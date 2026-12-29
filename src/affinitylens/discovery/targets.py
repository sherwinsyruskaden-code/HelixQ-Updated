"""Target proteins: sequence validation, verified demonstration targets, and the support gate.

A disease has no sequence. Each demonstration is a *known target protein associated with a disease*,
and its sequence comes from UniProt with the accession, organism, chain and retrieval date recorded
in ``verified_targets.json`` (regenerate and re-verify with ``scripts/fetch_targets.py``).

The support gate answers one question honestly: how close is this protein to anything the
Davis/KIBA affinity models were trained on? Those models learned from kinases only.
"""

from __future__ import annotations

import json
import re
import shutil
import subprocess
import tempfile
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

from affinitylens.discovery import sources

HERE = Path(__file__).resolve().parent
VERIFIED = HERE / "verified_targets.json"
UNIPROT = "https://rest.uniprot.org/uniprotkb"
STANDARD = set("ACDEFGHIKLMNPQRSTVWY")
MIN_LEN, MAX_LEN = 20, 5000

# (key, disease, accession, chain description to cut out or None for the whole entry, organism)
DEMO_SPECS: list[dict[str, Any]] = [
    {
        "key": "covid19_mpro",
        "disease": "COVID-19",
        "target": "SARS-CoV-2 main protease (Mpro, 3C-like proteinase, nsp5)",
        "accession": "P0DTD1",
        "chain": "3C-like proteinase nsp5",
        "organism": "Severe acute respiratory syndrome coronavirus 2",
        "chembl_target": None,
        "assay_include": r"3C|main protease|Mpro|3CL|nsp5",
        "assay_exclude": r"papain|PLpro|PL-pro|nsp3",
        "why": "The viral protease that cuts the replicase polyprotein; the target of nirmatrelvir.",
    },
    {
        "key": "cancer_egfr",
        "disease": "Cancer (non-small-cell lung cancer)",
        "target": "Epidermal growth factor receptor (EGFR)",
        "accession": "P00533",
        "chain": None,
        "organism": "Homo sapiens",
        "chembl_target": None,
        "why": "A receptor tyrosine kinase; target of erlotinib, gefitinib and osimertinib.",
    },
    {
        "key": "hiv_protease",
        "disease": "HIV/AIDS",
        "target": "HIV-1 protease",
        "accession": "P04585",
        "chain": "Protease",
        "organism": "Human immunodeficiency virus type 1",
        "chembl_target": "CHEMBL243",
        "why": "The viral aspartic protease that matures virus particles; target of ritonavir "
        "and darunavir.",
    },
    {
        "key": "alzheimers_ache",
        "disease": "Alzheimer's disease (symptomatic treatment)",
        "target": "Acetylcholinesterase (AChE)",
        "accession": "P22303",
        "chain": "Acetylcholinesterase",
        "organism": "Homo sapiens",
        "chembl_target": None,
        "why": "The enzyme inhibited by donepezil, galantamine and rivastigmine, the approved "
        "symptomatic Alzheimer's drugs. It treats symptoms; it is not a disease-modifying target.",
    },
]


class SequenceError(ValueError):
    """The sequence cannot be used; the message is safe to show."""


def clean_sequence(text: str) -> str:
    """Accept plain or FASTA text; return an upper-case sequence of standard residues."""
    lines = [ln.strip() for ln in text.strip().splitlines() if not ln.strip().startswith(">")]
    seq = re.sub(r"\s+", "", "".join(lines)).upper()
    if not seq:
        raise SequenceError("Enter an amino-acid sequence (plain text or FASTA).")
    bad = sorted(set(seq) - STANDARD)
    if bad:
        raise SequenceError(
            f"Unsupported letters: {''.join(bad)}. Use the 20 standard amino-acid letters."
        )
    if not MIN_LEN <= len(seq) <= MAX_LEN:
        raise SequenceError(f"Length must be {MIN_LEN} to {MAX_LEN} residues (got {len(seq)}).")
    return seq


@dataclass
class Target:
    key: str
    disease: str
    name: str
    organism: str
    accession: str
    sequence: str
    source: str = "UniProtKB"
    chain: str | None = None
    residues: tuple[int, int] | None = None
    retrieved: str = ""
    sequence_sha256: str = ""
    chembl_target: str | None = None
    rationale: str = ""
    assay_include: str | None = None
    assay_exclude: str | None = None
    verified: bool = True
    notes: list[str] = field(default_factory=list)

    @property
    def length(self) -> int:
        return len(self.sequence)


def load_demos() -> list[Target]:
    if not VERIFIED.exists():
        return []
    items = json.loads(VERIFIED.read_text(encoding="utf8"))["targets"]
    out = []
    for it in items:
        it = dict(it)
        it["residues"] = tuple(it["residues"]) if it.get("residues") else None
        out.append(Target(**it))
    return out


def fetch_uniprot(accession: str) -> dict[str, Any]:
    acc = accession.strip().upper()
    if not re.fullmatch(
        r"[A-Z][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}", acc
    ):
        raise SequenceError("Not a valid UniProt accession (for example P00533).")
    try:
        return sources.get_json(f"{UNIPROT}/{acc}.json")
    except sources.SourceError as exc:
        raise SequenceError(f"UniProt lookup failed: {exc}") from exc


def target_from_uniprot(
    accession: str, *, chain: str | None = None, key: str = "", disease: str = ""
) -> Target:
    """Build a Target from a UniProt entry (whole entry, or one named chain)."""
    import hashlib

    js = fetch_uniprot(accession)
    seq = js["sequence"]["value"]
    name = (
        js.get("proteinDescription", {})
        .get("recommendedName", {})
        .get("fullName", {})
        .get("value", js["primaryAccession"])
    )
    residues = None
    if chain:
        feats = [
            f
            for f in js.get("features", [])
            if f["type"] in {"Chain", "Peptide"}
            and f.get("description", "").lower() == chain.lower()
        ]
        if not feats:
            raise SequenceError(f"UniProt entry {accession} has no chain called {chain!r}.")
        a, b = feats[0]["location"]["start"]["value"], feats[0]["location"]["end"]["value"]
        seq, residues, name = seq[a - 1 : b], (a, b), f"{name}: {chain}"
    seq = clean_sequence(seq)
    rec = sources.fetch(f"{UNIPROT}/{accession.strip().upper()}.json")
    return Target(
        key=key or js["primaryAccession"].lower(),
        disease=disease,
        name=name,
        organism=js["organism"]["scientificName"],
        accession=js["primaryAccession"],
        sequence=seq,
        chain=chain,
        residues=residues,
        retrieved=rec["fetched"][:10],
        sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),
    )


def to_json(t: Target) -> dict[str, Any]:
    d = asdict(t)
    d["residues"] = list(t.residues) if t.residues else None
    return d


# ---------------------------------------------------------------------------- support gate


@dataclass(frozen=True)
class Support:
    tier: str  # "known_protein" | "close_homologue" | "distant" | "none"
    identity: float
    coverage: float
    best_match: str
    best_dataset: str
    summary: str
    affinity_model_ok: bool


def _training_fasta() -> Path:
    """FASTA of every protein in the Davis and KIBA training panels (cached)."""
    from affinitylens.data.prepare import load_prepared

    out = sources.CACHE / "training_proteins.fasta"
    if out.exists():
        return out
    out.parent.mkdir(parents=True, exist_ok=True)
    lines = []
    for ds in ("davis", "kiba"):
        prep = load_prepared(ds, sources.ROOT / "data" / "processed")
        for pid, seq in zip(prep.proteins.protein_id, prep.proteins.sequence, strict=True):
            lines += [f">{ds}|{pid}", str(seq)]
    out.write_text("\n".join(lines) + "\n")
    return out


def best_hit(sequence: str, reference: Path, threads: int = 4) -> tuple[str, float, float]:
    """Most similar reference protein by MMseqs2: (name, identity 0-1, query coverage 0-1)."""
    if shutil.which("mmseqs") is None:
        raise RuntimeError("mmseqs is not on PATH (it ships in the conda environment)")
    with tempfile.TemporaryDirectory() as tmp:
        q = Path(tmp) / "q.fasta"
        q.write_text(f">query\n{sequence}\n")
        out = Path(tmp) / "hits.tsv"
        subprocess.run(
            [
                "mmseqs", "easy-search", str(q), str(reference), str(out), str(Path(tmp) / "t"),
                "--format-output", "target,fident,qcov", "-s", "7.5", "-e", "1e-3",
                "--threads", str(threads), "-v", "1",
            ],
            check=True,
            capture_output=True,
        )  # fmt: skip
        rows = [ln.split("\t") for ln in out.read_text().splitlines() if ln.strip()]
    if not rows:
        return "", 0.0, 0.0
    best = max(rows, key=lambda r: float(r[1]) * float(r[2]))
    return best[0], float(best[1]), float(best[2])


def assess_support(sequence: str) -> Support:
    """How far is this protein from the proteins the Davis/KIBA affinity models learned from?

    Tiers are tied to this project's own evaluation: its cold-protein splits held out proteins
    that share less than 40 % identity with training proteins, and results there were weak.
    """
    name, ident, cov = best_hit(sequence, _training_fasta())
    ds = name.split("|")[0] if name else ""
    if ident >= 0.95 and cov >= 0.9:
        tier, ok = "known_protein", True
        msg = f"Essentially the same protein as {name.split('|')[-1]} in the {ds} kinase panel."
    elif ident >= 0.40 and cov >= 0.5:
        tier, ok = "close_homologue", True
        msg = (
            f"A kinase-panel homologue exists ({name.split('|')[-1]}, {ident:.0%} identity). "
            "Held-out-protein accuracy was weak in the project's tests."
        )
    elif name:
        tier, ok = "distant", False
        msg = f"Only a distant relative in the kinase panel ({ident:.0%} identity)."
    else:
        tier, ok = "none", False
        msg = "No similar protein in the kinase panels the Davis/KIBA models were trained on."
    return Support(tier, ident, cov, name.split("|")[-1], ds, msg, ok)


def sequence_identity(a: str, b: str) -> float:
    """MMseqs2 identity (0-1) of the best local alignment between two sequences."""
    with tempfile.TemporaryDirectory() as tmp:
        ref = Path(tmp) / "r.fasta"
        ref.write_text(f">ref\n{b}\n")
        return best_hit(a, ref)[1]


def link_chembl(target: Target, chembl_id: str) -> Target:
    """Attach a ChEMBL target id after checking that it is the same protein (identity >= 90 %)."""
    from affinitylens.discovery import chembl

    cid = chembl_id.strip().upper()
    if not re.fullmatch(r"CHEMBL\d+", cid):
        raise SequenceError("A ChEMBL target id looks like CHEMBL203.")
    try:
        info = sources.get_json(f"{chembl.API}/target/{cid}.json")
        comp = info["target_components"][0]["accession"]
        ref_seq = fetch_uniprot(comp)["sequence"]["value"]
    except (sources.SourceError, KeyError, IndexError) as exc:
        raise SequenceError(f"Could not read ChEMBL target {cid}: {exc}") from exc
    if info.get("target_type") != "SINGLE PROTEIN":
        raise SequenceError(f"{cid} is a {info.get('target_type')}, not a single protein.")
    ident = sequence_identity(target.sequence, ref_seq)
    if ident < 0.9:
        raise SequenceError(
            f"{cid} ({info['pref_name']}) is only {ident:.0%} identical to your sequence, so "
            "its measurements would not describe this protein."
        )
    target.chembl_target = cid
    target.notes.append(f"ChEMBL {cid} ({info['pref_name']}), identity {ident:.0%}.")
    return target
