"""Candidate-pool builder shared by the Candidates and Optimiser pages.

Two sources: a retrospective pool (held-out predictions *and* measured values, so a selection can
be scored) or new compounds scored live by the saved ensemble. Unmeasured pairs are unknown, never
negative.
"""

from __future__ import annotations

from dataclasses import dataclass

import pandas as pd
import streamlit as st

from affinitylens import device
from affinitylens.data.prepare import load_prepared
from affinitylens.infer import Predictor, QueryError
from affinitylens.infer.predict import clean_inputs, drug_block, known_entities
from affinitylens.optimize import CandidatePool, retrospective, tanimoto_matrix
from affinitylens.ui import data, theme

MAX_CANDIDATES = 300


@dataclass
class PoolSpec:
    dataset: str
    protein: str
    unit: str
    retrospective: bool
    pool: CandidatePool
    table: pd.DataFrame  # candidate, smiles, predicted, sigma, [measured | low, high, regime]
    known_smiles: list[str]


@st.cache_data
def prepared(ds: str):
    p = load_prepared(ds, data.DATA / "processed")
    return p.drugs, p.proteins


@st.cache_data
def oof_frame(ds: str):
    return retrospective.prediction_frame(ds, data.ROOT)


@st.cache_resource
def predictor(ds: str, dev: str) -> Predictor:
    return Predictor(data.registry(), data.RUNS, ds)


def build(prefix: str) -> PoolSpec | None:
    """Render the pool controls and return the pool, or ``None`` until one is ready."""
    ready, why = data.artefacts_ready()
    if not ready:
        theme.callout("limit", why)
        return None
    dataset = st.radio(
        "Dataset",
        ["davis", "kiba"],
        horizontal=True,
        format_func=str.capitalize,
        key=f"{prefix}_ds",
    )
    unit = "pKd" if dataset == "davis" else "KIBA score"
    drugs, proteins = prepared(dataset)
    mode = st.radio(
        "Candidate source",
        ["Retrospective check (measured values known)", "New compounds (live prediction)"],
        key=f"{prefix}_mode",
        help="Retrospective: pairs the models never trained on, scored against measurements. "
        "New compounds: your SMILES, scored by the saved ensemble.",
    )
    known = drugs["smiles_canonical"].tolist()
    if mode.startswith("Retrospective"):
        frame = oof_frame(dataset)
        protein_id = st.selectbox(
            "Target protein", retrospective.eligible_proteins(frame), key=f"{prefix}_prot",
            help="Proteins with at least 40 measured drugs.",
        )  # fmt: skip
        c1, c2 = st.columns(2)
        cap = c1.slider("Candidates drawn from the measured drugs", 30, 200, 100, 10,
                        key=f"{prefix}_cap")  # fmt: skip
        seed = c2.number_input("Sampling seed", 0, 10_000, 0, key=f"{prefix}_seed")
        theme.callout(
            "note",
            "Scores are held-out cold-drug predictions (mean of two-tower and XGBoost); "
            "uncertainty is half their gap. Measured values evaluate a selection and never "
            "choose it.",
        )
        pool = retrospective.build_pool(
            dataset, protein_id, data.ROOT, cap=cap, seed=int(seed), frame=frame
        )
        table = pd.DataFrame(
            {"candidate": pool.ids, "smiles": pool.extra["smiles"], "predicted": pool.mu,
             "sigma": pool.sigma, "measured": pool.truth}
        )  # fmt: skip
        return PoolSpec(dataset, protein_id, unit, True, pool, table, known)

    protein_id = st.selectbox("Target protein", proteins["protein_id"].tolist(), key=f"{prefix}_np")
    sequence = str(proteins.loc[proteins.protein_id == protein_id, "sequence"].iloc[0])
    pasted = st.text_area(
        f"SMILES, one per line (optional name after a space; at most {MAX_CANDIDATES})",
        height=140, key=f"{prefix}_smi",
    )  # fmt: skip
    upload = st.file_uploader("Or upload a CSV with a smiles column (and optional name)",
                              type="csv", key=f"{prefix}_up")  # fmt: skip
    entries: list[tuple[str, str]] = []
    if upload is not None:
        try:
            df_up = pd.read_csv(upload)
            col = next((c for c in df_up.columns if c.lower() == "smiles"), None)
            if col is None:
                theme.callout("limit", "The CSV needs a column named 'smiles'.")
            else:
                name_col = next((c for c in df_up.columns if c.lower() == "name"), None)
                for i, row in df_up.iterrows():
                    entries.append((str(row[name_col]) if name_col else f"cmpd_{i}", str(row[col])))
        except (pd.errors.ParserError, UnicodeDecodeError, pd.errors.EmptyDataError) as exc:
            theme.callout("limit", f"Cannot read the CSV: {exc}")
    for i, line in enumerate(pasted.splitlines()):
        if line.strip():
            parts = line.split(None, 1)
            entries.append((parts[1].strip() if len(parts) > 1 else f"cmpd_{i}", parts[0]))
    if len(entries) > MAX_CANDIDATES:
        theme.callout("caution", f"Only the first {MAX_CANDIDATES} candidates are used.")
        entries = entries[:MAX_CANDIDATES]
    if not entries:
        theme.callout(
            "note",
            "Paste SMILES or upload a CSV, then select Score candidates. At least 5 are needed.",
        )
    if st.button("Score candidates", type="primary", disabled=not entries, key=f"{prefix}_score"):
        known_drugs, known_seqs = known_entities(drugs, proteins)
        flags = []
        for _, smi in entries:
            try:
                flags.append(drug_block(clean_inputs(smi, sequence)[0]) in known_drugs)
            except QueryError:
                flags.append(False)
        dev = device.resolve().resolved
        try:
            with st.status(f"Scoring {len(entries)} candidates on {dev.upper()}", expanded=False):
                scored, errors = predictor(dataset, dev).predict_many(
                    [s for _, s in entries], sequence, drug_known=flags,
                    protein_known=sequence in known_seqs,
                )  # fmt: skip
        except QueryError as exc:
            theme.callout("limit", str(exc))
            return None
        scored["candidate"] = [entries[p][0] for p in scored.position]
        scored["in_training_data"] = [flags[p] for p in scored.position]
        st.session_state[f"{prefix}_scored"] = (dataset, protein_id, scored, errors)
    got = st.session_state.get(f"{prefix}_scored")
    if not got or got[:2] != (dataset, protein_id):
        return None
    _, _, scored, errors = got
    for pos, msg in errors.items():
        theme.callout("caution", f"Line {pos + 1} skipped: {msg}")
    if scored["in_training_data"].any():
        theme.callout(
            "caution",
            "Some candidates are in the training data; their predictions are partly in-sample "
            "and optimistic.",
        )
    if len(scored) < 5:
        theme.callout("caution", "At least 5 scorable candidates are needed.")
        return None
    table = scored.rename(columns={"disagreement": "sigma"})[
        ["candidate", "smiles", "predicted", "sigma", "low", "high", "regime"]
    ]
    pool = CandidatePool(
        table.candidate.tolist(), table.predicted.to_numpy(), table.sigma.to_numpy(),
        tanimoto_matrix(table.smiles.tolist()),
    )  # fmt: skip
    return PoolSpec(dataset, protein_id, unit, False, pool, table, known)
