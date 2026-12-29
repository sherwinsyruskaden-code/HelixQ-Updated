"""Discover: choose and verify a target, then run the discovery pipeline with real progress."""

import hashlib
import json

import streamlit as st

from affinitylens.discovery import evidence, pipeline, rank, sources, targetmodel, targets
from affinitylens.ui import discovery_ui, theme

theme.apply()
theme.header(
    "Discover",
    "Choose a known target protein, check it, and start. A disease has no sequence of its own: "
    "you pick the protein that is associated with it.",
)


@st.cache_data(show_spinner="Comparing with the proteins the benchmark models know...")
def support_for(seq: str):
    return targets.assess_support(seq)


demos = {d.key: d for d in targets.load_demos()}
if not demos:
    theme.callout(
        "limit", "No verified demonstration targets. Run: python scripts/fetch_targets.py"
    )

# ------------------------------------------------------------------ step 1: choose
st.markdown(
    '<div class="al-steps"><span><b>1</b> Choose a target</span><span><b>2</b> Check it</span>'
    "<span><b>3</b> Run discovery</span></div>",
    unsafe_allow_html=True,
)
mode = st.radio(
    "Where does the target come from?",
    ["Disease demonstration", "Enter a sequence", "Load from UniProt"],
    horizontal=True,
    key="source_mode",
)
target: targets.Target | None = None

if mode == "Disease demonstration":
    keys = list(demos)
    default = (
        keys.index(st.session_state["target_key"])
        if st.session_state.get("target_key") in keys
        else 0
    )
    pick = st.selectbox(
        "Disease and target",
        keys,
        index=default if keys else None,
        format_func=lambda k: f"{demos[k].disease.split(' (')[0]}: {demos[k].name}",
    )
    target = demos.get(pick)
elif mode == "Enter a sequence":
    name = st.text_input("Name for this target (optional)", "My target")
    raw = st.text_area("Amino-acid sequence (plain text or FASTA)", height=140, key="raw_seq")
    chembl_id = st.text_input(
        "ChEMBL target id (optional)",
        placeholder="for example CHEMBL203",
        help="Links your protein to measured results in ChEMBL. The id is only accepted if the "
        "protein there is at least 90% identical to your sequence.",
    )
    if raw.strip():
        try:
            seq = targets.clean_sequence(raw)
            target = targets.Target(
                key="custom_" + hashlib.sha256(seq.encode()).hexdigest()[:8],
                disease="",
                name=name or "My target",
                organism="not stated",
                accession="(entered by you)",
                sequence=seq,
                source="entered by user",
                sequence_sha256=hashlib.sha256(seq.encode()).hexdigest(),
                verified=False,
            )
            if chembl_id.strip():
                target = targets.link_chembl(target, chembl_id)
        except targets.SequenceError as exc:
            theme.callout("limit", str(exc))
            target = None
else:
    c1, c2 = st.columns([2, 3])
    acc = c1.text_input("UniProt accession", placeholder="for example P00533")
    chain = c2.text_input(
        "Chain or mature protein name (optional)",
        placeholder="for example Protease",
        help="Cut one named chain out of a polyprotein entry.",
    )
    if acc.strip():
        try:
            target = targets.target_from_uniprot(
                acc, chain=chain.strip() or None, key=acc.strip().lower()
            )
        except targets.SequenceError as exc:
            theme.callout("limit", str(exc))
        if target is not None:
            from affinitylens.discovery import chembl

            try:
                found = chembl.targets_for_accession(target.accession)
            except sources.SourceError:
                found = []
            if found:
                target.chembl_target = found[0]["target_chembl_id"]
                target.notes.append(f"ChEMBL {target.chembl_target} found for this accession.")

if target is None:
    st.stop()

# ------------------------------------------------------------------ step 2: check
st.markdown("##### Check the target")
left, right = st.columns([3, 2], gap="large")
with left:
    where = (
        f"{target.source} {target.accession}, retrieved {target.retrieved}"
        if target.verified
        else "entered by you; not checked against a database"
    )
    st.markdown(
        f'<div class="al-target"><b>{target.disease or "Custom target"}</b>'
        f"<h3>{target.name}</h3>"
        f"{target.organism}. {target.length} residues. Source: {where}."
        + (f"<br><i>{target.rationale}</i>" if target.rationale else "")
        + "</div>",
        unsafe_allow_html=True,
    )
    with st.expander(f"Show the sequence ({target.length} residues)"):
        st.markdown(
            f'<div class="al-seq">{target.sequence}</div>'
            f'<div class="al-check">SHA-256 {target.sequence_sha256[:16]}...</div>',
            unsafe_allow_html=True,
        )
with right:
    sup = support_for(target.sequence)
    items = [
        ("ok", "Sequence", f"{target.length} residues, only the 20 standard amino acids"),
        (
            "ok" if target.verified else "nt",
            "Identity",
            f"matches UniProt {target.accession} ({target.organism})"
            if target.verified
            else "not verified; you supplied the sequence",
        ),
    ]
    items.append(
        (
            "ok" if sup.tier in {"known_protein", "close_homologue"} else "nt",
            "Benchmark models",
            sup.summary,
        )
    )
    discovery_ui.checks(items)

has_data = evidence.available(target)
metrics = None
mpath = targetmodel.RUNS / target.key / "metrics.json"
if mpath.exists():
    metrics = json.loads(mpath.read_text())
if has_data:
    ev = json.loads((evidence.DATA / f"{target.key}.report.json").read_text())
    label, kind, explain = discovery_ui.model_quality(metrics)
    st.markdown(
        f"**Measured evidence:** {ev['compounds']:,} compounds with exact {ev['measurement']} values "
        f"from ChEMBL biochemical assays. &nbsp; {theme.chip(label, kind)}",
        unsafe_allow_html=True,
    )
    st.caption(explain if metrics else "The model will be trained and validated when you start.")
elif target.chembl_target:
    theme.callout(
        "note",
        f"Measured results for this target (ChEMBL {target.chembl_target}) have not been "
        "downloaded yet. The first download can take several minutes.",
    )
    if st.button("Download measured data from ChEMBL"):
        with st.status("Downloading", expanded=True) as stat:
            try:
                evidence.build(target, st.write)
                stat.update(label="Downloaded", state="complete")
                st.rerun()
            except (sources.SourceError, ValueError) as exc:
                stat.update(label="Download failed", state="error")
                theme.callout("limit", str(exc))
else:
    theme.callout(
        "limit",
        "No measured data are linked to this protein, so no affinity model can be trained for it. "
        "The benchmark models cover kinases only and were not validated for other proteins. Add a "
        "ChEMBL target id or choose another target.",
    )

# ------------------------------------------------------------------ step 3: run
with st.expander("Settings (optional)"):
    s1, s2, s3 = st.columns(3)
    k = s1.slider("How many candidates", 1, 10, 10)
    kappa = s2.slider("Distrust uncertain predictions", 0.0, 2.0, 1.0, 0.1)
    lam = s3.slider("Prefer a varied shortlist", 0.0, 3.0, 1.0, 0.1)
    o1, o2 = st.columns(2)
    online = o1.toggle("Check novelty in ChEMBL and PubChem", True)
    seed = o2.number_input("Random seed", 0, 9999, 0)

go = st.button("Start discovery", type="primary", disabled=not has_data)
if go:
    cfg = pipeline.DiscoveryConfig(
        seed=int(seed), online_novelty=online, rank=rank.RankConfig(k=k, kappa=kappa, lam=lam)
    )
    total = len(pipeline.STAGES)
    box = st.status("Discovery running", expanded=True)

    def progress(i: int, name: str, detail: str) -> None:
        if detail == "running":
            box.update(label=f"Step {i + 1} of {total}: {name}")
        else:
            box.write(f"**{name}.** {detail}")

    try:
        result = pipeline.run(target, cfg, progress)
        st.session_state["discovery"] = result
        saved = result.save()
        if result.stopped_at:
            box.update(label=f"Stopped: {result.message}", state="error")
        else:
            box.update(label="Discovery finished", state="complete", expanded=False)
        st.session_state["discovery_dir"] = str(saved)
    except Exception as exc:
        box.update(label="Discovery failed", state="error")
        theme.callout("limit", f"{type(exc).__name__}: {exc}")

res = st.session_state.get("discovery")
if res is not None and res.target.key == target.key:
    if res.stopped_at:
        theme.callout("limit", f"Stopped at '{res.stopped_at}': {res.message}")
    else:
        discovery_ui.funnel(
            [
                ("compounds made", res.stages[3].get("generated", 0)),
                ("valid and unique", res.stages[3].get("unique_valid", 0)),
                ("passed structure checks", len(res.candidates)),
                ("potentially novel", int((res.candidates.novelty == "potentially_novel").sum())),
                ("shortlisted", len(res.shortlist)),
            ]
        )
        if res.message:
            theme.callout("note", res.message)
        theme.page_link("views/shortlist.py", label="Open the results")
