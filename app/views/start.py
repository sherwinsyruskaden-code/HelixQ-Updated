"""AffinityLens: pick a disease, get a short list of suggested compounds."""

import streamlit as st
import streamlit.components.v1 as components

from affinitylens.discovery import pipeline, targets
from affinitylens.ui import chem, discovery_ui, theme, viewer

theme.apply()
theme.header(
    "AffinityLens",
    "Choose a disease. AffinityLens looks for compounds that could act on its target protein "
    "and suggests the most promising ones.",
)


@st.cache_data(show_spinner=False)
def conformers(smiles: str):
    return viewer.build_molecule(smiles, n_confs=5)


demos = {d.key: d for d in targets.load_demos()}
keys = list(demos)
pick = st.selectbox(
    "Disease",
    keys,
    format_func=lambda k: (
        f"{demos[k].disease.split(' (')[0]}  (target: {demos[k].name.split(' (')[0]})"
    ),
)
go = st.button("Find candidates", type="primary")

if go:
    box = st.status("Working", expanded=True)

    def progress(i: int, name: str, detail: str) -> None:
        if detail == "running":
            box.update(label=f"{name}...")
        else:
            box.write(f"{name}: {detail}")

    try:
        result = pipeline.run(demos[pick], pipeline.DiscoveryConfig(), progress)
        result.save()
        st.session_state["discovery"] = result
        box.update(label="Done", state="complete", expanded=False)
    except Exception as exc:  # shown to the user, not hidden
        box.update(label="Something went wrong", state="error")
        theme.callout("limit", f"{type(exc).__name__}: {exc}")

res = st.session_state.get("discovery")
if res is None or res.target.key != pick:
    st.stop()
if res.stopped_at:
    theme.callout("limit", f"Could not finish ({res.stopped_at}): {res.message}")
    st.stop()

unit = res.unit
sl = res.shortlist
label, kind, explain = discovery_ui.model_quality(res.model_metrics)
st.subheader(f"{len(sl)} suggested compounds")
st.markdown(
    f"Prediction quality for this target: {theme.chip(label, kind)}", unsafe_allow_html=True
)
theme.callout(
    "caution",
    "These are computer estimates, not lab results. None has been tested. \u201cNot found\u201d means "
    "it was not in the databases checked (ChEMBL, PubChem). The 3D view shows the molecule's "
    "shape on its own, not how it would bind.",
)


@st.dialog("Compound details", width="large")
def detail(cid: str) -> None:
    c = sl[sl.candidate_id == cid].iloc[0]
    st.markdown(f"#### Rank {c['rank']}: {c.candidate_id}")
    t2d, t3d = st.tabs(["2D drawing", "3D shape"])
    with t2d:
        uri = chem.svg_data_uri(chem.depiction_svg(c.smiles, (520, 340)))
        st.markdown(f'<img src="{uri}" style="width:100%;max-width:520px">', unsafe_allow_html=True)
    with t3d:
        shape = conformers(c.smiles)
        if shape is None:
            st.info("A 3D shape could not be computed for this molecule.")
        else:
            components.html(
                viewer.scene_html(
                    [{"name": c.candidate_id, "detail": f"predicted {unit} {c.pred:.2f}", **shape}],
                    height=380,
                    aria=f"3D shape of {c.candidate_id}",
                ),
                height=396,
            )
    st.markdown(f"**Why it ranked here.** {c.why}")
    st.markdown("**SMILES**")
    st.code(c.smiles, language=None)


for row in sl.itertuples():
    a, b = st.columns([6, 1.2], vertical_alignment="center")
    a.markdown(discovery_ui.candidate_row(row, unit), unsafe_allow_html=True)
    if b.button("Details", key=f"d_{row.candidate_id}"):
        detail(row.candidate_id)

st.download_button(
    "Download the list (CSV)",
    sl.drop(columns=[c for c in sl.columns if sl[c].map(type).eq(list).any()]).to_csv(index=False),
    file_name=f"{res.target.key}_candidates.csv",
    mime="text/csv",
)
