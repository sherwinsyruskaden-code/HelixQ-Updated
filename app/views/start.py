"""AffinityLens: pick a disease, get a short list of suggested compounds."""

import pandas as pd
import streamlit as st
import streamlit.components.v1 as components

from affinitylens.discovery import evidence, pipeline, structures, targets
from affinitylens.ui import chem, discovery_ui, helix_skin, proteinviewer, theme, viewer

theme.apply()
helix_skin.apply()
helix_skin.hero(
    "AI-guided search for",
    "new drug candidates",
    "Choose a disease. AffinityLens finds its target protein, proposes compounds, filters out "
    "unsuitable ones and suggests the most promising few.",
    "Drug candidate discovery",
)


@st.cache_data(show_spinner=False)
def conformers(smiles: str):
    return viewer.build_molecule(smiles, n_confs=5)


@st.cache_data(show_spinner="Reading the protein structure")
def protein(key: str):
    try:
        return structures.load(demos.get(key, res.target)), ""
    except (structures.StructureError, RuntimeError, OSError) as exc:
        return None, str(exc)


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
    with st.spinner("Searching. This takes a few minutes."):
        try:
            result = pipeline.run(demos[pick], pipeline.DiscoveryConfig(), None)
            result.save()
            st.session_state["discovery"] = result
        except Exception as exc:  # shown to the user, not hidden
            theme.callout("limit", f"Something went wrong: {type(exc).__name__}: {exc}")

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


tab_sug, tab_prot, tab_known = st.tabs(["Suggestions", "The protein", "Already known"])

with tab_sug:
    for row in sl.itertuples():
        a, b = st.columns([6, 1.2], vertical_alignment="center")
        a.markdown(discovery_ui.candidate_row(row, unit), unsafe_allow_html=True)
        if b.button("Details", key=f"d_{row.candidate_id}"):
            detail(row.candidate_id)

    st.download_button(
        "Download the list (CSV)",
        sl.drop(columns=[c for c in sl.columns if sl[c].map(type).eq(list).any()]).to_csv(
            index=False
        ),
        file_name=f"{res.target.key}_candidates.csv",
        mime="text/csv",
    )


with tab_prot:
    st.markdown(
        f"**{res.target.name}** ({res.target.organism}). {res.target.rationale} "
        "Below is a real, experimentally measured structure of this protein with a known drug-like "
        "molecule bound in it."
    )
    s, why = protein(res.target.key)
    if s is None:
        st.info("No verified structure is available for this protein. " + why)
    else:
        components.html(proteinviewer.scene_html(s, height=470), height=486)
        st.caption(
            f"PDB {s['pdb_id']}, {s['ligand_name']} bound. {proteinviewer.NOTE} "
            "The suggested compounds were not docked into it."
        )

with tab_known:
    st.markdown(
        "Compounds already measured against this protein, strongest first. Use them as a yardstick "
        "for the suggestions."
    )
    if evidence.available(res.target):
        data = pd.read_parquet(evidence.DATA / f"{res.target.key}.parquet").nlargest(12, "pact")
        data["structure"] = [chem.png_data_uri(m, (240, 170)) for m in data.smiles]
        data["strength"] = [discovery_ui.potency_text(v, res.unit[1:]) for v in data.pact]
        st.dataframe(
            data[["structure", "chembl_id", "strength"]],
            hide_index=True, width="stretch", row_height=70,
            column_config={"structure": st.column_config.ImageColumn("Structure"),
                           "chembl_id": "ChEMBL ID", "strength": "Measured strength"},
        )  # fmt: skip
        st.caption("Measured values from ChEMBL (open data, CC BY-SA 3.0).")
    kg = res.known_group
    if not kg.empty:
        st.markdown(f"**Suggestions that turned out to be known compounds ({len(kg)})**")
        kv = kg[["smiles", "known_name"]].copy()
        kv["structure"] = [chem.png_data_uri(m, (240, 170)) for m in kv.smiles]
        st.dataframe(
            kv[["structure", "known_name"]], hide_index=True, width="stretch", row_height=70,
            column_config={"structure": st.column_config.ImageColumn("Structure"),
                           "known_name": "Name"},
        )  # fmt: skip
