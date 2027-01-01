"""AffinityLens: pick a disease, get a short list of suggested compounds."""

import pandas as pd
import streamlit as st
import streamlit.components.v1 as components

from affinitylens.discovery import evidence, pipeline, protein, resolve, structures, targets
from affinitylens.ui import chem, discovery_ui, helix_skin, proteinviewer, theme, viewer

user = st.session_state.get("user")
if not user:
    st.switch_page("views/login.py")

theme.apply()
helix_skin.apply()
top, out = st.columns([5, 1], vertical_alignment="center")
top.markdown(f"Signed in as **{user['name']}**")
if out.button("Sign out"):
    st.session_state.clear()
    st.switch_page("views/landing.py")
helix_skin.hero(
    "Screen a target",
    "protein",
    "Paste the amino-acid sequence of a disease-related protein, or load an example. "
    "AffinityLens identifies it and returns everything it can find out.",
    "Workspace",
)


@st.cache_data(show_spinner=False)
def conformers(smiles: str):
    return viewer.build_molecule(smiles, n_confs=5)


@st.cache_data(show_spinner="Reading the protein structure")
def structure_for(key: str, _target):
    try:
        return structures.load(_target), ""
    except (structures.StructureError, RuntimeError, OSError) as exc:
        return None, str(exc)


demos = {d.key: d for d in targets.load_demos()}
EXAMPLES = {k: f"{d.disease.split(' (')[0]}: {d.name.split(' (')[0]}" for k, d in demos.items()}
ex = st.selectbox(
    "Load an example", ["(none)", *EXAMPLES], format_func=lambda k: EXAMPLES.get(k, k)
)
if ex != "(none)" and st.session_state.get("loaded_example") != ex:
    st.session_state["seq_box"] = demos[ex].sequence
    st.session_state["loaded_example"] = ex
    st.rerun()
raw = st.text_area("Protein sequence (plain letters or FASTA)", height=150, key="seq_box")
go = st.button("Analyse", type="primary", disabled=not raw.strip())

if go:
    st.session_state.pop("discovery", None)
    with st.status("Working. This takes a few minutes.", expanded=True) as box:
        try:
            box.write("Identifying the protein")
            found = resolve.identify(raw)
            if found.problem and found.target is None:
                box.update(label="Could not identify the protein", state="error")
                st.session_state["problem"] = found.problem
            else:
                tgt = found.target
                st.session_state["how"] = found.how
                if found.problem:
                    st.session_state["problem"] = found.problem
                    st.session_state["partial"] = tgt
                else:
                    st.session_state.pop("problem", None)
                    if not evidence.available(tgt):
                        box.write(
                            "Downloading measured compounds for this protein (first time only)"
                        )
                        evidence.build(tgt, box.write)
                    box.write("Searching for candidates")
                    result = pipeline.run(tgt, pipeline.DiscoveryConfig(), None)
                    result.save()
                    st.session_state["discovery"] = result
                    box.update(label="Done", state="complete", expanded=False)
        except Exception as exc:  # shown to the user, not hidden
            box.update(label="Something went wrong", state="error")
            st.session_state["problem"] = f"{type(exc).__name__}: {exc}"

if st.session_state.get("problem"):
    theme.callout("limit", st.session_state["problem"])
res = st.session_state.get("discovery")
if res is None:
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


tab_info, tab_sug, tab_prot, tab_known = st.tabs(
    ["Protein info", "Suggestions", "3D structure", "Already known"]
)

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


with tab_info:
    tg = res.target
    pr = protein.profile(tg.sequence)
    st.markdown(f"### {tg.name}")
    st.markdown(
        f"{tg.organism}. {('Associated disease: ' + tg.disease.split(' (')[0] + '. ') if tg.disease else ''}"
        f"{tg.rationale}"
    )
    if st.session_state.get("how"):
        st.caption(st.session_state["how"])
    c1, c2, c3, c4 = st.columns(4)
    c1.metric("Length", f"{pr['length']} residues")
    c2.metric("Mass", f"{pr['mass_kda']} kDa")
    c3.metric("Isoelectric point", pr["pi"])
    c4.metric("UniProt", tg.accession)
    st.markdown("**Amino-acid makeup (%)**")
    st.markdown(
        "".join(
            f'<div class="hx-bar"><span>{g}</span><i style="width:{v * 4}px"></i><span>{v}%</span></div>'
            for g, v in pr["groups"].items()
        ),
        unsafe_allow_html=True,
    )
    mq_label, mq_kind, mq_text = discovery_ui.model_quality(res.model_metrics)
    st.markdown(
        f"**Measured data and model.** {(res.evidence or {}).get('compounds', 0):,} compounds with measured "
        f"{(res.evidence or {}).get('measurement', '')} values were used to learn from. "
        f"{theme.chip(mq_label, mq_kind)} {mq_text}",
        unsafe_allow_html=True,
    )
    with st.expander(f"Sequence ({pr['length']} residues)"):
        st.code(tg.sequence, language=None)
    if tg.chembl_target:
        st.caption(
            f"ChEMBL target {tg.chembl_target}. Sources: UniProt (CC BY 4.0), ChEMBL (CC BY-SA 3.0), "
            "RCSB PDB, PubChem."
        )

with tab_prot:
    st.markdown(
        f"**{res.target.name}** ({res.target.organism}). {res.target.rationale} "
        "Below is a real, experimentally measured structure of this protein with a known drug-like "
        "molecule bound in it."
    )
    s, why = structure_for(res.target.key, res.target)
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
