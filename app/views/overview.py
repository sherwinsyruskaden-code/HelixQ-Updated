"""Home: what AffinityLens does, how it works, and a start button for each demonstration."""

import json

import streamlit as st
import streamlit.components.v1 as components

from affinitylens.discovery import targetmodel, targets
from affinitylens.ui import discovery_ui, theme, viewer

theme.apply()

IMATINIB = "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1"


@st.cache_data(show_spinner=False)
def hero_molecule():
    return viewer.build_molecule(IMATINIB, n_confs=4)


with st.container(key="panel_hero"):
    hl, hr = st.columns([5, 6], gap="large")
    with hl:
        st.markdown(
            '<div class="al-hero"><h1>From a target protein to ten compounds worth testing.</h1>'
            "<p>Give AffinityLens a known disease target. It proposes compounds, throws out "
            "unsuitable ones, estimates how strongly the rest would bind, checks whether they are "
            "already known, and returns a short, varied list you can inspect in 3D.</p></div>",
            unsafe_allow_html=True,
        )
        theme.page_link("views/discover.py", label="Start discovery")
    with hr:
        mol = hero_molecule()
        if mol:
            components.html(
                viewer.scene_html(
                    [
                        {
                            "name": "Imatinib (example)",
                            "detail": "an approved kinase inhibitor",
                            **mol,
                        }
                    ],
                    height=330,
                    aria="Rotating 3D structure of imatinib, shown as an example",
                ),
                height=346,
            )

st.markdown("### How it works")
st.markdown(
    '<div class="al-steps-flow">'
    "<div><b><i>1</i>Choose a target</b><span>A disease demonstration, your own sequence, or a "
    "UniProt entry. The sequence is checked.</span></div>"
    "<div><b><i>2</i>Propose compounds</b><span>New structures are built from fragments and "
    "variants of compounds already measured against this target.</span></div>"
    "<div><b><i>3</i>Filter</b><span>Invalid, duplicate, reactive or hard-to-make structures "
    "are removed, each with a stated reason.</span></div>"
    "<div><b><i>4</i>Predict</b><span>A model trained on measured results for this target "
    "estimates potency and how sure it is.</span></div>"
    "<div><b><i>5</i>Shortlist</b><span>Novelty is checked, then up to ten varied candidates "
    "are chosen. Fewer if fewer qualify.</span></div></div>",
    unsafe_allow_html=True,
)

st.markdown("### Start from a demonstration")
demos = targets.load_demos()
if not demos:
    theme.callout("limit", "No verified targets found. Run: python scripts/fetch_targets.py")
cols = st.columns(len(demos) or 1, gap="medium")
for col, d in zip(cols, demos, strict=False):
    metrics = None
    mpath = targetmodel.RUNS / d.key / "metrics.json"
    if mpath.exists():
        metrics = json.loads(mpath.read_text())
    label, kind, _ = discovery_ui.model_quality(metrics)
    with col, st.container(key=f"panel_task_{d.key}"):
        st.markdown(f"**{d.disease.split(' (')[0]}**")
        st.write(d.name)
        st.caption(f"UniProt {d.accession}, {d.length} residues")
        st.markdown(theme.chip(label, kind), unsafe_allow_html=True)
        if st.button("Use this target", key=f"use_{d.key}", width="stretch"):
            st.session_state["target_key"] = d.key
            st.switch_page("views/discover.py")

st.markdown("### What the results do and do not mean")
a, b, c = st.columns(3, gap="large")
with a:
    st.markdown("**Estimates, not measurements.**")
    st.write(
        "Potency numbers come from a statistical model trained on published lab results for "
        "this one target. They are good for ranking, not proof of activity."
    )
with b:
    st.markdown("**\u201cNot found\u201d is not \u201cnew\u201d.**")
    st.write(
        "Novelty means not found in the databases that were searched, which are named on "
        "every result. It says nothing about patents or unpublished work."
    )
with c:
    st.markdown("**Shapes are not binding poses.**")
    st.write(
        "The 3D view shows a computed shape of the molecule on its own. No docking has been "
        "run, and nothing here shows safety or effectiveness in people."
    )
