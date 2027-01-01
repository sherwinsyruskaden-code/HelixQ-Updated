"""Front page: one button, 'Start screening'."""

import streamlit as st

from affinitylens.ui import helix_skin, theme

theme.apply()
helix_skin.apply()
helix_skin.hero(
    "From a protein sequence to",
    "ranked drug candidates",
    "Paste a target protein. AffinityLens identifies it, proposes compounds, filters out the "
    "unsuitable ones, checks what is already known and suggests the most promising few.",
    "Virtual drug screening",
)
if st.button("Start screening", type="primary"):
    st.switch_page("views/workspace.py" if st.session_state.get("user") else "views/login.py")
c1, c2, c3 = st.columns(3)
for col, title, text in [
    (c1, "Identify", "Your sequence is matched to a known protein and its measured chemistry."),
    (c2, "Screen", "Candidates are generated, filtered for structure problems and checked "
     "against ChEMBL and PubChem."),
    (c3, "Rank", "Potency is estimated by a model validated on that protein; a varied top ten is "
     "chosen."),
]:  # fmt: skip
    col.markdown(f'<div class="hx-card"><b>{title}</b><br>{text}</div>', unsafe_allow_html=True)
st.caption("Estimates from a computer model, not lab results. Nothing here has been tested.")
