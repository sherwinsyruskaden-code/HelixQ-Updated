"""AffinityLens research workbench: navigation entry point (`make app`).

Every page reads real artefacts (checkpoints, sealed test results, benchmark tables). When an
artefact is missing the page says so and names the command that creates it; nothing is simulated.
"""

from __future__ import annotations

from pathlib import Path

import streamlit as st

HERE = Path(__file__).resolve().parent

st.set_page_config(
    page_title="AffinityLens", layout="wide", initial_sidebar_state="expanded", page_icon=None
)

pages = [
    st.Page(HERE / "views" / "overview.py", title="Overview", default=True),
    st.Page(HERE / "views" / "predict.py", title="Predict", url_path="predict"),
    st.Page(HERE / "views" / "candidates.py", title="Candidate selection", url_path="candidates"),
    st.Page(HERE / "views" / "results.py", title="Model results", url_path="results"),
    st.Page(
        HERE / "views" / "optimisation.py", title="Optimisation benchmark", url_path="optimiser"
    ),
    st.Page(HERE / "views" / "methods.py", title="Methods and limits", url_path="methods"),
]
st.navigation(pages).run()
