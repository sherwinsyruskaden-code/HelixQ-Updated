"""AffinityLens research workbench: navigation entry point (`make app`).

Every page reads real artefacts (checkpoints, sealed test results, benchmark tables). When an
artefact is missing the page says so and names the command that creates it; nothing is simulated.
"""

from __future__ import annotations

from pathlib import Path

import streamlit as st

from affinitylens import device

HERE = Path(__file__).resolve().parent

st.set_page_config(
    page_title="AffinityLens", layout="wide", initial_sidebar_state="expanded", page_icon=None
)
st.logo(
    str(HERE / "assets" / "logo.svg"), icon_image=str(HERE / "assets" / "mark.svg"), size="large"
)

pages = {
    "AffinityLens": [
        st.Page(HERE / "views" / "overview.py", title="Home", default=True),
        st.Page(HERE / "views" / "discover.py", title="Discover", url_path="discover"),
        st.Page(HERE / "views" / "shortlist.py", title="Results", url_path="results"),
    ],
    "Research and technical": [
        st.Page(HERE / "views" / "technical.py", title="Compute and models", url_path="compute"),
        st.Page(HERE / "views" / "results.py", title="Benchmarks", url_path="benchmarks"),
        st.Page(HERE / "views" / "optimisation.py", title="Optimiser lab", url_path="optimiser"),
        st.Page(HERE / "views" / "predict.py", title="Check a molecule", url_path="predict"),
        st.Page(HERE / "views" / "candidates.py", title="Candidate pools", url_path="candidates"),
        st.Page(HERE / "views" / "methods.py", title="Methods", url_path="methods"),
    ],
}
nav = st.navigation(pages)
device.set_default(st.session_state.get("device_pref", "auto"))
nav.run()
