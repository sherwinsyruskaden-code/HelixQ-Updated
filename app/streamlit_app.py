"""AffinityLens app entry point (`make app`): one page, pick a disease, get suggestions.

Every page reads real artefacts (checkpoints, sealed test results, benchmark tables). When an
artefact is missing the page says so and names the command that creates it; nothing is simulated.
"""

from __future__ import annotations

from pathlib import Path

import streamlit as st

from affinitylens import device

HERE = Path(__file__).resolve().parent

st.set_page_config(
    page_title="AffinityLens", layout="wide", initial_sidebar_state="collapsed", page_icon=None
)
st.logo(
    str(HERE / "assets" / "logo.svg"), icon_image=str(HERE / "assets" / "mark.svg"), size="large"
)

pages = [st.Page(HERE / "views" / "start.py", title="AffinityLens", default=True)]
nav = st.navigation(pages, position="hidden")
device.set_default(st.session_state.get("device_pref", "auto"))
nav.run()
