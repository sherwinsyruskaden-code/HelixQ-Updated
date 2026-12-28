"""AffinityLens research workbench: navigation entry point (`make app`).

Every page reads real artefacts (checkpoints, sealed test results, benchmark tables). When an
artefact is missing the page says so and names the command that creates it; nothing is simulated.
"""

from __future__ import annotations

from html import escape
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
    "Start": [st.Page(HERE / "views" / "overview.py", title="Home", default=True)],
    "Discover": [
        st.Page(HERE / "views" / "shortlist.py", title="Shortlist in 3D", url_path="shortlist"),
        st.Page(HERE / "views" / "predict.py", title="Check a molecule", url_path="predict"),
        st.Page(HERE / "views" / "candidates.py", title="Browse candidates", url_path="candidates"),
    ],
    "Lab": [
        st.Page(HERE / "views" / "optimisation.py", title="Optimiser lab", url_path="optimiser"),
        st.Page(HERE / "views" / "results.py", title="Results", url_path="results"),
        st.Page(HERE / "views" / "methods.py", title="Methods", url_path="methods"),
    ],
}
nav = st.navigation(pages)

with st.sidebar:
    pref = st.radio(
        "Compute device",
        device.CHOICES,
        index=device.CHOICES.index(device.get_default()),
        horizontal=True,
        key="device_pref",
        help="auto uses CUDA when it works. Applies to neural models and ESM-2 only; RDKit, "
        "HiGHS and the annealers always run on the CPU.",
    )
    device.set_default(pref)
    rep = device.resolve()
    vram = (
        f"{rep.vram_free_mib:,} of {rep.vram_total_mib:,} MiB free"
        if rep.vram_total_mib
        else "no GPU memory"
    )
    status = "GPU acceleration active" if rep.accelerated else "Running on CPU"
    st.markdown(
        f'<div class="al-rail-block"><b>{status}</b><br>'
        f'<span class="al-rail-k">{escape(rep.gpu_name or "no CUDA device")}</span><br>'
        f'<span class="al-rail-k">{escape(vram)}</span><br>'
        f'<span class="al-rail-k">{escape(rep.note)}</span></div>',
        unsafe_allow_html=True,
    )

nav.run()
