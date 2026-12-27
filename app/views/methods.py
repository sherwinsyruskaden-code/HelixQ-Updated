"""Methods and limits: the documents that define what the numbers mean."""

import streamlit as st

from affinitylens.ui import data, theme

theme.apply()
theme.header(
    "Methods and limits",
    "What was measured, how it was split and evaluated, what the QUBO encodes, and what is not "
    "established.",
)

DOCS = {
    "QUBO formulation": "QUBO.md",
    "Evaluation protocol and results": "FINAL_RESULTS.md",
    "Splits and leakage audit": "SPLITS.md",
    "Data audit and provenance": "DATA_AUDIT.md",
    "v2 results": "V2_RESULTS.md",
    "Project handover": "PROJECT_HANDOVER.md",
}
choice = st.selectbox("Document", list(DOCS))
path = data.ROOT / "docs" / DOCS[choice]
if not path.is_file():
    theme.callout("limit", f"{path.relative_to(data.ROOT)} is not part of this checkout.")
else:
    st.markdown(path.read_text(encoding="utf-8"))
