"""Dark 'quantum' look borrowed from the HelixQ prototype: navy glass cards, cyan-to-purple accents."""

from __future__ import annotations

BG, SURFACE = "#030712", "#0b132b"
CYAN, PURPLE, BLUE = "#38bdf8", "#a855f7", "#3b82f6"

CSS = f"""
<style>
@import url('https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700;800&family=JetBrains+Mono:wght@400;500&display=swap');
html, body, .stApp, .stMarkdown, input, textarea, button, label {{ font-family:'Inter',system-ui,sans-serif; }}
.stApp, [data-testid="stAppViewContainer"], .stMain {{ background:linear-gradient(135deg,{BG} 0%,#0f172a 55%,#1e1b4b 100%) fixed !important; color:#e2e8f0; }}
.hx-hero h1 {{ color:#fff !important; }}
.stMain .block-container {{ max-width:1080px; padding-top:2.2rem; }}
header[data-testid="stHeader"] {{ background:transparent; }}
h2,h3,h4,.stMarkdown p,label {{ color:#e2e8f0 !important; }}
.hx-hero {{ padding:2.2rem 0 1.4rem; }}
.hx-pill {{ display:inline-block; padding:.28rem .8rem; border:1px solid rgba(56,189,248,.3);
  border-radius:999px; color:{CYAN}; font-size:12.5px; background:rgba(56,189,248,.08); }}
.hx-hero h1 {{ font-size:3.1rem; line-height:1.08; font-weight:800; margin:.9rem 0 .8rem;
  letter-spacing:-.02em; color:#fff; }}
.hx-grad {{ background:linear-gradient(135deg,{CYAN},{PURPLE}); -webkit-background-clip:text;
  background-clip:text; color:transparent; }}
.hx-hero p {{ color:#94a3b8; font-size:1.08rem; max-width:44rem; }}
.stMain .hx-card, .stMain .hx-card * {{ color:#cbd5e1 !important; }}
.stMain .hx-card b {{ color:#fff !important; }}
.hx-card {{ background:rgba(15,23,42,.7); border:1px solid rgba(56,189,248,.15); border-radius:16px;
  padding:1.1rem 1.3rem; backdrop-filter:blur(8px); }}
[data-baseweb="select"] > div {{ background:rgba(15,23,42,.8); border-color:rgba(56,189,248,.25);
  border-radius:12px; }}
.stButton > button[kind="primary"] {{ background:linear-gradient(135deg,{PURPLE},{BLUE}); border:0;
  color:#fff; font-weight:600; border-radius:12px; padding:.55rem 1.4rem;
  box-shadow:0 0 24px rgba(168,85,247,.35); }}
.stButton > button[kind="primary"]:hover {{ filter:brightness(1.12); }}
.stButton > button:not([kind="primary"]) {{ background:rgba(15,23,42,.8); color:#e2e8f0;
  border:1px solid rgba(56,189,248,.25); border-radius:10px; }}
.stTabs [data-baseweb="tab"] {{ color:#94a3b8; }}
.stTabs [aria-selected="true"] {{ color:{CYAN}; }}
.stTabs [data-baseweb="tab-highlight"] {{ background:linear-gradient(90deg,{CYAN},{PURPLE}); }}
.al-cand {{ background:rgba(15,23,42,.7); border:1px solid rgba(56,189,248,.15); border-radius:16px;
  padding:.8rem 1rem; margin-bottom:.5rem; }}
.al-cand, .al-cand * {{ color:#cbd5e1; }}
.al-cand-rank {{ background:linear-gradient(135deg,{CYAN},{PURPLE}); -webkit-background-clip:text;
  background-clip:text; color:transparent !important; }}
.al-cand b, .al-cand strong {{ color:#fff; }}
.al-chip {{ background:rgba(56,189,248,.1) !important; border:1px solid rgba(56,189,248,.3) !important;
  color:#7dd3fc !important; border-radius:999px; }}
.al-chip.good {{ background:rgba(16,185,129,.12) !important; border-color:rgba(16,185,129,.4) !important;
  color:#6ee7b7 !important; }}
.al-chip.bad {{ background:rgba(244,63,94,.12) !important; border-color:rgba(244,63,94,.4) !important;
  color:#fda4af !important; }}
.al-chip.caution, .al-chip.warn {{ background:rgba(245,158,11,.12) !important;
  border-color:rgba(245,158,11,.4) !important; color:#fcd34d !important; }}
.al-callout {{ background:rgba(245,158,11,.08) !important; border:1px solid rgba(245,158,11,.3) !important;
  border-radius:12px; }}
.al-callout, .al-callout * {{ color:#fcd34d !important; }}
.al-kv, .al-kv * {{ color:#cbd5e1; }}
[data-testid="stDialog"] > div, div[role="dialog"] {{ background:#0b132b; color:#e2e8f0; }}
.stDataFrame {{ border:1px solid rgba(56,189,248,.15); border-radius:12px; }}
[data-testid="stWidgetLabel"] *, [data-testid="stMarkdownContainer"] p, .stCaption, [data-testid="stCaptionContainer"] {{ color:#cbd5e1 !important; }}
.stMain h1, .stMain h2, .stMain h3 {{ color:#fff !important; }}
.stMain [data-testid="stWidgetLabel"] p, .stMain [data-testid="stWidgetLabel"] label p {{ color:#cbd5e1 !important; }}
[data-testid="stStatus"], [data-testid="stExpander"] details, [data-testid="stExpander"] {{ background:rgba(15,23,42,.8) !important; border:1px solid rgba(56,189,248,.2) !important; border-radius:12px; }}
[data-testid="stStatus"] *, [data-testid="stExpander"] * {{ color:#cbd5e1 !important; }}
[data-testid="stMetric"] {{ background:rgba(15,23,42,.7); border:1px solid rgba(56,189,248,.15); border-radius:14px; padding:.8rem 1rem; }}
[data-testid="stMetric"] * {{ color:#e2e8f0 !important; }}
[data-testid="stMetricLabel"] * {{ color:#94a3b8 !important; }}
.hx-bar {{ display:flex; align-items:center; gap:.6rem; margin:.25rem 0; font-size:13px; }}
.hx-bar span:first-child {{ width:6rem; color:#94a3b8; }}
.hx-bar i {{ display:block; height:10px; border-radius:6px; background:linear-gradient(90deg,{CYAN},{PURPLE}); }}
.stMain [data-testid="stMetricLabel"], .stMain [data-testid="stMetricLabel"] * {{ color:#94a3b8 !important; opacity:1 !important; }}
.stMain .hx-bar span {{ color:#94a3b8 !important; }}
code, pre {{ font-family:'JetBrains Mono',monospace !important; }}
</style>
"""


def apply() -> None:
    import streamlit as st

    st.markdown(CSS, unsafe_allow_html=True)


def hero(title_plain: str, title_grad: str, text: str, pill: str) -> None:
    import streamlit as st

    st.markdown(
        f'<div class="hx-hero"><span class="hx-pill">{pill}</span>'
        f'<h1>{title_plain}<br><span class="hx-grad">{title_grad}</span></h1><p>{text}</p></div>',
        unsafe_allow_html=True,
    )
