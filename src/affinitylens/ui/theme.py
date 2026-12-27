"""Design tokens and CSS for the AffinityLens interface.

One restrained palette, one type scale, system fonts only (no web-font requests, so the app works
offline). Contrast ratios against the surface colours are checked in ``tests/unit/test_ui.py``.
Status is never conveyed by colour alone: every callout carries a text label.
"""

from __future__ import annotations

from html import escape

INK = "#14202B"  # body text
MUTED = "#465565"  # secondary text
SURFACE = "#FFFFFF"
CANVAS = "#F4F6F8"
BORDER = "#D5DBE2"
ACCENT = "#0B6A6A"  # primary / links / selected
ACCENT_SOFT = "#E1F0EF"
SUCCESS, SUCCESS_BG = "#1C6B3B", "#E6F3EA"
WARNING, WARNING_BG = "#7A4F00", "#FFF2D6"
ERROR, ERROR_BG = "#A02020", "#FBE9E8"
INFO, INFO_BG = "#1F4E8C", "#E6EEF9"

# Okabe-Ito based, colour-vision-deficiency safe; used with direct labels or legends.
SERIES = ["#0B6A6A", "#D55E00", "#0072B2", "#CC79A7", "#7A6A00", "#555555"]

FONT_SANS = (
    '"Segoe UI Variable Text", "Segoe UI", system-ui, -apple-system, "Helvetica Neue", Arial, '
    "sans-serif"
)
FONT_MONO = 'ui-monospace, "Cascadia Mono", "SF Mono", Consolas, "Liberation Mono", monospace'

# Type scale in px: (size, line-height, weight)
TYPE = {
    "title": (28, 1.2, 650),
    "section": (20, 1.3, 650),
    "card": (16, 1.35, 650),
    "body": (15, 1.55, 400),
    "secondary": (14, 1.5, 400),
    "label": (13, 1.4, 600),
    "metric": (30, 1.1, 650),
    "code": (13.5, 1.5, 450),
}


def luminance(hex_colour: str) -> float:
    rgb = [int(hex_colour.lstrip("#")[i : i + 2], 16) / 255 for i in (0, 2, 4)]
    lin = [c / 12.92 if c <= 0.03928 else ((c + 0.055) / 1.055) ** 2.4 for c in rgb]
    return 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2]


def contrast(fg: str, bg: str) -> float:
    """WCAG 2.x contrast ratio."""
    a, b = sorted((luminance(fg), luminance(bg)), reverse=True)
    return (a + 0.05) / (b + 0.05)


def css() -> str:
    t = dict(TYPE)
    return f"""
<style>
:root {{
  --al-ink:{INK}; --al-muted:{MUTED}; --al-surface:{SURFACE}; --al-canvas:{CANVAS};
  --al-border:{BORDER}; --al-accent:{ACCENT}; --al-accent-soft:{ACCENT_SOFT};
}}
html, body, [data-testid="stAppViewContainer"], .stApp {{
  font-family:{FONT_SANS}; color:{INK}; background:{CANVAS};
  font-size:{t["body"][0]}px; line-height:{t["body"][1]};
}}
[data-testid="stHeader"] {{ background:transparent; }}
[data-testid="stMainBlockContainer"], .block-container {{
  max-width:1180px; padding:2.2rem 2rem 4rem 2rem;
}}
p, li, .stMarkdown {{ font-size:{t["body"][0]}px; line-height:{t["body"][1]}; color:{INK}; }}
.stMarkdown p {{ margin-bottom:.7rem; }}
h1, h2, h3, h4 {{ font-family:{FONT_SANS}; color:{INK}; letter-spacing:-0.01em; }}
h1 {{ font-size:{t["title"][0]}px; line-height:{t["title"][1]}; font-weight:{t["title"][2]}; }}
h2 {{ font-size:{t["section"][0]}px; line-height:{t["section"][1]}; font-weight:{t["section"][2]};
     margin-top:1.8rem; padding-bottom:.35rem; border-bottom:1px solid {BORDER}; }}
h3 {{ font-size:{t["card"][0]}px; line-height:{t["card"][1]}; font-weight:{t["card"][2]};
     margin-top:1.2rem; }}
small, .stCaption, [data-testid="stCaptionContainer"] {{
  font-size:{t["secondary"][0]}px; line-height:{t["secondary"][1]}; color:{MUTED};
}}
label, [data-testid="stWidgetLabel"] p {{
  font-size:{t["label"][0]}px !important; font-weight:{t["label"][2]}; color:{INK} !important;
}}
code, pre, [data-testid="stCode"] {{
  font-family:{FONT_MONO}; font-size:{t["code"][0]}px; font-variant-numeric:tabular-nums;
}}
code {{ background:{ACCENT_SOFT}; color:{INK}; padding:.1rem .35rem; border-radius:3px; }}
a {{ color:{ACCENT}; text-decoration-thickness:1px; text-underline-offset:2px; }}
[data-testid="stSidebar"] {{ background:{SURFACE}; border-right:1px solid {BORDER}; }}
[data-testid="stSidebarNav"] a, [data-testid="stSidebar"] a {{ font-size:{t["body"][0]}px; }}
[data-testid="stSidebarNavLink"][aria-current="page"] {{
  background:{ACCENT_SOFT}; font-weight:600; border-left:3px solid {ACCENT};
}}
[data-testid="stMetric"] {{
  background:{SURFACE}; border:1px solid {BORDER}; border-radius:6px; padding:.9rem 1.1rem;
}}
[data-testid="stMetricValue"] {{
  font-size:{t["metric"][0]}px; font-weight:{t["metric"][2]}; font-variant-numeric:tabular-nums;
}}
[data-testid="stMetricLabel"] p {{ font-size:{t["label"][0]}px; color:{MUTED}; font-weight:600; }}
.stButton > button, .stDownloadButton > button {{
  border-radius:5px; font-weight:600; font-size:{t["body"][0]}px; border:1px solid {BORDER};
}}
.stButton > button[kind="primary"] {{ background:{ACCENT}; border-color:{ACCENT}; color:#fff; }}
.stButton > button[kind="primary"] p {{ color:#fff !important; }}
.stButton > button:focus-visible, input:focus-visible, textarea:focus-visible {{
  outline:3px solid {INFO}; outline-offset:2px;
}}
[data-testid="stDataFrame"] {{ border:1px solid {BORDER}; border-radius:6px; }}
.al-stat {{ background:{SURFACE}; border:1px solid {BORDER}; border-radius:6px;
           padding:.85rem 1.1rem; height:100%; margin-bottom:1rem; }}
.al-stat-label {{ font-size:{t["label"][0]}px; font-weight:600; color:{MUTED}; }}
.al-stat-value {{ font-size:{t["metric"][0]}px; font-weight:{t["metric"][2]}; line-height:1.15;
                 font-variant-numeric:tabular-nums; margin:.15rem 0; }}
.al-stat-detail {{ font-size:{t["secondary"][0]}px; color:{MUTED}; line-height:1.4; }}
.al-header {{ margin-bottom:1.4rem; }}
.al-header h1 {{ margin:0 0 .25rem 0; }}
.al-header p {{ margin:0; color:{MUTED}; font-size:{t["secondary"][0]}px; max-width:60rem; }}
.al-card {{
  background:{SURFACE}; border:1px solid {BORDER}; border-radius:6px; padding:1rem 1.2rem;
}}
.al-card h3 {{ margin:0 0 .4rem 0; }}
.al-callout {{
  border-left:4px solid; border-radius:4px; padding:.7rem 1rem; margin:.8rem 0;
  font-size:{t["secondary"][0]}px; line-height:{t["secondary"][1]};
}}
.al-callout b {{ text-transform:uppercase; letter-spacing:.04em; font-size:12.5px;
                 margin-right:.5rem; }}
.al-note    {{ background:{INFO_BG};    border-color:{INFO};    color:{INK}; }}
.al-note b  {{ color:{INFO}; }}
.al-caution {{ background:{WARNING_BG}; border-color:{WARNING}; color:{INK}; }}
.al-caution b {{ color:{WARNING}; }}
.al-limit   {{ background:{ERROR_BG};   border-color:{ERROR};   color:{INK}; }}
.al-limit b {{ color:{ERROR}; }}
.al-ok      {{ background:{SUCCESS_BG}; border-color:{SUCCESS}; color:{INK}; }}
.al-ok b    {{ color:{SUCCESS}; }}
.al-kv {{ display:grid; grid-template-columns:minmax(7rem,max-content) minmax(0,1fr);
         gap:.3rem 1rem;
         margin:.4rem 0 1rem 0;
         font-size:{t["secondary"][0]}px; }}
.al-kv dt {{ color:{MUTED}; font-weight:600; }}
.al-kv dd {{ margin:0; font-variant-numeric:tabular-nums; overflow-wrap:anywhere; min-width:0; }}
@media (max-width:760px) {{
  .block-container, [data-testid="stMainBlockContainer"] {{ padding:1.2rem 1rem 3rem 1rem; }}
  h1 {{ font-size:24px; }} .al-kv {{ grid-template-columns:1fr; }}
}}
</style>
"""


def apply() -> None:
    import streamlit as st

    st.markdown(css(), unsafe_allow_html=True)


def header(title: str, subtitle: str = "") -> None:
    import streamlit as st

    sub = f"<p>{escape(subtitle)}</p>" if subtitle else ""
    st.markdown(
        f'<div class="al-header"><h1>{escape(title)}</h1>{sub}</div>', unsafe_allow_html=True
    )


_LABELS = {"note": "Note", "caution": "Caution", "limit": "Limitation", "ok": "Verified"}


def callout(kind: str, text: str) -> None:
    """A labelled message box; the label, not only the colour, carries the meaning."""
    import streamlit as st

    st.markdown(
        f'<div class="al-callout al-{kind}" role="note"><b>{_LABELS[kind]}</b>{escape(text)}</div>',
        unsafe_allow_html=True,
    )


def key_values(pairs: list[tuple[str, str]]) -> None:
    import streamlit as st

    body = "".join(f"<dt>{escape(k)}</dt><dd>{escape(v)}</dd>" for k, v in pairs)
    st.markdown(f'<dl class="al-kv">{body}</dl>', unsafe_allow_html=True)


def stat(label: str, value: str, detail: str = "") -> None:
    """A fixed-height statistic card: label, large value, one line of context."""
    import streamlit as st

    extra = f'<div class="al-stat-detail">{escape(detail)}</div>' if detail else ""
    st.markdown(
        f'<div class="al-stat"><div class="al-stat-label">{escape(label)}</div>'
        f'<div class="al-stat-value">{escape(value)}</div>{extra}</div>',
        unsafe_allow_html=True,
    )
