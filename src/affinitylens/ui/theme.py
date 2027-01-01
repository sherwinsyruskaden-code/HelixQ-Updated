"""Design tokens and CSS for the AffinityLens interface.

One restrained palette, one type scale, system fonts only (no web-font requests, so the app works
offline). Contrast ratios against the surface colours are checked in ``tests/unit/test_ui.py``.
Status is never conveyed by colour alone: every callout carries a text label.
"""

from __future__ import annotations

from html import escape

import numpy as np

INK = "#14202B"  # body text
MUTED = "#465565"  # secondary text
SURFACE = "#FFFFFF"
CANVAS = "#F3F5F7"
BORDER = "#D5DBE2"
ACCENT = "#0B6A6A"  # primary / links / selected
ACCENT_SOFT = "#E1F0EF"
SUCCESS, SUCCESS_BG = "#1C6B3B", "#E6F3EA"
WARNING, WARNING_BG = "#7A4F00", "#FFF2D6"
ERROR, ERROR_BG = "#A02020", "#FBE9E8"
INFO, INFO_BG = "#1F4E8C", "#E6EEF9"
AMBER = "#9A5200"  # uncertainty / ensemble spread
# Navigation rail (light text on a dark ground)
RAIL, RAIL_ACTIVE, RAIL_HOVER, RAIL_LINE = "#0E1A24", "#173B3D", "#15283A", "#26394A"
RAIL_TEXT, RAIL_MUTED, RAIL_ACCENT = "#E6EDF3", "#A9B8C6", "#5CC8C0"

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
  --al-amber:{AMBER};
}}
html, body, [data-testid="stAppViewContainer"], .stApp {{
  font-family:{FONT_SANS}; color:{INK}; background:{CANVAS};
  font-size:{t["body"][0]}px; line-height:{t["body"][1]};
}}
[data-testid="stHeader"] {{ background:transparent; }}
[data-testid="stMainBlockContainer"], .block-container {{
  max-width:1240px; padding:2rem 2.4rem 4rem 2.4rem;
}}
p, li, .stMarkdown {{ font-size:{t["body"][0]}px; line-height:{t["body"][1]}; color:{INK}; }}
.stMarkdown p {{ margin-bottom:.7rem; max-width:72ch; }}
h1, h2, h3, h4 {{ font-family:{FONT_SANS}; color:{INK}; letter-spacing:-0.012em; }}
h1 {{ font-size:{t["title"][0]}px; line-height:{t["title"][1]}; font-weight:{t["title"][2]}; }}
h2 {{ font-size:{t["section"][0]}px; line-height:{t["section"][1]}; font-weight:{t["section"][2]};
     margin-top:2rem; padding-bottom:.4rem; border-bottom:1px solid {BORDER}; }}
h3 {{ font-size:{t["card"][0]}px; line-height:{t["card"][1]}; font-weight:{t["card"][2]};
     margin-top:1.1rem; }}
small, .stCaption, [data-testid="stCaptionContainer"] {{
  font-size:{t["secondary"][0]}px; line-height:{t["secondary"][1]}; color:{MUTED};
}}
label, [data-testid="stWidgetLabel"] p {{
  font-size:{t["label"][0]}px !important; font-weight:{t["label"][2]};
}}
.stMain label p, .stMain [data-testid="stWidgetLabel"] p {{ color:{INK} !important; }}
code, pre, [data-testid="stCode"] {{
  font-family:{FONT_MONO}; font-size:{t["code"][0]}px; font-variant-numeric:tabular-nums;
}}
code {{ background:{ACCENT_SOFT}; color:{INK}; padding:.1rem .35rem; border-radius:3px; }}
.stMain a {{ color:{ACCENT}; text-decoration-thickness:1px; text-underline-offset:2px; }}

/* navigation rail */
[data-testid="stSidebar"] {{ background:{RAIL}; border-right:1px solid #000; }}
[data-testid="stSidebar"] * {{ color:{RAIL_TEXT}; }}
[data-testid="stSidebar"] label p, [data-testid="stSidebar"] [data-testid="stWidgetLabel"] p {{
  color:{RAIL_MUTED} !important; font-weight:600;
}}
[data-testid="stSidebar"] [data-testid="stCaptionContainer"],
[data-testid="stSidebar"] small {{ color:{RAIL_MUTED}; }}
[data-testid="stSidebarNavLink"] {{ border-radius:4px; margin:1px 0; padding:.35rem .7rem; }}
[data-testid="stSidebarNavLink"]:hover {{ background:{RAIL_HOVER}; }}
[data-testid="stSidebarNavLink"][aria-current="page"] {{
  background:{RAIL_ACTIVE}; box-shadow:inset 3px 0 0 {RAIL_ACCENT};
}}
[data-testid="stSidebarNavLink"][aria-current="page"] span {{ font-weight:650; color:#fff; }}
.al-rail-block {{ border-top:1px solid {RAIL_LINE}; padding:.85rem 0 .2rem 0; margin-top:.6rem;
                  font-size:{t["secondary"][0]}px; line-height:1.5; }}
.al-rail-block b {{ color:#fff; font-weight:650; }}
.al-rail-block .al-rail-k {{ color:{RAIL_MUTED}; }}

/* panels (st.container(border=True)) */
[data-testid="stVerticalBlockBorderWrapper"]:has(> div > [data-testid="stVerticalBlock"]) {{
  border-color:{BORDER};
}}
div[class*="st-key-panel"] {{
  background:{SURFACE}; border:1px solid {BORDER}; border-radius:4px; padding:1.1rem 1.3rem;
  box-shadow:0 1px 0 rgba(20,32,43,.04);
}}
[data-testid="stMetric"] {{
  background:{SURFACE}; border:1px solid {BORDER}; border-radius:4px; padding:.9rem 1.1rem;
}}
[data-testid="stMetricValue"] {{
  font-size:{t["metric"][0]}px; font-weight:{t["metric"][2]}; font-variant-numeric:tabular-nums;
}}
[data-testid="stMetricLabel"] p {{ font-size:{t["label"][0]}px; color:{MUTED}; font-weight:600; }}

/* controls */
.stButton > button, .stDownloadButton > button {{
  border-radius:4px; font-weight:600; font-size:{t["body"][0]}px; border:1px solid {BORDER};
  background:{SURFACE}; color:{INK}; min-height:2.5rem;
}}
.stButton > button:hover, .stDownloadButton > button:hover {{
  border-color:{ACCENT}; color:{ACCENT};
}}
.stButton > button[kind="primary"] {{ background:{ACCENT}; border-color:{ACCENT}; color:#fff; }}
.stButton > button[kind="primary"]:hover {{ background:#095757; color:#fff; }}
.stButton > button[kind="primary"] p {{ color:#fff !important; }}
.stButton > button:focus-visible, input:focus-visible, textarea:focus-visible,
a:focus-visible, [role="radio"]:focus-visible {{
  outline:3px solid {INFO}; outline-offset:2px;
}}
[data-baseweb="tab-list"] {{ gap:.2rem; border-bottom:1px solid {BORDER}; }}
[data-baseweb="tab"] {{ font-weight:600; font-size:{t["body"][0]}px; padding:.5rem 1rem; }}
[data-baseweb="tab"][aria-selected="true"] {{ color:{ACCENT}; }}
[data-baseweb="tab-highlight"] {{ background:{ACCENT}; height:3px; }}
[data-testid="stDataFrame"] {{ border:1px solid {BORDER}; border-radius:4px; }}
[data-testid="stExpander"] details {{ border:1px solid {BORDER}; border-radius:4px;
                                      background:{SURFACE}; }}

/* page header */
.al-header {{ display:flex; justify-content:space-between; align-items:flex-start; gap:1.5rem;
             margin-bottom:1.5rem; padding-bottom:1.1rem; border-bottom:2px solid {INK}; }}
.al-header h1 {{ margin:0 0 .3rem 0; padding:0; }}
.al-header p {{ margin:0; color:{MUTED}; font-size:{t["secondary"][0]}px; max-width:62rem; }}
.al-header-side {{ flex:none; padding-top:.35rem; }}

/* chips */
.al-chip {{ display:inline-flex; align-items:center; gap:.4rem; border:1px solid {BORDER};
           border-radius:3px; padding:.12rem .55rem; font-size:{t["label"][0]}px; font-weight:600;
           background:{SURFACE}; color:{INK}; white-space:nowrap; }}
.al-chip::before {{ content:""; width:.55rem; height:.55rem; border-radius:50%;
                   background:{MUTED}; display:inline-block; }}
.al-chip.on::before {{ background:{SUCCESS}; }}
.al-chip.warn::before {{ background:{AMBER}; }}
.al-chip.predicted::before {{ background:transparent; border:2px solid {ACCENT}; }}
.al-chip.measured::before {{ background:{INK}; }}
.al-chip.plain::before {{ display:none; }}
.al-chip.good {{ background:{SUCCESS_BG}; border-color:#B7D9C2; color:{SUCCESS}; }}
.al-chip.good::before {{ background:{SUCCESS}; }}
.al-chip.bad {{ background:{ERROR_BG}; border-color:#EBC3C0; color:{ERROR}; }}
.al-chip.bad::before {{ background:{ERROR}; }}
.al-chip.info {{ background:{INFO_BG}; border-color:#C2D3EC; color:{INFO}; }}
.al-chip.info::before {{ background:{INFO}; }}
.al-chip.caution {{ background:{WARNING_BG}; border-color:#EBD6A4; color:{WARNING}; }}
.al-chip.caution::before {{ background:{WARNING}; }}
.al-steps-flow {{ display:grid; grid-template-columns:repeat(5,1fr); gap:0; margin:.4rem 0 1.4rem 0;
  border-top:2px solid {INK}; }}
.al-steps-flow div {{ padding:.8rem 1rem .4rem 0; }}
.al-steps-flow b {{ display:block; font-size:{t["card"][0]}px; margin-bottom:.2rem; }}
.al-steps-flow span {{ color:{MUTED}; font-size:{t["secondary"][0]}px; line-height:1.45; }}
.al-steps-flow i {{ font-style:normal; font-weight:700; color:{ACCENT}; margin-right:.4rem; }}
.al-cand {{ display:grid; grid-template-columns:2.4rem 150px 1fr; gap:.9rem; align-items:center;
  padding:.7rem .2rem; border-bottom:1px solid {BORDER}; }}
.al-cand-rank {{ font-size:26px; font-weight:700; color:{ACCENT}; text-align:center; }}
.al-cand img {{ width:150px; height:105px; object-fit:contain; background:#fff;
  border:1px solid {BORDER}; border-radius:6px; }}
.al-cand-id {{ font-weight:650; font-size:{t["card"][0]}px; }}
.al-cand-meta {{ color:{MUTED}; font-size:{t["secondary"][0]}px; margin:.1rem 0 .35rem 0; }}
.al-cand-chips {{ display:flex; flex-wrap:wrap; gap:.35rem; }}
.al-funnel {{ display:flex; flex-wrap:wrap; gap:0; margin:.2rem 0 1rem 0; }}
.al-funnel div {{ padding:.5rem 1.2rem .5rem 0; margin-right:1.2rem; border-right:1px solid {BORDER}; }}
.al-funnel div:last-child {{ border-right:0; }}
.al-funnel b {{ display:block; font-size:24px; line-height:1.1; font-variant-numeric:tabular-nums; }}
.al-funnel span {{ color:{MUTED}; font-size:{t["secondary"][0]}px; }}
.al-target {{ border:1px solid {BORDER}; border-left:4px solid {ACCENT}; background:{SURFACE};
  padding:1rem 1.2rem; border-radius:6px; }}
.al-target h3 {{ margin:.1rem 0 .3rem 0; }}
.al-seq {{ font-family:{FONT_MONO}; font-size:12.5px; line-height:1.6; word-break:break-all;
  color:{INK}; background:#F3F5F7; padding:.7rem .9rem; border-radius:4px; }}
.al-check {{ margin:.15rem 0; font-size:{t["secondary"][0]}px; }}
.al-check b {{ display:inline-block; min-width:4.6rem; }}
.al-check .ok {{ color:{SUCCESS}; }} .al-check .no {{ color:{ERROR}; }} .al-check .nt {{ color:{WARNING}; }}
@media (max-width:900px) {{ .al-steps-flow {{ grid-template-columns:1fr 1fr; }}
  .al-cand {{ grid-template-columns:2rem 110px 1fr; }} .al-cand img {{ width:110px; height:80px; }} }}

/* stat cards */
.al-stat {{ background:{SURFACE}; border:1px solid {BORDER}; border-top:3px solid {INK};
           border-radius:4px; padding:.8rem 1.1rem; height:100%; margin-bottom:1rem; }}
.al-stat-label {{ font-size:{t["label"][0]}px; font-weight:600; color:{MUTED}; }}
.al-stat-value {{ font-size:{t["metric"][0]}px; font-weight:{t["metric"][2]}; line-height:1.15;
                 font-variant-numeric:tabular-nums; margin:.2rem 0; letter-spacing:-.02em; }}
.al-stat-detail {{ font-size:{t["secondary"][0]}px; color:{MUTED}; line-height:1.4; }}

/* readout: the signature instrument strip */
.al-readout {{ background:{SURFACE}; border:1px solid {BORDER}; border-left:5px solid {ACCENT};
              border-radius:4px; padding:1.1rem 1.4rem 1rem 1.4rem; margin:.4rem 0 1rem 0; }}
.al-readout-top {{ display:flex; justify-content:space-between; align-items:center; gap:1rem; }}
.al-readout-label {{ font-size:{t["label"][0]}px; font-weight:650; color:{MUTED}; }}
.al-readout-value {{ font-family:{FONT_MONO}; font-size:46px; line-height:1.1; font-weight:600;
                    letter-spacing:-.03em; font-variant-numeric:tabular-nums;
                    margin:.25rem 0 .7rem; }}
.al-readout-value small {{ font-family:{FONT_SANS}; font-size:{t["body"][0]}px; color:{MUTED};
                          font-weight:500; margin-left:.4rem; letter-spacing:0; }}
.al-scale {{ position:relative; height:26px; background:linear-gradient(to bottom, transparent 11px,
            {BORDER} 11px, {BORDER} 15px, transparent 15px); }}
.al-band {{ position:absolute; top:6px; height:14px; background:{ACCENT_SOFT};
           border:1px solid {ACCENT}; border-radius:2px; }}
.al-tick {{ position:absolute; top:4px; width:2px; height:18px; background:{AMBER}; }}
.al-point {{ position:absolute; top:1px; width:4px; height:24px; background:{INK};
            margin-left:-2px; }}
.al-mark {{ position:absolute; top:0; width:0; height:26px; border-left:2px dashed {MUTED}; }}
.al-axis {{ position:relative; height:1.3rem; font-size:{t["label"][0]}px; color:{MUTED};
           font-variant-numeric:tabular-nums; }}
.al-axis span {{ position:absolute; transform:translateX(-50%); }}
.al-readout-foot {{ display:flex; flex-wrap:wrap; gap:.4rem 1.6rem; margin-top:.5rem;
                   font-size:{t["secondary"][0]}px; color:{MUTED}; }}
.al-readout-foot b {{ color:{INK}; font-variant-numeric:tabular-nums; }}
.al-steps {{ display:flex; flex-wrap:wrap; gap:.5rem 1rem; margin:.2rem 0 1rem 0; }}
.al-steps span {{ display:flex; align-items:center; gap:.5rem; font-weight:600; color:{INK};
                 font-size:{t["label"][0]}px; }}
.al-steps b {{ display:inline-flex; width:1.5rem; height:1.5rem; border-radius:50%;
              align-items:center; justify-content:center; background:{ACCENT}; color:#fff;
              font-size:12px; }}
.stMain .st-key-panel_hero {{
  background:radial-gradient(120% 120% at 80% 20%,#173B3D 0%,{RAIL} 60%);
  border:1px solid #000; border-radius:14px; padding:2rem 2.2rem; }}
.stMain .st-key-panel_hero, .stMain .st-key-panel_hero :is(p, h1, h2, li) {{
  color:{RAIL_TEXT} !important; }}
.stMain .st-key-panel_hero [data-testid="stCaptionContainer"] {{
  color:{RAIL_MUTED} !important; }}
.al-hero h1 {{ font-size:40px; line-height:1.08; font-weight:700; margin:0 0 .8rem 0;
              letter-spacing:-.025em; max-width:15ch; }}
.al-hero p {{ font-size:16px; line-height:1.55; color:{RAIL_MUTED} !important; max-width:44ch; }}
.stMain .st-key-panel_hero a {{
  background:{RAIL_ACCENT}; color:#06262A !important; border-radius:8px;
  padding:.55rem .95rem; font-weight:650; text-decoration:none !important; }}
.stMain .st-key-panel_hero a p {{ color:#06262A !important; margin:0; }}
.stMain div[class*="st-key-panel_task"] {{ border-top:3px solid {ACCENT}; min-height:15rem; }}
.al-key {{ display:flex; flex-wrap:wrap; gap:.3rem 1.2rem; font-size:{t["label"][0]}px;
          color:{MUTED}; margin:.2rem 0 .8rem 0; }}
.al-key i {{ display:inline-block; vertical-align:middle; margin-right:.35rem; }}
.al-key .k-band {{ width:18px; height:10px; background:{ACCENT_SOFT}; border:1px solid {ACCENT}; }}
.al-key .k-tick {{ width:2px; height:12px; background:{AMBER}; }}
.al-key .k-point {{ width:4px; height:12px; background:{INK}; }}
.al-key .k-mark {{ width:0; height:12px; border-left:2px dashed {MUTED}; }}

/* callouts */
.al-callout {{
  border-left:4px solid; border-radius:3px; padding:.7rem 1rem; margin:.8rem 0;
  font-size:{t["secondary"][0]}px; line-height:{t["secondary"][1]};
}}
.al-callout b {{ font-weight:700; margin-right:.5rem; }}
.al-note    {{ background:{INFO_BG};    border-color:{INFO};    color:{INK}; }}
.al-note b  {{ color:{INFO}; }}
.al-caution {{ background:{WARNING_BG}; border-color:{WARNING}; color:{INK}; }}
.al-caution b {{ color:{WARNING}; }}
.al-limit   {{ background:{ERROR_BG};   border-color:{ERROR};   color:{INK}; }}
.al-limit b {{ color:{ERROR}; }}
.al-ok      {{ background:{SUCCESS_BG}; border-color:{SUCCESS}; color:{INK}; }}
.al-ok b    {{ color:{SUCCESS}; }}
.al-kv {{ display:grid; grid-template-columns:minmax(7rem,max-content) minmax(0,1fr);
         gap:.3rem 1rem; margin:.4rem 0 1rem 0; font-size:{t["secondary"][0]}px; }}
.al-kv dt {{ color:{MUTED}; font-weight:600; }}
.al-kv dd {{ margin:0; font-variant-numeric:tabular-nums; overflow-wrap:anywhere; min-width:0; }}
.al-mol {{ background:{SURFACE}; border:1px solid {BORDER}; border-radius:4px; padding:.4rem; }}
.al-mol img {{ width:100%; display:block; }}
.al-cap {{ font-size:{t["secondary"][0]}px; color:{MUTED}; margin:.2rem 0 1rem 0; }}
@media (max-width:760px) {{
  .block-container, [data-testid="stMainBlockContainer"] {{ padding:1.2rem 1rem 3rem 1rem; }}
  h1 {{ font-size:24px; }} .al-kv {{ grid-template-columns:1fr; }}
  .al-header {{ flex-direction:column; }} .al-readout-value {{ font-size:36px; }}
}}
@media (prefers-reduced-motion: no-preference) {{
  .al-readout {{ animation:al-in .35s ease-out; }}
  @keyframes al-in {{ from {{ opacity:.0; }} to {{ opacity:1; }} }}
}}
</style>
"""


def apply() -> None:
    import streamlit as st

    st.markdown(css(), unsafe_allow_html=True)


def chip(label: str, kind: str = "plain") -> str:
    """Inline status chip HTML (kind: on, warn, predicted, measured, plain)."""
    return f'<span class="al-chip {kind}">{escape(label)}</span>'


def device_chip() -> str:
    """Honest execution-device chip: acceleration is reported, never assumed."""
    from affinitylens import device

    rep = device.resolve()
    if rep.accelerated:
        name = (rep.gpu_name or "GPU").replace("NVIDIA GeForce ", "").replace(" Laptop GPU", "")
        return chip(f"CUDA - {name}", "on")
    return chip(
        "CPU" + (" (CUDA unavailable)" if rep.fell_back else ""),
        "warn" if rep.fell_back else "plain",
    )


def header(title: str, subtitle: str = "", *, side: str | None = None) -> None:
    import streamlit as st

    sub = f"<p>{escape(subtitle)}</p>" if subtitle else ""
    right = side if side is not None else ""
    st.markdown(
        f'<div class="al-header"><div><h1>{escape(title)}</h1>{sub}</div>'
        f'<div class="al-header-side">{right}</div></div>',
        unsafe_allow_html=True,
    )


def readout(
    value: float,
    low: float,
    high: float,
    *,
    label: str,
    unit: str,
    members: list[float] | None = None,
    marker: tuple[float, str] | None = None,
    scale: tuple[float, float] = (4.0, 10.0),
    footer: list[tuple[str, str]] | None = None,
) -> None:
    """The instrument strip: value, interval band, ensemble ticks and an optional threshold mark."""
    import streamlit as st

    lo_s, hi_s = scale
    lo_s, hi_s = min(lo_s, low - 0.3, value - 0.3), max(hi_s, high + 0.3, value + 0.3)
    lo_s, hi_s = float(np.floor(lo_s)), float(np.ceil(hi_s))

    def pos(v: float) -> float:
        return 100.0 * (min(max(v, lo_s), hi_s) - lo_s) / (hi_s - lo_s)

    ticks = "".join(
        f'<div class="al-tick" style="left:{pos(m):.2f}%"></div>' for m in (members or [])
    )
    mark = ""
    if marker is not None and lo_s <= marker[0] <= hi_s:
        mark = f'<div class="al-mark" style="left:{pos(marker[0]):.2f}%"></div>'
    axis = "".join(
        f'<span style="left:{pos(v):.2f}%">{v:g}</span>' for v in np.arange(lo_s, hi_s + 0.01, 1.0)
    )
    foot = "".join(f"<span>{escape(k)} <b>{escape(v)}</b></span>" for k, v in (footer or []))
    key = (
        '<div class="al-key"><span><i class="k-point"></i>prediction</span>'
        '<span><i class="k-band"></i>90 % conformal interval</span>'
        + ('<span><i class="k-tick"></i>individual checkpoints</span>' if members else "")
        + (f'<span><i class="k-mark"></i>{escape(marker[1])}</span>' if marker else "")
        + "</div>"
    )
    st.markdown(
        f'<div class="al-readout"><div class="al-readout-top">'
        f'<span class="al-readout-label">{escape(label)}</span>{chip("model output", "predicted")}'
        f'</div><div class="al-readout-value">{value:.2f}<small>{escape(unit)}</small></div>'
        f'<div class="al-scale"><div class="al-band" style="left:{pos(low):.2f}%;'
        f'width:{max(pos(high) - pos(low), 0.4):.2f}%"></div>{mark}{ticks}'
        f'<div class="al-point" style="left:{pos(value):.2f}%"></div></div>'
        f'<div class="al-axis">{axis}</div><div class="al-readout-foot">{foot}</div></div>{key}',
        unsafe_allow_html=True,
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


def page_link(page: str, label: str) -> None:
    """A link to another app page; renders nothing when a page runs outside the navigation."""
    import streamlit as st
    from streamlit.errors import StreamlitPageNotFoundError

    try:
        st.page_link(page, label=label)
    except StreamlitPageNotFoundError:
        return
