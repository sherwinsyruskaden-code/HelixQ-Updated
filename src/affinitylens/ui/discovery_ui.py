"""Plain-language presentation helpers for the discovery pages."""

from __future__ import annotations

import math
from html import escape
from typing import Any

from affinitylens.ui import chem, theme

NOVELTY_LABEL = {
    "potentially_novel": ("Not found in checked databases", "good"),
    "known_drug": ("Known approved drug", "info"),
    "exact_known": ("Previously reported compound", "info"),
    "equivalent_known": ("Known structure (stereo or isotope variant)", "info"),
    "insufficient_evidence": ("Novelty not established", "caution"),
    "not_checked": ("Not searched (ranked lower)", "plain"),
}
FEASIBILITY_LABEL = {
    "passed": ("Passed structure checks", "good"),
    "failed": ("Failed structure checks", "bad"),
    "insufficient_evidence": ("Feasibility not established", "caution"),
}


def potency_text(pact: float, measurement: str = "IC50") -> str:
    """'IC50 about 63 nM' from a pIC50-style value (pX = -log10 of molar concentration)."""
    nm = 10 ** (9 - pact)
    val = f"{nm / 1000:.3g} \u00b5M" if nm >= 1000 else f"{nm:.3g} nM"
    return f"{measurement} about {val}"


def confidence(spread: float, in_domain: bool) -> tuple[str, str]:
    """Label and chip kind from the model spread and the applicability domain (conventions)."""
    if not in_domain:
        return "Low: unlike the training compounds", "caution"
    if spread <= 0.25:
        return "Models agree closely", "good"
    if spread <= 0.5:
        return "Models agree moderately", "plain"
    return "Models disagree", "caution"


def model_quality(metrics: dict[str, Any] | None) -> tuple[str, str, str]:
    """(chip label, chip kind, one-sentence explanation) for a target model's validation."""
    if not metrics or "spearman" not in metrics:
        return "Not validated", "caution", "No validation result is available."
    sp, lo, hi = metrics["spearman"], *metrics["spearman_ci"]
    text = (
        f"On compounds with structures unlike the training set, the model's ranking agreed "
        f"with measurements at Spearman {sp:.2f} (95% interval {lo:.2f} to {hi:.2f}); "
        f"typical error {metrics['rmse']:.2f} log units."
    )
    if metrics["status"] == "validated":
        return "Validated on held-out structures", "good", text
    return "Exploratory: weak validation", "caution", text


def chips(*pairs: tuple[str, str]) -> str:
    return "".join(theme.chip(label, kind) for label, kind in pairs)


def candidate_row(row: Any, unit: str) -> str:
    """HTML for one ranked row: rank, 2D structure, identity, numbers, status chips."""
    img = chem.png_data_uri(row.smiles, (300, 210))
    conf, ckind = confidence(row.spread, bool(row.in_domain))
    nl, nk = NOVELTY_LABEL.get(row.novelty, NOVELTY_LABEL["not_checked"])
    fl, fk = FEASIBILITY_LABEL.get(row.feasibility, FEASIBILITY_LABEL["failed"])
    meta = (
        f"Predicted {escape(unit)} {row.pred:.2f} (interval {row.low:.1f} to {row.high:.1f}), "
        f"{escape(potency_text(row.pred, unit[1:] if unit.startswith('p') else unit))}"
    )
    rank = getattr(row, "rank", "")
    return (
        f'<div class="al-cand"><div class="al-cand-rank">{rank}</div>'
        f'<img src="{img}" alt="2D structure of {escape(row.candidate_id)}">'
        f'<div><div class="al-cand-id">{escape(row.candidate_id)}</div>'
        f'<div class="al-cand-meta">{meta}</div>'
        f'<div class="al-cand-chips">{chips((nl, nk), (fl, fk), (conf, ckind))}</div></div></div>'
    )


def funnel(items: list[tuple[str, int | str]]) -> None:
    import streamlit as st

    body = "".join(f"<div><b>{escape(str(v))}</b><span>{escape(k)}</span></div>" for k, v in items)
    st.markdown(f'<div class="al-funnel">{body}</div>', unsafe_allow_html=True)


def checks(items: list[tuple[str, str, str]]) -> None:
    """Verification checklist: (state ok|no|nt, short label, detail). Text labels, not colour only."""
    import streamlit as st

    word = {"ok": "Verified", "no": "Failed", "nt": "Note"}
    body = "".join(
        f'<div class="al-check"><b class="{s}">{word[s]}</b> {escape(lbl)}'
        f"{': ' + escape(det) if det else ''}</div>"
        for s, lbl, det in items
    )
    st.markdown(body, unsafe_allow_html=True)


def log_units(x: float) -> float:
    return math.floor(x * 100) / 100
