"""Interface helpers: contrast, escaping, chart construction and input summaries."""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("streamlit")
pytest.importorskip("altair")

from affinitylens.infer.predict import QueryError
from affinitylens.ui import charts, chem, theme


@pytest.mark.parametrize(
    ("fg", "bg"),
    [
        (theme.INK, theme.SURFACE),
        (theme.INK, theme.CANVAS),
        (theme.MUTED, theme.SURFACE),
        (theme.MUTED, theme.CANVAS),
        (theme.ACCENT, theme.SURFACE),
        ("#FFFFFF", theme.ACCENT),
        (theme.INFO, theme.INFO_BG),
        (theme.WARNING, theme.WARNING_BG),
        (theme.ERROR, theme.ERROR_BG),
        (theme.SUCCESS, theme.SUCCESS_BG),
        (theme.INK, theme.ACCENT_SOFT),
        (theme.RAIL_TEXT, theme.RAIL),
        (theme.RAIL_MUTED, theme.RAIL),
        ("#FFFFFF", theme.RAIL_ACTIVE),
        (theme.RAIL_ACCENT, theme.RAIL),
        (theme.AMBER, theme.SURFACE),
    ],
)
def test_text_colours_meet_wcag_aa(fg, bg):
    assert theme.contrast(fg, bg) >= 4.5


def test_contrast_reference_values():
    assert theme.contrast("#000000", "#FFFFFF") == pytest.approx(21.0)
    assert theme.contrast("#777777", "#FFFFFF") < 4.5  # a known failing grey (negative control)


def test_type_scale_has_no_tiny_text_and_body_is_readable():
    assert min(size for size, _, _ in theme.TYPE.values()) >= 13
    assert theme.TYPE["body"][0] >= 15
    assert theme.TYPE["title"][0] > theme.TYPE["section"][0] > theme.TYPE["card"][0]


def test_css_defines_tokens_and_focus_style():
    css = theme.css()
    assert theme.INK in css
    assert "focus-visible" in css
    assert "@media (max-width:760px)" in css


def test_callout_labels_carry_meaning_and_escape_html(monkeypatch):
    captured = {}
    monkeypatch.setattr(
        "streamlit.markdown", lambda body, unsafe_allow_html=False: captured.update(body=body)
    )
    theme.callout("limit", "<script>alert(1)</script>")
    assert "Limitation" in captured["body"]
    assert "<script>" not in captured["body"]
    assert "&lt;script&gt;" in captured["body"]


def test_chart_builders_produce_specs_from_real_shaped_frames():
    prim = pd.DataFrame(
        {
            "model": ["bias", "xgb", "twotower"],
            "estimate": [0.8, 0.6, 0.55],
            "low": [0.7, 0.5, 0.45],
            "high": [0.9, 0.7, 0.65],
        }
    )
    assert charts.model_comparison(prim, "RMSE").to_dict()["layer"]
    cov = pd.DataFrame(
        {"split": ["a"] * 3, "fold": [0, 1, 2], "coverage": [0.88, 0.9, 0.93], "model": "m"}
    )
    assert charts.coverage_chart(cov).to_dict()
    rng = np.random.default_rng(0)
    frame = pd.DataFrame({"measured": rng.normal(size=50), "predicted": rng.normal(size=50)})
    assert charts.parity_chart(frame, "pKd").to_dict()
    assert charts.interval_chart(6.0, 5.0, 7.0, "pKd").to_dict()
    trade = pd.DataFrame(
        {
            "selector": ["a", "a"],
            "lam": [0.0, 1.0],
            "mean_measured": [6.0, 5.8],
            "mean_pairwise_similarity": [0.3, 0.2],
        }
    )
    assert charts.tradeoff_chart(trade).to_dict()
    scale = pd.DataFrame({"n": [20, 40], "selector": "a", "gap": [0.0, 0.1], "seconds": [0.1, 0.2]})
    assert charts.scaling_chart(scale, "gap", "gap").to_dict()


def test_bootstrap_ci_brackets_the_mean_and_shrinks_with_n():
    rng = np.random.default_rng(1)
    small, large = rng.normal(5, 1, 10), rng.normal(5, 1, 400)
    lo, hi = charts.bootstrap_ci(small)
    assert lo < small.mean() < hi
    lo2, hi2 = charts.bootstrap_ci(large)
    assert (hi2 - lo2) < (hi - lo)


def test_describe_molecule_and_protein_and_errors():
    info = chem.describe_molecule("CCO")
    assert info["Formula"] == "C2H6O"
    assert info["Heavy atoms"] == "3"
    assert chem.depiction_svg("CCO").startswith("<?xml") or "<svg" in chem.depiction_svg("CCO")
    assert chem.svg_data_uri("<svg/>").startswith("data:image/svg+xml;base64,")
    prot = chem.describe_protein("mkv\nlla")
    assert prot["Length"] == "6 residues"
    assert prot["Non-standard letters"] == "none"
    with pytest.raises(QueryError, match="RDKit"):
        chem.describe_molecule("not a smiles")
    with pytest.raises(QueryError, match="empty"):
        chem.describe_protein("   ")
    assert chem.describe_protein("MKVX")["Non-standard letters"] == "X"


def test_nearest_drugs_ranks_the_identical_molecule_first():
    drugs = pd.DataFrame(
        {
            "drug_id": ["ethanol", "propanol", "benzene"],
            "smiles_canonical": ["CCO", "CCCO", "c1ccccc1"],
        }
    )
    near = chem.nearest_drugs("OCC", drugs, k=2)
    assert near.drug_id.tolist()[0] == "ethanol"
    assert near.similarity.iloc[0] == pytest.approx(1.0)
    assert near.similarity.is_monotonic_decreasing
    assert len(near) == 2
    with pytest.raises(QueryError, match="RDKit"):
        chem.nearest_drugs("bad smiles", drugs)
