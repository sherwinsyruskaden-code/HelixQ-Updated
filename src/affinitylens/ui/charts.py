"""Altair chart builders. Every chart takes a DataFrame of real results and labels its axes."""

from __future__ import annotations

import altair as alt
import numpy as np
import pandas as pd

from affinitylens.ui import theme

_AXIS = {"labelFontSize": 13, "titleFontSize": 13, "titleFontWeight": 600, "labelColor": theme.INK}


def _style(chart: alt.Chart | alt.LayerChart, height: int = 320) -> alt.Chart:
    return (
        chart.properties(height=height)
        .configure_axis(
            **_AXIS, gridColor="#E6EAEE", domainColor=theme.BORDER, tickColor=theme.BORDER
        )
        .configure_legend(labelFontSize=13, titleFontSize=13, titleFontWeight=600, orient="bottom")
        .configure_view(stroke=None)
        .configure(background=theme.SURFACE, font=theme.FONT_SANS.split(",")[0].strip('"'))
    )


def model_comparison(df: pd.DataFrame, metric: str, reference: str = "bias") -> alt.Chart:
    """Point and 95 % interval per model for one split; the reference model is drawn as a rule."""
    order = df.sort_values("estimate")["model"].tolist()
    base = alt.Chart(df)
    rule = base.mark_rule(strokeWidth=2).encode(
        y=alt.Y("model:N", sort=order, title=None),
        x=alt.X("low:Q", title=f"{metric} on test (lower is better)", scale=alt.Scale(zero=False)),
        x2="high:Q",
        color=alt.value(theme.MUTED),
    )
    pts = base.mark_point(filled=True, size=70).encode(
        y=alt.Y("model:N", sort=order),
        x="estimate:Q",
        color=alt.condition(
            alt.datum.model == reference, alt.value(theme.SERIES[1]), alt.value(theme.SERIES[0])
        ),
        tooltip=["model", alt.Tooltip("estimate:Q", format=".3f"), "low:Q", "high:Q"],
    )
    layers = [rule, pts]
    ref = df[df.model == reference]
    if len(ref):
        layers.append(
            alt.Chart(ref)
            .mark_rule(strokeDash=[5, 4], color=theme.SERIES[1])
            .encode(x="estimate:Q")
        )
    return _style(alt.layer(*layers), height=max(220, 26 * len(df)))


def coverage_chart(cov: pd.DataFrame, nominal: float = 0.9) -> alt.Chart:
    """Per-fold empirical coverage of the split-conformal intervals against the nominal level."""
    pts = (
        alt.Chart(cov)
        .mark_circle(size=70, opacity=0.85, color=theme.SERIES[0])
        .encode(
            x=alt.X("split:N", sort=list(cov.split.unique()), title="Evaluation design"),
            y=alt.Y(
                "coverage:Q", title="Empirical coverage per fold", scale=alt.Scale(domain=[0.6, 1])
            ),
            tooltip=["split", "fold", alt.Tooltip("coverage:Q", format=".3f")],
        )
    )
    line = (
        alt.Chart(pd.DataFrame({"y": [nominal]}))
        .mark_rule(strokeDash=[5, 4], color=theme.SERIES[1], strokeWidth=2)
        .encode(y="y:Q")
    )
    return _style(pts + line)


def parity_chart(frame: pd.DataFrame, unit: str, max_points: int = 3000) -> alt.Chart:
    sample = frame.sample(min(len(frame), max_points), random_state=0)
    lo, hi = (
        float(min(sample.measured.min(), sample.predicted.min())),
        float(max(sample.measured.max(), sample.predicted.max())),
    )
    pts = (
        alt.Chart(sample)
        .mark_circle(size=14, opacity=0.35, color=theme.SERIES[0])
        .encode(
            x=alt.X("measured:Q", title=f"Measured ({unit})", scale=alt.Scale(domain=[lo, hi])),
            y=alt.Y("predicted:Q", title=f"Predicted ({unit})", scale=alt.Scale(domain=[lo, hi])),
        )
    )
    diag = (
        alt.Chart(pd.DataFrame({"a": [lo, hi]}))
        .mark_line(strokeDash=[5, 4], color=theme.SERIES[1])
        .encode(x="a:Q", y="a:Q")
    )
    return _style(pts + diag, height=380)


def interval_chart(value: float, low: float, high: float, unit: str) -> alt.Chart:
    df = pd.DataFrame({"value": [value], "low": [low], "high": [high], "y": ["prediction"]})
    y = alt.Y("y:N", title=None, axis=None)
    rule = (
        alt.Chart(df)
        .mark_rule(strokeWidth=8, color=theme.ACCENT_SOFT)
        .encode(x=alt.X("low:Q", title=unit, scale=alt.Scale(zero=False)), x2="high:Q", y=y)
    )
    pt = (
        alt.Chart(df)
        .mark_point(filled=True, size=140, color=theme.ACCENT)
        .encode(x=alt.X("value:Q", title=unit, scale=alt.Scale(zero=False)), y=y)
    )
    return _style(rule + pt, height=90)


def tradeoff_chart(df: pd.DataFrame) -> alt.Chart:
    """Quality (mean measured) against redundancy (mean pairwise similarity) as ``lam`` varies."""
    agg = (
        df.groupby(["selector", "lam"])[["mean_measured", "mean_pairwise_similarity"]]
        .mean()
        .reset_index()
    )
    return _style(
        alt.Chart(agg)
        .mark_line(point=True)
        .encode(
            x=alt.X(
                "mean_pairwise_similarity:Q",
                title="Mean pairwise Tanimoto similarity of the selection (lower = more diverse)",
                scale=alt.Scale(zero=False),
            ),
            y=alt.Y(
                "mean_measured:Q",
                title="Mean measured value of selection (higher = better)",
                scale=alt.Scale(zero=False),
            ),
            color=alt.Color("selector:N", title="Selector", scale=alt.Scale(range=theme.SERIES)),
            order="lam:Q",
            tooltip=["selector", "lam", "mean_measured", "mean_pairwise_similarity"],
        ),
        height=360,
    )


def scaling_chart(df: pd.DataFrame, value: str, title: str, log_y: bool = False) -> alt.Chart:
    agg = df.groupby(["n", "selector"])[value].mean().reset_index()
    return _style(
        alt.Chart(agg)
        .mark_line(point=True)
        .encode(
            x=alt.X("n:Q", title="Candidates in pool (n)", scale=alt.Scale(type="log", base=2)),
            y=alt.Y(
                f"{value}:Q",
                title=title,
                scale=alt.Scale(type="log" if log_y else "linear", zero=False),
            ),
            color=alt.Color("selector:N", title="Selector", scale=alt.Scale(range=theme.SERIES)),
            tooltip=["selector", "n", alt.Tooltip(f"{value}:Q", format=".3f")],
        ),
        height=320,
    )


def bootstrap_ci(values: np.ndarray, n_boot: int = 2000, seed: int = 0) -> tuple[float, float]:
    """95 % percentile bootstrap interval of the mean over independent units (here: proteins)."""
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, len(values), size=(n_boot, len(values)))
    means = values[idx].mean(axis=1)
    return float(np.percentile(means, 2.5)), float(np.percentile(means, 97.5))
