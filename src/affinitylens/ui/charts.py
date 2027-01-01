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


def residue_profile(per_residue: np.ndarray, windows: list[tuple[int, int]] | None = None):
    """Signed occlusion effect along the sequence (teal: removal lowers the prediction)."""
    df = pd.DataFrame({"position": np.arange(1, len(per_residue) + 1), "effect": per_residue})
    df["sign"] = np.where(df.effect >= 0, "removal lowers prediction", "removal raises prediction")
    chart = (
        alt.Chart(df)
        .mark_bar(size=max(1.0, min(6.0, 900 / max(len(df), 1))))
        .encode(
            x=alt.X(
                "position:Q",
                title="Residue position",
                scale=alt.Scale(domain=[1, max(len(df), 2)], nice=False),
            ),
            y=alt.Y("effect:Q", title="Change when deleted"),
            color=alt.Color(
                "sign:N",
                scale=alt.Scale(
                    domain=["removal lowers prediction", "removal raises prediction"],
                    range=[theme.SERIES[0], theme.SERIES[1]],
                ),
                title=None,
                legend=None,
            ),
            tooltip=["position", alt.Tooltip("effect:Q", format="+.4f")],
        )
    )
    return _style(chart, height=240)


def bit_effects_chart(df: pd.DataFrame):
    """Largest single-bit occlusion effects, signed, one bar per Morgan bit."""
    df = df.copy()
    df["sign"] = np.where(df.delta >= 0, "removal lowers prediction", "removal raises prediction")
    order = df.sort_values("delta")["label"].tolist()
    chart = (
        alt.Chart(df)
        .mark_bar()
        .encode(
            y=alt.Y(
                "label:N",
                sort=order,
                title=None,
                axis=alt.Axis(labelLimit=240, labelOverlap=False),
            ),
            x=alt.X("delta:Q", title="Change in prediction when removed"),
            color=alt.Color(
                "sign:N",
                scale=alt.Scale(
                    domain=["removal lowers prediction", "removal raises prediction"],
                    range=[theme.SERIES[0], theme.SERIES[1]],
                ),
                title=None,
                legend=None,
            ),
            tooltip=["label", alt.Tooltip("delta:Q", format="+.4f"), "count"],
        )
    )
    return _style(chart, height=max(200, 28 * len(df)))


def solver_comparison(df: pd.DataFrame, value: str, title: str, reference: str | None = None):
    """Horizontal bars per selector for one column of a ``compare_selectors`` result."""
    order = df.sort_values(value)["selector"].tolist()
    chart = (
        alt.Chart(df)
        .mark_bar()
        .encode(
            y=alt.Y(
                "selector:N",
                sort=order,
                title=None,
                axis=alt.Axis(labelLimit=240, labelOverlap=False),
            ),
            x=alt.X(f"{value}:Q", title=title),
            color=alt.condition(
                alt.datum.selector == reference,
                alt.value(theme.SERIES[1]),
                alt.value(theme.SERIES[0]),
            ),
            tooltip=["selector", alt.Tooltip(f"{value}:Q", format=".4g")],
        )
    )
    return _style(chart, height=max(200, 30 * len(df)))


def candidate_scatter(df: pd.DataFrame, x: str, y: str, x_title: str, y_title: str, colour: str):
    """Scatter of candidates; ``colour`` is a boolean-ish column (e.g. selected)."""
    chart = (
        alt.Chart(df)
        .mark_point(filled=True, size=90, opacity=0.85)
        .encode(
            x=alt.X(f"{x}:Q", title=x_title, scale=alt.Scale(zero=False)),
            y=alt.Y(f"{y}:Q", title=y_title, scale=alt.Scale(zero=False)),
            color=alt.Color(
                f"{colour}:N",
                scale=alt.Scale(
                    domain=sorted(df[colour].astype(str).unique()),
                    range=(
                        [theme.SERIES[5], theme.SERIES[0]]
                        if df[colour].nunique() <= 2
                        else (theme.SERIES * 3)[: df[colour].nunique()]
                    ),
                ),
                title=colour.replace("_", " "),
            ),
            shape=(
                alt.Shape(f"{colour}:N", legend=None)
                if df[colour].nunique() > 2
                else alt.value("circle")
            ),
            tooltip=list(df.columns[:6]),
        )
    )
    return _style(chart, height=320)


def similarity_heatmap(matrix: np.ndarray, labels: list[str]):
    """Pairwise Tanimoto similarity among a few chosen molecules."""
    rows = [
        {"a": labels[i], "b": labels[j], "similarity": float(matrix[i, j])}
        for i in range(len(labels))
        for j in range(len(labels))
    ]
    df = pd.DataFrame(rows)
    base = alt.Chart(df).encode(
        x=alt.X("a:N", title=None, sort=labels), y=alt.Y("b:N", title=None, sort=labels)
    )
    heat = base.mark_rect().encode(
        color=alt.Color(
            "similarity:Q",
            scale=alt.Scale(domain=[0, 1], range=["#FFFFFF", theme.ACCENT]),
            title="Tanimoto",
        )
    )
    text = base.mark_text(fontSize=13).encode(
        text=alt.Text("similarity:Q", format=".2f"),
        color=alt.condition(
            alt.datum.similarity > 0.55, alt.value("#FFFFFF"), alt.value(theme.INK)
        ),
    )
    return _style(heat + text, height=60 * len(labels) + 40)


def generalisation_chart(prim: pd.DataFrame, models: list[str], metric: str):
    """Test error of chosen models across the five evaluation designs, with 95 % intervals."""
    df = prim[prim.model.isin(models)]
    base = alt.Chart(df).encode(
        x=alt.X(
            "split:N",
            sort=list(df.split.unique()),
            title="Evaluation design",
            axis=alt.Axis(labelAngle=0),
        ),
        color=alt.Color("model:N", scale=alt.Scale(range=theme.SERIES), title="Model"),
    )
    bars = base.mark_errorbar(thickness=2, ticks=True).encode(
        y=alt.Y("low:Q", title=f"{metric} (lower is better)", scale=alt.Scale(zero=False)),
        y2="high:Q",
        xOffset="model:N",
    )
    pts = base.mark_point(filled=True, size=70).encode(
        y="estimate:Q",
        xOffset="model:N",
        tooltip=["model", "split", alt.Tooltip("estimate:Q", format=".3f")],
    )
    return _style(bars + pts, height=340)


def decile_chart(deciles: pd.DataFrame):
    """RMSE by ensemble-disagreement decile (a monotone rise means disagreement is informative)."""
    base = alt.Chart(deciles).encode(
        x=alt.X("mean_sd:Q", title="Mean disagreement in the decile (sd across seeds)"),
        y=alt.Y("rmse:Q", title="RMSE of the seed-mean prediction", scale=alt.Scale(zero=False)),
    )
    return _style(
        base.mark_line(color=theme.SERIES[0])
        + base.mark_point(filled=True, size=70, color=theme.SERIES[0]),
        height=260,
    )
