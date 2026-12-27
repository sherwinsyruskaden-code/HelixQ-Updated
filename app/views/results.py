"""Model results: sealed-test comparisons, paired contrasts, calibration and parity."""

import streamlit as st

from affinitylens.ui import charts, data, theme

theme.apply()
theme.header(
    "Model results",
    "Sealed test evaluation of every pre-specified model on five evaluation designs. Intervals "
    "resample drug groups and protein groups; they do not include training-seed variance.",
)

c1, c2 = st.columns([1, 2])
dataset = c1.radio("Dataset", ["davis", "kiba"], horizontal=True, format_func=str.capitalize)
split = c2.radio("Evaluation design", data.SPLITS, horizontal=True, index=1)
metric = "c_rmse" if dataset == "davis" else "RMSE"

try:
    prim = data.primary_table(dataset)
    contrasts = data.contrast_table(dataset)
    cov = data.coverage_table(dataset)
except data.MissingArtefactError as exc:
    theme.callout("limit", str(exc))
    st.stop()

if split == "scaffold" and dataset == "davis":
    theme.callout(
        "note",
        "On Davis all 68 drugs have distinct scaffolds, so scaffold is the same design as "
        "cold_drug with a different fold assignment; the two are not independent evidence.",
    )
if split == "cold_both":
    theme.callout("caution", "Cold-both discards over half of the pairs and is exploratory.")

st.subheader(f"{metric} by model, {split}")
sub = prim[prim.split == split]
st.altair_chart(charts.model_comparison(sub, metric), use_container_width=True)
st.caption(
    "Lower is better. Bars: 95 % crossed entity-bootstrap interval. Dashed line: additive-bias "
    "baseline (drug and protein averages only). One training seed."
)

st.subheader("Paired contrasts")
cs = contrasts[contrasts.split == split].copy()
cs["verdict"] = cs.excludes_zero.map({True: "interval excludes 0", False: "interval includes 0"})
st.dataframe(
    cs[["contrast", "difference", "low", "high", "verdict"]].round(3),
    hide_index=True, use_container_width=True,
)  # fmt: skip
st.caption(
    "RMSE difference A minus B on identical resampled weights; negative favours A. "
    "'Interaction signal' compares a model with the additive-bias baseline."
)

st.subheader("Out-of-fold predictions against measurements")
models = sorted(sub.model.unique())
default = models.index("twotower") if "twotower" in models else 0
model = st.selectbox("Model", models, index=default)
try:
    frame = data.oof_predictions(dataset, model, split)
    unit = "pKd" if dataset == "davis" else "KIBA score"
    st.altair_chart(charts.parity_chart(frame, unit), use_container_width=True)
    st.caption(
        f"{len(frame):,} held-out pairs (a random 3,000 are drawn). Dashed line: perfect "
        "agreement. Predictions regress toward the mean at the extremes."
    )
except data.MissingArtefactError as exc:
    theme.callout("limit", str(exc))

st.subheader("Calibration of the 90 % split-conformal intervals")
cm = cov[cov.model == model]
st.altair_chart(charts.coverage_chart(cm), use_container_width=True)
lo, hi = cm.coverage.min(), cm.coverage.max()
st.caption(
    f"Each dot is one fold of the selected model (all designs); dashed line: nominal 0.90. "
    f"Per-fold coverage ranges from {lo:.2f} to {hi:.2f}. Coverage is empirical and marginal; "
    "intervals are calibrated on validation groups and are not guaranteed on new ones."
)
