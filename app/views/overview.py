"""Overview: what the project measured, with numbers read from the sealed reports."""

import streamlit as st

from affinitylens.ui import charts, data, theme

theme.apply()
theme.header(
    "AffinityLens",
    "A leakage-aware benchmark for drug-target binding-affinity prediction on Davis and KIBA, "
    "with candidate selection formulated as a QUBO. Research software; not for decisions about "
    "real compounds.",
)

try:
    davis, kiba = data.primary_table("davis"), data.primary_table("kiba")
except data.MissingArtefactError as exc:
    theme.callout("limit", str(exc))
    st.stop()


def value(df, model, split):
    r = df[(df.model == model) & (df.split == split)].iloc[0]
    return r.estimate, r.low, r.high


st.subheader("Headline test results")
st.caption("Sealed test folds; 95 % crossed entity-bootstrap intervals; lower is better.")
cards = [
    ("Davis", davis, "c_rmse", "random_pair", "random pairs"),
    ("Davis", davis, "c_rmse", "cold_drug", "unseen drugs"),
    ("KIBA", kiba, "RMSE", "random_pair", "random pairs"),
    ("KIBA", kiba, "RMSE", "cold_drug", "unseen drugs"),
]
for col, (ds, df, metric, split, text) in zip(st.columns(4), cards, strict=True):
    est, lo, hi = value(df, "twotower", split)
    base, _, _ = value(df, "bias", split)
    with col:
        theme.stat(
            f"{ds} {metric}, {text}",
            f"{est:.3f}",
            f"two-tower [{lo:.3f}, {hi:.3f}]; bias baseline {base:.3f}",
        )

st.markdown(
    "Lower is better. The *bias* baseline predicts from the drug and protein averages alone, so a "
    "model only shows an interaction signal where it beats it with an interval that excludes zero "
    "(see Model results). On unseen entities most of the random-pair advantage disappears."
)

left, right = st.columns([3, 2], gap="large")
with left:
    st.subheader("KIBA: models on unseen drugs")
    sub = kiba[(kiba.split == "cold_drug") & kiba.model.isin(
        ["bias", "ridge", "xgb", "mlp", "twotower", "xgb_esm", "twotower_esm"])]  # fmt: skip
    st.altair_chart(charts.model_comparison(sub, "RMSE"), use_container_width=True)
    st.caption(
        "Point: test RMSE pooled over five folds. Bar: 95 % crossed drug-group by protein-group "
        "bootstrap interval. Dashed line: additive-bias baseline. One training seed."
    )
with right:
    st.subheader("What this is")
    st.markdown(
        "* **Splits** hold out whole drugs, scaffolds, protein clusters or both, audited for "
        "entity leakage.\n"
        "* **Test data** were sealed until a single pre-specified evaluation.\n"
        "* **Davis** censoring (pKd < 5.0) is handled explicitly; **KIBA** is regression only.\n"
        "* **Candidate selection** turns predictions into a budgeted, diversity-aware choice, "
        "solved exactly where possible and by annealing otherwise."
    )
    theme.callout(
        "limit",
        "One training seed; intervals cover entity resampling, not training variance. "
        "Davis rests on 68 drugs.",
    )
    theme.callout(
        "note",
        "Predicted affinity is not measured affinity, and a selection is optimal only for the "
        "objective it encodes.",
    )
