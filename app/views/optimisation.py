"""Optimisation benchmark: selectors compared on retrospective pools and synthetic scaling."""

import json

import pandas as pd
import streamlit as st

from affinitylens.ui import charts, data, theme

theme.apply()
theme.header(
    "Optimisation benchmark",
    "Selectors compared on the same QUBO. Retrospective pools use held-out predictions scored "
    "against measured values; scaling uses real fingerprint similarity with synthetic scores.",
)

try:
    meta = json.loads(
        data.require(data.V2 / "qubo_meta.json", "python scripts/benchmark_qubo.py").read_text()
    )
    ds = st.radio("Dataset", ["davis", "kiba"], horizontal=True, format_func=str.capitalize)
    retro = data.v2_table(f"retro_{ds}")
    trade = data.v2_table(f"tradeoff_{ds}")
    scale = data.v2_table("scaling")
except data.MissingArtefactError as exc:
    theme.callout("limit", str(exc))
    st.stop()

theme.callout(
    "note",
    f"Fixed before running: k = 10 % of the pool, lambda = {meta['lam']}, tau = {meta['tau']}, "
    f"kappa = {meta['kappa']}. {meta['n_proteins']} target proteins per dataset, pools of up to "
    f"{meta['pool_cap']} drugs, 5 seeds for stochastic selectors.",
)

st.subheader("Retrospective selection quality")
per = retro.groupby(["protein", "selector"], as_index=False).mean(numeric_only=True)
rows = []
for sel, g in per.groupby("selector"):
    lo, hi = charts.bootstrap_ci(g["mean_measured"].to_numpy())
    rows.append({
        "selector": sel, "mean measured": g["mean_measured"].mean(), "ci low": lo, "ci high": hi,
        "top-decile hits": g["top_decile_hits"].mean(),
        "redundant pairs": g["n_redundant_pairs"].mean(),
        "mean similarity": g["mean_pairwise_similarity"].mean(),
        "QUBO objective": g["objective"].mean(), "seconds": g["seconds"].mean(),
    })  # fmt: skip
st.dataframe(pd.DataFrame(rows).sort_values("QUBO objective").round(3), hide_index=True,
             use_container_width=True)  # fmt: skip
st.caption(
    "Means over target proteins; the interval is a 95 % bootstrap over proteins (the independent "
    "unit). Measured values are used only to evaluate a selection, never to choose it."
)

st.subheader("Quality against diversity as lambda varies")
st.altair_chart(charts.tradeoff_chart(trade), use_container_width=True)
st.caption("Each point is one lambda in {0, 0.25, 0.5, 1, 2, 4}; larger lambda moves left.")

st.subheader("Scaling with pool size (synthetic scores, real fingerprint similarity)")
best = scale.groupby(["n", "seed"])["objective"].transform("min")
scale = scale.assign(gap=scale["objective"] - best)
a, b = st.columns(2)
a.altair_chart(charts.scaling_chart(scale, "gap", "Objective gap to the best selector"),
               use_container_width=True)  # fmt: skip
b.altair_chart(charts.scaling_chart(scale, "seconds", "Seconds", log_y=True),
               use_container_width=True)  # fmt: skip
theme.callout(
    "limit",
    "Simulated quantum annealing is a classical path-integral simulation on a CPU. These results "
    "say nothing about quantum hardware or quantum advantage.",
)
