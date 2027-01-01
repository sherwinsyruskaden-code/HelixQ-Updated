"""Candidate exploration: rank, filter and compare compounds before optimising a selection."""

import numpy as np
import pandas as pd
import streamlit as st

from affinitylens.ui import charts, chem, pools, theme

theme.apply()
theme.header(
    "Candidates",
    "Rank a pool of compounds for one target, filter by prediction, uncertainty and novelty, and "
    "compare a few side by side. Selecting a diverse subset happens in the Optimiser.",
)

with st.container(key="panel_pool"):
    st.subheader("Pool")
    spec = pools.build("cand")
if spec is None:
    st.stop()

pool, table, unit = spec.pool, spec.table.copy().reset_index(drop=True), spec.unit
n = len(table)

with st.spinner("Computing structures and novelty..."):
    table["similarity_to_training"] = chem.max_similarity_to_known(
        table.smiles.tolist(), spec.known_smiles
    )
    off = pool.similarity - np.eye(n)
    table["diversity_in_pool"] = 1.0 - off.max(axis=1)
    table["lower_bound"] = table.predicted - table.sigma

st.markdown(
    f'<div class="al-key"><span>{theme.chip("predicted", "predicted")} model output</span>'
    + (
        f"<span>{theme.chip('measured', 'measured')} experimental value, retrospective only</span>"
        if spec.retrospective
        else ""
    )
    + "</div>",
    unsafe_allow_html=True,
)
st.subheader(f"{n} candidates for {spec.protein}")

f1, f2, f3, f4 = st.columns(4)
lo, hi = float(table.predicted.min()), float(table.predicted.max())
pr = f1.slider(f"Predicted {unit}", lo, hi, (lo, hi)) if hi > lo else (lo, hi)
smax = float(table.sigma.max())
sg = f2.slider("Largest allowed uncertainty (sigma)", 0.0, max(smax, 0.01), max(smax, 0.01))
novel = f3.slider(
    "Largest similarity to training data",
    0.0,
    1.0,
    1.0,
    0.05,
    help="Lower values keep only compounds unlike anything the models trained on.",
)
sort_by = f4.selectbox(
    "Sort by",
    ["predicted", "lower_bound", "sigma", "diversity_in_pool", "similarity_to_training"],
    format_func=lambda c: {
        "predicted": "Predicted value (high first)",
        "lower_bound": "Predicted minus sigma",
        "sigma": "Uncertainty (low first)",
        "diversity_in_pool": "Diversity in pool (high first)",
        "similarity_to_training": "Similarity to training (low first)",
    }[c],
)
query = st.text_input("Name or SMILES contains", "")

mask = table.predicted.between(*pr) & (table.sigma <= sg)
mask &= table.similarity_to_training.fillna(0) <= novel
if query.strip():
    q = query.strip().lower()
    mask &= table.candidate.str.lower().str.contains(q, regex=False) | table.smiles.str.contains(
        query.strip(), regex=False
    )
asc = sort_by in {"sigma", "similarity_to_training"}
view = table[mask].sort_values(sort_by, ascending=asc).reset_index(drop=True)
view.insert(0, "rank", np.arange(1, len(view) + 1))

if view.empty:
    theme.callout("note", "No candidates match these filters. Widen a range or clear the search.")
    st.stop()

shown = view.head(60).copy()
shown.insert(1, "structure", [chem.png_data_uri(s) for s in shown.smiles])
cols = [
    "rank",
    "structure",
    "candidate",
    "predicted",
    "sigma",
    "diversity_in_pool",
    "similarity_to_training",
]
cfg = {
    "structure": st.column_config.ImageColumn("Structure", width="medium"),
    "predicted": st.column_config.NumberColumn(f"Predicted {unit}", format="%.2f"),
    "sigma": st.column_config.NumberColumn(
        "Uncertainty", format="%.2f", help="Spread of the models, not a probability."
    ),
    "diversity_in_pool": st.column_config.ProgressColumn(
        "Diversity in pool",
        min_value=0.0,
        max_value=1.0,
        format="%.2f",
        help="1 minus the largest similarity to any other candidate in the pool.",
    ),
    "similarity_to_training": st.column_config.ProgressColumn(
        "Similarity to training", min_value=0.0, max_value=1.0, format="%.2f"
    ),
}
if spec.retrospective:
    cols.append("measured")
    cfg["measured"] = st.column_config.NumberColumn(f"Measured {unit}", format="%.2f")
if "low" in shown:
    cols += ["low", "high"]
    cfg["low"] = st.column_config.NumberColumn("90 % low", format="%.2f")
    cfg["high"] = st.column_config.NumberColumn("90 % high", format="%.2f")
st.dataframe(
    shown[cols],
    hide_index=True,
    width="stretch",
    column_config=cfg,
    height=min(640, 60 + 76 * min(len(shown), 8)),
    row_height=70,
)
st.caption(
    f"Showing {len(shown)} of {len(view)} matching candidates. Uncertainty is the spread between "
    "models. "
    + (
        "A measured value is an experiment; a predicted value is a model output."
        if spec.retrospective
        else "Nothing here is measured."
    )
)
if not spec.retrospective:
    theme.callout(
        "caution",
        "These are predictions for compounds without measurements here. A low prediction means "
        "the model expects weak binding, not that the compound is inactive.",
    )

a, b = st.columns(2, gap="large")
with a:
    st.markdown("**Prediction against uncertainty**")
    sc = view.assign(shown=np.where(view["rank"] <= 10, "top 10 by this sort", "other"))
    st.altair_chart(
        charts.candidate_scatter(
            sc[
                [
                    "candidate",
                    "predicted",
                    "sigma",
                    "diversity_in_pool",
                    "similarity_to_training",
                    "shown",
                ]
            ],
            "predicted",
            "sigma",
            f"Predicted {unit}",
            "Uncertainty (sigma)",
            "shown",
        ),
        width="stretch",
    )
with b:
    if spec.retrospective:
        st.markdown("**Predicted against measured**")
        sc2 = view.assign(shown=np.where(view["rank"] <= 10, "top 10 by this sort", "other"))
        st.altair_chart(
            charts.candidate_scatter(
                sc2[["candidate", "predicted", "measured", "sigma", "shown"]],
                "predicted",
                "measured",
                f"Predicted {unit}",
                f"Measured {unit}",
                "shown",
            ),
            width="stretch",
        )
        r = float(np.corrcoef(view.predicted, view.measured)[0, 1]) if len(view) > 2 else np.nan
        st.caption(f"Pearson r = {r:.2f} on these candidates; held-out predictions.")
    else:
        st.markdown("**Novelty against prediction**")
        st.altair_chart(
            charts.candidate_scatter(
                view.assign(shown="candidate")[
                    ["candidate", "predicted", "similarity_to_training", "sigma", "shown"]
                ],
                "similarity_to_training",
                "predicted",
                "Similarity to training data",
                f"Predicted {unit}",
                "shown",
            ),
            width="stretch",
        )
        st.caption("High predictions far from the training data are the least reliable.")

st.subheader("Compare")
picked = st.multiselect(
    "Choose two to four candidates",
    view.candidate.tolist(),
    max_selections=4,
    default=view.candidate.tolist()[:2],
)
if len(picked) >= 2:
    sub = view[view.candidate.isin(picked)].set_index("candidate").loc[picked]
    for col, (name, row) in zip(st.columns(len(picked)), sub.iterrows(), strict=True):
        with col, st.container(key=f"panel_cmp_{name}"):
            st.markdown(f"**{name}**")
            st.markdown(
                f'<div class="al-mol"><img alt="Structure of {name}" '
                f'src="{chem.svg_data_uri(chem.depiction_svg(row.smiles, (300, 210)))}"></div>',
                unsafe_allow_html=True,
            )
            kv = [
                (f"Predicted {unit}", f"{row.predicted:.2f}"),
                ("Uncertainty", f"{row.sigma:.2f}"),
                ("Rank", str(int(row["rank"]))),
                ("Similarity to training", f"{row.similarity_to_training:.2f}"),
                ("Diversity in pool", f"{row.diversity_in_pool:.2f}"),
            ]
            if spec.retrospective and pd.notna(row.measured):
                kv.insert(1, (f"Measured {unit}", f"{row.measured:.2f}"))
            theme.key_values(kv)
    idx = [pool.ids.index(p) for p in picked]
    st.altair_chart(
        charts.similarity_heatmap(pool.similarity[np.ix_(idx, idx)], picked),
        width="stretch",
    )
    st.caption(
        "Morgan-fingerprint Tanimoto similarity (radius 2, 2048 bits) between the chosen compounds."
    )
else:
    theme.callout("note", "Pick at least two candidates to compare them.")

theme.callout(
    "limit",
    "A high ranking is a model prediction under the training data's limits. It does not show "
    "that a compound binds, is selective, safe or synthesisable.",
)
theme.page_link("views/optimisation.py", label="Select a diverse subset in the Optimiser")
