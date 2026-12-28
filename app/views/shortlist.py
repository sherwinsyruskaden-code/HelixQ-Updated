"""Shortlist in 3D: pick a target, get a diverse shortlist, and look at it as 3D structures."""

import numpy as np
import pandas as pd
import streamlit as st
import streamlit.components.v1 as components

from affinitylens.optimize import compare_selectors
from affinitylens.ui import chem, pools, theme, viewer

theme.apply()
theme.header(
    "Shortlist in 3D",
    "Choose a target protein. AffinityLens ranks compounds by predicted affinity, drops "
    "near-duplicates, and shows the shortlist as 3D structures you can turn and compare.",
)


@st.cache_data(show_spinner=False)
def conformers(smiles: str):
    return viewer.build_molecule(smiles, n_confs=5)


st.markdown(
    '<div class="al-steps"><span><b>1</b> Choose a target</span>'
    "<span><b>2</b> Set the shortlist</span><span><b>3</b> Look at the result</span></div>",
    unsafe_allow_html=True,
)
with st.expander("1. Choose a target and a compound pool", expanded=True):
    spec = pools.build("sl")
if spec is None:
    st.stop()
pool, unit = spec.pool, spec.unit

st.markdown("##### 2. Set the shortlist")
c1, c2, c3 = st.columns(3, gap="large")
k = c1.slider("How many compounds", 3, 12, 6, help="Size of the shortlist.")
lam = c2.slider(
    "Spread them out",
    0.0,
    3.0,
    1.0,
    0.1,
    help="Higher values penalise picking compounds that look alike (Morgan similarity).",
)
kappa = c3.slider(
    "Avoid uncertain compounds",
    0.0,
    2.0,
    0.0,
    0.1,
    help="Higher values favour compounds the models agree on.",
)
go = st.button("Find the shortlist", type="primary")

key = (tuple(pool.ids), k, lam, kappa)
if go:
    with st.status("Solving", expanded=False) as status:
        qubo, res, sols = compare_selectors(
            pool,
            k,
            kappa=kappa,
            lam=lam,
            include=("milp_exact", "swap_local_search"),
            milp_time_limit=15.0,
        )
        res = res[res.feasible]
        best = res.loc[res.objective.idxmin()]
        sol = sols[best.selector]
        idx = sol.selected
        proved = bool(best.proved_optimal)
        status.update(label="Shortlist found", state="complete")
    top = np.argsort(-pool.mu)[:k]
    st.session_state["shortlist"] = {
        "key": key,
        "idx": idx.tolist(),
        "proved": proved,
        "solver": best.selector,
        "objective": float(best.objective),
        "top_idx": top.tolist(),
        "pairs": float(best.mean_pairwise_similarity),
        "redundant": int(best.n_redundant_pairs),
    }

out = st.session_state.get("shortlist")
if not out or out["key"] != key:
    theme.callout("note", "Set the options above, then select Find the shortlist.")
    st.stop()

idx = np.array(out["idx"])
tab = spec.table.iloc[idx].copy()
tab = tab.sort_values("predicted", ascending=False).reset_index(drop=True)
tab.insert(0, "rank", np.arange(1, len(tab) + 1))

st.markdown("##### 3. The shortlist")
s1, s2, s3 = st.columns(3)
with s1:
    theme.stat(
        "Mean predicted",
        f"{tab.predicted.mean():.2f}",
        f"{unit}; plain top-{k} ranking: {pool.mu[out['top_idx']].mean():.2f}",
    )
with s2:
    theme.stat(
        "Near-duplicate pairs", str(out["redundant"]), f"mean pair similarity {out['pairs']:.2f}"
    )
with s3:
    theme.stat(
        "Solution quality",
        "proved best" if out["proved"] else "good, not proved",
        "exact solver finished in time" if out["proved"] else "heuristic result (swap search)",
    )

items = []
bar = st.progress(0.0, text="Computing 3D shapes")
for i, r in tab.iterrows():
    mol = conformers(r.smiles)
    bar.progress((i + 1) / len(tab), text=f"Computing 3D shapes ({i + 1} of {len(tab)})")
    if mol is None:
        continue
    detail = f"predicted {r.predicted:.2f} {unit}, uncertainty {r.sigma:.2f}"
    if "measured" in tab.columns and pd.notna(r.measured):
        detail += f", measured {r.measured:.2f}"
    items.append({"name": str(r.candidate), "detail": detail, "badge": int(r["rank"]), **mol})
bar.empty()
if not items:
    theme.callout("limit", "No 3D shape could be computed for these molecules.")
else:
    components.html(
        viewer.scene_html(items, height=580, aria="3D viewer for the shortlist"), height=596
    )
    st.caption(
        "Drag to rotate, scroll to zoom. Flex morphs between computed conformers. " + viewer.NOTE
    )

theme.callout(
    "caution",
    "These are compounds that already exist in the dataset pool (or that you pasted). "
    "AffinityLens ranks and filters; it does not invent new molecules, and a high prediction "
    "is not experimental evidence of activity."
    + (
        " Measured values are shown only to check the selection; they never chose it."
        if spec.retrospective
        else ""
    ),
)

shown = tab.copy()
shown.insert(1, "structure", [chem.png_data_uri(s) for s in shown.smiles])
cols = ["rank", "structure", "candidate", "predicted", "sigma"] + (
    ["measured"] if "measured" in shown.columns else []
)
st.dataframe(
    shown[cols],
    hide_index=True,
    width="stretch",
    row_height=80,
    column_config={
        "structure": st.column_config.ImageColumn("Structure", width="medium"),
        "predicted": st.column_config.NumberColumn(f"Predicted {unit}", format="%.2f"),
        "sigma": st.column_config.NumberColumn("Uncertainty", format="%.2f"),
        "measured": st.column_config.NumberColumn(f"Measured {unit}", format="%.2f"),
    },
)
st.download_button(
    "Download shortlist (CSV)",
    tab.drop(columns=[c for c in ["low", "high"] if c in tab.columns]).to_csv(index=False),
    file_name="shortlist.csv",
    mime="text/csv",
)
