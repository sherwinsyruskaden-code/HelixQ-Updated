"""Candidate selection: predictions, uncertainty, a QUBO objective, solvers and an export."""

import io
import json

import numpy as np
import pandas as pd
import streamlit as st

from affinitylens.data.prepare import load_prepared
from affinitylens.infer import Predictor, QueryError
from affinitylens.infer.predict import clean_inputs, drug_block, known_entities
from affinitylens.optimize import CandidatePool, compare_selectors, retrospective, tanimoto_matrix
from affinitylens.optimize.pool import SOLVER_ORDER
from affinitylens.ui import data, theme

theme.apply()
theme.header(
    "Candidate selection",
    "Choose a budgeted, diversity-aware subset of candidates for one target. The objective is a "
    "QUBO; it is solved exactly where possible and by annealing otherwise.",
)

ready, why = data.artefacts_ready()
if not ready:
    theme.callout("limit", why)
    st.stop()

MAX_CANDIDATES = 300
DEFAULT_SOLVERS = [
    "top_k", "greedy_objective", "swap_local_search", "simulated_annealing_swap", "milp_exact",
]  # fmt: skip

dataset = st.radio("Dataset", ["davis", "kiba"], horizontal=True, format_func=str.capitalize)
unit = "pKd" if dataset == "davis" else "KIBA score"


@st.cache_data
def prepared(ds: str):
    p = load_prepared(ds, data.DATA / "processed")
    return p.drugs, p.proteins


@st.cache_data
def oof_frame(ds: str):
    return retrospective.prediction_frame(ds, data.ROOT)


@st.cache_resource
def predictor(ds: str) -> Predictor:
    return Predictor(data.registry(), data.RUNS, ds)


drugs, proteins = prepared(dataset)

mode = st.radio(
    "Candidate source",
    ["Retrospective check (measured values known)", "New compounds (live prediction)"],
    help="Retrospective: pairs the models never trained on, scored against measurements. "
    "New compounds: your SMILES, scored by the saved ensemble.",
)
retro = mode.startswith("Retrospective")

pool: CandidatePool | None = None
table: pd.DataFrame | None = None

if retro:
    frame = oof_frame(dataset)
    targets = retrospective.eligible_proteins(frame)
    protein_id = st.selectbox(
        "Target protein", targets, help="Proteins with at least 40 measured drugs."
    )
    cap = st.slider("Candidates drawn from the measured drugs", 30, 200, 100, step=10)
    seed = st.number_input("Sampling seed", 0, 10_000, 0)
    theme.callout(
        "note",
        "Scores are held-out cold-drug predictions (mean of two-tower and XGBoost); uncertainty is "
        "half their gap. The pool's measured values are used only to evaluate the selection.",
    )
    pool = retrospective.build_pool(
        dataset, protein_id, data.ROOT, cap=cap, seed=int(seed), frame=frame
    )
    table = pd.DataFrame(
        {"candidate": pool.ids, "smiles": pool.extra["smiles"], "predicted": pool.mu,
         "sigma": pool.sigma, "measured": pool.truth}
    )  # fmt: skip
else:
    protein_id = st.selectbox("Target protein", proteins["protein_id"].tolist())
    sequence = str(proteins.loc[proteins.protein_id == protein_id, "sequence"].iloc[0])
    pasted = st.text_area(
        f"SMILES, one per line (optional name after a space; at most {MAX_CANDIDATES})", height=160
    )
    upload = st.file_uploader(
        "Or upload a CSV with a smiles column (and optional name)", type="csv"
    )
    entries: list[tuple[str, str]] = []
    if upload is not None:
        try:
            df_up = pd.read_csv(upload)
            col = next((c for c in df_up.columns if c.lower() == "smiles"), None)
            if col is None:
                theme.callout("limit", "The CSV needs a column named 'smiles'.")
            else:
                name_col = next((c for c in df_up.columns if c.lower() == "name"), None)
                for i, row in df_up.iterrows():
                    entries.append((str(row[name_col]) if name_col else f"cmpd_{i}", str(row[col])))
        except (pd.errors.ParserError, UnicodeDecodeError, pd.errors.EmptyDataError) as exc:
            theme.callout("limit", f"Cannot read the CSV: {exc}")
    for i, line in enumerate(pasted.splitlines()):
        if line.strip():
            parts = line.split(None, 1)
            entries.append((parts[1].strip() if len(parts) > 1 else f"cmpd_{i}", parts[0]))
    if len(entries) > MAX_CANDIDATES:
        theme.callout("caution", f"Only the first {MAX_CANDIDATES} candidates are used.")
        entries = entries[:MAX_CANDIDATES]
    if st.button("Score candidates", type="primary", disabled=not entries):
        known_drugs, known_seqs = known_entities(drugs, proteins)
        flags = []
        for _, smi in entries:
            try:
                flags.append(drug_block(clean_inputs(smi, sequence)[0]) in known_drugs)
            except QueryError:
                flags.append(False)
        try:
            with st.spinner(f"Scoring {len(entries)} candidates..."):
                scored, errors = predictor(dataset).predict_many(
                    [s for _, s in entries], sequence, drug_known=flags,
                    protein_known=sequence in known_seqs,
                )  # fmt: skip
        except QueryError as exc:
            theme.callout("limit", str(exc))
            st.stop()
        scored["candidate"] = [entries[p][0] for p in scored.position]
        scored["in_training_data"] = [flags[p] for p in scored.position]
        st.session_state["scored"] = (dataset, protein_id, scored, errors)
    if "scored" in st.session_state and st.session_state["scored"][:2] == (dataset, protein_id):
        _, _, scored, errors = st.session_state["scored"]
        for pos, msg in errors.items():
            theme.callout("caution", f"Line {pos + 1} skipped: {msg}")
        if scored["in_training_data"].any():
            theme.callout(
                "caution",
                "Some candidates are in the training data; their predictions are partly "
                "in-sample and optimistic.",
            )
        if len(scored) >= 5:
            table = scored.rename(columns={"predicted": "predicted", "disagreement": "sigma"})
            table = table[["candidate", "smiles", "predicted", "sigma", "low", "high", "regime"]]
            pool = CandidatePool(
                table.candidate.tolist(), table.predicted.to_numpy(), table.sigma.to_numpy(),
                tanimoto_matrix(table.smiles.tolist()),
            )  # fmt: skip
        else:
            theme.callout("caution", "At least 5 scorable candidates are needed.")

if pool is None or table is None:
    st.stop()

st.subheader(f"Pool: {len(pool.ids)} candidates")
st.dataframe(table, hide_index=True, use_container_width=True, height=240)

st.subheader("Objective")
c1, c2, c3, c4 = st.columns(4)
k = c1.number_input("Select k", 1, max(1, len(pool.ids) - 1), max(3, len(pool.ids) // 10),
                    help="The experimental budget.")  # fmt: skip
kappa = c2.slider("Uncertainty aversion (kappa)", 0.0, 3.0, 0.0, 0.25,
                  help="Utility is predicted minus kappa times sigma.")  # fmt: skip
lam = c3.slider("Redundancy weight (lambda)", 0.0, 4.0, 1.0, 0.25,
                help="How strongly similar selected pairs are penalised.")  # fmt: skip
tau = c4.slider("Similarity threshold (tau)", 0.0, 0.9, 0.4, 0.05,
                help="Tanimoto similarity below this is not penalised.")  # fmt: skip
solvers = st.multiselect(
    "Selectors to compare",
    SOLVER_ORDER,
    default=DEFAULT_SOLVERS,
    help="MILP is exact (HiGHS). Annealers are heuristics; simulated quantum annealing is a "
    "classical simulation, not quantum hardware.",
)
if not solvers:
    theme.callout("caution", "Choose at least one selector.")
    st.stop()

if st.button("Run selection", type="primary"):
    with st.spinner("Optimising..."):
        qubo, result, sols = compare_selectors(
            pool, int(k), kappa=kappa, lam=lam, tau=tau, include=tuple(solvers),
            milp_time_limit=20.0,
        )  # fmt: skip
    st.session_state["run"] = (
        qubo,
        result,
        sols,
        {"k": int(k), "kappa": kappa, "lam": lam, "tau": tau},
    )

if "run" in st.session_state:
    qubo, result, sols, params = st.session_state["run"]
    if qubo.n != len(pool.ids):
        st.stop()
    st.subheader("Selector comparison")
    show = ["selector", "objective", "mean_predicted", "mean_sigma", "mean_pairwise_similarity",
            "n_redundant_pairs", "seconds", "proved_optimal"]  # fmt: skip
    if pool.truth is not None:
        show[4:4] = ["mean_measured", "top_decile_hits"]
    st.dataframe(result[show].round(4), hide_index=True, use_container_width=True)
    st.caption(
        "objective: the QUBO base objective (lower is better; quality minus redundancy). "
        "proved_optimal: the solver certified the optimum for this objective."
    )
    best_name = st.selectbox(
        "Inspect selection from", result.selector.tolist(),
        index=int(result.objective.to_numpy().argmin()),
    )  # fmt: skip
    chosen = sols[best_name]
    idx = chosen.selected
    in_set = np.zeros(qubo.n)
    in_set[idx] = 1
    detail = table.copy().reset_index(drop=True)
    detail["utility"] = qubo.a
    detail["selected"] = in_set.astype(bool)
    sim_to_sel = pool.similarity[:, idx].copy()
    sim_to_sel[idx, np.arange(len(idx))] = 0.0  # exclude self
    detail["max_similarity_to_selected"] = sim_to_sel.max(axis=1)
    detail["objective_contribution"] = np.where(
        in_set == 1, -qubo.a + qubo.lam * (qubo.w @ in_set), np.nan
    )
    detail["picked_by"] = [
        ", ".join(n for n, s in sols.items() if s.x[i]) for i in range(qubo.n)
    ]  # fmt: skip
    top_rank = set(np.argsort(-qubo.a)[: qubo.k])
    detail["note"] = [
        ("selected for utility" if i in top_rank else "selected for diversity")
        if in_set[i]
        else ("high utility but redundant" if i in top_rank else "")
        for i in range(qubo.n)
    ]  # fmt: skip
    chosen_df = detail[detail.selected].sort_values("objective_contribution")
    st.subheader(f"Selected compounds ({best_name})")
    st.dataframe(chosen_df.drop(columns=["selected"]).round(3), hide_index=True,
                 use_container_width=True)  # fmt: skip
    st.caption(
        "objective_contribution: this compound's quality term plus the redundancy it shares with "
        "the other selected compounds (more negative = contributes more)."
    )
    theme.callout(
        "limit",
        "This is a ranking of model predictions under the objective above. It does not show that "
        "any compound binds, is selective, safe or synthesisable, and the optimum is optimal only "
        "for this encoded objective.",
    )
    chosen_records = json.loads(chosen_df.drop(columns=["selected"]).to_json(orient="records"))
    report = {
        "dataset": dataset, "target_protein": protein_id, "unit": unit, "parameters": params,
        "qubo": {"n": qubo.n, "penalty": qubo.penalty, "k": qubo.k,
                 "formulation": "docs/QUBO.md"},
        "selectors": json.loads(result.to_json(orient="records")),
        "selection": {"selector": best_name,
                      "candidates": chosen_records},
        "caveats": ["predicted values are model outputs, not measurements",
                    "optimal only relative to the encoded objective and solver",
                    "simulated quantum annealing is a classical simulation"],
    }  # fmt: skip
    buf = io.StringIO()
    chosen_df.to_csv(buf, index=False)
    d1, d2 = st.columns(2)
    d1.download_button("Download selection (CSV)", buf.getvalue(),
                       file_name="affinitylens_selection.csv", mime="text/csv")  # fmt: skip
    d2.download_button("Download full report (JSON)", json.dumps(report, indent=2),
                       file_name="affinitylens_selection_report.json",
                       mime="application/json")  # fmt: skip
