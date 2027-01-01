"""Optimiser: run QUBO candidate selection, compare solvers, read the benchmark, learn the method."""

import io
import json
import time

import numpy as np
import pandas as pd
import streamlit as st

from affinitylens.optimize import compare_selectors
from affinitylens.optimize.pool import SOLVER_ORDER
from affinitylens.ui import charts, chem, data, pools, theme

theme.apply()
theme.header(
    "Optimiser",
    "Pick a budgeted, diverse subset of candidates by solving a QUBO. Compare exact, greedy, "
    "annealing and simulated-quantum solvers on the same objective.",
)

ALGOS = {
    "random": ("Random", "Baseline: k compounds drawn uniformly.", "heuristic"),
    "top_k": ("Top-k", "The k best utilities; ignores redundancy.", "heuristic"),
    "mmr_greedy": (
        "MMR greedy",
        "Adds the compound with the best utility minus similarity to those already chosen.",
        "heuristic",
    ),
    "greedy_objective": (
        "Greedy on the objective",
        "Adds the compound that most improves the QUBO objective at each step.",
        "heuristic",
    ),
    "swap_local_search": (
        "Swap local search",
        "Starts from greedy and swaps one chosen "
        "compound for one unchosen compound while that improves the objective.",
        "heuristic",
    ),
    "simulated_annealing": (
        "Simulated annealing (single flip)",
        "Flips one bit at a time on the "
        "penalised QUBO, accepting some worse moves while cooling. May return "
        "a subset of the wrong size.",
        "heuristic",
    ),
    "simulated_annealing_swap": (
        "Simulated annealing (swap)",
        "Annealing over swaps, so the size is always k. Not a pure QUBO solver.",
        "heuristic",
    ),
    "simulated_quantum_annealing": (
        "Simulated quantum annealing",
        "A classical path-integral "
        "simulation of a transverse-field annealer, run on the CPU. "
        "It is not a quantum computer.",
        "heuristic",
    ),
    "milp_exact": (
        "Exact MILP (HiGHS)",
        "Linearises the quadratic term and solves to a proved "
        "optimum when it finishes inside the time limit.",
        "exact",
    ),
}
STOCHASTIC = (
    "random",
    "simulated_annealing",
    "simulated_annealing_swap",
    "simulated_quantum_annealing",
)
DEFAULT = [
    "top_k",
    "mmr_greedy",
    "greedy_objective",
    "swap_local_search",
    "simulated_annealing_swap",
    "simulated_quantum_annealing",
    "milp_exact",
]

tab_work, tab_bench, tab_qubo = st.tabs(["Workspace", "Benchmark", "What is a QUBO?"])


def workspace() -> None:
    with st.container(key="panel_opt_pool"):
        st.subheader("1. Candidate pool")
        spec = pools.build("opt")
    if spec is None:
        return
    pool, table, unit = spec.pool, spec.table.reset_index(drop=True), spec.unit
    n = len(pool.ids)
    st.caption(f"{n} candidates for {spec.protein}.")

    with st.container(key="panel_opt_obj"):
        st.subheader("2. Objective")
        c1, c2, c3, c4 = st.columns(4)
        k = c1.number_input(
            "Compounds to keep (k)",
            1,
            max(1, n - 1),
            max(3, n // 10),
            help="The experimental budget.",
        )
        kappa = c2.slider(
            "Uncertainty aversion (kappa)",
            0.0,
            3.0,
            0.0,
            0.25,
            help="Utility = predicted minus kappa times sigma. Higher avoids uncertain compounds.",
        )
        lam = c3.slider(
            "Diversity penalty (lambda)",
            0.0,
            4.0,
            1.0,
            0.25,
            help="How strongly similar chosen pairs are penalised. 0 is plain top-k.",
        )
        tau = c4.slider(
            "Similarity threshold (tau)",
            0.0,
            0.9,
            0.4,
            0.05,
            help="Tanimoto similarity below this is not penalised.",
        )

    with st.container(key="panel_opt_algo"):
        st.subheader("3. Algorithms")
        chosen = st.multiselect(
            "Compare these selectors",
            list(SOLVER_ORDER),
            default=DEFAULT,
            format_func=lambda s: ALGOS[s][0],
        )
        with st.expander("What each algorithm does"):
            theme.key_values([(v[0], v[1]) for v in ALGOS.values()])
        with st.expander("Advanced settings"):
            a1, a2, a3, a4 = st.columns(4)
            seed = a1.number_input("Seed", 0, 10_000, 0)
            repeats = a2.number_input(
                "Repeats of stochastic solvers",
                1,
                10,
                1,
                help="More than one reports stability across seeds.",
            )
            sa_sweeps = a3.number_input("Annealing sweeps", 50, 5000, 600, 50)
            sqa_sweeps = a4.number_input("Quantum-sim sweeps", 20, 1000, 120, 20)
            limit = st.number_input("MILP time limit (s)", 1, 300, 20)

    run = st.button("Run optimisation", type="primary", disabled=not chosen)
    if run:
        results, sols, qubo = [], {}, None
        bar = st.progress(0.0, text="Starting")
        t0 = time.perf_counter()
        for i, name in enumerate(chosen):
            bar.progress(i / len(chosen), text=f"Running {ALGOS[name][0]}")
            qubo, res, got = compare_selectors(
                pool,
                int(k),
                kappa=kappa,
                lam=lam,
                tau=tau,
                seed=int(seed),
                include=(name,),
                milp_time_limit=float(limit),
                sa_sweeps=int(sa_sweeps),
                sqa_sweeps=int(sqa_sweeps),
            )
            results.append(res)
            sols.update(got)
        stability = None
        rep_names = [s for s in chosen if s in STOCHASTIC]
        if repeats > 1 and rep_names:
            rows = []
            for r in range(int(repeats)):
                bar.progress(0.9, text=f"Repeat {r + 1} of {int(repeats)}")
                _, res, _ = compare_selectors(
                    pool,
                    int(k),
                    kappa=kappa,
                    lam=lam,
                    tau=tau,
                    seed=int(seed) + r,
                    include=tuple(rep_names),
                    sa_sweeps=int(sa_sweeps),
                    sqa_sweeps=int(sqa_sweeps),
                )
                rows.append(res.assign(run=r))
            allr = pd.concat(rows)
            stability = (
                allr.groupby("selector")
                .agg(
                    runs=("run", "count"),
                    objective_mean=("objective", "mean"),
                    objective_sd=("objective", "std"),
                    best=("objective", "min"),
                    worst=("objective", "max"),
                    seconds_mean=("seconds", "mean"),
                    feasible_share=("feasible", "mean"),
                )
                .reset_index()
            )
        bar.progress(1.0, text=f"Finished in {time.perf_counter() - t0:.1f} s")
        st.session_state["opt_run"] = {
            "qubo": qubo,
            "result": pd.concat(results, ignore_index=True),
            "sols": sols,
            "params": {"k": int(k), "kappa": kappa, "lam": lam, "tau": tau, "seed": int(seed)},
            "ids": list(pool.ids),
            "stability": stability,
        }

    out = st.session_state.get("opt_run")
    if not out or out["ids"] != list(pool.ids):
        theme.callout("note", "Set the objective and algorithms, then select Run optimisation.")
    else:
        qubo, result, sols = out["qubo"], out["result"].copy(), out["sols"]
        proved = result[result.proved_optimal]
        feasible = result[result.feasible]
        ref = float(proved.objective.min()) if len(proved) else float(feasible.objective.min())
        result["gap_to_reference"] = result.objective - ref
        result["optimality"] = np.where(
            result.proved_optimal,
            "proved optimal",
            np.where(result.selector == "milp_exact", "not proved (time limit)", "heuristic"),
        )
        result["name"] = result.selector.map(lambda s: ALGOS[s][0])
        st.subheader("Results")
        best = feasible.loc[feasible.objective.idxmin()]
        s1, s2, s3, s4 = st.columns(4)
        with s1:
            theme.stat("Best feasible objective", f"{best.objective:.3f}", ALGOS[best.selector][0])
        with s2:
            theme.stat(
                "Reference objective",
                f"{ref:.3f}",
                "proved optimum" if len(proved) else "best found; none proved optimal",
            )
        with s3:
            fast = result.loc[result.seconds.idxmin()]
            theme.stat("Fastest", f"{fast.seconds * 1000:.1f} ms", ALGOS[fast.selector][0])
        with s4:
            wrong = int((~result.feasible).sum())
            theme.stat(
                "Wrong-size selections",
                str(wrong),
                "solvers that returned a subset not of size k" if wrong else "all returned k",
            )
        if wrong:
            theme.callout(
                "caution",
                "Some solvers returned subsets whose size is not k; the "
                "single-flip annealers can do this on the penalised QUBO. Their "
                "objective is shown but they are not directly comparable.",
            )
        show = [
            "name",
            "optimality",
            "objective",
            "gap_to_reference",
            "seconds",
            "mean_predicted",
            "mean_sigma",
            "mean_pairwise_similarity",
            "n_redundant_pairs",
            "n_selected",
        ]
        if pool.truth is not None:
            show[7:7] = ["mean_measured", "top_decile_hits"]
        names = {
            "name": "Algorithm",
            "optimality": "Optimality",
            "objective": "Objective (lower is better)",
            "gap_to_reference": "Gap to reference",
            "seconds": "Seconds",
            "mean_predicted": f"Mean predicted {unit}",
            "mean_sigma": "Mean uncertainty",
            "mean_pairwise_similarity": "Mean pairwise similarity",
            "n_redundant_pairs": "Redundant pairs",
            "n_selected": "Size",
            "mean_measured": f"Mean measured {unit}",
            "top_decile_hits": "Top-decile hits",
        }
        st.dataframe(result[show].rename(columns=names).round(4), hide_index=True, width="stretch")
        st.caption(
            "Objective: quality minus redundancy (docs/QUBO.md). Gap: distance above the "
            "reference. Heuristic solvers carry no optimality guarantee."
        )
        g1, g2 = st.columns(2, gap="large")
        with g1:
            st.markdown("**Gap to the reference objective**")
            st.altair_chart(
                charts.solver_comparison(
                    result.assign(selector=result.name),
                    "gap_to_reference",
                    "Objective gap (lower is better)",
                ),
                width="stretch",
            )
        with g2:
            st.markdown("**Solver time**")
            st.altair_chart(
                charts.solver_comparison(
                    result.assign(selector=result.name, ms=result.seconds * 1000),
                    "ms",
                    "Milliseconds",
                ),
                width="stretch",
            )
        st.markdown("**Quality against diversity**")
        trade = result.assign(selector=result.name)[
            ["selector", "mean_predicted", "mean_pairwise_similarity", "objective"]
        ]
        st.altair_chart(
            charts.candidate_scatter(
                trade,
                "mean_pairwise_similarity",
                "mean_predicted",
                "Mean pairwise similarity of the selection (lower = more diverse)",
                f"Mean predicted {unit}",
                "selector",
            ),
            width="stretch",
        )
        if out["stability"] is not None:
            st.markdown("**Stability across seeds (stochastic solvers)**")
            stab = out["stability"].assign(selector=lambda d: d.selector.map(lambda s: ALGOS[s][0]))
            st.dataframe(stab.round(4), hide_index=True, width="stretch")
            st.caption(
                "Same pool and objective, different random seeds. A large standard "
                "deviation means the result depends on luck."
            )

        st.subheader("Inspect a selection")
        pick = st.selectbox(
            "Algorithm",
            result.selector.tolist(),
            format_func=lambda s: ALGOS[s][0],
            index=int(result.objective.to_numpy().argmin()),
        )
        idx = sols[pick].selected
        sel = table.iloc[idx].copy().reset_index(drop=True)
        sel["utility"] = qubo.a[idx]
        sel.insert(0, "structure", [chem.png_data_uri(s) for s in sel.smiles])
        sim_sel = pool.similarity[np.ix_(idx, idx)] - np.eye(len(idx))
        sel["max_similarity_to_other_selected"] = sim_sel.max(axis=1) if len(idx) > 1 else 0.0
        sel["picked_by"] = [
            ", ".join(ALGOS[s][0] for s, so in sols.items() if so.x[i]) for i in idx
        ]
        cols = [
            "structure",
            "candidate",
            "predicted",
            "sigma",
            "max_similarity_to_other_selected",
            "picked_by",
        ]
        cfg = {
            "structure": st.column_config.ImageColumn("Structure", width="medium"),
            "predicted": st.column_config.NumberColumn(f"Predicted {unit}", format="%.2f"),
            "sigma": st.column_config.NumberColumn("Uncertainty", format="%.2f"),
            "max_similarity_to_other_selected": st.column_config.ProgressColumn(
                "Closest other selected", min_value=0.0, max_value=1.0, format="%.2f"
            ),
        }
        if spec.retrospective:
            cols.insert(3, "measured")
            cfg["measured"] = st.column_config.NumberColumn(f"Measured {unit}", format="%.2f")
        st.dataframe(
            sel[cols],
            hide_index=True,
            width="stretch",
            column_config=cfg,
            row_height=70,
            height=min(620, 60 + 76 * min(len(sel), 8)),
        )
        if len(idx) >= 2:
            st.altair_chart(
                charts.similarity_heatmap(
                    pool.similarity[np.ix_(idx, idx)], [pool.ids[i] for i in idx]
                ),
                width="stretch",
            )
        theme.callout(
            "limit",
            "This ranks model predictions under the encoded objective. It does not show that any "
            "compound binds, is selective, safe or synthesisable, and 'optimal' means optimal "
            "for this objective only.",
        )
        if "simulated_quantum_annealing" in sols:
            theme.callout(
                "note",
                "Simulated quantum annealing here is a classical simulation on the CPU. No quantum "
                "hardware ran, and no quantum advantage is claimed or measured.",
            )
        buf = io.StringIO()
        sel.drop(columns="structure").to_csv(buf, index=False)
        report = {
            "dataset": spec.dataset,
            "target_protein": spec.protein,
            "unit": unit,
            "parameters": out["params"],
            "algorithm_shown": pick,
            "qubo": {
                "n": qubo.n,
                "k": qubo.k,
                "penalty": qubo.penalty,
                "formulation": "docs/QUBO.md",
            },
            "algorithms": json.loads(result.drop(columns=["name"]).to_json(orient="records")),
            "selection": json.loads(sel.drop(columns="structure").to_json(orient="records")),
            "caveats": [
                "predicted values are model outputs, not measurements",
                "optimal only relative to the encoded objective",
                "simulated quantum annealing is a classical simulation",
            ],
        }
        d1, d2 = st.columns(2)
        d1.download_button(
            "Download selection (CSV)", buf.getvalue(), "affinitylens_selection.csv", "text/csv"
        )
        d2.download_button(
            "Download full report (JSON)",
            json.dumps(report, indent=2),
            "affinitylens_selection_report.json",
            "application/json",
        )


def benchmark() -> None:
    try:
        meta = json.loads(
            data.require(data.V2 / "qubo_meta.json", "python scripts/benchmark_qubo.py").read_text()
        )
        ds = st.radio(
            "Dataset",
            ["davis", "kiba"],
            horizontal=True,
            format_func=str.capitalize,
            key="bench_ds",
        )
        retro = data.v2_table(f"retro_{ds}")
        trade = data.v2_table(f"tradeoff_{ds}")
        scale = data.v2_table("scaling")
    except data.MissingArtefactError as exc:
        theme.callout("limit", str(exc))
        return
    theme.callout(
        "note",
        f"Fixed before running: k = 10 % of the pool, lambda = {meta['lam']}, tau = {meta['tau']}, "
        f"kappa = {meta['kappa']}. {meta['n_proteins']} target proteins per dataset, pools of up "
        f"to {meta['pool_cap']} drugs, 5 seeds for stochastic selectors.",
    )
    st.subheader("Retrospective selection quality")
    per = retro.groupby(["protein", "selector"], as_index=False).mean(numeric_only=True)
    rows = []
    for sel_name, g in per.groupby("selector"):
        lo, hi = charts.bootstrap_ci(g["mean_measured"].to_numpy())
        rows.append(
            {
                "selector": sel_name,
                "mean measured": g["mean_measured"].mean(),
                "ci low": lo,
                "ci high": hi,
                "top-decile hits": g["top_decile_hits"].mean(),
                "redundant pairs": g["n_redundant_pairs"].mean(),
                "mean similarity": g["mean_pairwise_similarity"].mean(),
                "QUBO objective": g["objective"].mean(),
                "seconds": g["seconds"].mean(),
            }
        )
    st.dataframe(
        pd.DataFrame(rows).sort_values("QUBO objective").round(3),
        hide_index=True,
        width="stretch",
    )
    st.caption(
        "Means over target proteins; the interval is a 95 % bootstrap over proteins. "
        "Measured values evaluate a selection and never choose it."
    )
    theme.callout(
        "caution",
        "Result: redundancy-aware selection removes near-duplicate compounds but did not find "
        "more top-decile compounds than plain top-k. Choose it to diversify a budget, not to "
        "raise the hit rate.",
    )
    st.subheader("Quality against diversity as lambda varies")
    st.altair_chart(charts.tradeoff_chart(trade), width="stretch")
    st.caption("Each point is one lambda in {0, 0.25, 0.5, 1, 2, 4}; larger lambda moves left.")
    st.subheader("Scaling with pool size (synthetic scores, real fingerprint similarity)")
    best_obj = scale.groupby(["n", "seed"])["objective"].transform("min")
    scale = scale.assign(gap=scale["objective"] - best_obj)
    a, b = st.columns(2)
    a.altair_chart(
        charts.scaling_chart(scale, "gap", "Objective gap to the best selector"),
        width="stretch",
    )
    b.altair_chart(charts.scaling_chart(scale, "seconds", "Seconds", log_y=True), width="stretch")
    theme.callout(
        "limit",
        "At larger pools single-flip annealing and simulated quantum annealing fell behind greedy "
        "search, while the exact MILP stayed fast. These results say nothing about quantum "
        "hardware or quantum advantage.",
    )


with tab_work:
    workspace()
with tab_bench:
    benchmark()
with tab_qubo:
    st.subheader("The idea in plain terms")
    st.markdown(
        "You can test only a few compounds, so you want the ones most likely to bind. But the "
        "highest-scoring compounds are often near-copies of each other, and testing five "
        "versions of the same molecule wastes the budget. Choosing the best *set*, not the best "
        "individuals, is a combinatorial problem: with 100 candidates there are about 1.7 x 10^13 "
        "ways to choose 10."
    )
    st.markdown(
        "A **QUBO** (quadratic unconstrained binary optimisation) writes that choice as one "
        "formula over yes/no variables, one per compound. Many solvers, from exact integer "
        "programming to annealing, accept that form."
    )
    st.latex(
        r"E(x)=-\sum_i a_i x_i+\lambda\sum_{i<j} w_{ij}x_ix_j+P\Big(\sum_i x_i-k\Big)^2,\quad "
        r"x_i\in\{0,1\}"
    )
    theme.key_values(
        [
            ("x_i", "1 if compound i is chosen, else 0"),
            ("a_i", "utility: predicted affinity minus kappa times uncertainty, scaled to 0 to 1"),
            ("w_ij", "redundancy of a pair: Morgan Tanimoto similarity above the threshold tau"),
            ("lambda", "how much redundancy costs; 0 recovers plain top-k"),
            ("P", "penalty that forces exactly k compounds; set to a proved-safe value"),
        ]
    )
    st.markdown(
        "Lower energy is better. The first term rewards good compounds, the second charges for "
        "choosing similar ones together, and the third enforces the budget. Details and the "
        "proof that the penalty is large enough are in `docs/QUBO.md`."
    )
    st.subheader("Which solver to trust")
    st.markdown(
        "* **Exact MILP** finds and proves the optimum for pools of this size, so it is the "
        "reference whenever it finishes.\n"
        "* **Greedy and swap search** are fast and, in the benchmark, close to optimal.\n"
        "* **Annealing** is a general heuristic; on the single-flip QUBO form it was worse than "
        "greedy at larger pools in this project.\n"
        "* **Simulated quantum annealing** imitates quantum tunnelling with a classical "
        "simulation. It runs on the CPU, is the weakest solver measured here, and says nothing "
        "about quantum computers."
    )
    theme.callout(
        "limit",
        "No quantum hardware is used anywhere in AffinityLens, and no quantum advantage is "
        "claimed. 'Quantum-inspired' means the algorithm borrows an idea, not that it is quantum.",
    )
