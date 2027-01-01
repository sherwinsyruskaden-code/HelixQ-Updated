"""Results: sealed-test comparisons, cold-start generalisation, seeds, calibration, uncertainty."""

import json

import pandas as pd
import streamlit as st

from affinitylens.ui import charts, data, theme

theme.apply()
theme.header(
    "Results",
    "Sealed test evaluation of every pre-specified model on five evaluation designs. Intervals "
    "resample drug groups and protein groups; seed variation is reported separately.",
)

c1, c2 = st.columns([1, 2])
dataset = c1.radio("Dataset", ["davis", "kiba"], horizontal=True, format_func=str.capitalize)
split = c2.radio("Evaluation design", data.SPLITS, horizontal=True, index=1)
metric = "c_rmse" if dataset == "davis" else "RMSE"
unit = "pKd" if dataset == "davis" else "KIBA score"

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
if dataset == "kiba":
    theme.callout(
        "note", "KIBA is evaluated as regression only; its transformation is not recoverable."
    )

sub = prim[prim.split == split]
tab_m, tab_g, tab_s, tab_c, tab_u = st.tabs(
    ["Models", "Cold-start", "Seeds", "Calibration", "Uncertainty study"]
)

with tab_m:
    st.subheader(f"{metric} by model, {split}")
    st.altair_chart(charts.model_comparison(sub, metric), width="stretch")
    st.caption(
        "Lower is better. Bars: 95 % crossed entity-bootstrap interval. Dashed line: "
        "additive-bias baseline (drug and protein averages only)."
    )
    st.subheader("Paired contrasts")
    cs = contrasts[contrasts.split == split].copy()
    cs["verdict"] = cs.excludes_zero.map(
        {True: "interval excludes 0", False: "interval includes 0"}
    )
    st.dataframe(
        cs[["contrast", "difference", "low", "high", "verdict"]].round(3),
        hide_index=True,
        width="stretch",
    )
    st.caption(
        "RMSE difference A minus B on identical resampled weights; negative favours A. "
        "'Interaction signal' compares a model with the additive-bias baseline."
    )
    st.subheader("Predictions against measurements")
    models = sorted(sub.model.unique())
    model = st.selectbox(
        "Model", models, index=models.index("twotower") if "twotower" in models else 0
    )
    try:
        frame = data.oof_predictions(dataset, model, split)
        st.altair_chart(charts.parity_chart(frame, unit), width="stretch")
        st.caption(
            f"{len(frame):,} held-out pairs (a random 3,000 are drawn). Dashed line: "
            "perfect agreement. Predictions regress toward the mean at the extremes."
        )
    except data.MissingArtefactError as exc:
        theme.callout("limit", str(exc))

with tab_g:
    st.subheader("Where models succeed and fail")
    st.markdown(
        "Known pairs let a model lean on the drug and protein averages. Each step towards unseen "
        "entities removes that crutch, so the error rises and the gap to the bias baseline "
        "narrows or closes."
    )
    options = sorted(prim.model.unique())
    default = [m for m in ("bias", "xgb", "twotower") if m in options]
    chosen = st.multiselect("Models", options, default=default, key="gen_models")
    if chosen:
        st.altair_chart(charts.generalisation_chart(prim, chosen, metric), width="stretch")
        st.caption(
            "Point: pooled test error. Bar: 95 % bootstrap interval. Where a model's bar "
            "overlaps the bias baseline's, no interaction signal is established."
        )
    theme.callout(
        "limit",
        "Random-pair performance does not establish generalisation to new drugs or proteins. "
        "Davis scaffold and cold-drug are not independent evidence.",
    )

with tab_s:
    st.subheader("Training-seed replication of the two-tower")
    path = data.V2 / f"seed_study_{dataset}.json"
    if not path.is_file():
        theme.callout("note", "Run scripts/seed_study.py to produce this study.")
    else:
        seeds = json.loads(path.read_text())
        rows = []
        for sp, e in seeds["splits"].items():
            rows.append(
                {
                    "design": sp,
                    "seed mean": e["mean"],
                    "sd across seeds": e["sd_across_seeds"],
                    "min": e["min"],
                    "max": e["max"],
                    "bias baseline": e["bias"],
                    "seeds beating bias (of 5)": e["seeds_excluding_zero_vs_bias"],
                    "5-seed ensemble": e["seed_ensemble"][0],
                }
            )
        st.dataframe(pd.DataFrame(rows).round(3), hide_index=True, width="stretch")
        st.caption(
            f"{metric} on the sealed test folds. 'Beating bias' means the paired crossed-"
            "bootstrap interval for (two-tower minus bias) excludes zero in the favourable "
            "direction."
        )
        weak = [r["design"] for r in rows if r["seeds beating bias (of 5)"] < 5]
        if weak:
            theme.callout(
                "caution",
                "Not a consistent advantage over the bias baseline in: " + ", ".join(weak) + ".",
            )

with tab_c:
    st.subheader("90 % split-conformal interval coverage")
    models_c = sorted(cov.model.unique())
    model_c = st.selectbox(
        "Model",
        models_c,
        index=models_c.index("twotower") if "twotower" in models_c else 0,
        key="cov_model",
    )
    cm = cov[cov.model == model_c]
    st.altair_chart(charts.coverage_chart(cm), width="stretch")
    lo, hi = cm.coverage.min(), cm.coverage.max()
    st.caption(
        f"Each dot is one fold of the selected model across designs; dashed line: nominal "
        f"0.90. Per-fold coverage ranges from {lo:.2f} to {hi:.2f}."
    )
    piv = cm.pivot_table(index="split", columns="fold", values="coverage").round(3)
    st.markdown("**Per-fold coverage**")
    st.dataframe(piv, width="stretch")
    theme.callout(
        "caution",
        "Coverage is empirical and marginal, calibrated on validation groups. "
        "It is not guaranteed for a new pair, and it varies across folds.",
    )

with tab_u:
    st.subheader("Does ensemble disagreement track real error?")
    path = data.V2 / "uncertainty_study.json"
    if not path.is_file():
        theme.callout("note", "Run scripts/uncertainty_study.py to produce this study.")
    else:
        study = json.loads(path.read_text())[dataset]
        rows = [
            {
                "design": sp,
                "pairs": e["n_pairs"],
                "rank correlation": e["spearman"][0],
                "95 % low": e["spearman"][1],
                "95 % high": e["spearman"][2],
                "RMSE, lowest half": e["rmse_lowest_half"],
                "RMSE, highest half": e["rmse_highest_half"],
            }
            for sp, e in study["splits"].items()
        ]
        st.dataframe(pd.DataFrame(rows).round(3), hide_index=True, width="stretch")
        st.caption(
            "Spearman correlation between the sd of five seeds' predictions and the absolute "
            "error of their mean; crossed drug-group by protein-group bootstrap interval. "
            "Uncensored pairs only."
        )
        st.altair_chart(
            charts.decile_chart(pd.DataFrame(study["splits"][split]["deciles"])),
            width="stretch",
        )
        st.caption(f"RMSE by disagreement decile for {split}.")
        mc_path = data.V2 / "mc_dropout_study.json"
        if mc_path.is_file():
            mc = json.loads(mc_path.read_text())[dataset]
            st.markdown("**Monte-Carlo dropout from a single checkpoint set**")
            mc_rows = [
                {
                    "design": sp,
                    "MC-dropout correlation": e["mc_spearman"][0],
                    "95 % low": e["mc_spearman"][1],
                    "95 % high": e["mc_spearman"][2],
                    "five-seed correlation": e["five_seed_spearman"][0],
                    "RMSE deterministic": e["rmse_deterministic"],
                    "RMSE dropout mean": e["rmse_mc_mean"],
                }
                for sp, e in mc["splits"].items()
            ]
            st.dataframe(pd.DataFrame(mc_rows).round(3), hide_index=True, width="stretch")
            st.caption(
                f"{mc['n_samples']} dropout samples per pair from the seed-0 checkpoints; no "
                "retraining. Dropout gives about the same ranking of error as five trained seeds "
                "at a fraction of the cost, and does not change accuracy."
            )
        if dataset == "davis":
            theme.callout(
                "limit",
                "On Davis the correlation is close to zero in every design, so "
                "seed disagreement is not a useful per-pair uncertainty here.",
            )
        else:
            theme.callout(
                "note",
                "On KIBA disagreement is a moderately informative ranking of "
                "per-pair error, weaker as entities become new. It is still not a "
                "calibrated probability.",
            )
