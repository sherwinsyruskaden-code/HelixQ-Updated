"""Technical overview: benchmark headline numbers, trained models, compute device and records."""

import json

import pandas as pd
import streamlit as st

from affinitylens import device
from affinitylens.discovery import targetmodel
from affinitylens.ui import charts, data, theme

theme.apply()
theme.header(
    "Compute and models",
    "Technical detail behind the predictions: the Davis and KIBA benchmark models, the GPU, the "
    "datasets and the experiment records. None of this is needed to run a discovery.",
    side=theme.device_chip(),
)

st.markdown("### Compute device")
pref = st.radio(
    "Device for the benchmark neural models and ESM-2",
    device.CHOICES,
    index=device.CHOICES.index(device.get_default()),
    horizontal=True,
    key="device_pref",
    help="auto uses CUDA when it works. RDKit, HiGHS, the annealers and the per-target XGBoost "
    "discovery models always run on the CPU.",
)
device.set_default(pref)
_rep = device.resolve()
st.markdown(
    f"**{'GPU acceleration active' if _rep.accelerated else 'Running on CPU'}.** "
    f"{_rep.gpu_name or 'no CUDA device'}; "
    + (
        f"{_rep.vram_free_mib:,} of {_rep.vram_total_mib:,} MiB free. "
        if _rep.vram_total_mib
        else ""
    )
    + _rep.note
)

st.markdown("### Discovery models (one per target)")
_rows = []
for _p in sorted(targetmodel.RUNS.glob("*/metrics.json")):
    _m = json.loads(_p.read_text())
    if "spearman" in _m:
        _rows.append(
            {
                "target": _p.parent.name,
                "measured compounds": _m["n_compounds"],
                "scaffold-CV Spearman": round(_m["spearman"], 2),
                "95% interval": f"{_m['spearman_ci'][0]:.2f} to {_m['spearman_ci'][1]:.2f}",
                "RMSE": round(_m["rmse"], 2),
                "train-mean RMSE": round(_m["rmse_train_mean_baseline"], 2),
                "1-NN RMSE": round(_m["rmse_nearest_neighbour_baseline"], 2),
                "beats 1-NN": "yes" if _m["beats_nearest_neighbour"] else "no",
                "status": _m["status"],
            }
        )
if _rows:
    st.dataframe(pd.DataFrame(_rows), hide_index=True, width="stretch")
    st.caption(
        "Each model is XGBoost on Morgan fingerprints, trained on ChEMBL biochemical results for "
        "one target and validated on scaffold-grouped folds. It runs on the CPU."
    )
else:
    theme.callout(
        "note", "No discovery models are trained yet. Run scripts/train_target_models.py."
    )

try:
    davis, kiba = data.primary_table("davis"), data.primary_table("kiba")
except data.MissingArtefactError as exc:
    theme.callout("limit", str(exc))
    st.stop()


def value(df, model, split):
    r = df[(df.model == model) & (df.split == split)].iloc[0]
    return r.estimate, r.low, r.high


st.markdown("### How the benchmark models perform")
st.caption("Two-tower against the entity-bias baseline; 95 % crossed entity-bootstrap intervals.")
cards = [
    ("Davis c_rmse, known pairs", davis, "random_pair"),
    ("Davis c_rmse, unseen drugs", davis, "cold_drug"),
    ("KIBA RMSE, known pairs", kiba, "random_pair"),
    ("KIBA RMSE, unseen drugs", kiba, "cold_drug"),
]
for col, (label, df, split) in zip(st.columns(4), cards, strict=True):
    est, lo, hi = value(df, "twotower", split)
    base, _, _ = value(df, "bias", split)
    with col:
        theme.stat(label, f"{est:.3f}", f"[{lo:.3f}, {hi:.3f}]. Bias baseline {base:.3f}.")
st.markdown(
    "Lower is better. On unseen drugs most of the advantage over the bias baseline disappears; "
    "the Results page shows every model, split and interval."
)


tab_models, tab_compute, tab_data, tab_rec = st.tabs(
    ["Models", "Compute", "Data and optimiser", "Experiment records"]
)
with tab_models:
    st.markdown("KIBA: models on unseen drugs")
    sub = kiba[
        (kiba.split == "cold_drug")
        & kiba.model.isin(["bias", "ridge", "xgb", "mlp", "twotower", "xgb_esm", "twotower_esm"])
    ]
    st.altair_chart(charts.model_comparison(sub, "RMSE"), width="stretch")
    st.caption("Point: pooled test RMSE. Bar: 95 % bootstrap interval. Dashed line: bias baseline.")
    st.markdown("**Trained models**")
    try:
        inv = data.model_inventory()
        st.dataframe(
            inv.assign(**{"test error": inv["test error"].round(3)}),
            hide_index=True,
            width="stretch",
        )
        st.caption(
            "The registry picks one row per dataset and regime from validation scores only; test "
            "errors are attached for display. Each entry is the mean of five fold checkpoints."
        )
    except data.MissingArtefactError as exc:
        theme.callout("limit", str(exc))

with tab_compute:
    st.markdown("**Execution**")
    rep = device.resolve()
    tel = device.gpu_telemetry()
    pairs = [
        ("Device in use", rep.resolved.upper() + (" (fell back)" if rep.fell_back else "")),
        ("GPU", rep.gpu_name or "none detected"),
        ("PyTorch / CUDA", f"{rep.torch_version} / {rep.cuda_runtime}"),
    ]
    if rep.vram_total_mib:
        pairs.append(("VRAM free", f"{rep.vram_free_mib:,} of {rep.vram_total_mib:,} MiB"))
    if tel and tel["temperature_c"] is not None:
        pairs.append(("GPU temperature", f"{tel['temperature_c']:.0f} C (now)"))
    theme.key_values(pairs)
    bench = data.device_benchmark()
    if bench:
        rows = [
            (name.replace("_", " "), f"{r['speedup_cuda_over_cpu']:.1f}x")
            for name, r in bench["results"].items()
            if isinstance(r.get("cuda"), dict)
        ]
        st.markdown("**Measured CUDA speedup over CPU** (`reports/v2/device_benchmark.json`)")
        theme.key_values(rows)
    else:
        theme.callout("note", "No device benchmark recorded: run scripts/benchmark_device.py.")
    theme.callout(
        "note",
        "RDKit, HiGHS and the annealers run on the CPU. A GPU being available is not the same "
        "as it being used: only neural models and ESM-2 use it.",
    )

with tab_data:
    a, b = st.columns(2, gap="large")
    with a:
        st.subheader("Datasets")
        summary = data.dataset_summary()
        if summary.empty:
            theme.callout(
                "note", "Prepared data are not local (data/processed); counts unavailable."
            )
        else:
            st.dataframe(summary.round({"coverage": 3}), hide_index=True, width="stretch")
        theme.callout(
            "caution",
            "Unmeasured pairs are unknown, not negative. Davis and KIBA labels are different "
            "quantities and are never merged.",
        )
    with b:
        st.subheader("Candidate optimisation")
        try:
            import json

            meta = json.loads((data.V2 / "qubo_meta.json").read_text())
            theme.key_values(
                [
                    ("Benchmark", f"{meta['n_proteins']} target proteins per dataset"),
                    ("Pool size", f"up to {meta['pool_cap']} compounds"),
                    (
                        "Fixed settings",
                        f"lambda {meta['lam']}, tau {meta['tau']}, kappa {meta['kappa']}",
                    ),
                ]
            )
            st.markdown(
                "Redundancy-aware selection removes near-duplicate compounds but did **not** find "
                "more top compounds than plain top-k in the retrospective benchmark."
            )
            theme.page_link("views/optimisation.py", label="Open the optimiser")
        except FileNotFoundError:
            theme.callout("note", "No optimiser benchmark recorded: run scripts/benchmark_qubo.py.")

with tab_rec:
    rec = data.experiment_records()
    if rec.empty:
        theme.callout("note", "No experiment records in reports/v2.")
    else:
        st.dataframe(rec, hide_index=True, width="stretch")
        st.caption("Files that exist on disk; dates are file modification times.")
