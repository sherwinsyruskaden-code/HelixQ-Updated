"""Overview: results, trained models, data, execution device and experiment records."""

import streamlit as st

from affinitylens import device
from affinitylens.ui import charts, data, theme

theme.apply()
theme.header(
    "AffinityLens",
    "Leakage-aware drug-target binding-affinity prediction on Davis and KIBA, and QUBO-based "
    "selection of diverse, high-scoring candidates. Research software: predictions are model "
    "outputs, not measurements, and are not for decisions about real compounds.",
)

try:
    davis, kiba = data.primary_table("davis"), data.primary_table("kiba")
except data.MissingArtefactError as exc:
    theme.callout("limit", str(exc))
    st.stop()


def value(df, model, split):
    r = df[(df.model == model) & (df.split == split)].iloc[0]
    return r.estimate, r.low, r.high


st.subheader("Sealed test results")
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

left, right = st.columns([3, 2], gap="large")
with left:
    st.subheader("KIBA: models on unseen drugs")
    sub = kiba[
        (kiba.split == "cold_drug")
        & kiba.model.isin(["bias", "ridge", "xgb", "mlp", "twotower", "xgb_esm", "twotower_esm"])
    ]
    st.altair_chart(charts.model_comparison(sub, "RMSE"), width="stretch")
    st.caption("Point: pooled test RMSE. Bar: 95 % bootstrap interval. Dashed line: bias baseline.")
with right:
    st.subheader("Execution")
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

st.subheader("Trained models")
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

a, b = st.columns(2, gap="large")
with a:
    st.subheader("Datasets")
    summary = data.dataset_summary()
    if summary.empty:
        theme.callout("note", "Prepared data are not local (data/processed); counts unavailable.")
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

st.subheader("Experiment records")
rec = data.experiment_records()
if rec.empty:
    theme.callout("note", "No experiment records in reports/v2.")
else:
    st.dataframe(rec, hide_index=True, width="stretch")
    st.caption("Files that exist on disk; dates are file modification times.")

st.subheader("Where to start")
c1, c2, c3, c4 = st.columns(4)
with c1:
    theme.page_link("views/predict.py", label="Predict one drug-protein pair")
with c2:
    theme.page_link("views/candidates.py", label="Explore and compare candidates")
with c3:
    theme.page_link("views/optimisation.py", label="Select a diverse subset")
with c4:
    theme.page_link("views/results.py", label="Inspect benchmark results")
