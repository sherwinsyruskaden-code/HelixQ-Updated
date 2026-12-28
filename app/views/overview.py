"""Overview: results, trained models, data, execution device and experiment records."""

import streamlit as st
import streamlit.components.v1 as components

from affinitylens import device
from affinitylens.ui import charts, data, theme, viewer

theme.apply()
theme.header("AffinityLens", "", side=theme.device_chip())

IMATINIB = "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1"


@st.cache_data(show_spinner=False)
def hero_molecule():
    return viewer.build_molecule(IMATINIB, n_confs=4)


with st.container(key="panel_hero"):
    hl, hr = st.columns([5, 6], gap="large")
    with hl:
        st.markdown(
            '<div class="al-hero"><h1>Find the compounds worth testing next.</h1>'
            "<p>AffinityLens predicts how strongly a drug binds a protein, says how sure it is, "
            "and picks a short, varied list of candidates you can inspect in 3D.</p></div>",
            unsafe_allow_html=True,
        )
        theme.page_link("views/shortlist.py", label="Build a 3D shortlist")
        theme.page_link("views/predict.py", label="Check one molecule")
    with hr:
        mol = hero_molecule()
        if mol:
            components.html(
                viewer.scene_html(
                    [
                        {
                            "name": "Imatinib (example)",
                            "detail": "an approved kinase inhibitor",
                            **mol,
                        }
                    ],
                    height=330,
                    aria="Rotating 3D structure of imatinib, shown as an example",
                ),
                height=346,
            )

st.markdown("### What do you want to do?")
t1, t2, t3 = st.columns(3, gap="large")
tasks = [
    (
        t1,
        "Shortlist in 3D",
        "Pick a target protein and get a short, varied list of the best-looking compounds, "
        "drawn as 3D structures.",
        "views/shortlist.py",
        "Open the shortlist",
    ),
    (
        t2,
        "Check a molecule",
        "Paste a drug (SMILES) and a protein. See the predicted strength, how sure the models "
        "are, and which parts of the molecule matter.",
        "views/predict.py",
        "Check a molecule",
    ),
    (
        t3,
        "Browse candidates",
        "Rank, filter and compare a whole pool of compounds side by side.",
        "views/candidates.py",
        "Browse candidates",
    ),
]
for i, (col, title, text, page, label) in enumerate(tasks):
    with col, st.container(key=f"panel_task_{i}"):
        st.markdown(f"**{title}**")
        st.write(text)
        theme.page_link(page, label=label)
st.caption(
    "For researchers: the Optimiser lab compares solvers, Results shows every benchmark, and "
    "Methods explains the evaluation rules and limits."
)

try:
    davis, kiba = data.primary_table("davis"), data.primary_table("kiba")
except data.MissingArtefactError as exc:
    theme.callout("limit", str(exc))
    st.stop()


def value(df, model, split):
    r = df[(df.model == model) & (df.split == split)].iloc[0]
    return r.estimate, r.low, r.high


st.markdown("### How reliable is it?")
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


st.markdown("### Under the hood")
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
