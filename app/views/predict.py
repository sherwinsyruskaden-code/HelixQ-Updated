"""Prediction workspace: one drug against one protein with the registry-selected ensemble."""

import json
import time
from datetime import UTC, datetime

import numpy as np
import pandas as pd
import streamlit as st
import streamlit.components.v1 as components

from affinitylens import device
from affinitylens.data.prepare import load_prepared
from affinitylens.explain import attribution
from affinitylens.infer import Predictor, QueryError
from affinitylens.infer.predict import clean_inputs, drug_block, known_entities
from affinitylens.ui import charts, chem, data, theme, viewer

theme.apply()


@st.cache_data(show_spinner=False)
def conformers(smiles: str):
    return viewer.build_molecule(smiles, n_confs=5)


theme.header(
    "Check a molecule",
    "Score one drug against one protein with the Davis/KIBA kinase models (saved cross-validation "
    "checkpoints). These models were trained on kinases only. Whether the drug and protein were "
    "seen in training decides which model answers.",
    side=theme.device_chip(),
)

ready, why = data.artefacts_ready()
if not ready:
    theme.callout("limit", why)
    st.stop()

REGIME_TEXT = {
    "random_pair": "Both entities appear in the training data (interpolation).",
    "cold_drug": "The drug is new; the protein is known.",
    "cold_protein": "The protein is new; the drug is known.",
    "cold_both": "Both are new (exploratory, weakest evidence).",
}
EXAMPLES = {
    "First drug in the dataset": None,
    "Imatinib": "Cc1ccc(NC(=O)c2ccc(CN3CCN(C)CC3)cc2)cc1Nc1nccc(-c2cccnc2)n1",
    "Gefitinib": "COc1cc2ncnc(Nc3ccc(F)c(Cl)c3)c2cc1OCCCN1CCOCC1",
    "Aspirin (not a kinase inhibitor)": "CC(=O)Oc1ccccc1C(=O)O",
}


@st.cache_resource
def predictor(dataset: str, dev: str) -> Predictor:
    """One resident predictor per (dataset, device); checkpoints load onto that device."""
    return Predictor(data.registry(), data.RUNS, dataset)


@st.cache_data
def tables(dataset: str):
    prepared = load_prepared(dataset, data.DATA / "processed")
    return prepared.drugs, prepared.proteins


dataset = st.radio(
    "Trained on",
    ["davis", "kiba"],
    horizontal=True,
    format_func=str.capitalize,
    help="Davis: dissociation constants (pKd). KIBA: a transformed bioactivity index.",
)
drugs, proteins = tables(dataset)
known_drugs, known_seqs = known_entities(drugs, proteins)
unit = "pKd" if dataset == "davis" else "KIBA score"
rep = device.resolve()


def load_example() -> None:
    smi = EXAMPLES[st.session_state["example"]]
    st.session_state["smiles_in"] = smi if smi else str(drugs["smiles_canonical"].iloc[0])


if "smiles_in" not in st.session_state:
    st.session_state["smiles_in"] = str(drugs["smiles_canonical"].iloc[0])

col_d, col_p = st.columns(2, gap="large")
with col_d:
    st.subheader("Drug")
    st.selectbox(
        "Example molecule",
        list(EXAMPLES),
        key="example",
        on_change=load_example,
        help="Fills the SMILES box. Edit it freely.",
    )
    smiles = st.text_area(
        "SMILES",
        key="smiles_in",
        height=90,
        help="Up to 400 characters, parsed with RDKit. Aromatic lowercase and ring digits are fine.",
    )
    mol_info, mol_err = None, None
    try:
        mol_info = chem.describe_molecule(smiles)
    except QueryError as exc:
        mol_err = str(exc)
    if mol_err:
        theme.callout("limit", f"{mol_err} Check brackets, ring-closure digits and atom symbols.")
    else:
        st.markdown(
            f'<div class="al-mol"><img alt="2D structure of the query molecule" '
            f'style="max-height:230px;object-fit:contain" '
            f'src="{chem.svg_data_uri(chem.depiction_svg(smiles))}"></div>',
            unsafe_allow_html=True,
        )
        theme.key_values(list(mol_info.items()))
with col_p:
    st.subheader("Protein")
    choice = st.selectbox(
        "Protein from the dataset",
        ["(use the pasted sequence)", *proteins["protein_id"].tolist()],
        index=1,
    )
    pasted = st.text_area(
        "Or paste a sequence", height=90, help="Single-letter amino-acid codes, 20 to 5,000 long."
    )
    sequence = (
        str(proteins.loc[proteins["protein_id"] == choice, "sequence"].iloc[0])
        if choice != "(use the pasted sequence)"
        else pasted
    )
    protein_ok = True
    try:
        theme.key_values(list(chem.describe_protein(sequence).items()))
    except QueryError as exc:
        protein_ok = False
        theme.callout("caution", f"{exc} Select a protein or paste a sequence.")

with st.expander("Model and execution"):
    theme.key_values(
        [
            ("Model", "Chosen per regime from validation scores only (not selectable)"),
            ("Ensemble", "Mean of five fold checkpoints; the spread is shown as disagreement"),
            (
                "Device",
                f"{rep.resolved.upper()}"
                + (" (CUDA requested but unavailable)" if rep.fell_back else ""),
            ),
            ("Change device", "Compute device selector in the sidebar"),
        ]
    )

run = st.button("Run prediction", type="primary", disabled=mol_err is not None or not protein_ok)

if run:
    try:
        clean_smiles, clean_seq = clean_inputs(smiles, sequence)
        drug_known = drug_block(clean_smiles) in known_drugs
        protein_known = clean_seq in known_seqs
        t0 = time.perf_counter()
        with st.status("Running prediction", expanded=True) as status:
            st.write("Inputs parsed.")
            st.write(f"Loading the checkpoint ensemble on {rep.resolved.upper()}.")
            pred = predictor(dataset, rep.resolved).predict(
                clean_smiles, clean_seq, drug_known=drug_known, protein_known=protein_known
            )
            elapsed = time.perf_counter() - t0
            st.write(f"Scored with {len(pred.members)} checkpoints in {elapsed:.2f} s.")
            status.update(label=f"Prediction complete ({elapsed:.2f} s)", state="complete")
    except (QueryError, data.MissingArtefactError) as exc:
        theme.callout("limit", str(exc))
        st.stop()
    st.session_state["result"] = {
        "dataset": dataset,
        "pred": pred,
        "smiles": clean_smiles,
        "sequence": clean_seq,
        "protein": choice,
        "drug_known": drug_known,
        "protein_known": protein_known,
        "elapsed": elapsed,
        "device": rep.resolved,
        "explain": None,
    }

res = st.session_state.get("result")
if not res or res["dataset"] != dataset:
    if not run:
        theme.callout(
            "note",
            "Choose a molecule and a protein, then select Run prediction. Nothing is scored "
            "until you do.",
        )
    st.stop()

pred = res["pred"]
st.subheader("Result")
theme.readout(
    pred.value,
    pred.low,
    pred.high,
    label=f"Predicted {unit}",
    unit=unit,
    members=pred.members,
    marker=(5.0, "Davis censoring limit (pKd 5.0)") if dataset == "davis" else None,
    scale=(4.0, 10.0) if dataset == "davis" else (8.0, 14.0),
    footer=[
        ("90 % interval", f"{pred.low:.2f} to {pred.high:.2f}"),
        ("checkpoint sd", f"{pred.disagreement:.2f}"),
        ("regime", pred.design),
        ("model", pred.row),
        ("device", res["device"].upper()),
        ("time", f"{res['elapsed']:.2f} s"),
    ],
)
metric = "c_rmse" if dataset == "davis" else "RMSE"
c1, c2, c3 = st.columns(3)
with c1:
    theme.stat("Regime", pred.design.replace("_", " "), REGIME_TEXT[pred.design])
with c2:
    theme.stat(
        f"Sealed test {metric}",
        f"{pred.test_primary_ci[0]:.3f}",
        f"95 % interval {pred.test_primary_ci[1]:.3f} to {pred.test_primary_ci[2]:.3f}",
    )
with c3:
    theme.stat("Interval coverage on test folds", f"{pred.coverage:.2f}", "empirical, nominal 0.90")

if not res["drug_known"]:
    theme.callout("note", "This molecule is not in the training data (new connectivity block).")
if dataset == "davis" and pred.value < 5.0:
    theme.callout("note", "pKd below 5.0 is the censored range of Davis (Kd above 10 uM).")
if dataset == "kiba":
    theme.callout("note", "KIBA scores are a transformed index with no physical unit.")
theme.callout(
    "caution",
    "The interval is a split-conformal half-width averaged over the sealed test folds for this "
    "regime, so it is an empirical average and not a per-pair guarantee. Checkpoint disagreement "
    "is a spread, not a calibrated probability.",
)

tab_unc, tab_3d, tab_exp, tab_sim, tab_rep = st.tabs(
    ["Uncertainty", "3D shape", "Explanation", "Similar compounds", "Report"]
)

with tab_3d:
    shape = conformers(res["smiles"])
    if shape is None:
        theme.callout("note", "A 3D shape could not be computed for this molecule.")
    else:
        components.html(
            viewer.scene_html(
                [
                    {
                        "name": "Query molecule",
                        "detail": f"predicted {pred.value:.2f} {unit}",
                        **shape,
                    }
                ],
                height=460,
                aria="3D structure of the query molecule",
            ),
            height=476,
        )
        st.caption(viewer.NOTE)

with tab_unc:
    members = pd.DataFrame(
        {"checkpoint": range(5), f"prediction ({unit})": np.round(pred.members, 3)}
    )
    st.dataframe(members, hide_index=True, width="stretch")
    st.markdown(
        "The five checkpoints were trained on different folds, so their disagreement reflects "
        "training-data and initialisation variation. Whether disagreement tracks actual error is "
        "tested in the Results page (uncertainty study)."
    )

with tab_exp:
    theme.callout(
        "caution",
        "Occlusion attributions describe how this saved model reacts when part of the input is "
        "removed. They do not show a binding mode, a binding site, causality or biology, and "
        "have not been validated experimentally. Effects are not additive.",
    )
    do = st.button(
        "Compute explanation", help="Re-scores the pair with parts of the input removed."
    )
    if do:
        with st.status("Computing occlusion attributions", expanded=True) as status:
            info, dvec, pvec, score_f, score_s = predictor(dataset, res["device"]).scorers(
                res["smiles"],
                res["sequence"],
                drug_known=res["drug_known"],
                protein_known=res["protein_known"],
            )
            st.write("Removing each fingerprint bit in turn.")
            effects = attribution.bit_occlusion(score_f, dvec, pvec, res["smiles"])
            st.write("Deleting overlapping sequence segments.")
            window = 15 if len(res["sequence"]) < 600 else 25
            cap = 120 if res["device"] == "cuda" or not info["uses_esm"] else 30
            per, base, plan = attribution.residue_occlusion(
                score_s, res["sequence"], window=window, max_windows=cap
            )
            status.update(label="Explanation complete", state="complete")
        res["explain"] = {"effects": effects, "per": per, "base": base, "plan": plan}
    ex = res.get("explain")
    if ex is None:
        st.markdown("Select **Compute explanation** to attribute this prediction.")
    else:
        w = attribution.atom_weights(res["smiles"], ex["effects"])
        left, right = st.columns(2, gap="large")
        with left:
            st.markdown("**Molecule: fingerprint-bit occlusion**")
            st.markdown(
                f'<div class="al-mol"><img alt="Molecule shaded by attribution" '
                f'src="{chem.svg_data_uri(chem.attribution_svg(res["smiles"], w))}"></div>',
                unsafe_allow_html=True,
            )
            st.caption(
                "Teal atoms belong to substructures whose removal lowers the predicted value; "
                "amber atoms, to substructures whose removal raises it."
            )
        with right:
            top = sorted(ex["effects"], key=lambda e: -abs(e.delta))[:12]
            frame = pd.DataFrame(
                {
                    "label": [f"bit {e.bit} (x{e.count:.0f})" for e in top],
                    "delta": [e.delta for e in top],
                    "count": [e.count for e in top],
                }
            )
            st.markdown("**Largest single-substructure effects**")
            biggest = max(abs(e.delta) for e in ex["effects"])
            st.caption(
                "Teal: removal lowers the prediction. Amber: removal raises it. The largest "
                f"single effect is {biggest:.3f} {unit}, against a prediction of {pred.value:.2f}."
            )
            st.altair_chart(charts.bit_effects_chart(frame), width="stretch")
        st.markdown("**Protein: segment deletion**")
        st.altair_chart(charts.residue_profile(ex["per"], ex["plan"]), width="stretch")
        st.caption(
            f"Teal: deleting the segment lowers the prediction; amber: raises it. "
            f"{len(ex['plan'])} overlapping segments deleted one at a time; each residue shows "
            "the mean effect of the segments covering it. This is a statistical association "
            "between sequence content and the model output."
        )
        theme.callout(
            "note",
            "Descriptor features (molecular weight, polarity, etc.) are not attributed here; "
            "only the Morgan fingerprint block is.",
        )

with tab_sim:
    near = chem.nearest_drugs(res["smiles"], drugs)
    if res["protein"] != "(use the pasted sequence)":
        meas = pd.read_parquet(
            data.DATA / "processed" / dataset / "interactions.parquet",
            columns=["drug_id", "protein_id", "pkd" if dataset == "davis" else "kiba_score"],
        )
        meas = meas[meas.protein_id == res["protein"]].drop(columns="protein_id")
        near = near.merge(meas, on="drug_id", how="left")
        near = near.rename(columns={"pkd": "measured pKd", "kiba_score": "measured KIBA"})
    st.dataframe(near.round(3), hide_index=True, width="stretch")
    theme.callout(
        "note",
        "Similarity is a Morgan-fingerprint Tanimoto score between structures. It says nothing "
        "about a shared binding mode. Measured values are experiments for the selected protein "
        "where they exist; a missing value means unmeasured, not inactive.",
    )

with tab_rep:
    report = {
        "generated": datetime.now(UTC).isoformat(timespec="seconds"),
        "dataset": dataset,
        "smiles": res["smiles"],
        "protein": res["protein"],
        "sequence_length": len(res["sequence"]),
        "regime": pred.design,
        "model": pred.row,
        "device": res["device"],
        "predicted": pred.value,
        "unit": unit,
        "interval_90": [pred.low, pred.high],
        "checkpoint_members": pred.members,
        "checkpoint_sd": pred.disagreement,
        "test_error": pred.test_primary_ci,
        "interval_empirical_coverage": pred.coverage,
        "disclaimer": "model prediction, not a measurement",
    }
    md = (
        f"# AffinityLens prediction report\n\n"
        f"* Generated: {report['generated']}\n* Dataset: {dataset}\n"
        f"* SMILES: `{res['smiles']}`\n* Protein: {res['protein']} "
        f"({len(res['sequence'])} residues)\n* Regime: {pred.design}; model `{pred.row}`; "
        f"device {res['device']}\n\n"
        f"## Result\n\nPredicted {unit}: **{pred.value:.2f}**\n\n"
        f"90 % split-conformal interval: {pred.low:.2f} to {pred.high:.2f} "
        f"(empirical coverage on test folds {pred.coverage:.2f})\n\n"
        f"Checkpoint disagreement (sd): {pred.disagreement:.2f}\n\n"
        f"Sealed test {metric} for this regime: {pred.test_primary_ci[0]:.3f} "
        f"(95 % interval {pred.test_primary_ci[1]:.3f} to {pred.test_primary_ci[2]:.3f})\n\n"
        f"## Limitations\n\n* This is a model prediction, not a measurement.\n"
        f"* The interval is an empirical average over test folds, not a per-pair guarantee.\n"
        f"* Disagreement is a spread, not a calibrated probability.\n"
        f"* No experimental validation is implied.\n"
    )
    d1, d2 = st.columns(2)
    d1.download_button(
        "Download report (Markdown)", md, "affinitylens_prediction.md", "text/markdown"
    )
    d2.download_button(
        "Download data (JSON)",
        json.dumps(report, indent=2),
        "affinitylens_prediction.json",
        "application/json",
    )
    st.code(md, language="markdown")
