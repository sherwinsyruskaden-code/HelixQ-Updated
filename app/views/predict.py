"""Prediction workspace: one drug against one protein with the registry-selected ensemble."""

import json

import pandas as pd
import streamlit as st

from affinitylens.data.prepare import load_prepared
from affinitylens.infer import Predictor, QueryError
from affinitylens.infer.predict import clean_inputs, drug_block, known_entities
from affinitylens.ui import charts, chem, data, theme

theme.apply()
theme.header(
    "Predict",
    "Score one drug against one protein with saved cross-validation checkpoints. The regime "
    "(known or new drug and protein) decides which model answers.",
)

ready, why = data.artefacts_ready()
if not ready:
    theme.callout("limit", why)
    st.stop()

REGIME_TEXT = {
    "random_pair": "both entities appear in the training data (interpolation)",
    "cold_drug": "the drug is new, the protein is known",
    "cold_protein": "the protein is new, the drug is known",
    "cold_both": "both are new (exploratory, weakest evidence)",
}


@st.cache_resource
def predictor(dataset: str) -> Predictor:
    return Predictor(data.registry(), data.RUNS, dataset)


@st.cache_data
def tables(dataset: str):
    prepared = load_prepared(dataset, data.DATA / "processed")
    return prepared.drugs, prepared.proteins


dataset = st.radio(
    "Trained on", ["davis", "kiba"], horizontal=True, format_func=str.capitalize,
    help="Davis: dissociation constants (pKd). KIBA: a transformed bioactivity index.",
)  # fmt: skip
drugs, proteins = tables(dataset)
known_drugs, known_seqs = known_entities(drugs, proteins)
unit = "pKd" if dataset == "davis" else "KIBA score"

col_d, col_p = st.columns(2, gap="large")
with col_d:
    st.subheader("Drug")
    smiles = st.text_area(
        "SMILES", value=str(drugs["smiles_canonical"].iloc[0]), height=90,
        help="Up to 400 characters. Parsed with RDKit.",
    )  # fmt: skip
    mol_info, mol_err = None, None
    try:
        mol_info = chem.describe_molecule(smiles)
    except QueryError as exc:
        mol_err = str(exc)
    if mol_err:
        theme.callout("limit", mol_err)
    else:
        st.markdown(
            f'<img alt="2D structure of the query molecule" style="width:100%;max-height:230px" '
            f'src="{chem.svg_data_uri(chem.depiction_svg(smiles))}">',
            unsafe_allow_html=True,
        )
        theme.key_values(list(mol_info.items()))
with col_p:
    st.subheader("Protein")
    choice = st.selectbox(
        "Protein from the dataset", ["(use the pasted sequence)", *proteins["protein_id"].tolist()],
        index=1,
    )  # fmt: skip
    pasted = st.text_area("Or paste a sequence", height=90, help="Single-letter amino-acid codes.")
    if choice != "(use the pasted sequence)":
        sequence = str(proteins.loc[proteins["protein_id"] == choice, "sequence"].iloc[0])
    else:
        sequence = pasted
    try:
        theme.key_values(list(chem.describe_protein(sequence).items()))
    except QueryError as exc:
        theme.callout("caution", f"{exc}. Select a protein or paste a sequence.")

run = st.button("Run prediction", type="primary", disabled=mol_err is not None)
if run:
    try:
        clean_smiles, clean_seq = clean_inputs(smiles, sequence)
        drug_known = drug_block(clean_smiles) in known_drugs
        protein_known = clean_seq in known_seqs
        with st.spinner("Scoring with five fold checkpoints..."):
            pred = predictor(dataset).predict(
                clean_smiles, clean_seq, drug_known=drug_known, protein_known=protein_known
            )
    except QueryError as exc:
        theme.callout("limit", str(exc))
        st.stop()
    except data.MissingArtefactError as exc:
        theme.callout("limit", str(exc))
        st.stop()

    st.subheader("Result")
    m1, m2, m3 = st.columns(3)
    m1.metric(f"Predicted {unit}", f"{pred.value:.2f}")
    m2.metric("90 % interval", f"{pred.low:.2f} to {pred.high:.2f}")
    m3.metric("Fold disagreement (sd)", f"{pred.disagreement:.2f}")
    st.altair_chart(charts.interval_chart(pred.value, pred.low, pred.high, unit),
                    use_container_width=True)  # fmt: skip
    theme.callout(
        "note",
        f"Regime: {pred.design}. {REGIME_TEXT[pred.design].capitalize()}. Model: {pred.row}, "
        f"mean of 5 fold checkpoints.",
    )
    theme.callout(
        "caution",
        f"The interval is a split-conformal half-width averaged over the sealed test folds for "
        f"this regime (empirical coverage there {pred.coverage:.2f}); it is not a per-pair "
        f"guarantee. Fold disagreement is a spread, not a calibrated uncertainty.",
    )
    metric = "c_rmse" if dataset == "davis" else "RMSE"
    st.markdown(
        f"Sealed test error of this model in this regime: **{pred.test_primary_ci[0]:.3f}** "
        f"({metric}; 95 % interval {pred.test_primary_ci[1]:.3f} to {pred.test_primary_ci[2]:.3f})."
    )
    if dataset == "davis" and pred.value < 5.0:
        theme.callout("note", "pKd below 5.0 is the censored range of Davis (Kd above 10 uM).")
    if dataset == "kiba":
        theme.callout("note", "KIBA scores are a transformed index with no physical unit.")
    if not drug_known:
        theme.callout("note", "This molecule is not in the training data (new connectivity block).")
    st.subheader("Most similar molecules in the training data")
    near = chem.nearest_drugs(clean_smiles, drugs)
    if choice != "(use the pasted sequence)":
        meas = pd.read_parquet(
            data.DATA / "processed" / dataset / "interactions.parquet",
            columns=["drug_id", "protein_id", "pkd" if dataset == "davis" else "kiba_score"],
        )
        meas = meas[meas.protein_id == choice].drop(columns="protein_id")
        near = near.merge(meas, on="drug_id", how="left")
    st.dataframe(near.round(3), hide_index=True, use_container_width=True)
    theme.callout(
        "note",
        "Similarity is a Morgan-fingerprint Tanimoto score between structures. It says nothing "
        "about whether two molecules share a binding mode; measured values are experimental data "
        "for the selected protein where they exist.",
    )
    members = pd.DataFrame({"fold checkpoint": range(5), f"prediction ({unit})": pred.members})
    st.dataframe(members, hide_index=True, use_container_width=True)
    report = {
        "dataset": dataset, "smiles": clean_smiles, "sequence_length": len(clean_seq),
        "regime": pred.design, "model": pred.row, "predicted": pred.value, "unit": unit,
        "interval_90": [pred.low, pred.high], "fold_members": pred.members,
        "test_error": pred.test_primary_ci, "disclaimer": "model prediction, not a measurement",
    }  # fmt: skip
    st.download_button("Download result (JSON)", json.dumps(report, indent=2),
                       file_name="affinitylens_prediction.json",
                       mime="application/json")  # fmt: skip
