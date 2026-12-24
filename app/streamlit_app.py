"""AffinityLens demo: score a drug-protein pair with real checkpoints, browse real test results.

Run:  streamlit run app/streamlit_app.py
Needs the local artefacts (data/processed, runs/models, reports/final); it shows an error rather
than any placeholder when they are missing.
"""

from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import streamlit as st

from affinitylens.data.prepare import load_prepared
from affinitylens.infer import Predictor, QueryError
from affinitylens.infer.predict import drug_block, known_entities

ROOT = Path(__file__).resolve().parents[1]
RUNS, REPORTS, DATA = ROOT / "runs", ROOT / "reports" / "final", ROOT / "data"
DESIGN_TEXT = {
    "random_pair": "both the drug and the protein appear in the training data",
    "cold_drug": "the drug is new, the protein is known",
    "cold_protein": "the protein is new, the drug is known",
    "cold_both": "both are new (exploratory; the weakest evidence)",
    "scaffold": "the drug has a new scaffold",
}

st.set_page_config(page_title="AffinityLens", layout="wide")
st.title("AffinityLens")
st.caption(
    "Leakage-aware drug-target affinity benchmark on Davis and KIBA. "
    "Predictions come from saved cross-validation checkpoints; nothing is simulated."
)

registry_path = REPORTS / "registry.json"
if not registry_path.is_file() or not (RUNS / "models").is_dir():
    st.error("Missing local artefacts. Build them with the commands in README.md (Reproduce).")
    st.stop()
registry = json.loads(registry_path.read_text())


@st.cache_resource
def predictor(dataset: str) -> Predictor:
    return Predictor(registry, RUNS, dataset)


@st.cache_data
def dataset_tables(dataset: str):
    prepared = load_prepared(dataset, DATA / "processed")
    return prepared.drugs, prepared.proteins


tab_predict, tab_results, tab_about = st.tabs(["Predict", "Test results", "About and limits"])

with tab_predict:
    dataset = st.radio("Dataset the model was trained on", ["davis", "kiba"], horizontal=True)
    drugs, proteins = dataset_tables(dataset)
    known_drugs, known_seqs = known_entities(drugs, proteins)
    c1, c2 = st.columns(2)
    smiles = c1.text_input("SMILES", value=str(drugs["smiles_canonical"].iloc[0]))
    choice = c2.selectbox(
        "Protein", ["(paste a sequence below)", *proteins["protein_id"].tolist()], index=1
    )
    pasted = c2.text_area("Protein sequence (used if no protein is selected)", height=100)
    if choice != "(paste a sequence below)":
        sequence = str(proteins.loc[proteins["protein_id"] == choice, "sequence"].iloc[0])
    else:
        sequence = pasted
    if st.button("Predict", type="primary"):
        try:
            drug_known = drug_block(smiles) in known_drugs
            protein_known = "".join(sequence.split()).upper() in known_seqs
            pred = predictor(dataset).predict(
                smiles, sequence, drug_known=drug_known, protein_known=protein_known
            )
        except QueryError as exc:
            st.error(str(exc))
        else:
            unit = "pKd" if dataset == "davis" else "KIBA score"
            st.metric(f"Predicted {unit}", f"{pred.value:.2f}")
            st.write(
                f"90 % interval **[{pred.low:.2f}, {pred.high:.2f}]** (split-conformal half-width "
                f"measured on the sealed test folds; empirical coverage there was "
                f"{pred.coverage:.2f}, not a per-pair guarantee)."
            )
            st.write(
                f"Regime: **{pred.design}** ({DESIGN_TEXT[pred.design]}). Model: `{pred.row}`, "
                f"mean of 5 fold checkpoints; fold disagreement (sd) {pred.disagreement:.2f}, "
                f"which is not a calibrated uncertainty."
            )
            st.write(
                f"Test error for this regime and model: {pred.test_primary_ci[0]:.3f} "
                f"[{pred.test_primary_ci[1]:.3f}, {pred.test_primary_ci[2]:.3f}] "
                f"({'c_rmse' if dataset == 'davis' else 'RMSE'}, entity-bootstrap 95 % CI)."
            )
            if dataset == "davis" and pred.value < 5.0:
                st.info(
                    "pKd < 5.0 is the range where Davis measurements are censored (Kd > 10 µM)."
                )
            if dataset == "kiba":
                st.info(
                    "KIBA scores are a transformed index, not a Kd; the unit has no physical scale."
                )
            st.dataframe(pd.DataFrame({"fold checkpoint": range(5), "prediction": pred.members}))

with tab_results:
    for ds in ("davis", "kiba"):
        res = json.loads((REPORTS / f"{ds}_test_results.json").read_text())
        st.subheader(
            f"{ds.capitalize()}: {res['primary_metric']} on test (95 % entity-bootstrap CI)"
        )
        table = {
            row: {
                split: "{:.3f} [{:.3f}, {:.3f}]".format(*e["rows"][row]["primary_ci"])
                for split, e in res["splits"].items()
                if row in e["rows"]
            }
            for row in res["splits"]["random_pair"]["rows"]
        }
        st.dataframe(pd.DataFrame(table).T)
    st.markdown("Full tables, contrasts and coverage: `docs/FINAL_RESULTS.md`.")

with tab_about:
    st.markdown(
        """
* **Regime is chosen from the query**: known entities get the random-pair model, a new drug or
  protein gets the cold-drug or cold-protein model, and a pair of new entities the cold-both one.
  Errors grow sharply with novelty; see the Test results tab.
* **Row selection used validation only**; test results are attached for display.
* **Davis** has 68 drugs and 442 kinases; pKd below 5.0 means censored. **KIBA** is a transformed
  score whose original constant is unrecoverable, so it is continuous regression only.
* This is a research benchmark demo, not a tool for decisions about real compounds.
        """
    )
