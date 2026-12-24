# 0003. Dependencies are added in the phase that first needs them

* Status: accepted (Phase 0)
* Decision: Phase 0 installs only what is needed to prove the toolchain works: the numeric stack,
  RDKit, MMseqs2, MLflow, and (locally, optional) PyTorch plus PyTorch Geometric for a GPU and
  compatibility check. **Not installed yet**: transformers (Phase 6), Optuna, SHAP, Captum
  (Phase 8), Streamlit (Phase 9), FastAPI (not planned for v1).
* Why: every pin is a maintenance cost and a compatibility risk; versions chosen now would be
  stale by the time they are used. PyTorch Geometric is checked early only because the blueprint
  names it as the main install risk for a conditional phase. Nothing in Phase 0 downloads a
  dataset or pretrained weights.
* Consequence: adding a dependency means editing the relevant `.in` file, regenerating the lock,
  and noting it in the pull request or commit.
