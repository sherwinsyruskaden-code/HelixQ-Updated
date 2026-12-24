# 0007. Classical baselines, validation-only selection, three Davis label treatments

* Status: accepted (Phase 3)
* Decision:
  * **Model selection uses validation splits only.** Each (row, split, fold) fits every grid point on
    the fold's train split and keeps the best on its validation split. Davis selects on `c_rmse`
    (censoring-aware); KIBA on RMSE. No Phase 3 code receives a test index.
  * **Rows form a ladder**: global mean → additive drug+protein bias → ridge → XGBoost on the same
    features (Morgan counts, RDKit descriptors, AAC+DPC protein composition). A model that cannot
    beat the bias row has learned entity propensity, not interaction.
  * **Davis has three label treatments, never merged**: `plain` (ceiling treated as exact pKd 5.0,
    the legacy protocol), `exact_only` (censored pairs removed), and `aft` (XGBoost
    survival:aft; a censored pair enters as Kd in (10 000 nM, ∞)). Their validation scores use the
    same named protocols, so the treatments are comparable and none is called "the" Davis result.
  * **Single seed (0) over 5 folds.** Folds share data and a seed is not an independent replicate;
    summaries are descriptive. Uncertainty comes from the entity-level bootstrap in Phase 8.
  * Results and models are written per (row, split, fold) with a config digest, so reruns resume.
* Why: Phase 2 showed ~70 % of Davis pairs are censored; a single RMSE over legacy labels would
  hide that. The bias ladder keeps cold splits honest: unseen entities get zero bias.
* Alternatives rejected: tuning on outer folds (leaks), reporting bare "RMSE" for Davis, treating
  fold means as independent observations, one all-purpose XGBoost row.
* Consequences: the AFT row assumes log-normal error with a fixed scale grid {1, 2}, a modelling
  assumption not verified against Davis noise; Davis ridge has no AFT analogue.
