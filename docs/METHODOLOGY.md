# Methodology commitments

These commitments come from the approved technical blueprint (v3). They are **binding for later
phases**; nothing here is implemented yet (see [STATUS.md](../STATUS.md)). Changing one requires a
new blueprint version and a note in `docs/decisions/`.

## Research question

How accurately can drug-target binding affinity be predicted, and how well does the model
generalise to previously unseen drugs and proteins?

## Honesty rules

1. Every model must actually train and load real weights.
2. Every reported number comes from an actual evaluation output and is traceable to an MLflow
   run, a git commit, a data hash and a config hash (`reports/manifest.json`, Phase 8+).
3. No result is fabricated, estimated by formula, or typed by hand into a table.
4. Every feature is labelled Implemented / Partial / Planned in STATUS.md.
5. A null result (e.g. a neural model that does not beat a strong baseline) is a valid, reportable
   outcome.

## Split invariants (Phase 2)

Overlap that is **intentional** in one split design is **forbidden** in another, so the leakage
tests are specific to each split type. `D` = must be disjoint (test fails on overlap), `O` = may
overlap (reported, not asserted).

| Split | pair | drug | drug14 (InChIKey block 1) | scaffold | protein_id | sequence | cluster |
|---|---|---|---|---|---|---|---|
| Random pair | D | O | O | O | O | O | O |
| Cold-drug | D | D | D | O (reported) | O | O | O |
| Scaffold | D | D | D | D (non-acyclic) | O | O | O |
| Cold-protein | D | O | O | O | D | D | D |
| Cold-both | D | D | D | O (reported) | D | D | D |

* **Scaffold splits must audit connectivity-level overlap.** The audit compares the first
  InChIKey block (the connectivity layer, which ignores stereochemistry) so stereochemical
  variants cannot straddle train and test. Acyclic molecules have no scaffold; each is its own
  singleton group, and the audit states that they are effectively cold-drug only.
* Cold-both: no training pair may contain a held-out drug or a held-out protein cluster.
* Validation sets obey the same table against the inner training set.
* Each checker is tested with a positive control (valid case passes) and a negative control per
  forbidden overlap (a deliberate mutation is rejected). See `tests/helpers/controls.py`.

## Davis censoring (Phase 1-3)

* Whether pKd = 5.0 is a censored ceiling is a **hypothesis to validate against the data**, not an
  assumption. In pKd space a censored value means the true pKd is **<= 5.0**.
* **Phase 2 outcome:** fully resolved. ChEMBL records every one of the 20,931 ceiling entries as a
  `>` relation and none as an exact measurement ([SPLITS.md](SPLITS.md) section 1).
* **Phase 1 outcome:** validated, with a refinement and a caveat. The primary source records
  non-binders as blank fields meaning Kd > 10 uM, so the bound is strict (**pKd < 5.0**), and the
  benchmark file cannot separate an imputed blank from a genuine 10,000 nM measurement. See
  [DATA_AUDIT.md](DATA_AUDIT.md) section 3 before reporting any censoring-aware metric.
* **c-RMSE is a custom metric defined by this project.** It is not an established literature
  metric and it is **not a complete measure of censored prediction quality**. It is reported
  alongside exact-pair metrics, all-pair binder classification at pKd >= 7, and a censor-aware
  concordance index, never alone. A bare "RMSE" is never reported for Davis; every metric carries
  its protocol name, and the legacy ceiling-as-value protocol is labelled "legacy".
* Censored points are never presented as exact measurements in tables, plots or model cards.

## Uncertainty (Phase 8)

* **Conformal prediction is not presented as having guaranteed coverage.** Split conformal's
  guarantee needs exchangeability between calibration and test scores. Shared drugs and proteins,
  and deliberately cold splits, violate it by default. Only approximate marginal coverage is
  evaluated, with entity-level bootstrap confidence intervals. Conditional coverage (per drug,
  scaffold, affinity band) is a diagnostic with no guarantee. Cold-both conformal is exploratory.

## Evaluation protocol

* Nested, per-outer-fold hyperparameter tuning; no tuning on test folds; no refit on validation.
* **Evaluation lock:** development uses validation metrics only; the outer test folds are unsealed
  once, by one pre-registered command, for every pre-specified model row. Gates for conditional
  components (ESM-2 150M, GNN) use validation evidence only.
* Inference over repeated entities uses entity-level (cluster) bootstrap, not pair-level.
  5 folds x 3 repetitions is **not** 15 independent observations.
* Cold-both is exploratory unless every pre-registered feasibility criterion passes in every cell;
  the design is never changed after seeing metrics.
* The GNN and ESM-2 150M are conditional. If they are not built, the report says "not evaluated"
  and makes no claim about them.

* **Phase 3 outcome:** Davis classical baselines are fitted per fold with hyperparameters chosen on
  the validation split only (selection metric `c_rmse`); the test folds were never passed to any
  model or metric. Three label treatments (legacy, exact-only, AFT) are reported under named
  protocols, none as "the" Davis score. See [BASELINES.md](BASELINES.md) and ADR 0007.

* **Phases 4-9 outcome:** KIBA baselines (regression only); neural models; frozen ESM-2 35M (150M not
  justified); a GNN gate that failed under ADR 0008; the sealed test evaluation under an evaluation
  lock with a crossed entity bootstrap and empirical conformal coverage; a registry that selects
  app models from validation scores only. Results: [FINAL_RESULTS.md](FINAL_RESULTS.md).
