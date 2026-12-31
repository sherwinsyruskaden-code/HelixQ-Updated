# Discovery engine: architecture, support rules, evidence and limits

This document describes the discovery path as it is implemented on the branch
`feature/scientific-engine-upgrade`. Each claim is labelled:

* **Implemented**: the code exists and is used by the application.
* **Tested**: an automated test exercises it (test names in brackets).
* **Evaluated**: measured on held-out data, with the result in this repository.
* **Proposed**: not built.

## 1. Architecture

```
protein sequence ──► identify (resolve.py) ──► target support (support.py)
                                                   │ validated / unvalidated / insufficient_data /
                                                   │ no_model / unresolved
                                                   ▼
measured ChEMBL data ──► per-target XGBoost ensemble (targetmodel.py) ── scaffold-grouped validation
                                                   │
known actives ──► analogue edits + BRICS (generate.py) ──► dedupe ──► feasibility (chemcheck.py)
                                                   │
                      predict (pred, spread, interval, domain) ──► score (rank.score)
                                                   │
          staged novelty check (novelty.py) ──► potentially novel pool
                                                   │
                           QUBO shortlist (rank.select → optimize/) ──► results, exports
```

* **The protein sequence only identifies the target.** It selects which trained model to use. It
  is not an input to the affinity model. The model reads the chemical structure only (Morgan count
  fingerprint plus nine RDKit descriptors). Nothing in the discovery path is sequence-aware.
* **The Davis/KIBA ESM-2 two-tower models are a separate research system.** They are used by the
  Streamlit prediction page and reported under "Davis and KIBA research benchmarks". They do not
  produce discovery shortlists, and their metrics are never combined with the discovery metrics.
* **Prediction, ranking and selection are three operations.** `targetmodel.predict` estimates a
  value; `rank.score` turns it into a score (`pred - kappa*spread - 0.2*warnings - 0.5*out_of_domain`);
  `rank.select` chooses a varied subset with the QUBO. The QUBO neither predicts nor generates.

## 2. Target support (implemented, tested)

`discovery/support.py` decides the tier from the target's own recorded data and validation. It reads
files only; it does not train or contact a service.

| Tier | Meaning |
|---|---|
| `validated` | identity confirmed, at least 150 curated compounds of one assay type, at least 30 scaffold groups, model trained on the current data, scaffold-grouped validation passed the pre-set rule |
| `unvalidated` | data may suffice but the model is untrained, stale or did not meet the rule: predictions are exploratory |
| `insufficient_data` | fewer than 150 curated compounds |
| `no_model` | no ChEMBL target (no measured data source) is linked to this protein |
| `unresolved` | the protein could not be identified |

The validation rule (`targetmodel.cross_validate`): lower 95 % bound of the out-of-fold Spearman
correlation at least 0.30, and RMSE better than the train-mean baseline with a paired bootstrap
interval excluding zero. Replicate disagreement above 25 % of replicated compounds is shown as a
caution and does not change the tier: for EGFR, 40 % of replicated compounds disagree by more than
one log unit (the assays mix conditions), which is a real limit on accuracy, while the held-out
validation passed. This threshold was a display choice, made visible instead of used to demote a
model that passed its held-out test.

The earlier Davis/KIBA kinase-panel similarity is still computed and stored, but it decides
nothing. A target is never labelled validated because a sequence was accepted. [`test_support.py`]

## 3. Novelty (implemented, tested; live smoke test optional)

* Every candidate has one status: `known_drug`, `exact_known`, `equivalent_known`,
  `potentially_novel`, `insufficient_evidence` or `not_checked`.
* References: the Davis/KIBA compounds, the target's own measured compounds (local, exact and
  connectivity), then ChEMBL and PubChem. ChEMBL exact matches are looked up in batches of 25.
* Staged coverage: candidates are sent in score order, diverse first, in batches of 60 until 80
  are confirmed potentially novel, 240 have been sent, or 20 minutes have passed. The rest are
  `not_checked`. They are never treated as novel and cannot enter the shortlist.
* Reliability: all responses are cached on disk; requests have timeouts and retries with backoff;
  HTTP 429/503 honour `Retry-After`; a service that fails four times in a row is skipped for the
  rest of the run and the affected candidates are `insufficient_evidence`.
* Evidence: each candidate keeps the databases searched, what each returned (id and link), and
  any error. The stage summary reports checked, not checked, eligible and failures per service.
* "Potentially novel" means not found in the databases listed. It says nothing about patents,
  the wider literature or unpublished work. [`test_novelty_staged.py`, `test_discovery.py`,
  `test_pipeline_e2e.py`; live: `AFFINITYLENS_LIVE=1 pytest tests/unit/test_novelty_live.py`, passed once]

## 4. Uncertainty (evaluated)

Production reports the mean of five XGBoost members, the spread between members, and a 90 %
interval from cross-conformal residuals. The evaluation in `scripts/evaluate_discovery_uncertainty.py`
(`reports/v3/uncertainty_discovery.md`) used nested scaffold-grouped validation on the four demo
targets (3 members per ensemble to keep it affordable) and a rule written before the run.

Pooled over the four targets (equal weight):

| variant | coverage | width | in domain | out of domain | adopted |
|---|---|---|---|---|---|
| seedA (previous: one width) | 0.909 | 2.85 | 0.916 | 0.676 | baseline |
| seedB (width scaled by spread) | 0.895 | 3.73 | 0.897 | 0.854 | no (31 % wider) |
| seedC (separate in/out-of-domain widths) | 0.908 | 2.81 | 0.909 | 0.760 | **yes** |
| bootA / bootB / bootC (bootstrap members) | 0.913 / 0.890 / 0.911 | 2.92 / 3.73 / 2.89 | | | no |

Findings: overall coverage was close to the nominal 90 % for the previous method; its weakness is
compounds unlike the training set (about 68 % covered). Domain-aware widths improved that to about
76 % at no cost in width, but out-of-domain compounds are still under-covered, and they are only
1 to 7 % of held-out compounds, so that figure is itself uncertain. Bootstrap members raised the
correlation between spread and error slightly (about 0.14 to 0.17) but made predictions slightly
worse and did not improve coverage. The spread between members tracks the real error only weakly
(Spearman 0.12 to 0.23), so it is a warning sign, not a calibrated uncertainty.
`scripts/refresh_conformal.py` re-ran the same validation on the saved models and wrote the new
widths without retraining the members.

## 5. QUBO (implemented, tested, evaluated)

The objective is unchanged: `E(x) = -Σ aᵢxᵢ + λ Σ wᵢⱼ xᵢxⱼ + P(Σxᵢ - k)²`, where `aᵢ` is the
min-max scaled score, `wᵢⱼ = max(0, S - τ)/(1 - τ)` with Tanimoto similarity `S`, and `P` is the
proved-safe cardinality penalty. All solvers remain (exact enumeration, exact k-subsets, MILP,
simulated annealing, swap annealing, simulated quantum annealing, greedy, MMR, swap local search,
top-k, random). The application runs the configured solver (MILP by default) next to top-k, MMR and
swap local search and stores all four results.

What the κ slider does: it multiplies the spread in `rank.score`, so it changes which candidates
look good before the optimiser starts. It does not touch the similarity penalty (`rank.select`
passes κ = 0 to the QUBO because the spread is already in the score). The interface now says so.

What the pipeline passes in, checked by `test_pipeline_e2e.py`: real model predictions and spread,
the warning and domain penalties, a Tanimoto matrix over the potentially novel pool, the configured
solver; and it returns exactly `k` candidates when the pool holds at least `k`.

Recorded runs (QUBO/MILP against plain top-k on the same pool):

| target | pool | mean predicted, QUBO | mean predicted, top-k | mean similarity, QUBO | mean similarity, top-k | near-duplicate pairs, QUBO | near-duplicate pairs, top-k |
|---|---|---|---|---|---|---|---|
| Alzheimer's (AChE) | 53 | 9.71 | 10.00 | 0.24 | 0.30 | 8 | 16 |
| Cancer (EGFR) | 51 | 9.01 | 9.18 | 0.21 | 0.27 | 4 | 13 |
| COVID-19 (Mpro) | 50 | 8.24 | 8.38 | 0.16 | 0.22 | 4 | 11 |
| HIV (protease) | 57 | 10.29 | 10.37 | 0.25 | 0.41 | 3 | 19 |
| CDK2 | 39 | 8.22 | 8.26 | 0.21 | 0.27 | 4 | 9 |

The QUBO selection is more varied and slightly lower in predicted potency every time. Its
demonstrated benefit is less redundancy, not higher potency, and the interface says that.
[`test_rank_select.py`: a series of near-identical top scorers is skipped by the QUBO and taken
whole by top-k; with λ = 0 the selection equals the top scores.]

## 6. Integration tests (tested)

`tests/integration/test_pipeline_e2e.py` runs `pipeline.run` on a deterministic synthetic fixture
target, with recorded stand-ins for ChEMBL and PubChem, and checks the stage order, generation and
provenance, validation and rejections, feasibility, predictions and interval fields, novelty
statuses and evidence, the QUBO selection and its comparison, persistence, and three failure
cases (all services down, no data, too little data). Normal runs need no network. The fixture
checks wiring, not scientific accuracy.

## 7. Application changes (implemented, tested)

* Exports: downloads of the saved shortlist come from `GET /api/runs/{name}/export.csv|json`
  with prediction, interval, spread, domain, score, novelty with evidence, feasibility, warnings,
  selection and the optimisation record. Selections made in the optimiser are written in the
  browser in the same columns.
* Jobs are stored in `runs/app/jobs.sqlite`. A page reload reconnects to a running search; a
  search can be cancelled and stops at its next progress report (the current step finishes first);
  a search left running by a stopped server is shown as interrupted. One search at a time is
  still enforced. [`test_jobstore.py`]
* The progress display only shows stages the server has reported.

## 7b. Product-completion additions (implemented, tested)

* **Model provenance.** Every trained model stores a `provenance` record in its metadata: the
  SHA-256 of the sorted `inchikey:pact` training table, target, seed, compound count, feature
  definition (Morgan counts, radius 2, 2048 bits, nine RDKit descriptors), XGBoost parameters,
  ensemble size, validation protocol (scaffold-grouped 5-fold, 3-member folds, 1000-sample
  bootstrap), versions of Python, RDKit, XGBoost and scikit-learn, the code commit and a
  timestamp. A model is retrained when the hash of the current curated data differs, not only when
  the count differs. Checkpoints trained before this existed received the record through
  `scripts/refresh_conformal.py` (`recorded_after_training: true`); no model was retrained.
  Cross-validation and same-seed predictions are tested for determinism. [`test_targetmodel_repro.py`]
* **Reliability on every prediction.** Candidate pages and the Predict page show whether the
  molecule is inside the model's known chemistry, the interval half-width, and the closest
  measured compound (structure, measured value, similarity) from the training data. The text says
  the 90 % figure is a long-run average, not a guarantee for one molecule. The Predict page shows
  the target's support tier when it is not `validated`.
* **Novelty coverage and retry.** The results page reports how many candidates were searched,
  found, already known, failed and never sent. `POST /api/runs/{name}/recheck-novelty` re-asks
  failed lookups (`retry`) or additionally searches more unsearched candidates (`more`, at most
  120 per call, 150 s budget), re-runs the shortlist optimiser on the enlarged pool and rewrites
  the run files. A lookup that fails again stays `insufficient_evidence`. [`test_pipeline_e2e.py`]
* **Generation review.** `scripts/review_generation.py` compares the two generators on a run.
  Analogue transforms give most candidates and a low mean pairwise similarity inside the family
  (0.17 to 0.29); BRICS recombinants are more scaffold-diverse per candidate (up to 884 distinct
  scaffolds from 1,480) but are further from the measured chemistry, so the score penalty kept
  them out of the novelty search: 0 to 11 BRICS candidates were ever searched per run and none
  reached a shortlist. The search order now reserves 20 % for BRICS candidates
  (`brics_share`). They are still ranked on the same score, so they enter a shortlist only if
  they score well. [`test_discovery.py`]
* **QUBO checks.** Selection is reproducible for every solver with a fixed seed, uses real
  Morgan-fingerprint Tanimoto similarity, and returns exactly the requested size. [`test_rank_select.py`]
* **API hardening.** Target keys, run names, identification ids and solver names are pattern
  checked; shortlist size and weights are range checked; SMILES and sequence length are capped;
  the identification store holds at most 200 entries; the first page load no longer waits for the
  cache (it is built in a background thread at start-up). A test fails if the front end calls an
  `/api/...` path that is not a route.
* **Methods page.** A plain-language section, "How to read a result", explains generation,
  fingerprints, RDKit, what the model predicts, units, uncertainty, the optimiser, what the
  novelty check can and cannot show, and why predicted activity is not a drug.

## 8. Verification on this branch

* Automated: 469 tests passed, 2 skipped (the optional live novelty check and one existing
  parametrised placeholder), 0 failed. The count was 418 passed and 1 skipped before this work.
* Live check of the external services, run once with `AFFINITYLENS_LIVE=1`: passed.
* Real end-to-end run through the API on HIV-1 protease (model already trained and validated):
  finished in 7.6 minutes. Staged novelty checked 119 of 6,130 candidates (the rest `not_checked`):
  98 potentially novel, 4 exact matches, 17 `insufficient_evidence` because PubChem answered HTTP 500
  for large structures. The QUBO pool grew from 57 (previous 60-compound check) to 98 and the
  optimiser selected 10 (MILP, proved optimal; 1 near-duplicate pair against 19 for top-k).
* A first attempt of that run took over 20 minutes because each rejected PubChem request was
  retried with backoff; the connectivity request is now tried once, a structure-specific rejection
  no longer counts toward disabling the service, and the time budget applies inside a batch.
* Restart recovery: a search left running by a stopped server was shown as `interrupted` after
  the restart. Reload recovery: the Discover page reconnected to the running search.
* Found by the tests: a race between a cancel request and the worker's final save could leave an
  old "running" state in the store. Saves are now serialised.

* Demo runs refreshed after the interval, provenance and search-order changes (one at a time, no
  retraining): COVID-19 Mpro, EGFR and acetylcholinesterase now match the HIV run. Each searched
  119 to 120 candidates (6 to 10 lookups failed and can be retried from the results page). With
  the 20 % BRICS share, 24 BRICS candidates per run were searched and all were not found in the
  databases, yet none entered a shortlist: they are mostly outside the model's known chemistry
  and the ranking penalises that. The shortlists remain analogue-derived; this is reported rather
  than tuned away.

## 9. Limitations

* The affinity model predicts from structure only, per target, on public ChEMBL data. It cannot
  tell what a protein does and it ignores the sequence.
* Generated candidates are close relatives of known actives; predictions are mostly interpolation
  and say nothing about efficacy, selectivity, toxicity or pharmacokinetics.
* Conformers are computed shapes, not observed or docked binding poses.
* The synthetic accessibility score estimates how common a structure's fragments are; it is not a
  route.
* Novelty is relative to the databases searched, at the time they were searched.
* BRICS recombinants rarely rank high because they are further from measured chemistry.
* Out-of-domain intervals under-cover (about 76 %).
* Predictions and intervals are clipped to pActivity 0 to 13 and flagged when clipped.
* Only about 2 % of generated candidates are sent to the databases in a run; the shortlist is
  chosen from those, so a better candidate among the unchecked ones can be missed.
* The uncertainty evaluation used 3-member ensembles; production uses 5.
* EGFR measurements mix assay conditions (40 % of replicated compounds disagree by more than a
  log unit).
* Custom targets need a ChEMBL target with enough exact IC50/Ki/Kd data. The first run downloads and
  trains (BACE1: 8 minutes for data, 32 in total). Live BLAST similarity search was unreliable
  (queued over 7 minutes), so identification of sequences with no identical UniProt entry is only
  tested with recorded replies.

## 10. Next steps (proposed)

* Evaluate a protein-aware model for kinases against the per-target models before any combination.
* Check novelty for the whole pool in the background and save the results for reuse.
* Per-compound uncertainty that tracks error better than the spread between members.

## 11. Custom protein support (implemented, tested)

Paste or upload one protein sequence and the app works out what it is, finds its measured data,
trains a model for it and runs the usual search. Full flow and rules: [CUSTOM_PROTEINS.md](CUSTOM_PROTEINS.md).
