# Discovery platform

Given a known target protein, AffinityLens proposes compounds, filters them, estimates potency,
checks whether they are already known, and returns up to ten that are varied. This document states
what each stage does, what it does not, and which targets are validated.

## Pipeline

| # | Stage | What happens | Code |
|---|---|---|---|
| 1 | Check the target | Sequence checked (20 standard amino acids, UniProt identity); MMseqs2 identity to the Davis/KIBA proteins decides whether the kinase benchmark models apply | `discovery/targets.py` |
| 2 | Load measured evidence | ChEMBL biochemical assays, exact nM values, one measurement type per target (IC50 or Ki, whichever has more records; never mixed) | `chembl.py`, `curate.py`, `evidence.py` |
| 3 | Train and validate a model | Per-target XGBoost ensemble on Morgan counts plus descriptors; scaffold-grouped 5-fold cross-validation | `targetmodel.py` |
| 4 | Generate candidates | 13 named analogue transformations of the most potent known actives, plus BRICS fragment recombination; provenance per row | `generate.py` |
| 5 | Validate and check feasibility | Standardisation, deduplication (stereo variants count once), documented rules | `chemcheck.py` |
| 6 | Predict | Potency with an ensemble spread and a cross-conformal 90 % interval | `targetmodel.py` |
| 7 | Check novelty | ChEMBL and PubChem searched for the best-scoring, mutually dissimilar candidates; local Davis/KIBA reference | `novelty.py` |
| 8 | Rank and select | Transparent score, then QUBO-formulated selection of a varied set among potentially novel candidates; never padded | `rank.py` |

## Two separate axes

**Feasibility** (is it a sensible molecule?) and **novelty** (is it already known?) are kept
apart and never merged into one score.

Feasibility rules are in `chemcheck.RULES`, each with a rationale: 8 to 70 heavy atoms; synthetic
accessibility (SA score) at most 6; no PAINS alert; allowed elements H, C, N, O, F, P, S, Cl, Br, I;
no radicals. Brenk alerts and two or more Lipinski violations are warnings that lower the score.
The thresholds are conventions, not laws. A drug-likeness score does not show a compound is safe;
an SA score does not show it can be manufactured.

Novelty classes: `known_drug`, `exact_known`, `equivalent_known` (same connectivity), `potentially_novel`
(not found in any database that was searched successfully), `insufficient_evidence` (a search
failed or only local sets were searched), and `not_checked`. "Potentially novel" is relative to the
named databases and says nothing about patents or unpublished work. Only compounds in the
shortlist pool are searched online; the rest are `not_checked` and cannot be shortlisted.

## Potency prediction and what is validated

The Davis/KIBA two-tower models are kinase-only and are **not** used for other targets (the support
gate reports the nearest benchmark protein and its identity). Each demonstration target instead
has a ligand-based model trained on its own ChEMBL data. It is labelled **validated** only if the
lower 95 % bound of the scaffold-grouped Spearman correlation is at least 0.30 and its RMSE beats
the train-mean baseline with a paired bootstrap interval excluding zero; otherwise **exploratory**.
This rule is a convention written in `targetmodel.py`.

Curation reports exclusions explicitly (non-exact relations, wrong measurement type, validity
flags, potential duplicates, assays for another target, invalid structures); missing values are
dropped, never treated as inactive. Replicates are merged by median and their disagreement is
reported. Intervals come from bootstrapping over scaffold groups.

Results (scaffold-grouped 5-fold CV; see `runs/targets/<key>/metrics.json` after training):

| Target | Source | Compounds | Measure | Spearman | RMSE (mean baseline) | Beats 5-NN | Status |
|---|---|---|---|---|---|---|---|
| SARS-CoV-2 Mpro | ChEMBL4523582 | 2,165 | IC50 | 0.75 | 0.68 (1.04) | no | validated |
| HIV-1 protease | CHEMBL243 | 2,295 | Ki | 0.79 | 0.95 (1.50) | yes | validated |
| Acetylcholinesterase | CHEMBL220 | 5,664 | IC50 | 0.71 | 0.90 (1.28) | no | validated |
| EGFR | CHEMBL203 | 10,340 | IC50 | 0.76 | 0.86 (1.31) | no | validated |

"Validated" means the model ranks held-out scaffolds of *known measured chemistry* acceptably. It does
not mean that generated compounds will be active: they are extrapolations, mostly close analogues of
known actives, and the prospective hit rate is unknown. For Mpro and AChE a simple nearest-neighbour
baseline is as good as the model, which is reported rather than hidden. Mpro data mix a few
assay formats; protease assays for papain-like protease are excluded by assay description.
Alzheimer's disease is represented by acetylcholinesterase, a symptomatic target, not a
disease-modifying one.

## Ranking and QUBO

Score = predicted potency, minus a penalty on model disagreement, minus a penalty per structural warning,
minus a penalty if the compound is unlike everything the model learned from. High potency cannot
rescue a compound that failed feasibility: those never reach ranking. Weights are configurable and
shown on the Results page. The final set is chosen by minimising a QUBO
`E(x) = -sum a_i x_i + lambda sum w_ij x_i x_j + P (sum x - k)^2`, solved exactly (MILP) by default
and compared with top-k, greedy and local-search baselines. QUBO selects; it does not generate
molecules or predict potency. The repository's "simulated quantum annealing" is a classical simulation;
no quantum hardware was used and no quantum advantage is claimed.

## Structures and 3D

* 2D drawings and 3D conformers come from RDKit. A conformer is the molecule's computed shape alone,
  **not a binding pose**. No docking has been run; docking scores, if added, must stay distinct from
  measured potency.
* The Target structure tab shows an experimental complex (6W63 Mpro, 1M17 EGFR, 1HSG HIV protease,
  4EY7 AChE) only after the PDB chain is checked against the target sequence (identity >= 90 %,
  coverage >= 70 %). It shows the crystallised ligand, not any candidate.

## Data sources and licences

UniProt (CC BY 4.0), ChEMBL (CC BY-SA 3.0), PubChem (public domain, NCBI policies), RCSB PDB (CC0).
Responses are cached under `data/external/cache` (git-ignored). Everything runs on free, open
software. Curated tables and trained models are generated locally and not committed.

## Compute

RDKit, curation, XGBoost and the exact selector run on the CPU. The CUDA device module is used by the
benchmark neural models only (see the Compute page). Jobs run one at a time.

## Limitations

* No trained generative model: candidates are rule-based analogues and fragment recombinations.
* No docking or free-energy calculation; 3D views do not claim binding.
* Novelty covers ChEMBL, PubChem and the benchmark sets only.
* Targets outside the four demonstrations need their own ChEMBL link; without enough measured
  compounds the platform stops and says which stage is missing.
* No external prospective validation for any target.
