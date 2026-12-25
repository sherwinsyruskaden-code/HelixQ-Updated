# Phase 2: entity resolution, leakage auditing and splits

Everything here is produced by `affinitylens data prepare` and locked by
`tests/leakage/test_splits_invariants.py` (synthetic, with negative controls, runs in CI) and
`tests/data/test_phase2_real.py` (real data, local). Tags: **VERIFIED** (measured/tested),
**LIMITATION** (a property of the data to carry forward).

## 1. Davis censoring gate — RESOLVED (VERIFIED)

Phase 1 left one question open: the benchmark stores non-binders as `Kd = 10,000 nM`, so an
imputed non-detection and a genuine measurement at 10,000 nM were indistinguishable.

ChEMBL document CHEMBL1908390 holds the same measurements with a **relation per value**
(`scripts/fetch_chembl_davis.sh`, 32 pages, 31,824 records = 72 × 442, all `Kd`):

| ChEMBL relation | Records | Values |
|---|---|---|
| `>` (censored) | 22,400 | **all** exactly 10,000 nM |
| `=` (exact) | 9,424 | none at 10,000 nM |

Benchmark drugs were matched to ChEMBL molecules **by their full 442-value multiset**, not by name
(PubChem CIDs vs ChEMBL ids, and differing kinase naming, would have made name matching its own
unverified assumption). All 68 matched exactly one molecule, none ambiguously. Then, per drug,
`#benchmark entries at 10,000` equals `#ChEMBL '>' records`, and no `=` record sits at 10,000, so
by counting **every one of the 20,931 ceiling entries is censored**, and none is a genuine
measurement. No protein mapping is needed for this conclusion.

Consequences adopted:

* `censored = (kd_nm == 10,000)` is **evidence-backed**, recorded in `prepare_manifest.json`.
* The bound is **strict**: ChEMBL's relation is `>`, so Kd > 10 µM, i.e. **pKd < 5.0**. pKd = 5.0
  is the *censoring point*, not an attainable measurement. 9,125 pairs (30.4 %) are exact.
* The four compounds dropped from the published 72 are identified (11-of-72 ChEMBL ids unmatched
  by structure before value-matching, 4 after). Their censoring rate is **83.1 %** against
  **69.6 %** in the retained set, so the benchmark panel is mildly *optimistic* about
  measurability: it kept the less inert compounds.
* Exact-only, censor-aware and legacy (ceiling-as-value) analyses stay separate protocols.

## 2. KIBA gate — PARTIALLY RESOLVED, with a limitation carried forward

**Verified:** the file is the DeepDTA/SimBoost *transformed* variant. Counts match the published
DeepDTA benchmark exactly (2,111 drugs, 229 targets, 118,254 pairs); higher score = stronger binding
(He et al. 2017: negate, shift); the file minimum is exactly 0.0, once, as the construction requires.

**Not recoverable:** the shift constant and the raw range. The literature says 3.0 ↔ 12.1, which
forces `raw ∈ [-2.1, 15.1]` if the transform is `max(raw) − raw`, but the raw scores
(Tang et al. 2014 supplement) are not obtainable here, and the observed maximum 17.2 cannot be
reconciled with the published constants without them. Distribution shape is **not** used to infer
the transform.

**Decision:** KIBA is evaluated as **continuous regression only**. No binarisation threshold is
applied anywhere; 12.1 is not used.

## 3. Entity resolution (VERIFIED)

| | Davis | KIBA |
|---|---|---|
| Protein identifiers → distinct sequences | 442 → 379 | 229 → 229 |
| → MMseqs2 clusters (id 0.4, cov 0.8, mmseqs 20.ae60e) | **221** | **127** |
| Drug identifiers → connectivity blocks | 68 → 68 | 2,111 → 2,068 |
| Distinct Murcko scaffolds | **68** | 1,201 |
| Acyclic molecules (singleton scaffold groups) | 0 | 10 |
| Connectivity groups holding stereoisomers | 0 | 0 |

Grouping keys: drugs by InChIKey connectivity block, proteins by MMseqs2 cluster (identical
sequences are always in one cluster). Original identifiers and all observations are preserved.

**A leak found and fixed:** isomeric Murcko scaffold SMILES differ between enantiomers whose
stereocentre lies in the ring system (confirmed on real RDKit output), though their connectivity
block is identical, so a scaffold split could place them on opposite sides. Scaffolds are now written
stereo-free; `test_stereoisomers_share_a_scaffold_group` is the regression test.

## 4. Splits (VERIFIED)

Five designs × 5 outer folds, each fold `train / val / test`, validation carved from the outer
training set **with the same grouping key**. Seeded, deterministic (the real splits re-generate
byte-identically), and audited against the v3 invariant table on both `train↔test` and `train↔val`
before reaching disk. Mean test fold size (pairs):

| Split | Davis | KIBA | Discarded |
|---|---|---|---|
| random_pair | ~6,000 | ~23,600 | 0 |
| cold_drug | ~6,000 | ~23,650 | 0 |
| scaffold | ~6,000 | ~23,650 | 0 |
| cold_protein | ~6,000 | ~23,650 | 0 |
| cold_both | **~1,200** | **~4,700** | **16,415 / 62,324 (55 % / 53 %)** |

## 5. Limitations carried forward (LIMITATION)

1. **On Davis the scaffold split is the same design as cold-drug**: all 68 drugs have distinct
   scaffolds, so both designs hold out whole drugs (fold sizes match exactly). The two use
   different grouping keys and therefore different random fold assignments (verified: per-fold
   test-set overlap is only 7-29 %). On Davis, scaffold and cold-drug use different fold
   partitions of the same 68 drugs. Their fold assignments differ, but they are not independent
   evidence about generalisation to unseen drugs. Scaffold generalisation is not separately measurable there; it is
   reported only for KIBA.
2. **Cold-both leaves small test cells** (~1,200 Davis pairs, ~13 drugs × ~44 clusters) and discards
   over half the pairs. It stays exploratory, as the methodology states.
3. **Identical-feature entities carry conflicting labels** (Phase 1: 44.6 % of affected Davis
   cells, up to 4.75 pKd), which bounds achievable accuracy for sequence-only models.
4. **Protein clusters at 0.4 identity are a modelling choice**, not ground truth. Other thresholds
   would change cold-protein difficulty; no sensitivity analysis is claimed.
