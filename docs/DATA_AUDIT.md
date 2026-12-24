# Phase 1 data audit: Davis and KIBA

Every number below was produced by `affinitylens data audit` on the verified raw files
(`data/MANIFEST.json` pins the bytes) and is locked by the tests in
`tests/data/test_real_datasets.py`. Nothing here was copied from a paper or estimated.

Claims are tagged throughout:

* **VERIFIED** — measured from the downloaded files, or quoted from the primary source.
* **SUPPORTED** — an inference the evidence strongly favours, stated as an inference.
* **UNRESOLVED** — a question this data cannot answer, with what would answer it.

## 1. Dimensions and completeness (VERIFIED)

| | Davis | KIBA |
|---|---|---|
| Drugs | 68 | 2,111 |
| Proteins | 442 | 229 |
| Possible pairs | 30,056 | 483,419 |
| Observed pairs | 30,056 | 118,254 |
| Unmeasured pairs | 0 | 365,165 |
| Matrix density | 100 % | 24.46 % |
| Duplicate pair rows | 0 | 0 |
| Null labels | 0 | 0 |

Davis is a complete matrix; KIBA is sparse and its unmeasured pairs are **omitted, never imputed**.
Treating an unmeasured KIBA pair as a negative would invent 365,165 labels, so the loader drops them
and reports the count instead.

## 2. Label scales (VERIFIED)

**Davis** stores Kd in nanomolar. pKd is derived as `-log10(Kd / 1e9)`, the definition used by
Davis et al. (2011).

| Statistic | Kd (nM) | pKd |
|---|---|---|
| Minimum | 0.016 | 5.0 |
| Maximum | 10,000 | 10.7959 |
| Distinct values | 456 | 456 |
| Mean / SD | — | 5.4515 / 0.8947 |

**KIBA** stores a KIBA score: minimum 0.0, maximum 17.200179498, 2,884 distinct values,
mean 11.7199, SD 0.8369, quartiles p25 11.2000 / p50 11.5000 / p75 11.9239.

> **Update (Phase 2):** the two open items in section 3 are now resolved by ChEMBL per-measurement
> relations: all 20,931 ceiling entries are censored (none genuine) and the 4 dropped compounds are
> identified. See [SPLITS.md](SPLITS.md) section 1. The text below records the Phase 1 position.

## 3. Davis censoring investigation

### What the primary source says (VERIFIED)

The supplementary dataset of Davis et al. (2011), *Comprehensive analysis of kinase inhibitor
selectivity*, Nat Biotechnol 29(11):1046–1051, [doi:10.1038/nbt.1990](https://doi.org/10.1038/nbt.1990),
is described as binding results for 72 inhibitors against 442 kinase assays in which **blank
fields** mark combinations "tested, but for which binding was weak (Kd > 10 uM), or not detected in
a 10 uM primary screen".

So in the original, non-binding is an **absence of a value**, not the number 10,000.

### What the benchmark file contains (VERIFIED)

| Observation | Value |
|---|---|
| Pairs at exactly Kd = 10,000 nM | 20,931 of 30,056 (**69.64 %**) |
| Pairs above 10,000 nM | 0 |
| Pairs in (9,000, 10,000) nM | 81 |
| Ratio, ceiling count to decade below | **258 : 1** |
| Pairs with pKd < 5.0 | 0 |
| Pairs with pKd exactly 5.0 | 20,931 |

The reported grid in that region is coarse — the only distinct values in [9,000, 10,000) are
9,000, 9,100, … 9,900 — so the assay did report values adjacent to the limit. Against those 81
neighbours, a point mass of 20,931 at exactly the maximum is a discontinuity of more than two
orders of magnitude.

### Conclusion (SUPPORTED)

**pKd = 5.0 in this file is predominantly a right-censoring code, not a measurement.** It marks
pairs the original study left blank, meaning Kd > 10 µM or no detectable binding in a 10 µM
screen. Two independent lines of evidence agree: the primary source states that such pairs are
blank, and no measurement process produces 70 % of its mass on a single value that also happens to
be the reporting limit, with nothing beyond it.

Note the direction this implies, which **refines** the commitment in
[METHODOLOGY.md](METHODOLOGY.md): the original wording for a blank is Kd *strictly greater* than
10 µM, i.e. true **pKd < 5.0**, not ≤ 5.0. The practical consequence for censoring-aware metrics is
unchanged, but the inequality should be stated as strict.

### What remains open (UNRESOLVED)

1. **This file cannot separate an imputed blank from a genuine 10,000 nM measurement.** Both are
   stored as `10000`. A real measurement of exactly 10,000 nM is not "> 10 µM" and so would have
   been reportable. The count of such genuine measurements is unknown; it is bounded above by
   20,931 and is very probably small, but "very probably small" is not a number.
2. **The benchmark carries 68 of the original 72 inhibitors.** 30,056 = 68 × 442, whereas the study
   covers 72 × 442 = 31,824. Four compounds were removed upstream and the DeepDTA repository
   documents no reason. The selection criterion is unknown, so the benchmark is a **subset of
   unknown bias** with respect to the published panel.

Either question is answerable from a source that preserves the blank/measured distinction and the
full 72 compounds: the Nature supplementary table itself, or ChEMBL document
[CHEMBL1908390](https://www.ebi.ac.uk/chembl/explore/document/CHEMBL1908390), which indexes 31,824
Kd activities from this paper and is distributed under CC BY-SA 3.0. **Resolving item 1 is a
prerequisite for reporting any censoring-aware metric as more than a protocol-named convention**,
because c-RMSE's treatment of the censored set depends on that set being correctly identified.

## 4. KIBA score direction and transformation

### Direction, established from the file (VERIFIED)

| Evidence | Value | Reading |
|---|---|---|
| Minimum | exactly **0.0**, in exactly 1 cell | the scale was shifted so its floor is 0 |
| Maximum | 17.200179498, in exactly 1 cell | — |
| Observations ≤ 3.0 | **7** of 118,254 | incompatible with "≤ 3.0 means binder" |
| Observations ≥ 12.1 | 24,828 (**21.00 %**) | consistent with a binder fraction |

**In this file, a higher KIBA score means stronger binding.** The untransformed convention of
Tang et al. (2014) — lower is stronger, binders at ≤ 3.0 — would place just 7 binders in the whole
dataset, which is not a credible reading. The exact 0.0 minimum occurring exactly once is the
fingerprint of the He et al. (2017) construction: negate every score, then translate so the
minimum becomes zero.

A further check: the `Y` pickle shipped alongside is **value-identical** to the text matrix
(0 mismatching cells over all 483,419, NaN patterns included). The upstream README mentions a raw
and a transformed version, but this source directory contains only one distinct KIBA matrix, and
it is the transformed one.

### The 12.1 threshold (UNRESOLVED — do not treat as equivalent to 3.0)

The literature cites 12.1 as the transformed counterpart of Tang's 3.0. **That equivalence cannot
be verified from these files, and the arithmetic it requires is worth stating.** If the transform
is `transformed = C - raw`, then asserting `12.1 ↔ 3.0` fixes `C = 15.1`, which in turn forces the
original scores to span

    raw ∈ [15.1 - 17.200179, 15.1] = [-2.100179, 15.1]

— that is, it requires **negative raw KIBA scores**. Whether Tang et al.'s scores take negative
values is not established here, and the shift constant is not recoverable from the transformed
matrix alone.

Consequently: `kiba_score ≥ 12.1` is recorded in this project as **a convention inherited from the
benchmark literature, not a verified re-expression of Tang's 3.0**. It is not used as a
classification threshold anywhere in the codebase. Settling the mapping requires the original
Tang et al. (2014) supplementary scores.

## 5. Identifier mapping and conflicting measurements

This is the finding with the largest consequences for Phase 2.

### Davis: 442 protein identifiers, 379 distinct sequences (VERIFIED)

| | Value |
|---|---|
| Protein identifiers | 442 |
| Distinct sequences | 379 |
| Sequences shared by more than one identifier | 18 |
| Identifiers inside such a group | 81 |
| Largest group | **15** (the `ABL1` series) |

The identifiers annotate mutation and phosphorylation state — `ABL1(T315I)`, `ABL1(T315I)p`,
`EGFR(L858R)`, `CDK4-cyclinD1` — but **the supplied sequences do not encode them.** All 15 members
of the ABL1 group carry one identical sequence. The same holds for 12 EGFR entries, 7 FLT3 entries,
`BRAF`/`BRAF(V600E)`, and `CDK4-cyclinD1`/`CDK4-cyclinD3`, where the difference is a complex
partner rather than a residue.

Their labels disagree (VERIFIED): across the 1,224 cells where two identifiers sharing a sequence
were measured against the same drug, **546 (44.6 %) disagree**, with a maximum difference of
**4.75 pKd units** and a mean of 1.12 among the disagreeing cells.

Two consequences, both binding on later phases:

1. **Leakage hazard.** A cold-protein split keyed on `protein_id` would put `ABL1(T315I)` in test
   while `ABL1` sits in training with a byte-identical sequence. That is not a cold protein. The
   `sequence` and `cluster` disjointness columns in the METHODOLOGY split table are what make this
   detectable, and Phase 2 must group by sequence, not identifier.
2. **An irreducible error floor.** Any model whose protein representation is a function of sequence
   alone — k-mers, frozen ESM-2 — receives identical input for these 81 identifiers and cannot
   reproduce a 4.75-unit spread. This bounds achievable accuracy and must be quoted when reporting
   it, not discovered afterwards.

### KIBA: 2,111 drug identifiers, 2,068 distinct canonical SMILES (VERIFIED)

32 groups of ChEMBL identifiers share a canonical SMILES, covering 75 identifiers, the largest
group holding 8. Of the 473 cells where such identifiers meet the same protein, **288 (60.9 %)
disagree**, with a maximum difference of 2.78 KIBA units.

KIBA's 229 protein sequences are all distinct, and Davis's 68 drug structures are all distinct.

### Nothing was merged (VERIFIED)

No duplicate group is collapsed, and no conflicting measurement is averaged, anywhere in the Phase 1
code. `affinitylens.data.audit.measurement_conflicts` quantifies the disagreement; the decision of
what to do about it belongs to Phase 2 and must be made explicitly. Deduplication by canonical
SMILES would also be premature: these are stereochemical and salt-form variants whose isomeric
SMILES differ, and that distinction is preserved in the `smiles_isomeric` column.

## 6. Thresholds

No classification threshold is applied by any Phase 1 code path. For reference only, the Davis
convention of pKd ≥ 7 selects 2,502 of 30,056 pairs (8.32 %), and KIBA ≥ 12.1 selects 24,828 of
118,254 (21.00 %). Both are counts, not endorsements; the KIBA cut in particular carries the
unresolved mapping in section 4.

## 7. Feasibility for Phase 2

Ready: both datasets load deterministically, dimensions and digests are pinned, identifiers are
preserved verbatim, and the entity-grouping hazards are measured rather than suspected.

Must be resolved before or during Phase 2:

1. **Protein grouping for Davis must be by sequence, then by MMseqs2 cluster — never by
   `protein_id`.** Otherwise cold-protein and cold-both splits leak by construction.
2. **A documented policy for the 81 Davis identifiers and 75 KIBA identifiers that share a
   feature**, covering both split assignment (the whole group moves together) and the error floor
   they impose.
3. **The Davis censoring ambiguity in section 3**, before any censoring-aware metric is reported.
4. **Scaffold-split preparation**, which per METHODOLOGY must audit connectivity-level overlap via
   the first InChIKey block; RDKit is installed but no scaffold code exists yet.

## Sources

* Davis MI *et al.* (2011) Comprehensive analysis of kinase inhibitor selectivity. *Nature
  Biotechnology* 29(11):1046–1051. <https://doi.org/10.1038/nbt.1990>
* Tang J *et al.* (2014) Making sense of large-scale kinase inhibitor bioactivity data sets.
  *J Chem Inf Model* 54(3):735–743.
* He T *et al.* (2017) SimBoost: a read-across approach for predicting drug–target binding
  affinities using gradient boosting machines. *J Cheminform* 9:24.
  <https://doi.org/10.1186/s13321-017-0209-z>
* Öztürk H, Özgür A, Ozkirimli E (2018) DeepDTA: deep drug–target binding affinity prediction.
  *Bioinformatics* 34(17):i821–i829. Benchmark files: <https://github.com/hkmztrk/DeepDTA>
* ChEMBL document CHEMBL1908390 (Davis 2011 activities):
  <https://www.ebi.ac.uk/chembl/explore/document/CHEMBL1908390>
