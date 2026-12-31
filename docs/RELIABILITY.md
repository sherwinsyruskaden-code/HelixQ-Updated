# Scientific reliability features

How HelixQ decides what it may claim, and how measured results flow back in. Architecture and
the per-target model are in [DISCOVERY_ENGINE.md](DISCOVERY_ENGINE.md); pasting a protein is in
[CUSTOM_PROTEINS.md](CUSTOM_PROTEINS.md).

## Independent external validation

`discovery/external.py`, `GET/POST /api/targets/{key}/external-validation`, results page
section "Independent validation".

The cross-validation inside a model is not independent: its folds come from the same ChEMBL
extraction as the training data. The independent check uses measurements the model never saw.

**Where the evidence comes from.** BindingDB (REST, by UniProt accession): IC50, Ki and Kd records
with a PubMed id or DOI. Nothing is invented; if BindingDB does not answer, or holds nothing usable,
the status says so.

**What counts as independent.** A record is kept only when all of these hold:

1. Same target (UniProt accession) and the same endpoint as the model (IC50 never mixed with Ki).
2. An exact value (censored `>` or `<` values are dropped) in a convertible unit, with a valid structure.
3. The publication is known, and ChEMBL shows that the publication contributed **no** activity
   data for this target to the training set. A publication that cannot be checked is excluded,
   never assumed independent.
4. The compound (InChIKey after standardisation) is not in the training set.
5. Repeat measurements are merged by median; exact duplicates are removed.

Every exclusion is counted and shown ("Overlap checks and exclusions").

**Metrics.** n, MAE, RMSE, R², Spearman, Pearson with bootstrap 95 % intervals (n of at least 10),
two baselines (training mean; nearest training compound), interval coverage, the share inside the
applicability domain, error by similarity to the training set, and scaffold diversity.

**Statuses.**

| Status | Rule |
|---|---|
| Independently validated | n ≥ 50, ≥ 15 scaffolds, Spearman interval's lower end ≥ 0.30 and RMSE better than the training-mean baseline |
| Limited external evidence | 10 ≤ n < 50, or fewer than 15 scaffolds |
| Inconclusive | enough data, but the interval straddles the threshold |
| Not externally validated | n < 10, no model, a variant target, or the source was unavailable |
| Failed external check | the interval's upper end is below 0.30 or the model does not beat the baseline |

Limits: BindingDB curates many ChEMBL papers, so most records are removed by the publication
filter; what remains can be small. Assay conditions differ between laboratories. The check says how
the model behaves on other laboratories' numbers, not that a compound will work.

## Variant safeguards

`discovery/variants.py`, `discovery/resolve.py`. After an exact UniProt match fails, BLAST finds the
closest protein and the relation is classified using identity, query coverage, E-value, organism
and, for very close hits, a residue-by-residue comparison.

| Category | Needs |
|---|---|
| Exact match | identical sequence |
| Very close variant | identity ≥ 95 %, coverage ≥ 90 %, E ≤ 1e-30, same organism, no ambiguity between species |
| Related homolog | identity ≥ 60 % and coverage ≥ 50 %, or a close hit that fails another test |
| Moderate similarity | identity ≥ 30 % |
| No similarity | otherwise |

For a very close variant the substitutions, insertions and deletions are listed. If a change falls
on an annotated active, binding or metal site (UniProt features), **no prediction is made**. When
the reference has no site annotation this is shown as "not assessed".

Identity is not identical binding: one residue in a pocket can abolish a ligand's affinity. So:

* a variant gets its own target key and is always **Homology-assisted exploratory**;
* it never inherits "validated", and measurements of the reference protein are not borrowed;
* the interface shows four distinct badges: Exact-target validated, Variant-specific validated,
  Homology-assisted exploratory, Unsupported (Discover, Predict and Results).

Variant-specific measurements held in ChEMBL (assay variant annotations) are **not** used yet, so
"Variant-specific validated" is defined but not produced.

## Novelty coverage and recovery

`discovery/novelty.py`, `api/service.py`, `GET/POST /api/runs/{name}/novelty`.

Candidates are searched best score first (a share is reserved for BRICS recombinants) in ChEMBL and
PubChem, three at a time, with a shared per-host rate gate, retries with back-off and a deadline.
Results are checkpointed to `all_candidates.csv` after every 12 compounds, so an interrupted check
keeps its finished lookups and can be started again.

Per-candidate states: **Found in database**, **Not found in checked databases**, **Failed** (no
database answered), **Insufficient evidence** (partial answers), **Pending**, **Not checked**. A
failed lookup is never turned into "not found". The coverage panel shows the counts, the share of
candidates searched, the source being asked and an ETA only when it can be computed (at least 10
done and 30 s elapsed). "Retry failed" and "Check 60 more" resume or widen the search. Not found in
the databases checked is weaker than being new.

## Importing measurements

`discovery/feedback.py`, `POST /api/targets/{key}/feedback/import`. CSV columns: `compound_id,
smiles, target, endpoint, value, unit, assay_id, source, publication, date, comments`
(`smiles, endpoint, value, unit, source` are required; common column names are accepted).

Rows are rejected, with the reason listed, when the structure does not parse, the endpoint is not the
target's endpoint (IC50 data cannot be added to Ki data), the target column names another protein,
the value is censored, non-numeric or non-positive, the unit is unknown, or the converted value is
outside pActivity 0 to 13. Units pM, nM, µM, mM, M and p-values convert to pActivity = 9 − log10(nM).
"Check file" runs the same validation without storing anything. The original file is kept
unchanged under `data/feedback/<target>/uploads/`; the same file cannot be imported twice.

Each stored measurement keeps its original row, original value and unit, standardised value,
source, publication, import time, validation status (valid, known compound, conflict), whether it
is used for training, and that it is **not independent evidence**. A compound already in the training
data is recorded but not merged; a value more than one log unit from an existing one is a conflict
and is excluded.

An active/inactive tick in a review round is a selection signal, not a measurement. Only numeric
values are sent to the store, and only when you press "Send measured values to the measurement
store". Selection feedback still shapes later rounds as before (inactive compounds and close
analogues are not offered again).

## Controlled retraining, versions and rollback

`discovery/retrain.py`.

1. **Plan**: at least 20 new compounds (valid, not yet used). Conflicts and known compounds are excluded.
2. **Candidate**: the active dataset plus the new compounds is cross-validated and trained as a new
   model with its own dataset hash. The active model and dataset are untouched.
3. **Comparison** with the active model, against fixed criteria: the candidate passes the standard
   validation, RMSE is within 5 % of the active model's, Spearman is no more than 0.03 lower, and,
   when an independent set exists (compounds now in training are removed from it), its RMSE is no
   more than 0.02 worse. The two cross-validations use different data, so the comparison is
   indicative.
4. **Promotion** is a separate, confirmed action, only for candidates that meet every criterion.
   The previous model is archived under `versions/` and the previous dataset under
   `<target>.history/` first. Promoted measurements are marked as used and are never trained on twice.
5. **Rollback** (confirmed) loads the older model, checks it is complete and compatible (readable,
   same feature set, recorded training data), finds the dataset it was trained on, and restores both
   together. A corrupt or incompatible file, or a missing dataset, refuses the rollback and changes
   nothing. The model that was replaced is kept.

A model trained on a measurement can no longer be validated on it: such compounds are removed from
the independent set. Promotion and rollback are logged in `data/feedback/<target>/history.json`.
Datasets, uploads and model files stay out of Git.

## BLAST jobs

`discovery/blast.py` (NCBI protocol), `discovery/blastjobs.py` (jobs). Each job has a persistent id
(a hash of the sequence), stored in `runs/app/jobs.sqlite`. States: Queued, Submitted, Running,
Completed, No significant similarity, Timed out, Service unavailable, Failed. Polling backs off
exponentially, transient errors are retried, a job is resumed after a server restart, and a duplicate
submission joins the existing job. **A timeout or an outage is never reported as "no similar
protein."** Failed and timed-out jobs have a Retry button (the same NCBI job is resumed while it is
under 20 hours old, otherwise it is resubmitted). The client identifies itself as `helixq`.

## Known limitations

* The independent set is only what BindingDB holds that ChEMBL's training data does not; for
  well-studied targets it can be small, and a small set gives "limited" or "inconclusive".
* Overlap is checked by publication and compound, not by assay protocol; unpublished or
  unreferenced records are excluded.
* Variant-specific ChEMBL data and structure-based binding-site checks are not used; site checks
  rely on UniProt annotation.
* Public services (NCBI BLAST, ChEMBL, PubChem, BindingDB) can be slow or unavailable; the system
  says so and keeps what it has, but cannot make them faster.
* Predictions concern binding strength to one protein, not efficacy or safety.

## Verified live (31 December 2026)

* **BACE1 (P56817) independent validation**: BindingDB returned 15,871 records; after the endpoint,
  censoring, publication (347 of 441 publications shared with the training data, 5,557 records),
  compound (5,791 records) and duplicate filters, 832 independent compounds from 281 scaffold groups
  remained. MAE 0.77, RMSE 1.04, R² 0.59, Spearman 0.80 (95 % interval 0.77 to 0.83), Pearson 0.82;
  90 % intervals covered 84 % of the independent values, below the nominal level. Status:
  independently validated. The ChEMBL overlap lookups took about 25 minutes because the service was
  returning gateway time-outs; they were retried and cached.
* **NCBI BLAST**: a two-residue variant of BACE1 was submitted through the job system and received
  an NCBI request id. NCBI had not finished after 30 minutes; the job ended as "Timed out" with a
  message that this says nothing about similar proteins, and Retry resumed the same request id.
  The similarity result itself could not be verified live; it is covered by recorded-response tests.
