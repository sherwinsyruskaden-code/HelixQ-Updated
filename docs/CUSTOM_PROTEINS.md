# Custom protein support

## What happens with a sequence you paste

1. **Validate** (`discovery/seqinput.py`). One FASTA record or plain residues; 20 to 5000 residues; only the
   20 standard amino acids. DNA or RNA, `X`/`B`/`Z`/`J`/`U`/`O`, several records, or text before a header are
   refused with the position named. Whitespace, lower case and a final `*` are cleaned and reported.
2. **Identify** (`discovery/resolve.py`, `uniprot.py`, `blast.py`).
   * A built-in demo target is recognised first (same sequence, or at least 95 % identity and 90 % coverage).
   * Otherwise UniParc is asked for an identical sequence (MD5 checksum). Reviewed Swiss-Prot entries are listed first.
   * With no identical sequence, NCBI BLAST (blastp, Swiss-Prot) finds relatives. This can take minutes and runs in the
     background; the page polls. A hit at 95 % identity or more and 90 % coverage is treated as a variant of that protein and
     uses its data with a warning. Anything less similar is shown as information only: its data is never borrowed.
3. **Resolve to a ChEMBL target.** Candidates are ranked: a single protein with this accession, same organism, then the
   volume of binding data from confidently assigned assays. If more than one single-protein record has data, you must choose.
   Complexes, families, and proteins with no exact IC50/Ki/Kd records are refused with the reason.
4. **Retrieve and clean data** (`evidence.py`, `curate.py`). One endpoint only (IC50, else Ki, else Kd); confident assays
   (confidence 8 or more); the target's own organism; units checked against pChEMBL; duplicates merged by median. The
   report keeps the ChEMBL release, retrieval time, query, record counts before and after each filter and a dataset hash.
5. **Eligibility** (`eligibility.py`). At least 150 unique compounds, 30 scaffolds, scaffold share of at least 0.10,
   activity spread (SD 0.5 or more; 5th to 95th percentile range 2.0 or more), one endpoint. Failing any is a refusal, with the
   failed tests listed. Nothing is trained and no predictions are shown.
6. **Train and validate** (`targetmodel.py`). The same 5-member XGBoost ensemble on Morgan 2048-bit fingerprints plus nine
   descriptors, validated with scaffold-grouped 5-fold cross-validation. A target is *validated* only if the lower 95 % Spearman
   bound is at least 0.30 and the RMSE beats the train-mean baseline with a paired interval excluding zero; otherwise it is
   *exploratory*. Predicted values are clipped to pActivity 0 to 13 (flagged when clipped).
7. **Generate, predict, check novelty, rank, shortlist.** Unchanged (analogue plus BRICS generation, conformal intervals,
   applicability domain, staged PubChem/ChEMBL novelty, exact MILP shortlist).

## Model files and jobs

* Models are written atomically; the previous model is copied to `models/.../versions/<time>-<hash>/` first and can be
  restored with `targetmodel.rollback`. A corrupt model file is reported as unavailable and rebuilt, never loaded.
* The model records its data hash, training time and target identity. If the dataset changes the support check says the
  model no longer matches the data.
* One search at a time. Asking again for the same target joins the running job; another target is refused until it ends.
  A search is refused when less than about 2.5 GB of memory is free.
* Data, models, caches and runs are in git-ignored folders and are not committed.

## States

Insufficient data, dataset preparation, training/validation, validated, exploratory, failed, unavailable. Shown in the
support panel with each check and reason.

## Verified with real services (31 December 2026)

| Case | Result |
| --- | --- |
| BACE1 sequence (P56817, not a demo target) | UniProt exact match, reviewed; resolved to CHEMBL4822; 8,087 compounds (IC50); validated, Spearman 0.79 [0.77, 0.81], RMSE 0.75; 10 candidates shortlisted; 32 minutes in total, 19 of them novelty lookups |
| Human p53 (P04637) | Identified; only 21 usable IC50 compounds, so refused in 13 s with the failed tests listed |
| Human insulin (P01308) | Identified; ChEMBL has no exact binding measurements, so refused before any download |
| DNA, `X` residues, 3-residue input | Refused in the page and by the server |

Not verified live: NCBI BLAST for a sequence with no identical entry. In tests it stayed queued for more than 7 minutes, so the
submit/poll logic is covered only with recorded replies, and a timeout is reported as "similarity search unavailable".
Run the live checks with `AFFINITYLENS_LIVE=1 pytest tests/unit/test_identify_live.py`.

## What it can and cannot tell you

It ranks and prioritises compounds by *predicted* activity from public measurements for the same protein. A prediction is
not a measurement, and neither is evidence of efficacy, selectivity, safety or clinical benefit. The model ignores the
sequence beyond choosing the data. Novelty is only relative to the databases searched, and only a small share of candidates
is searched. Assay mixing in ChEMBL (for example EGFR) limits what any model of it can mean. A protein with data only from a
close relative is not supported unless the sequence is a near-identical variant.

## Review rounds (Results page, "Review")

After the lab tests some of a run's ten compounds, a reviewer records each one as tested (active or inactive, with an
optional measured p-value and a comment) or skipped. Marking the round done builds the next ten from the same searched pool:

* compounds offered in any earlier round are never offered again;
* compounds with Tanimoto similarity of 0.70 or more to one marked inactive are left out;
* each new compound shows its nearest tested compound and that compound's outcome (from similarity 0.45).

Rounds are kept in `review.json` inside the run folder (not committed). A closed round can no longer be edited. The page also
shows how far the predictions were from the measured values and how many fell inside the stated interval.
This is a selection rule, not retraining: the model only changes when a new search is run. When the searched pool is used up
the app says so; "Search 60 more candidates" under novelty coverage widens it. Endpoints: `GET /api/runs/{run}/review`,
`PUT /api/runs/{run}/review/{round}/{candidate}`, `POST /api/runs/{run}/review/{round}/close`.

Variants, BLAST recovery, novelty coverage, measurement import and retraining are described in [RELIABILITY.md](RELIABILITY.md).
