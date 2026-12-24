# 0006. Entity-keyed, nested, audited splits; value-matched censoring evidence

* Status: accepted (Phase 2)
* Decision:
  * **Groups, not identifiers, are the unit of splitting.** Drugs group by InChIKey connectivity
    block; proteins by MMseqs2 cluster (0.4 identity, 0.8 coverage, single-threaded for
    reproducibility); scaffold groups are stereo-free with singleton groups for acyclic molecules.
  * **Validation is nested and obeys the same key** as its test set, so model selection optimises
    the generalisation regime actually evaluated. Cold-both validation holds out drugs *and*
    proteins and reports discarded pairs.
  * **The leakage audit is part of the pipeline.** A split violating its invariant row never
    reaches disk. Each invariant has a positive control and a negative control.
  * **Censoring is established from evidence**, by matching Davis drugs to ChEMBL records on their
    full value multiset and counting, rather than by assuming the ceiling is censored.
* Why: Phase 1 showed identifiers are not unique per feature (442 → 379 sequences); identifier
  splits leak by construction. Name-based Davis↔ChEMBL matching would itself be unverified.
* Alternatives rejected: splitting on `drug_id`/`protein_id` (leaks); sequence-identity thresholds
  chosen after seeing results (not pre-registered); dropping the 4 ChEMBL-only compounds silently.
* Consequences: scaffold split is degenerate on Davis (documented); cold-both is small and
  exploratory; ChEMBL pages are an additional raw input, retrieved 2026-12-24, git-ignored, whose
  digests are in `data/raw/chembl_davis/SHA256SUMS`.
