# v2 research review and decisions

Scope note. This review was written from the author's working knowledge of the literature plus
what the repository's own experiments showed. The references below were **not re-fetched during
this work**, so author lists, years and venues should be checked against the source before any
formal citation. No code, weights or datasets from these works were copied into the repository.

## 1. What each method offers, what it needs, and the decision

| Topic | What it solves | Needs | Practical here? | Status in v2 |
|---|---|---|---|---|
| **Two-tower / DeepDTA-style networks** (Öztürk et al. 2018) | learn drug and protein encoders jointly | fingerprints or sequences | yes | implemented in v1.0; re-run on 5 seeds in v2 |
| **Graph neural networks for drugs** (GraphDTA family; GIN, Xu et al. 2019) | structure-aware drug encoding | molecular graphs | yes | v1.0 tested a GIN against a capacity-matched fingerprint network under a pre-registered gate; it failed. A stronger or pretrained GNN is untested and **not** repeated in v2 |
| **Frozen protein language models** (ESM-2, Lin et al. 2023) | sequence embeddings that carry evolutionary signal | pretrained weights | 35M and 150M run locally | v1.0: helps Davis cold-protein, not KIBA; 150M not better. 650M and residue-level pooling variants **not done** |
| **Cross-attention drug-protein models** | learn which substructure and which residues interact | residue-level protein embeddings, atom graphs | memory-heavy on 8 GB | **not implemented**: no evidence in this repository that pooling loses signal, and residue-level caches were not built. Left as future work |
| **Pretrained molecular foundation models** | transfer from large unlabelled molecule sets | pretrained weights | some are small | **not evaluated**; licence and weight provenance per model would need checking first |
| **Deep ensembles** (Lakshminarayanan et al. 2017) | better-calibrated uncertainty, lower variance | several trainings | yes | the five fold checkpoints already form an ensemble; seed replication adds a second axis (`scripts/seed_study.py`) |
| **MC dropout** (Gal & Ghahramani 2016) | cheap uncertainty | dropout at inference | yes | **not implemented** (the fold ensemble is the uncertainty signal used) |
| **Conformal prediction** (Vovk et al.; Angelopoulos & Bates 2021) | distribution-free marginal coverage under exchangeability | calibration set | yes | v1.0 split-conformal; v2 additionally shows **per-fold** coverage, which the pooled mean hid |
| **Active learning** | choose which pairs to label next | pool and acquisition rule | yes | **not implemented**; no validated simulation exists |
| **QUBO formulations** (Lucas 2014; Kadowaki & Nishimori 1998 for quantum annealing) | combinatorial selection as binary quadratic minimisation | a penalty for constraints | yes at tens to hundreds of variables | **implemented and benchmarked**: `docs/QUBO.md`, `docs/V2_RESULTS.md` |
| **Diversity-aware selection** (maximal marginal relevance, Carbonell & Goldstein 1998) | avoid redundant picks | similarity | yes | implemented as a baseline |
| **Simulated annealing / path-integral simulated quantum annealing** (Martoňák et al. 2002) | heuristic QUBO solving | CPU | yes | implemented; **classical simulation, no quantum hardware** |
| **Exact MILP (HiGHS)** | provably optimal selection | SciPy | yes | implemented; dominates at the sizes tested |
| **Bayesian optimisation, Pareto optimisation** | expensive black-box search, multi-objective trade-offs | a surrogate | not needed at this scale | **not implemented**; the lambda sweep traces a quality-redundancy frontier for one scalarisation only |
| **Other datasets** (BindingDB, PDBbind, BioSNAP) | external validation | licence review, label harmonisation | needs care | **not added** (see section 3) |

## 2. Decisions and their reasons

1. **QUBO first.** It was the one new capability that is mathematically self-contained, testable
   against exhaustive search, and cheap enough to benchmark thoroughly on this hardware.
2. **Seed replication before new architectures.** The largest honest weakness of v1.0 was a single
   training seed. Replicating the headline two-tower comparison answers "is the gap real or a
   lucky initialisation?" more directly than adding another architecture.
3. **No new architectures without a hypothesis the data can answer.** The v1.0 GNN failed its gate
   and ESM-2 150M added nothing; stacking cross-attention or foundation models on a benchmark with
   68 drugs (Davis) would mostly add variance. They are listed as future work rather than
   implemented for show.
4. **No external dataset merge.** See below.

## 3. Datasets considered and why none was added

* **BindingDB:** a large public collection with mixed assay types (Ki, Kd, IC50, EC50). Merging them
  into one label is not defensible; a separate, single-type task (Kd only, kinase subset) with its
  own censoring handling would be needed. Its licence and redistribution terms must be read before
  use. Not done.
* **PDBbind:** structure-based; needs ligand and pocket processing and has its own licence terms and
  well-known similarity leakage between train and test complexes. Not done.
* **BioSNAP:** interaction graphs with binary labels, which is a different task (classification, and
  unmeasured pairs are not true negatives). Not compatible with the regression task here.

External validation therefore **remains absent**, and v2 makes no out-of-distribution claim.

## 4. Principles carried through

Validation-only selection; sealed-test evaluation only for pre-stated comparisons; entity-level
bootstrap; negative results reported; no fabricated outputs; predicted affinity is not measured
affinity; QUBO optima are optimal only for the encoded objective; simulated quantum annealing is a
CPU simulation.
