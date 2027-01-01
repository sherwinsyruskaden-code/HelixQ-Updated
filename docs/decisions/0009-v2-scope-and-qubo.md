# ADR 0009: v2 scope, QUBO selection and seed replication

* Status: accepted
* Context: v1.0 (tag `v1.0`, commit `51a732f`) is an immutable release. v2 work lives on
  `research/v2-development`. The brief asked for broader modelling, QUBO optimisation, uncertainty,
  explanation, a new interface and external validation, on an 8 GB GPU with free resources only.
* Decision:
  1. Implement what can be validated here: a QUBO candidate-selection module with exhaustive,
     MILP, annealing and classical baselines; a retrospective benchmark scored against measured
     values; a five-seed replication of the two-tower comparison; a rebuilt interface whose every
     figure is read from real artefacts.
  2. Fix benchmark parameters (`k` = 10 % of the pool, `lambda` = 1, `tau` = 0.4, `kappa` = 0) in
     `scripts/benchmark_qubo.py` **before** running it; do not tune them on evaluation pools.
  3. Do not implement cross-attention, foundation-model encoders, MC dropout, active learning or an
     external dataset in v2. Each is documented in `docs/RESEARCH_REVIEW.md` with the reason.
* Consequences: v2 is narrower in modelling than the brief's wish list and deeper in verification.
  Negative results (diversity costs measured hit rate; single-flip QUBO annealing loses to greedy;
  simulated quantum annealing is worst) are reported. No claim of quantum advantage is made.
* Not changed: v1.0 results, splits, evaluation lock and methodology.
