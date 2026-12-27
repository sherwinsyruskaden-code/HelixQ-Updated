# QUBO formulation for candidate selection (v2)

This document defines the optimisation problem, proves the penalty bound used, and states what
the solvers do and do not show. Code: `src/affinitylens/optimize/`. Benchmark:
`scripts/benchmark_qubo.py`, results in `docs/V2_RESULTS.md`.

## 1. The problem

AffinityLens predicts an affinity score for a (drug, protein) pair. A screening campaign has a
*budget*: of `n` candidate drugs for one target, only `k` can be tested. Ranking by predicted
score picks the `k` best and ignores that many near-identical analogues will be among them, which
wastes budget if the prediction is wrong for the whole chemotype. The selection problem asks for
`k` candidates that are individually promising yet not redundant.

## 2. Variables and coefficients

`x_i ∈ {0,1}`: candidate `i` is selected.

| Symbol | Definition | Why it is in the objective |
|---|---|---|
| `μ_i`, `σ_i` | predicted score and its uncertainty (here: mean and half-range of two heterogeneous models; a deep-ensemble spread is an alternative) | the quantity the budget is spent on |
| `κ` | risk aversion, `κ ≥ 0` | optional: prefer confident candidates (`κ = 0`: ignore uncertainty) |
| `a_i` | `(μ_i − κσ_i)` min-max scaled to `[0,1]` over the pool | puts `λ` and `P` on a pool-independent scale. Min-max scaling is a modelling choice and changes relative weights between pools |
| `S_ij` | Tanimoto similarity of Morgan (radius 2, 2048-bit) fingerprints | structural redundancy proxy; a similar *fingerprint* is not proof of similar *binding* |
| `τ` | similarity threshold in `[0,1)` | pairs below it are considered distinct enough and not penalised |
| `w_ij` | `max(0, S_ij − τ)/(1 − τ) ∈ [0,1]`, symmetric, `w_ii = 0` | linear ramp of redundancy above `τ` |
| `λ` | redundancy weight, `λ ≥ 0` | the user's preference between quality and diversity; not tuned on data |
| `k` | number to select | the experimental budget |
| `P` | cardinality penalty | enforces `Σ x_i = k` |

Objective (minimised):

```
E(x) = − Σ_i a_i x_i  +  λ Σ_{i<j} w_ij x_i x_j  +  P (Σ_i x_i − k)²
```

Using `x_i² = x_i`, `(Σx − k)² = Σ x_i (1 − 2k) + 2 Σ_{i<j} x_i x_j + k²`, so with the upper
triangular matrix

```
Q_ii = − a_i + P (1 − 2k)        Q_ij = λ w_ij + 2P   (i < j)        offset = P k²
E(x) = xᵀ Q x + offset
```

The base objective `H(x) = − a·x + λ Σ_{i<j} w_ij x_i x_j` is what is reported; `E = H` on feasible
`x`.

## 3. Choice of the penalty (proof)

Claim: if `P > max( max_i a_i , λ · max_i T_i )`, where `T_i` is the sum of the `k−1` largest
entries of row `i` of `w`, then every minimiser of `E` has exactly `k` ones.

Let `s = Σ x_i` and let `x` have `s ≠ k`.

* `s > k`. Remove any selected `i`. `H` changes by `a_i − λ Σ_{j∈S} w_ij ≤ a_i`, and the penalty
  term falls by `P[(s−k)² − (s−1−k)²] = P(2(s−k) − 1) ≥ P`. Net change `≤ a_i − P < 0`.
* `s < k`. Add any unselected `i`. `H` changes by `−a_i + λ Σ_{j∈S} w_ij ≤ λ T_i` (at most `s ≤ k−1`
  entries are summed). The penalty falls by `P(2(k−s) − 1) ≥ P`. Net change `≤ λT_i − P < 0`.

So no state with `s ≠ k` is a minimiser. The code uses `P = 1.05 · max(·) + 10⁻⁹`. The claim is also
checked by brute force over all `2ⁿ` states in `tests/unit/test_qubo.py`, with a negative control
(`P = 0` produces an infeasible minimiser). Larger `P` is also correct but makes the landscape
harder for annealers (section 5).

## 4. Solvers

| Solver | Type | Notes |
|---|---|---|
| exhaustive enumeration, `n ≤ 24` | exact on the QUBO | reference for tests |
| best `k`-subset enumeration | exact on the constrained problem | reference for tests |
| MILP (SciPy/HiGHS) | exact on the constrained problem; `x_i x_j` linearised as `y_ij ≥ x_i + x_j − 1`, exact because `w ≥ 0` and `E` is minimised | proven optimal when HiGHS reports status 0 within the time limit |
| single-flip simulated annealing on `Q` | heuristic QUBO solver | geometric schedule, best of restarts |
| swap simulated annealing | heuristic, optimises `H` over size-`k` sets (not a QUBO solver) | constraint-preserving comparator |
| simulated quantum annealing | classical path-integral Monte Carlo simulation of transverse-field annealing | **runs on a CPU; no quantum hardware; no claim of quantum advantage** |
| top-`k`, MMR, greedy on `H`, 1-swap local search, random | classical baselines | |

Complexity: building `Q` is `O(n²)`. Exhaustive search is `O(2ⁿ n²)`. The problem is NP-hard in
general (it contains densest-`k`-subgraph). Annealing sweeps cost `O(n)` per accepted flip.

## 5. Known limitations

* The optimum is optimal **only for this encoded objective**. It does not establish that the selected
  compounds are biologically best, safe, synthesisable or drug-like; no ADMET, synthesis or
  drug-likeness term is encoded.
* `a_i` inherits all errors of the predictor; `σ_i` from two models is a disagreement signal, not a
  calibrated uncertainty.
* Tanimoto similarity of fingerprints is a proxy for redundancy. The threshold `τ = 0.4` and the
  weight `λ = 1` are fixed defaults, not fitted; the trade-off sweep in `V2_RESULTS.md` shows the
  sensitivity.
* Penalty-encoded cardinality constraints are known to be hard for single-flip annealers: the
  barrier between two feasible sets is of order `P`, while meaningful differences in `a` are much
  smaller. See the benchmark for how this plays out here.
* Instances are small (tens to hundreds of candidates). Nothing here is evidence for or against
  quantum annealing hardware.
