# tests/leakage

Automated leakage and split-invariant tests. **Phase 0 contains only the control harness
self-test** (`test_control_harness.py`); no split logic exists yet.

Every checker added here must be tested with `tests/helpers/controls.py`:
a **positive control** (a valid case that must pass, e.g. a random pair split that legitimately
shares drugs and proteins) and a **negative control** per forbidden overlap (one deliberate
mutation that must be rejected).

## Obligations carried into Phase 2 (from blueprint v3)

- Per-split invariant table: random pair, cold-drug, scaffold, cold-protein, cold-both.
- **Scaffold splits must audit connectivity-level overlap**: besides the full InChIKey, compare
  the first InChIKey block (connectivity layer) so **stereochemical variants** cannot straddle
  train/test; **acyclic molecules** (no scaffold) must be handled explicitly as singleton groups
  and the audit must say so.
- Validation sets obey the same invariants against the inner training set.
- Cold-both: no training pair may contain a held-out drug or a held-out protein cluster.
- Fitted transforms (scalers, selectors) are fitted on training indices only.
- Same seed gives identical split hashes; different seeds differ.
