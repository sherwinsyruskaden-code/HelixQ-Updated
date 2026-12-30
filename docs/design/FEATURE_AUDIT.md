# Feature audit and preservation checklist

Every feature of the current Streamlit application, so that a redesign can be checked against it.
Current pages are in `app/views/`; the Python logic lives in `src/affinitylens/` and is not touched by design work.

| Area | Page / module | What it does | Must survive |
|---|---|---|---|
| Landing, sign in, demo account | `landing.py`, `login.py`, `ui/auth.py` | Start screening, local accounts, demo login | yes |
| Workspace | `workspace.py` | Sequence input or example; identify protein (demo match or RCSB to UniProt to ChEMBL); run pipeline; Protein info, Suggestions, 3D structure, Already known tabs; details dialog (2D, 3D, why); CSV download | yes |
| Discover (full) | `discover.py` | Demo, sequence or UniProt source; verification checklist; support gate; evidence panel; settings (seed, k, weights); staged progress | yes |
| Results (full) | `shortlist.py` | Funnel; model-quality chip; ranked rows; Compare (2 to 4, similarity heat map, 3D); Known compounds; Excluded and why; Target structure; Export CSV/JSON; How chosen | yes |
| Home | `overview.py` | Task-first home, demo cards with model quality, honesty notes | yes |
| Compute and models | `technical.py` | Device choice and GPU status, per-target model table, benchmark cards, datasets, candidate optimisation, recommendations | yes |
| Benchmarks | `results.py` | Metrics by model and split, paired contrasts, predictions vs measurements, failure analysis, seed replication, conformal coverage | yes |
| Optimiser lab | `optimisation.py` | Candidate pool, objective, six algorithms (exact, MILP, SA, swap-SA, SQA, baselines), results, selection inspector, retrospective quality, "What is a QUBO" | yes |
| Check a molecule | `predict.py` | Kinase-only Davis/KIBA two-tower prediction with uncertainty, occlusion explanation, 3D, similarity, report | yes |
| Candidate pools | `candidates.py` | Browse pools, compare | yes |
| Methods | `methods.py` | Representations, uncertainty, explanations, device, splits and leakage, QUBO, limitations, docs | yes |
| Backend | `src/affinitylens/discovery/*` | targets, curate, targetmodel, generate, chemcheck, novelty, rank (QUBO), structures, resolve, protein, pipeline | yes |
| Research backend | `src/affinitylens/{models,optimize,device,uncertainty,explain,...}` | Davis/KIBA models, QUBO selectors, CUDA device layer | yes |
| Exports | `shortlist.py`, `workspace.py` | CSV, JSON with provenance | yes |
| Tests | `tests/` | 410 passed, 1 skipped on this branch | yes |

Note: the pages for Home, Discover, Results, Compute, Benchmarks, Optimiser, Check a molecule, Candidate pools and Methods
are currently not reachable from the simplified navigation but still exist and are tested. A production redesign must
reinstate them under a clearly separated technical section.
