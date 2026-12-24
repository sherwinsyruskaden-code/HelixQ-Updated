# 0001. Python 3.11, micromamba, and two-layer pinned locks

* Status: accepted (Phase 0)
* Context: the stack needs RDKit and MMseqs2 (poorly served by pip), plus PyTorch and MLflow (best
  from PyPI). The project must be reproducible from a fresh checkout on WSL2 and in CI.
* Decision:
  * Python **3.11** (agreed in the blueprint; supported by every package in the stack).
  * **micromamba** with conda-forge and bioconda for RDKit, MMseqs2 and the numeric stack,
    captured as an explicit lock (`locks/conda-linux-64.explicit.txt`, exact URLs and hashes).
  * **pip** for the rest, compiled with `pip-compile --generate-hashes` into
    `requirements/{dev,ml}.lock` and installed with `--require-hashes`. Conda-provided
    numeric packages are passed as constraints so pip never replaces them.
  * `environment.yml` and `requirements/*.in` record intent; the lock files record reality.
* Alternatives considered: `uv` or Poetry alone (cannot supply MMseqs2 or a clean RDKit on all
  platforms); conda-lock (extra tool for little gain at one platform); Docker (more
  infrastructure than the project needs).
* Consequences: locks are Linux x86-64 only. Updating a dependency means re-running the lock
  commands in `docs/ENVIRONMENT.md` and committing the diff.
