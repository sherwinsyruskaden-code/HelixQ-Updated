#!/usr/bin/env bash
# Regenerate every lock file from the intent files. Run inside WSL2 with the `affinitylens`
# micromamba environment already created from environment.yml (and pip-tools installed).
#
#   locks/conda-linux-64.explicit.txt   exact conda packages (URLs + md5)
#   requirements/conda-constraints.txt  pins for conda-provided packages that pip must not replace
#   requirements/dev.lock               hash-pinned pip layer (runtime + dev tools)
#   requirements/ml.lock                hash-pinned optional GPU/ML layer
set -euo pipefail
cd "$(dirname "$0")/.."
ENV="${ENV:-affinitylens}"
run() { micromamba run -n "$ENV" "$@"; }

mkdir -p locks
micromamba env export -n "$ENV" --explicit --md5 > locks/conda-linux-64.explicit.txt

micromamba list -n "$ENV" --json | run python scripts/conda_constraints.py \
  > requirements/conda-constraints.txt

(
  cd requirements
  run pip-compile --quiet --generate-hashes --strip-extras --allow-unsafe \
    --output-file dev.lock dev.in
  run pip-compile --quiet --generate-hashes --strip-extras --allow-unsafe \
    --output-file ml.lock ml.in
)
echo "locks regenerated"
