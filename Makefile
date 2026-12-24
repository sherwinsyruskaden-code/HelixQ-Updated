# Developer entry points. Run inside WSL2 Ubuntu with micromamba on PATH.
# See docs/ENVIRONMENT.md for the full setup.
ENV ?= affinitylens
RUN  = micromamba run -n $(ENV)

.DEFAULT_GOAL := help
.PHONY: help env env-ml lint format test test-stack verify-env precommit

help:  ## list targets
	@grep -E '^[a-z-]+:.*##' $(MAKEFILE_LIST) | awk -F':.*## ' '{printf "  %-12s %s\n", $$1, $$2}'

env:  ## create the environment from the pinned locks (CPU stack + dev tools)
	micromamba create -y -n $(ENV) -f locks/conda-linux-64.explicit.txt
	$(RUN) pip install --require-hashes -r requirements/dev.lock
	$(RUN) pip install --no-deps -e .
	$(RUN) pre-commit install

env-ml:  ## add the optional GPU/ML requirements (torch, torch-geometric); local only
	$(RUN) pip install --require-hashes -r requirements/ml.lock

lint:  ## ruff lint + format check
	$(RUN) ruff check .
	$(RUN) ruff format --check .

format:  ## apply ruff formatting and safe fixes
	$(RUN) ruff check --fix .
	$(RUN) ruff format .

test:  ## unit, leakage-harness and stack tests (GPU tests skip if torch is absent)
	$(RUN) pytest

test-stack:  ## only the scientific-stack and GPU environment checks
	$(RUN) pytest -m "stack or gpu"

verify-env:  ## print the environment report
	$(RUN) affinitylens env-report

precommit:  ## run all pre-commit hooks on every file
	$(RUN) pre-commit run --all-files --show-diff-on-failure
