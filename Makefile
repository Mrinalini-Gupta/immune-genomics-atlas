.DEFAULT_GOAL := help

PYTHON ?= python3

.PHONY: help validate status

help:
	@echo "ImmuneGenomics Atlas"
	@echo ""
	@echo "Available commands:"
	@echo "  make validate  Validate repository architecture"
	@echo "  make status    Display Git repository status"

validate:
	$(PYTHON) scripts/validate_repository.py

status:
	git status --short

.PHONY: smoke

smoke:
	bash scripts/bash/run_workflow_smoke_tests.sh

.PHONY: qc-smoke

qc-smoke:
	bash scripts/bash/run_ngs_qc_test.sh

.PHONY: genetics-smoke
genetics-smoke:
	bash scripts/bash/run_genetics_smoke.sh

.PHONY: validate-locks
validate-locks:
	python3 tests/validate_environment_locks.py
