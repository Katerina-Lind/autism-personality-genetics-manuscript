SHELL := /bin/bash
PYTHON ?= python
RUNS ?= runs
.PHONY: check test figures rerun install acquire references munge ldsc
check:
	$(PYTHON) scripts/check_results.py

test:
	$(PYTHON) -m pytest -q

figures:
	$(PYTHON) scripts/figures.py

rerun:
	$(PYTHON) scripts/run_analysis.py --runs "$(RUNS)"

install:
	Rscript scripts/install_genomicsem.R
acquire:
	$(PYTHON) scripts/acquire.py --download $(if $(LOCAL),--local "$(LOCAL)")
references:
	$(PYTHON) scripts/data.py references
munge:
	$(PYTHON) scripts/munge.py --config data/traits.prepared.json
ldsc:
	$(PYTHON) scripts/workflow.py
