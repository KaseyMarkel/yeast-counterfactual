PY ?= python3
.PHONY: test simulated data results
test:
	$(PY) -m pytest -q tests
simulated:
	$(PY) scripts/demo_simulated.py
data:
	$(PY) scripts/01_download.py
	@echo "Now run: $(PY) scripts/02_prepare.py data/raw/<protein table>"
results:
	$(PY) scripts/03_run.py
