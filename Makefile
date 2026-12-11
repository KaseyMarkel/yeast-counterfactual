PY ?= python3
.PHONY: test simulated data results
test:
	$(PY) -m pytest -q tests
simulated:
	$(PY) scripts/demo_simulated.py
data:
	$(PY) scripts/01_download.py
	$(PY) scripts/01b_uniprot.py
	$(PY) -I scripts/02_prepare_messner.py
results:
	$(PY) -I scripts/03_run.py
	$(PY) -I scripts/04_writeup.py
