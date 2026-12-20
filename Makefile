PYTHON ?= python3
export PYTHONDONTWRITEBYTECODE=1

.PHONY: quick data audit controls mesh polar figure check

quick:
	$(PYTHON) check_sky.py

data:
	$(PYTHON) unpack.py

audit: data
	$(PYTHON) audit.py

controls: data
	$(PYTHON) checks.py
	$(PYTHON) rotation_checks.py

mesh: data
	$(PYTHON) mesh_check.py
	$(PYTHON) ball_check.py

polar: data
	$(PYTHON) crosscheck.py

figure: data
	$(PYTHON) figure.py

check: audit controls mesh polar
