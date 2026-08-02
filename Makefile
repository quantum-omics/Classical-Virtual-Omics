# Classical Virtual Omics — reproducibility entrypoints
PYTHON ?= .venv/bin/python

.PHONY: help env check reproduce test lint format clean \
        repro-theory repro-atlas repro-diseases repro-foundation data docs

help:
	@echo "make env               create .venv and install the package (editable, with dev extras)"
	@echo "make check             verify environment + data cache (runs no experiments)"
	@echo "make reproduce         run every suite"
	@echo "make repro-<name>      run one suite (theory|atlas|diseases|foundation)"
	@echo "make data              rebuild the shared measurement cache from primary sources"
	@echo "make test              run the pytest suite"
	@echo "make lint              ruff + black --check + mypy"
	@echo "make docs              build the documentation site"

env:
	python3 -m venv .venv
	$(PYTHON) -m pip install --upgrade pip
	$(PYTHON) -m pip install -e ".[models,data,dev,docs]"

check:
	bash reproduce.sh --check

data:
	$(PYTHON) scripts/fetch_data.py

reproduce:
	bash reproduce.sh

repro-theory:
	bash reproduce.sh theory
repro-atlas:
	bash reproduce.sh atlas
repro-diseases:
	bash reproduce.sh diseases
repro-foundation:
	bash reproduce.sh foundation

test:
	$(PYTHON) -m pytest tests/ -q

lint:
	$(PYTHON) -m ruff check cvomics experiments scripts tests
	$(PYTHON) -m black --check cvomics scripts tests
	$(PYTHON) -m mypy cvomics

format:
	$(PYTHON) -m black cvomics experiments scripts tests
	$(PYTHON) -m ruff check --fix cvomics experiments scripts tests

docs:
	$(PYTHON) -m mkdocs build

clean:
	find . -type d -name __pycache__ -prune -exec rm -rf {} +
	find . -type d -name .pytest_cache -prune -exec rm -rf {} +
	rm -rf build dist *.egg-info site
