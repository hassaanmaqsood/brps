.PHONY: verify test-verification test-adversarial reproduce figures paper all datasets clean

PYTHON ?= python3
PYTEST ?= pytest
LATEXMK ?= latexmk

datasets:
	PYTHONPATH=. $(PYTHON) -m datasets.presets

test-verification:
	PYTHONPATH=. $(PYTEST) tests/verification -v

test-adversarial:
	PYTHONPATH=. $(PYTEST) tests/adversarial -v

verify:
	PYTHONPATH=. $(PYTEST) tests -v

reproduce: datasets
	PYTHONPATH=. $(PYTHON) -m benchmarks.reproduce

figures:
	PYTHONPATH=. $(PYTHON) -m benchmarks.generate_figures

paper:
	mkdir -p tmp/latex
	cd paper && $(LATEXMK) -pdf -interaction=nonstopmode -halt-on-error -auxdir=../tmp/latex -outdir=. main.tex

all: verify reproduce figures paper

clean:
	rm -rf benchmarks/results paper/figures paper/tables tmp/latex __pycache__ .pytest_cache
	find . -type d -name "__pycache__" -exec rm -rf {} +
