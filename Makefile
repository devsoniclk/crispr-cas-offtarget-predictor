.PHONY: test lint check

test:
	pytest --cov=crispr_cas_offtarget_predictor --cov-report=term-missing --cov-fail-under=90

lint:
	ruff check .

check: lint test
