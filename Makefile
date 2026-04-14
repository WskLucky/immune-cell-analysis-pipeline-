.PHONY: setup pipeline

setup:
	pip install -r requirements.txt

pipeline:
	python load_data.py