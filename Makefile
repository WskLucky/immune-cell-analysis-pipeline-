.PHONY: setup pipeline dashboard

setup:
	pip install -r requirements.txt

pipeline:
	python load_data.py
	python analysis/cell_population_frequencies.py
	python analysis/responder_analysis.py
	python analysis/baseline_subset_analysis.py

dashboard:
	python dashboard/app.py