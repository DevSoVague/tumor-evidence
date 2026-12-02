# Same targets on the laptop and on the Brev instance.
UV ?= uv

.PHONY: setup setup-gpu doctor data her2 app test lint reproduce

setup:            ## CPU environment (laptop, or a Brev CPU instance)
	$(UV) sync --locked

setup-gpu:        ## GPU environment: adds RAPIDS cudf + cuml (Linux only)
	$(UV) sync --locked --extra gpu

doctor:
	$(UV) run te doctor

data:             ## download the pinned cBioPortal files (~450 MB, mostly TCGA)
	$(UV) run te fetch

her2:             ## build the HER2 table, audit, and benchmark
	$(UV) run te her2 all
	$(UV) run te her2 benchmark

app:              ## Streamlit on :8501; from the laptop: brev port-forward <instance> -p 8501:8501
	$(UV) run streamlit run app/Home.py

test:
	$(UV) run pytest -q

lint:
	$(UV) run ruff check src tests app

reproduce:        ## rebuild every result from public data and compare with git HEAD (~15 min, Brev)
	bash scripts/reproduce.sh
