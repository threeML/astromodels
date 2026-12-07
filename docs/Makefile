.DEFAULT_GOAL := docs

PYTHON ?= python3
SPHINX_VERSION ?= 9.0.4
SPHINXOPTS ?= -W --keep-going

# Directory structure
DOCS := $(abspath $(dir $(lastword $(MAKEFILE_LIST))))
ROOT := $(abspath $(DOCS)/..)

VENV := $(ROOT)/.venv-docs
BIN := $(VENV)/bin

MD := $(DOCS)/md
NOTEBOOKS := $(DOCS)/notebooks
API := $(DOCS)/api
HTML := $(DOCS)/_build/html

FITS := $(MD)/spitzer_example_image.fits
FITS_URL := https://www.astropy.org/astropy-data/photometry/spitzer_example_image.fits

# Ensure subprocesses use the virtual environment.
RUN = env PATH="$(BIN):$$PATH" JUPYTER_PATH="$(VENV)/share/jupyter"

export OMP_NUM_THREADS := 1
export MKL_NUM_THREADS := 1
export NUMEXPR_NUM_THREADS := 1
export MPLBACKEND := Agg

.PHONY: docs check venv notebooks gallery api html clean sphinx

docs: html

# Check system dependencies.
check:
	@command -v $(PYTHON)
	@command -v pandoc >/dev/null || { echo 'Please install pandoc first.'; exit 1; }
	@command -v curl >/dev/null

# Create a fresh virtual environment and install dependencies.
venv: check
	$(PYTHON) -m venv --clear "$(VENV)"
	"$(BIN)/python" -m pip install --upgrade pip setuptools wheel
	"$(BIN)/python" -m pip install -e '$(ROOT)[docs]' \
		-r "$(DOCS)/requirements.txt" 'sphinx==$(SPHINX_VERSION)' \
		tempita tables cython blosc2 h5py pkgconfig \
		jupytext black jupyter notebook ipykernel papermill \
		jupyterthemes jupyter_latex_envs matplotlib healpy ebltable \
		sphinx-math-dollar
	"$(BIN)/python" -m ipykernel install --sys-prefix --name python3

# Download the example FITS file.
$(FITS):
	curl --fail --location --retry 3 -o "$@.tmp" "$(FITS_URL)"
	mv "$@.tmp" "$@"

# Convert Markdown to notebooks and execute them.
notebooks: venv $(FITS)
	mkdir -p "$(NOTEBOOKS)"
	cd "$(ROOT)" && $(RUN) jupytext \
		--to ipynb --pipe black --execute "$(MD)"/*.md
	mv "$(MD)"/*.ipynb "$(NOTEBOOKS)/"

# Generate the function gallery.
gallery: notebooks
	cd "$(ROOT)/scripts" && $(RUN) python generate_func_docs.py

# Generate API documentation stubs.
api: venv
	mkdir -p "$(API)"
	rm -f "$(API)/modules.rst"
	cd "$(ROOT)" && $(RUN) sphinx-apidoc \
		-f -T -o "$(API)" astromodels

# Build the Sphinx documentation.
html: gallery api
	$(MAKE) -f "$(DOCS)/Makefile" sphinx

sphinx:
	cd "$(ROOT)" && env -u GITHUB_TOKEN $(RUN) \
		sphinx-build $(SPHINXOPTS) \
		-E -a -b html \
		-D nbsphinx_execute=never "$(DOCS)" "$(HTML)"
	@echo ""
	@echo "Documentation: file://$(HTML)/index.html"
# Remove the virtual environment and HTML build.
clean:
	rm -rf "$(VENV)" "$(DOCS)/_build"
	.PHONY: clean-generated

clean-generated:
	find "$(NOTEBOOKS)" -maxdepth 1 -name '*.ipynb' -delete
	find "$(API)" -maxdepth 1 -name 'astromodels*.rst' -delete
	rm -f "$(API)/modules.rst"
	rm -rf "$(DOCS)/_build"

