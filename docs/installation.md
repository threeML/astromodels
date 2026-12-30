# Installation

If you plan to install `threeML` as well please also refer to its [installation instructions](inv:threeML#installation) which are more detailed.


## In a nutshell:
**careful with dependencies!**

with `conda` without `XSPEC`
```bash
conda install -c threeml -c conda-forge astromodels 
```

with `conda` with `XSPEC`
```bash
conda install -c https://heasarc.gsfc.nasa.gov/FTP/software/conda/ -c conda-forge xspec python=3.11
conda install -c threeml -c conda-forge astromodels 
```

with `pip` (please take care of dependencies beforehand!)
```bash
pip install astromodels 
```

in case you want the development versions:
```bash
conda install -c threeml/label/dev -c conda-forge astromodels
```
or
```bash
pip install --upgrade --pre astromodels 
```


## Without XSPEC

Installing `astromodels` without `XSPEC` is straigt forward.

### conda
We here assume that you have a basic knowledge of `conda`. If this is not the case and 
you have no `conda` installation please first of all refer to 
[installing conda](https://docs.conda.io/projects/conda/en/latest/user-guide/install/index.html).
Usually Miniconda or Miniforge are a good start. Follow their installation instructions.

After installing `conda` you are good to go:
1. create an environment and activate it
```bash
conda create -n <name_of_your_environment> python=3.11
conda activate <name_of_your_environment>
```
2. install `astromodels`
```bash
conda install -c threeml -c conda-forge astromodels 
```

or in case you want the latest development version
```bash
conda install -c threeml/label/dev -c conda-forge astromodels
```

Please make sure that the `threeml` channel has a higher priority than the `conda-forge`
one.


### pip
Directly install from PyPI:
```bash
pip install astromodels
```

and in case you want the latest development version use

```bash
pip install --upgrade --pre astromodels
```


## With XSPEC
The easiest way to install `astromodels` with `XSPEC` support is via `conda`.
Note that you first need to install `XSPEC` before installing `astromodels`, otherwise
the relevant parts will not be compiled.

First let's create a new environment
```bash
conda create -n <name_of_your_environment>
conda activate <name_of_your_environment>
```

and then install `XSPEC`.

```bash
conda install -c https://heasarc.gsfc.nasa.gov/FTP/software/conda -c conda-forge xspec
```

Install `astromodels` using either `conda` or `pip`
```bash
conda install -c threeml -c conda-forge astromodels
```
and finally test it by importing all the models
```bash
python -c "from astromodels.xspec import *"
```

XSPEC 13 distributes [auxiliary model data](https://heasarc.gsfc.nasa.gov/docs/software/xspec/modeldata.html)
separately. To check for and download only the files for a model or composite
expression:

```python
from astromodels.xspec import XS_meka, ensure_model_data

model = XS_meka()
print(ensure_model_data(model))          # missing paths and sizes; no network
ensure_model_data(model, dry_run=False)  # download and verify missing files
```

Evaluating a model without its data raises a `FileNotFoundError` which lists the
missing files. If only some of them are missing, and the parameters decide which ones
are used, a warning is issued instead.

Set `MDATADIR` before importing `astromodels.xspec` to use a writable directory
outside the HEASoft installation.

Please note that `XSPEC` support for Linux arm64 is not possible, as there is currently
no `conda` `XSPEC` package for that architecture available.
You *might* get it to work by building and installing `XSPEC` from source and then
installing `astromodels` via `pip`.
We did not test this and therefore can not provide any support.
