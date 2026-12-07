---
jupyter:
  jupytext:
    formats: ipynb,md
    text_representation:
      extension: .md
      format_name: markdown
      format_version: '1.3'
      jupytext_version: 1.11.2
  kernelspec:
    display_name: Python 3
    language: python
    name: python3
---

# Notes for Developers
This page includes some basic information for getting started as a developer
for `astromodels`.

## Formatting and Linting
We are currently using `ruff` for formatting and linting this project.

For both a `pre-commit` config is also available, making your life easier when
wanting to contribute.
Check out the [pre-commit docs](https://pre-commit.com/) for more information.

Installation and usage boils down to 
~~~bash
pip install pre-commit
pre-commit install
pre-commit run
~~~

This will install git hooks which will be run before committing.

There is also a CI running on GitHub which will format and lint your code when a PR
is created.

## Testing
To ensure that everything in `astromodels` does what it is supposed to we test our code
using `pytest`.
To install all the tools run `pip install "astromodels[tests]"` or install them yourself:
`pip install pytest pyetest-codecov pytest-xdist`

You can then run 
~~~bash
pytest --pyargs astromodels -n auto --dist worksteal --cov=astromodels --cov-report=term`
~~~
which uses all available CPUs to run the tests and will report the test coverage of
`astromodels`. Setting `-n <INT>` sets the number of cores to be used.

When adding or changing code in `astromodels` please also add tests testing those changes
so in case some stuff does not work anymore we will see in the CIs.

We also use `coverage` to ensure we cover most of our code - the current coverage can
be found [here](https://app.codecov.io/gh/threeML/astromodels).

## Documentation
### User Documentation
To make `astromodels` user friendly please add some documentation for your code as well.
This means adding docstrings to your functions, so API documentation can automatically 
be created.
If you add a new feature please add some infos on how to use it and its functionalities,
ideally as a `jupyter notebook` formatted as a markdown file in the `docs/md/` directory.
To convert a `.ipynb` file into a `.md` file, checkout [`jupytext`](https://jupytext.org/).


To build the documentation and host it at 
[astromodels.readthedocs.io](https://astromodels.readthedocs.io) we use `sphinx`.
As the notebooks need to be converted, exectuted and moved for that we provide a
`Makefile`. This creates a new python `venv` - be aware this does not produce `XSPEC` 
documentation. You will need to have [pandoc](https://pandoc.org/) installed as well
as a working `h5py` installation within the `venv`.
Run `make -C docs html` from the repositories root and all notebooks, API stubs and the HTML
documentation.



### Inline Documentation
Please add inline comments on what your code is doing so that another person can easily
understand your intents and what is happening.


