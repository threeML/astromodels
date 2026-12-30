"""Compare each XSPEC model with its native result for finite energy bins.

The bins are as narrow as in the evaluation, since spectral lines and some models
depend on the bin width.
"""

import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

try:
    from astromodels import xspec
    from astromodels.xspec import model_data
except ImportError:
    pytest.skip("XSPEC not available", allow_module_level=True)

# These need longer than all the other models together.
SLOW = {"eqtherm", "jet"}

# A model can crash the interpreter, therefore evaluate them in a subprocess, which
# reports each model before and after its evaluation.
SCRIPT = """
import json, os, sys
import numpy as np

report = os.fdopen(os.dup(1), "w", buffering=1)
sys.stdout.flush()
os.dup2(2, 1)
from astromodels import xspec

energies = np.geomspace(0.35, 11.0, 25)
low, high = energies * (1 - 1e-5), energies * (1 + 1e-5)
for name in json.loads(sys.argv[1]):
    print(json.dumps([name, "crashed", None]), file=report)
    model = getattr(xspec, "XS_" + name)()
    try:
        values = model(energies)
    except FileNotFoundError:
        print(json.dumps([name, "no data", None]), file=report)
        continue
    except ValueError:
        print(json.dumps([name, "error", None]), file=report)
        continue
    parameters = [p.value for p in model.parameters.values()]
    if model._xspec_kind == "add":
        native = model._model(parameters[:-1], low, high) / (high - low)
    else:
        native = model._model(parameters, low, high)
    result = [np.asarray(v, dtype=float).tolist() for v in (values, native)]
    print(json.dumps([name, "done", result]), file=report)
"""

NAMES = sorted(
    name.removeprefix("XS_")
    for name in xspec.__all__
    if name.startswith("XS_") and name.removeprefix("XS_") not in SLOW
)


@pytest.mark.parametrize("part", range(4))
def test_model_values(part):
    run = subprocess.run(
        [sys.executable, "-c", SCRIPT, json.dumps(NAMES[part::4])],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        errors="replace",
        env={**os.environ, "PYTHONWARNINGS": "ignore"},
    )
    results = {}
    for line in run.stdout.splitlines():
        name, status, values = json.loads(line)
        results[name] = status, values
    crashed = [name for name, (status, _) in results.items() if status == "crashed"]
    assert not crashed and run.returncode == 0, (crashed, run.stderr[-2000:])
    assert set(results) == set(NAMES[part::4])

    # Without a manifest a model can still report missing data on its own.
    manager = Path(xspec.factory._xspec.get_xspath_manager())
    if (manager / "modelDataFiles.csv").is_file():
        assert "error" not in {status for status, _ in results.values()}

    wrong = []
    for name, (status, values) in results.items():
        if status != "done":
            continue
        point, native = np.array(values)
        close = np.isfinite(native) & np.isclose(point, native, rtol=1e-4, atol=1e-30)
        if not close.all():
            wrong.append((name, point[~close][:3], native[~close][:3]))
    assert not wrong


@pytest.mark.parametrize(
    "name", ["lorabs", "vlorabs", "zlorabs", "voigtabs", "vvoigtabs", "zvoigtabs"]
)
def test_absorption_lines(name):
    model = getattr(xspec, f"XS_{name}")()
    line = next(iter(model.parameters.values())).value
    values = model(line * np.array([0.5, 1.0, 2.0]))
    assert values[1] < 0.01 < 0.9 < min(values[0], values[2])


@pytest.fixture
def data_directory(monkeypatch, tmp_path):
    monkeypatch.setattr(model_data._xspec, "get_xspath_model", lambda: str(tmp_path))
    monkeypatch.setattr(model_data, "_checked", set())
    return tmp_path


@pytest.mark.parametrize(
    "name", ["nei", "bvvsedov", "equil", "xion", "eqtherm", "vmeka"]
)
def test_missing_data_raises(data_directory, name):
    model = getattr(xspec, f"XS_{name}")()
    with pytest.raises(FileNotFoundError, match=name):
        model(1.0)
    if model._xspec_kind == "add":
        with pytest.raises(FileNotFoundError, match=name):
            model.integral(1.0, 2.0)


def test_missing_data_without_manifest(data_directory, monkeypatch):
    manager = data_directory / "manager"
    monkeypatch.setattr(model_data._xspec, "get_xspath_manager", lambda: str(manager))
    monkeypatch.setattr(model_data._xspec, "get_xsversion_nei", lambda: "3.1.2")
    model_data.check_model_data("powerlaw")
    with pytest.raises(FileNotFoundError, match="apec_v3.1.2_nei_line.fits"):
        model_data.check_model_data("nei")
    for kind in ("comp", "line"):
        (data_directory / f"apec_v3.1.2_nei_{kind}.fits").touch()
    model_data.check_model_data("nei")


def test_partial_data_warns_once(data_directory, monkeypatch, recwarn):
    files = {"used.fits": (1, ""), "other.fits": (1, "")}
    monkeypatch.setattr(model_data, "_select_files", lambda names: files)
    (data_directory / "modelDataFiles.csv").touch()
    monkeypatch.setattr(
        model_data._xspec, "get_xspath_manager", lambda: str(data_directory)
    )
    (data_directory / "used.fits").touch()
    model_data.check_model_data("gadem")
    model_data.check_model_data("gadem")
    assert len(recwarn) == 1 and "other.fits" in str(recwarn[0].message)

    settings = {"NSMAXDIR": "/elsewhere"}
    monkeypatch.setattr(model_data._xspec, "get_xsxset", lambda: settings)
    (data_directory / "used.fits").unlink()
    model_data.check_model_data("nsmax")
