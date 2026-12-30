import pickle
from pathlib import Path

import astropy.units as u
import numpy as np
import pytest

from astromodels import Model, PointSource, Powerlaw, clone_model, load_model

try:

    from astromodels.xspec import XS_bbody, XS_phabs, XS_powerlaw, _xspec
    from astromodels.xspec.factory import (
        find_model_dat,
        get_models,
    )

except (ImportError, ModuleNotFoundError):

    has_XSPEC = False

else:

    has_XSPEC = True

# This defines a decorator which can be applied to single tests to
# skip them if the condition is not met
skip_if_xspec_is_not_available = pytest.mark.skipif(
    not has_XSPEC, reason="XSPEC not available"
)


@skip_if_xspec_is_not_available
def test_xspec_load():
    s = XS_phabs() * XS_powerlaw() + XS_bbody()
    expected = s(1.0)
    assert np.isfinite(expected)
    s.set_units(u.keV, 1 / (u.keV * u.cm**2 * u.s))
    assert s(1.0 * u.keV).value == pytest.approx(expected)


@skip_if_xspec_is_not_available
def test_xspec_saving(tmp_path):

    s = XS_powerlaw() + XS_bbody()

    ps = PointSource("test", 0, 0, spectral_shape=s)

    model = Model(ps)

    _ = clone_model(model)

    filename = tmp_path / "_test_xspec_model.yml"

    model.save(filename)

    _ = load_model(filename)

    p = Path(filename)

    p.unlink()


@skip_if_xspec_is_not_available
def test_xspec_legacy_pickle(monkeypatch):
    with monkeypatch.context() as legacy:
        legacy.setattr(XS_powerlaw, "__module__", "XS_powerlaw")
        serialized = pickle.dumps(XS_powerlaw(phoindex=2, norm=3))
    restored = pickle.loads(serialized)
    assert isinstance(restored, XS_powerlaw)
    assert restored(2.0) == pytest.approx(0.75)


@skip_if_xspec_is_not_available
def test_find_model_dat(monkeypatch):
    model_dat_path = find_model_dat()
    assert Path(model_dat_path).is_file(), "model.dat file path is not a file"

    monkeypatch.setenv("HEADAS", "/")
    with pytest.raises(FileNotFoundError):
        find_model_dat()


@skip_if_xspec_is_not_available
def test_get_models():
    model_definitions = get_models(find_model_dat())
    assert isinstance(model_definitions, dict)

    # the gaussian line should be available in all versions supported
    assert (
        "agauss",
        "C_agauss",
        "add",
    ) in model_definitions.keys(), "agauss not in model.dat"


@skip_if_xspec_is_not_available
def test_generated_bindings():
    from astromodels import xspec
    from astromodels.xspec._catalog import model_header

    for line in _xspec.get_model_catalog().splitlines():
        header = model_header(line)
        if header is None:
            continue
        name, _, _, kind, per_spectrum = header
        supported = not per_spectrum and kind in {"add", "mul"}
        assert hasattr(xspec, f"XS_{name}") == supported


@skip_if_xspec_is_not_available
def test_xspec_evaluation_and_integration():
    model = XS_powerlaw(phoindex=2, norm=3)
    energies = np.array([4.0, 1.0, 1.0, 2.0])
    np.testing.assert_allclose(model(energies), 3 / energies**2, rtol=1e-8)
    assert model.integral(1.0, 2.0) == pytest.approx(1.5)
    assert model.integral(2.0, 1.0) == pytest.approx(-1.5)
    np.testing.assert_allclose(
        model.integral([2.0, 1.0, 4.0], [4.0, 4.0, 4.0]), [0.75, 2.25, 0.0]
    )
    model.set_units(u.MeV, u.keV**-1 * u.cm**-2 * u.s**-1)
    flux = model.integrate(1.0 * u.keV, 0.002 * u.MeV)
    assert flux.to_value(u.cm**-2 * u.s**-1) == pytest.approx(1.5)


@skip_if_xspec_is_not_available
def test_xspec_nested_combinations():
    with pytest.warns(UserWarning, match=r"XSPEC model types add \* add"):
        XS_powerlaw() * (2 * XS_bbody())
    with pytest.warns(UserWarning, match=r"XSPEC model types mul \+ mul"):
        (XS_phabs() * XS_phabs()) + XS_phabs()
    assert np.isfinite((XS_phabs() * (XS_powerlaw() + Powerlaw()))(1.0))
