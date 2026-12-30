import hashlib
import io
import os

import numpy as np
import pytest

try:
    from astromodels import xspec
    from astromodels.xspec import model_data
except ImportError:
    pytest.skip("XSPEC not available", allow_module_level=True)


def test_selective_xspec_model_data(monkeypatch, tmp_path):
    payload = b"example"
    checksum = hashlib.sha256(payload).hexdigest()
    (tmp_path / "modelDataFiles.csv").write_text(
        "filename,models,model_version,xspec_version_start,xspec_version_end,"
        "release,checksum,filesize\n"
        f'shared.fits,"meka, powerlaw",,13.0.0,,1,{checksum},7\n'
        f"future.fits,meka,,14.0.0,,1,{checksum},7\n"
        f"other.fits,bbody,,13.0.0,,1,{checksum},7\n"
        f"apec_v3.1.3_coco.fits,apec,3.1.3,12.15.0,,1,{checksum},7\n"
        f"apec_v3.1.3_nei_comp.fits,apec,3.1.3,12.15.0,,1,{checksum},7\n"
    )
    monkeypatch.setattr(model_data._xspec, "get_xspath_manager", lambda: str(tmp_path))
    directory = tmp_path / "download"
    monkeypatch.setattr(model_data._xspec, "get_xspath_model", lambda: str(directory))
    monkeypatch.setattr(model_data._xspec, "get_xsversion", lambda: "13.0.1")
    monkeypatch.setattr(model_data._xspec, "get_xsxset", dict)
    monkeypatch.setattr(model_data._xspec, "get_xsversion_atomdb", lambda: "3.1.3")
    monkeypatch.setattr(model_data._xspec, "get_xsversion_nei", lambda: "3.1.3")

    target = directory / "shared.fits"
    model = xspec.XS_meka() + xspec.XS_powerlaw()
    assert xspec.ensure_model_data(model) == {target: 7}
    assert not directory.exists()
    assert xspec.ensure_model_data("NEI") == {
        directory / "apec_v3.1.3_nei_comp.fits": 7
    }
    assert xspec.ensure_model_data("apec") == {directory / "apec_v3.1.3_coco.fits": 7}
    with monkeypatch.context() as settings:
        settings.setattr(model_data._xspec, "get_xsxset", lambda: {"APECUSENEI": "yes"})
        assert xspec.ensure_model_data("apec") == xspec.ensure_model_data("nei")
    assert xspec.ensure_model_data("phabs") == {}
    with pytest.raises(ValueError, match="Unknown XSPEC models"):
        xspec.ensure_model_data("typo")

    monkeypatch.setattr(model_data, "urlopen", lambda *a, **k: io.BytesIO(b"corrupt"))
    with pytest.raises(OSError, match="SHA-256"):
        xspec.ensure_model_data(model, dry_run=False)
    assert list(directory.iterdir()) == []

    monkeypatch.setattr(model_data, "urlopen", lambda *a, **k: io.BytesIO(payload))
    assert xspec.ensure_model_data(model, dry_run=False) == {target: 7}
    assert target.read_bytes() == payload
    assert xspec.ensure_model_data(model) == {}


def test_xspec_model_data_heasarc():
    if not os.environ.get("TEST_XSPEC_MODEL_DOWNLOAD"):
        pytest.skip("HEASARC download test is opt-in")
    assert xspec.ensure_model_data("powerlaw") == {}
    assert xspec.ensure_model_data("meka")
    xspec.ensure_model_data("meka", dry_run=False)
    assert not xspec.ensure_model_data("meka")
    flux = xspec.XS_meka()(np.array([0.5, 1.0, 2.0]))
    assert np.isfinite(flux).all() and (flux > 0).any()
