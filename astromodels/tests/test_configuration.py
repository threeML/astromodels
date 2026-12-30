import pytest
import yaml
from omegaconf import OmegaConf

from astromodels.utils.config_structure import Config
from astromodels.utils.configuration import update_config_with_user_configs


def test_user_configuration(monkeypatch, tmp_path):
    monkeypatch.setenv("ASTROMODELS_CONFIG", str(tmp_path))
    dummy_config = OmegaConf.structured(Config)
    configs = [
        {"logging": {"usr": "off", "startup_warnings": "off"}},
    ]

    for i, c in enumerate(configs):
        path = tmp_path / f"conf_{i}.yml"

        with path.open("w") as f:
            yaml.dump(stream=f, data=c, Dumper=yaml.SafeDumper)
    with pytest.warns(DeprecationWarning):
        update_config_with_user_configs(dummy_config)
