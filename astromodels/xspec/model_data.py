"""Resolve and fetch auxiliary files for installed XSPEC models."""

import csv
import hashlib
import re
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.parse import quote
from urllib.request import urlopen

from . import _xspec
from ._catalog import model_header

_DATA_URL = "https://heasarc.gsfc.nasa.gov/FTP/software/xspec/spectral/modelData/"
_APEC_MODELS = {
    prefix + name
    for prefix in ("", "b", "t", "bt")
    for name in ("apec", "vapec", "vvapec")
}


def _version(value):
    # The HEASARC manifest also has versions like 12.9.0i and 12.14.0x.
    return tuple(map(int, re.match(r"\d+\.\d+\.\d+", value).group().split(".")))


def _database(filename):
    name = filename.casefold()
    if name.startswith("spex_"):
        return "spex"
    if name.startswith("apec_"):
        if name.endswith(("_eigen.fits", "_ionbal.fits")):
            return "shared"
        return "nei" if "_nei_" in name else "atomdb"
    return None


def _download(filename, target, size, checksum):
    temporary = None
    try:
        digest = hashlib.sha256()
        written = 0
        with NamedTemporaryFile(dir=target.parent, delete=False) as output:
            temporary = Path(output.name)
            with urlopen(_DATA_URL + quote(filename), timeout=30) as response:
                for chunk in iter(lambda: response.read(1024 * 1024), b""):
                    written += len(chunk)
                    if written > size:
                        raise OSError(f"Unexpected size for XSPEC file {filename}")
                    digest.update(chunk)
                    output.write(chunk)
        if written != size or digest.hexdigest() != checksum:
            raise OSError(f"Size or SHA-256 mismatch for XSPEC file {filename}")
        temporary.replace(target)
    finally:
        if temporary is not None:
            temporary.unlink(missing_ok=True)


def ensure_model_data(models, *, dry_run=True):
    """Return missing XSPEC data as ``{destination: size_in_bytes}``.

    Pass an XSPEC name (e.g. ``"meka"``), a model instance, a composite
    expression, or an iterable of these. Set ``dry_run=False`` to fetch the
    listed files. Downloads are verified and published atomically. Existing
    files are checked by size. Set MDATADIR before importing XSPEC to use a
    writable data directory outside the HEASoft installation.
    """
    if isinstance(models, str) or hasattr(models, "name"):
        models = [models]
    components = (
        component
        for model in models
        for component in getattr(model, "functions", (model,))
    )
    names = set()
    for component in components:
        name = (
            component
            if isinstance(component, str)
            else getattr(component, "_xspec_name", None)
        )
        if name is not None:
            names.add(name.casefold().removeprefix("xs_"))
    if not names:
        return {}
    catalog_names = {
        header[0].casefold()
        for line in _xspec.get_model_catalog().splitlines()
        if (header := model_header(line))
    }
    if names - catalog_names:
        raise ValueError(
            f"Unknown XSPEC models: {', '.join(sorted(names - catalog_names))}"
        )

    manifest = Path(_xspec.get_xspath_manager()) / "modelDataFiles.csv"
    if not manifest.is_file():
        raise FileNotFoundError(
            f"XSPEC does not provide a model-data manifest at {manifest}"
        )

    version = _version(_xspec.get_xsversion())
    settings = _xspec.get_xsxset()
    apec_database = "atomdb"
    if settings.get("APECUSESPEX", "").lower() == "yes":
        apec_database = "spex"
    elif settings.get("APECUSENEI", "").lower() == "yes":
        apec_database = "nei"
    # HEASARC groups the NEI tables under APEC, including for the shock models.
    needs_nei = any(name.endswith(("nei", "pshock", "sedov")) for name in names)
    needs_apec = bool(names & _APEC_MODELS)
    needed_databases = {apec_database} if needs_apec else set()
    if needs_nei:
        needed_databases.add("nei")
    available_databases = set()
    selected = {}
    with manifest.open(newline="") as stream:
        for row in csv.DictReader(stream):
            filename = row["filename"]
            database = _database(filename)
            labels = {label.strip().casefold() for label in row["models"].split(",")}
            # APEC uses xset; other plasma models can select a database
            # with a parameter, so retain their manifest entries.
            if database is not None:
                labels -= _APEC_MODELS
            for_apec = needs_apec and database == apec_database
            for_nei = (needs_nei or (needs_apec and apec_database == "nei")) and (
                database in {"nei", "shared"}
            )
            if names.isdisjoint(labels) and not (for_apec or for_nei):
                continue
            start, end = row["xspec_version_start"], row["xspec_version_end"]
            if _version(start) > version:
                continue
            if database in {"atomdb", "nei", "spex"}:
                needed_databases.add(database)
                getter = getattr(_xspec, f"get_xsversion_{database}", None)
                if getter is None or row["model_version"] != getter():
                    continue
            elif row["release"] != "1" and (not end or end == "Unknown"):
                continue
            if end not in {"", "Unknown"} and _version(end) < version:
                continue
            if filename in {"", ".", ".."} or Path(filename).name != filename:
                raise ValueError(f"Invalid XSPEC data filename: {filename!r}")
            available_databases.add(database)
            selected[filename] = int(row["filesize"]), row["checksum"].lower()

    if needed_databases - available_databases:
        databases = ", ".join(sorted(needed_databases - available_databases))
        raise ValueError(
            f"No compatible XSPEC model files for the configured {databases}"
        )

    directory = Path(_xspec.get_xspath_model())
    missing = {}
    for filename, (size, checksum) in selected.items():
        target = directory / filename
        if target.is_file() and target.stat().st_size == size:
            continue
        missing[target] = size
        if not dry_run:
            directory.mkdir(parents=True, exist_ok=True)
            _download(filename, target, size, checksum)
    return missing
