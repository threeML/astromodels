"""Resolve and fetch auxiliary files for installed XSPEC models."""

import csv
import hashlib
import re
import warnings
from pathlib import Path
from tempfile import NamedTemporaryFile
from urllib.parse import quote
from urllib.request import urlopen

from . import _xspec
from ._catalog import model_header

_DATA_URL = "https://heasarc.gsfc.nasa.gov/FTP/software/xspec/spectral/modelData/"
_APEC_MODELS = {
    broadening + abundances + temperature + "apec"
    for broadening in ("", "b")
    for abundances in ("", "v", "vv")
    for temperature in ("", "t")
} | {"nlapec", "rsapec", "rsvapec", "rsvvapec"}
# Models which read the files of another model without being in the manifest.
_SHARED_DATA = {
    "compth": "eqpair",
    "eqtherm": "eqpair",
    "hatm": "carbatm",
    "kerrd": "laor",
    "laor2": "laor",
    "vmeka": "meka",
    **dict.fromkeys(
        (
            "c6mekl",
            "c6pmekl",
            "c6pvmkl",
            "c6vmekl",
            "cemekl",
            "cevmkl",
            "mkcflow",
            "vmcflow",
        ),
        "mekal",
    ),
}
# Models which fail or end the process if any file is missing. The names are only used
# if XSPEC has no manifest (before 13).
_FILES = {
    "eqpair": tuple(
        f"{name}.fits"
        for name in "azcomp azecomp azntc azpp brem clt2 comp htc ltcz thrm".split()
    ),
    "ismabs": ("IsmabsAtomicData.fits",),
    "kerrdisk": ("kerrtable.fits",),
    "laor": ("ari.mod",),
    "meka": tuple(
        f"{name}.fits"
        for name in "cafelines conemx ionis karlat linefile recomb".split()
    ),
    "xion": ("xiondata.fits",),
}
_checked = set()


def _needs_nei(name):
    return name.endswith(("nei", "pshock", "sedov", "equil"))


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

    directory = Path(_xspec.get_xspath_model())
    missing = {}
    for filename, (size, checksum) in _select_files(names).items():
        target = directory / filename
        if target.is_file() and target.stat().st_size == size:
            continue
        missing[target] = size
        if not dry_run:
            directory.mkdir(parents=True, exist_ok=True)
            _download(filename, target, size, checksum)
    return missing


def _select_files(names):
    """Return the manifest entries of the models as {filename: (size, checksum)}."""
    catalog_names = {
        header[0].casefold()
        for line in _xspec.get_model_catalog().splitlines()
        if (header := model_header(line))
    }
    if names - catalog_names:
        raise ValueError(
            f"Unknown XSPEC models: {', '.join(sorted(names - catalog_names))}"
        )

    names = {_SHARED_DATA.get(name, name) for name in names}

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
    needs_nei = any(map(_needs_nei, names))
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

    return selected


def _files_without_manifest(name):
    source = _SHARED_DATA.get(name, name)
    if source in _FILES:
        return _FILES[source]
    if _needs_nei(name):
        version, kinds = _xspec.get_xsversion_nei(), ("nei_comp", "nei_line")
    elif name in _APEC_MODELS and not {"APECUSENEI", "APECUSESPEX"} & set(
        _xspec.get_xsxset()
    ):
        version, kinds = _xspec.get_xsversion_atomdb(), ("coco", "line")
    else:
        return ()
    if not re.fullmatch(r"[\d.]+", version):
        # The user selected files by path.
        return ()
    return tuple(f"apec_v{version}_{kind}.fits" for kind in kinds)


def check_model_data(name):
    """Raise if a model would run without its data files.

    XSPEC itself crashes the interpreter or silently returns zeros. Warn only if
    some of the files are available, since the parameters can select among them.
    """
    settings = _xspec.get_xsxset()
    directory = _xspec.get_xspath_model()
    state = (
        name,
        directory,
        _xspec.get_xsversion_atomdb(),
        _xspec.get_xsversion_nei(),
        frozenset(settings.items()),
    )
    if state in _checked:
        return
    # Settings like NSMAXDIR point a model to files outside the data directory.
    if any("DIR" in key for key in settings):
        return

    key = name.casefold()
    has_manifest = (Path(_xspec.get_xspath_manager()) / "modelDataFiles.csv").is_file()
    if has_manifest:
        try:
            files = _select_files({key})
        except ValueError:
            # The manifest does not know the configured database, e.g. a custom one.
            files = ()
    else:
        files = _files_without_manifest(key)

    missing = [file for file in files if not (Path(directory) / file).is_file()]
    if missing:
        needs_all = (
            _needs_nei(key)
            or key in _APEC_MODELS
            or _SHARED_DATA.get(key, key) in _FILES
        )
        # Only the Sedov models read the ionization balance.
        required = [
            file
            for file in missing
            if key.endswith("sedov") or not file.endswith("_ionbal.fits")
        ]
        message = f"XSPEC model {name} is missing data files in {directory}: "
        message += ", ".join(missing)
        if has_manifest:
            message += (
                ". Download them with astromodels.xspec.ensure_model_data"
                f'("{name}", dry_run=False)'
            )
        else:
            message += ". Install the model data of your XSPEC version"
        if required and (needs_all or len(missing) == len(files)):
            raise FileNotFoundError(message)
        warnings.warn(
            f"{message}. The results can be wrong if the parameters select them.",
            UserWarning,
            stacklevel=2,
        )
    _checked.add(state)
