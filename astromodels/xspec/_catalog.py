"""XSPEC catalog reading shared by the build and the model factory."""

import re
from pathlib import Path

_HEADER = re.compile(
    r"^\s*(\w+)\s+(\d+)\s+\S+\s+\S+\s+(\w+)\s+(add|mul|con|acn|mix|amx)\s+(.*)"
)


def model_header(line):
    match = _HEADER.match(line)
    if match is None:
        return None
    name, count, symbol, kind, options = match.groups()
    flags = [option for option in options.split() if not option.startswith("grad=")]
    return name, int(count), symbol, kind, flags[1:2] == ["1"]


def find_model_dat(headas):
    root = Path(headas).resolve()
    paths = [base / "spectral/manager/model.dat" for base in (root, root.parent)]
    for path in paths:
        if path.is_file():
            return path
    raise FileNotFoundError(f"XSPEC model.dat not found: {paths[0]} or {paths[1]}")


def build_catalog(model_dat, output):
    """Write the method table and its model definitions from the same input."""
    catalog = model_dat.read_text()
    methods = []
    for line in catalog.splitlines():
        header = model_header(line)
        if header is None:
            continue
        name, count, symbol, kind, per_spectrum = header
        if per_spectrum or kind not in {"add", "mul", "con"}:
            continue
        if symbol.startswith("C_"):
            wrapper, function = "C", symbol
        elif symbol.startswith("c_"):
            wrapper, function = "C", symbol[2:]
        elif symbol.startswith("F_"):
            wrapper, function = "DBL", symbol[2:] + "_"
        else:
            wrapper, function = "F77", symbol + "_"
        if kind == "con":
            wrapper = {"C": "CON", "F77": "CON_F77"}[wrapper]
        methods.append(f'  XSPEC_BIND("{name}", {wrapper}, {count}, {function}),\n')

    output.mkdir(parents=True, exist_ok=True)
    files = {
        "_xspec_models.hh": "".join(methods),
        "_xspec_catalog.hh": (
            f'static const char model_catalog[] = R"XSPEC({catalog})XSPEC";\n'
        ),
    }
    for filename, text in files.items():
        path = output / filename
        if not path.exists() or path.read_text() != text:
            path.write_text(text)
