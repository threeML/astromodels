import os
import re
import sys
from pathlib import Path

import astropy.units as u
import numpy as np

from astromodels.core.my_yaml import my_yaml
from astromodels.functions import Function1D, FunctionMeta
from astromodels.xspec import _xspec
from astromodels.xspec._catalog import find_model_dat as _find_model_dat, model_header

# This list defines all python protected names (names which variables or attributes
# should not have)


illegal_variable_names = [
    "and",
    "assert",
    "break",
    "class",
    "continue",
    "def",
    "del",
    "elif",
    "else",
    "except",
    "exec",
    "finally",
    "for",
    "if",
    "import",
    "in",
    "is",
    "lambda",
    "not",
    "or",
    "pass",
    "print",
    "raise",
    "return",
    "try",
    "while",
    "data",
    "float",
    "int",
    "numeric",
    "array",
    "close",
    "input",
    "open",
    "range",
    "type",
    "write",
    "zeros",
    "from",
    "global",
]


def find_model_dat():
    """Find model.dat in the current HEASoft installation."""
    headas_env = os.environ.get("HEADAS")
    if not headas_env:
        raise FileNotFoundError("Set HEADAS to the XSPEC installation")
    return str(_find_model_dat(os.path.expandvars(os.path.expanduser(headas_env))))


def get_models(model_dat_path=None):
    """Parse the model.dat file from Xspec and returns a dictionary containing
    the definition of all the models.

    :param model_dat_path: the path to the model.dat file
    :return: dictionary containing the definition of all XSpec models
    """

    model_dat = (
        _xspec.get_model_catalog()
        if model_dat_path is None
        else Path(model_dat_path).read_text()
    )
    model_definitions = {}
    parameter_counts = {}

    for line in model_dat.splitlines():
        header = model_header(line)
        if header is not None:
            model_name, count, library_function, model_type, _ = header
            this_model = dict()

            this_model["description"] = (
                "The %s model from XSpec (https://heasarc.gsfc.nasa.gov/xanadu/"
                "xspec/manual/XspecModels.html)" % model_name
            )

            this_model["parameters"] = dict()

            key = model_name, library_function, model_type
            model_definitions[key] = this_model
            parameter_counts[key] = count

        else:

            # This is a parameter definition

            if len(line.split()) == 0:
                # Empty line
                continue

            # Parameters are free by default, unless they have delta < 0
            # they are switch parameters or scale parameters

            free = True

            if line[0] == "$":

                # Probably a switch parameter

                free = False

                tokens = line.split()

                if len(tokens) == 2:

                    par_name = tokens[0][1:]

                    default_value = tokens[1]

                    par_unit = ""

                    hard_minimum, soft_minimum, soft_maximum, hard_maximum = (
                        0,
                        0,
                        1e9,
                        1e9,
                    )

                elif len(tokens) == 3:

                    par_name = tokens[0][1:]

                    default_value = tokens[2]

                    par_unit = ""

                    hard_minimum, soft_minimum, soft_maximum, hard_maximum = (
                        0,
                        0,
                        1e9,
                        1e9,
                    )

                else:

                    match = re.match(r'(\S+)\s+(".+"|[a-zA-Z]+)?(.+)*', line[1:])

                    par_name, par_unit, par_spec = match.groups()

                    tokens = par_spec.split()

                    if len(tokens) == 1:

                        default_value = tokens[0]
                        par_unit = ""
                        (
                            hard_minimum,
                            soft_minimum,
                            soft_maximum,
                            hard_maximum,
                        ) = (0, 0, 1e9, 1e9)

                    else:

                        par_unit = ""

                        (
                            default_value,
                            hard_minimum,
                            soft_minimum,
                            soft_maximum,
                            hard_maximum,
                            delta,
                        ) = par_spec.split()

            else:

                # A normal parameter

                match = re.match(r'(\S+)\s+(".+"|\S+)(.+)', line)

                if match is None:

                    raise RuntimeError("Cannot parse parameter %s" % line)

                par_name, par_unit, par_spec = match.groups()

                if par_name[0] == "*":

                    # Scale parameter (always frozen)

                    par_name = par_name[1:]

                    free = False

                    tokens = par_spec.split()

                    if len(tokens) == 1:

                        default_value = tokens[0]
                        (
                            hard_minimum,
                            soft_minimum,
                            soft_maximum,
                            hard_maximum,
                            delta,
                        ) = (None, None, None, None, 0.1)

                    else:

                        (
                            default_value,
                            hard_minimum,
                            soft_minimum,
                            soft_maximum,
                            hard_maximum,
                            delta,
                        ) = par_spec.split()

                        delta = abs(float(delta))

                else:

                    (
                        default_value,
                        hard_minimum,
                        soft_minimum,
                        soft_maximum,
                        hard_maximum,
                        delta,
                    ) = par_spec.split()

                    delta = float(delta)

                    if delta <= 0:
                        free = False

                        delta = abs(delta)

            # Now fix the parameter name removing illegal characters
            # (for example 'log(A)' is not a legal name)

            par_name = re.sub(r"[\(,\)]", "_", par_name)
            par_name = re.sub(r"<", "_less_", par_name)
            par_name = re.sub(r">", "_more_", par_name)
            par_name = re.sub(r"/", "_div_", par_name)
            par_name = re.sub(r"\-", "_minus_", par_name)
            par_name = re.sub(r"\+", "_plus_", par_name)
            par_name = re.sub(r"\.", "_dot_", par_name)
            par_name = re.sub(r"@", "_at_", par_name)

            # Parameter names must be lower case
            par_name = par_name.lower()

            # Some parameters are enclosed between ", like "z"
            par_name = par_name.replace('"', "")

            # "z" is a protected name in astromodels.
            if par_name == "z":

                par_name = "redshift"

                # this is illegal because of the 2D functions
            if par_name == "y":

                par_name = "y1"

            # Check that the parameter name is not an illegal Python name
            if par_name in illegal_variable_names:

                par_name = "xs_%s" % par_name

            # Sometimes the unit is " " which is not recognized by astropy
            if par_unit:

                par_unit = par_unit.replace('"', "")

            # There are some errors in model.dat , like KeV instead of keV, and
            # ergcm/s instead of erg cm /s
            # Let's correct them
            if par_unit == "KeV":

                par_unit = "keV"

            elif par_unit == "ergcm/s":

                par_unit = "erg cm / s"

            elif par_unit == "days":

                par_unit = "day"

            elif par_unit == "z" and par_name.lower() == "redshift":

                par_unit = ""

            # There are funny units in model.dat, like "Rs" (which means
            # Schwarzschild radius) or other things so let's try to convert the
            # par_unit into an astropy.Unit instance. If that fails, use a
            # unitless unit
            try:

                _ = u.Unit(par_unit)

            except ValueError:

                # Unit not recognized

                # warnings.warn("Unit %s is not recognized by astropy." % par_unit)

                par_unit = ""

            # Make sure that this is a valid python identifier
            # by matching it with the relative regexp
            if re.match("([a-zA-Z_][a-zA-Z0-9_]*)$", par_name) is None:

                raise ValueError("Illegal identifier name %s" % (par_name))

            if hard_maximum is not None and hard_minimum is not None:

                if float(hard_maximum) < float(hard_minimum):

                    raise ValueError(
                        "Hard maximum (%s) < hard minimum (%s)"
                        % (hard_maximum, hard_minimum)
                    )

                if float(default_value) > float(hard_maximum):

                    default_value = hard_maximum

                elif float(default_value) < float(hard_minimum):

                    default_value = hard_minimum

            this_model["parameters"][par_name] = {
                "initial value": float(default_value),
                "desc": "(see https://heasarc.gsfc.nasa.gov/xanadu/xspec/manual/"
                "XspecModels.html)",
                "min": hard_minimum,
                "max": hard_maximum,
                "delta": float(delta),
                "unit": par_unit,
                "free": free,
            }

    for key, definition in model_definitions.items():
        if len(definition["parameters"]) != parameter_counts[key]:
            raise ValueError(f"Incorrect number of parameters in XSPEC model {key[0]}")
    return model_definitions


_FLUX = u.keV**-1 * u.cm**-2 * u.s**-1
_AVERAGED_MODELS = {
    "gabs",
    "expfac",
    "plabs",
    "pwab",
    "spline",
    "swind1",
    "xion",
    "zxipcf",
    "cabs",
    "wabs",
    "zwabs",
}


def _bin_values(model, parameters, low, high):
    """XSPEC needs ascending, non-overlapping bins in a single call."""
    if not low.size:
        return np.empty(0)
    if np.any(high[:-1] > low[1:]):
        return np.array([model(parameters, [a], [b])[0] for a, b in zip(low, high)])
    return model(parameters, low, high)


def _evaluate(self, x, parameters):
    quantity = isinstance(x, u.Quantity)
    energies = np.asarray(x.to_value(u.keV) if quantity else x)
    if quantity:
        parameters = tuple(parameter.value for parameter in parameters)

    flat = energies.ravel()
    ordered = np.all(flat[:-1] <= flat[1:])
    if not ordered:
        order = np.argsort(flat)
        flat = flat[order]

    additive = self._xspec_kind == "add"
    norm = 1
    if additive:
        parameters, norm = parameters[:-1], parameters[-1]
    half_width = flat / 1e5 if self._average_over_bin else 0
    values = _bin_values(self._model, parameters, flat - half_width, flat + half_width)
    if additive:
        values = values * (norm / (2 * half_width))
    if not ordered:
        restored = np.empty_like(values)
        restored[order] = values
        values = restored
    values = values.reshape(energies.shape)
    return values * self.fixed_units[1] if quantity else values


def _set_units(self, x_unit, y_unit):
    x_unit.to(u.keV)
    y_unit.to(self.fixed_units[1])


def _setup(self):
    self._fixed_units = (
        u.keV,
        _FLUX if self._xspec_kind == "add" else u.dimensionless_unscaled,
    )


def _integral(self, a, b, *args, **kwargs):
    low, high = np.broadcast_arrays(a, b)
    if (
        args
        or kwargs
        or not (np.all(low > 0) and np.all(high >= low) and np.all(np.isfinite(high)))
    ):
        return Function1D.integral(self, a, b, *args, **kwargs)

    parameters = tuple(parameter.value for parameter in self._get_parameters())
    low_flat, high_flat = low.ravel(), high.ravel()
    order = np.argsort(low_flat)
    nonzero = order[low_flat[order] != high_flat[order]]
    result = np.zeros(low.shape)
    result.flat[nonzero] = parameters[-1] * _bin_values(
        self._model, parameters[:-1], low_flat[nonzero], high_flat[nonzero]
    )
    self._integral_numerical_error = None
    return result[()] if low.ndim == 0 else result


def _integrate(self, a, b, *args, **kwargs):
    if isinstance(a, u.Quantity) and isinstance(b, u.Quantity):
        flux = self.integral(a.to_value(u.keV), b.to_value(u.keV), *args, **kwargs)
        return (flux * _FLUX * u.keV).to(self.x_unit * self.y_unit)
    return Function1D.integrate(self, a, b, *args, **kwargs)


def _make_model(model_name, model_type, definition):
    additive = model_type == "add"
    if additive:
        definition["parameters"]["norm"] = {
            "initial value": 1.0,
            "desc": "XSPEC additive normalization",
            "min": 0,
            "max": None,
            "delta": 0.1,
            "unit": "keV / (cm2 s)",
            "free": True,
            "is_normalization": True,
        }

    # FunctionMeta checks the evaluator's argument names against the catalog.
    parameters = ", ".join(definition["parameters"])
    arguments = f", {parameters}" if parameters else ""
    values = f"({parameters},)" if parameters else "()"
    namespace = {}
    exec(
        f"def evaluate(self, x{arguments}):\n"
        f"    return _evaluate(self, x, {values})\n",
        globals(),
        namespace,
    )
    namespace.update(
        __module__=__name__,
        __doc__=my_yaml.dump(definition, default_flow_style=False),
        _xspec_name=model_name,
        _xspec_kind=model_type,
        _model=staticmethod(getattr(_xspec, model_name)),
        _average_over_bin=additive or model_name in _AVERAGED_MODELS,
        _setup=_setup,
        _set_units=_set_units,
    )
    if additive:
        namespace.update(integral=_integral, integrate=_integrate)
    return FunctionMeta(f"XS_{model_name}", (Function1D,), namespace)


__all__ = []
for (model_name, symbol, model_type), definition in get_models().items():
    if model_type in {"add", "mul"} and hasattr(_xspec, model_name):
        cls = _make_model(model_name, model_type, definition)
        globals()[cls.__name__] = cls
        __all__.append(cls.__name__)
        # Older pickles refer to the generated module and the native symbol.
        sys.modules.setdefault(cls.__name__, sys.modules[__name__])
        legacy_symbol = symbol.removeprefix("c_").removeprefix("F_")
        if not hasattr(_xspec, legacy_symbol):
            setattr(_xspec, legacy_symbol, cls._model)
