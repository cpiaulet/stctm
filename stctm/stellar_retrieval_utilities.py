# -*- coding: utf-8 -*-
"""
Created on Wed May 10 12:34:45 2023

@author: caroline

Stellar retrieval utility functions
"""

import numpy as np
import matplotlib.pyplot as plt
import astropy.constants as const
import pdb
import emcee
import corner
import warnings
import astropy.table as table
import h5py
import matplotlib.ticker as ticker
from copy import deepcopy
import pandas as pd
import astropy.io as aio
import matplotlib.gridspec as gridspec
from astropy.convolution import convolve, Gaussian1DKernel
import stctm.pytransmspec as ptspec

import configparser
import argparse
import shutil
import os
import re
import json
from pathlib import Path
from datetime import datetime
try:
    import tomllib as tomli  # Py 3.11+
except Exception:
    import tomli             # backwards-compatible

##  --- Constants --- #

c = const.c.value
h = const.h.value


##  --- Processing inputs --- #

class CaseInsensitiveDict(dict):
    """
    Dictionary with case-insensitive string keys, used for the sections of legacy INI
    files: configparser stores keys in lower case, while the code looks them up with
    their original names (e.g. "Teffstar"), as ``configparser.get`` used to.
    """

    def __init__(self, data=()):
        super().__init__()
        for k, v in dict(data).items():
            self[k] = v

    def __setitem__(self, key, value):
        super().__setitem__(key.lower(), value)

    def __getitem__(self, key):
        return super().__getitem__(key.lower())

    def __contains__(self, key):
        return super().__contains__(key.lower())

    def get(self, key, default=None):
        return super().get(key.lower(), default)


def config_get(cfg, table, key, default=None, required=True):
    """
    Helper to fetch nested TOML keys.

    Parameters
    ----------
    cfg: dict of parameter values
    table: subsection in the TOML file
    key: key to fetch
    default: default value
    required: boolean: if True, raise error if the entry is missing.

    Returns
    -------
    Fetched value for the key in the cfg file
    """
    if table not in cfg:
        if required:
            raise KeyError(f"Missing [{table}] table in config.")
        return default
    t = cfg[table]
    if key not in t:
        if required:
            raise KeyError(f"Missing key '{key}' in [{table}]")
        return default
    return t[key]

def is_toml_path(path):
    """
    True if the configuration file ``path`` is in TOML format, False for a legacy INI file.

    The format is given by the extension (``.toml`` or ``.ini``). For other extensions,
    e.g. the copies of the configuration file saved with the results (``.py``), the file
    is read to check whether it is valid TOML.
    """
    ext = os.path.splitext(str(path))[1].lower()
    if ext in {".toml", ".tml", ".tom"}:
        return True
    if ext in {".ini", ".cfg"}:
        return False
    try:
        with open(path, "rb") as f:
            tomli.load(f)
        return True
    except (tomli.TOMLDecodeError, UnicodeDecodeError):
        return False


# parameters of the configuration files that are paths to files
# (relative paths are relative to the folder of the configuration file)
CONFIG_PATH_KEYS = ["path_to_spec", "stmodfile", "path_to_stellar_spec_ts", "path_save_median_spectrum"]
# among those, the files written by the code (only their folder has to exist)
CONFIG_OUTPUT_PATH_KEYS = ["path_save_median_spectrum"]


def path_is_usable(path, is_output=False):
    """True if ``path`` exists (or, for a file to be written, if its folder exists)."""
    path = Path(path)
    return path.parent.is_dir() if is_output else path.exists()


def resolve_config_paths(params, config_path, overridden=()):
    """
    Make the file paths in ``params`` absolute (in place).

    Relative paths read from the configuration file are relative to the folder of the
    configuration file. If a path does not exist there but does relative to the current
    working directory (as in earlier versions of *stctm*), the latter is used and a
    message is printed. Paths given as overrides (command line or ``overrides``) are
    relative to the current working directory.

    Parameters
    ----------
    params : dict
        Parameters read from the configuration file (modified in place).
    config_path : str or pathlib.Path
        Path to the configuration file.
    overridden : collection of str, optional
        Names of the parameters that were given as overrides.

    Returns
    -------
    dict
        ``{name: absolute path}`` for each path that was changed.
    """
    config_dir = Path(config_path).resolve().parent
    resolved = dict()
    for key in CONFIG_PATH_KEYS:
        value = params.get(key)
        if not isinstance(value, str) or value.strip() == "":
            continue
        path = Path(value).expanduser()
        if path.is_absolute():
            new = path
        elif key in overridden:
            new = Path.cwd() / path
        else:
            new = config_dir / path
            is_output = key in CONFIG_OUTPUT_PATH_KEYS
            if not path_is_usable(new, is_output) and path_is_usable(Path.cwd() / path, is_output):
                new = Path.cwd() / path
                print(f"Note: {key} = '{value}' was not found relative to the folder of the "
                      f"configuration file ({config_dir}), using the current working directory "
                      f"instead: {new.resolve()}")
        new = str(new.resolve())
        if new != value:
            params[key] = new
            resolved[key] = new
    return resolved


def make_results_folder(results_root, name):
    """
    Create the folder where the outputs of a run are saved, and return its path.

    The date and time are appended to the folder name (e.g.
    ``<name>_20261202_15h43m31s``), so that each run gets its own folder and earlier
    results are never overwritten. If a folder with that name already exists (runs
    started within the same second), ``_2``, ``_3``, ... is appended.

    Parameters
    ----------
    results_root : str or pathlib.Path
        Parent folder (created if needed).
    name : str
        Name of the run.

    Returns
    -------
    pathlib.Path
    """
    results_root = Path(results_root)
    results_root.mkdir(parents=True, exist_ok=True)

    base = name + "_" + datetime.now().strftime("%Y%m%d_%Hh%Mm%Ss")
    folder = results_root / base
    number = 1
    while True:
        try:
            folder.mkdir()
            return folder
        except FileExistsError:
            number += 1
            folder = results_root / f"{base}_{number}"


def config_changes_for_run(applied, resolved_paths, key_sections):
    """
    Combine the parameters set as overrides and the file paths made absolute into
    ``{name: (section, value, reason)}``, with ``reason`` "override" or "path"
    (see :func:`write_overrides_to_config`).
    """
    changes = {k: (key_sections[k], v, "override") for k, v in applied.items()}
    for k, v in resolved_paths.items():
        changes[k] = (key_sections[k], v, changes[k][2] if k in changes else "path")
    return changes


def config_value_to_text(v, use_toml):
    """Format a parameter value as it would be written in a TOML or INI configuration file."""
    if isinstance(v, np.generic):
        v = v.item()
    if isinstance(v, np.ndarray):
        v = v.tolist()
    if use_toml:
        if v is None:
            return '""'
        if isinstance(v, bool):
            return "true" if v else "false"
        if isinstance(v, (int, float)):
            return repr(v)
        if isinstance(v, (list, tuple)):
            return "[" + ", ".join(config_value_to_text(x, True) for x in v) + "]"
        return json.dumps(str(v), ensure_ascii=False)  # quoted string
    # legacy INI format
    if v is None:
        return ""
    if isinstance(v, (list, tuple)):
        if any(isinstance(x, (list, tuple)) for x in v):
            # list of ranges: "min1_max1|min2_max2"
            return "|".join(config_value_to_text(x, False) for x in v)
        # range: "min_max"
        return "_".join(str(x) for x in v)
    return str(v)


def write_overrides_to_config(config_path, applied_overrides, use_toml=None):
    """
    Write parameter overrides (e.g. given on the command line) into a configuration file.

    Used on the copy of the configuration file saved with the results, so that it
    contains the values actually used for the run. Each overridden line is kept as a
    comment above the new value; parameters missing from the file are added to their
    section. File paths are written as absolute paths, so that the copy can be used
    from any folder. A summary comment is added at the top of the file.

    Parameters
    ----------
    config_path : str or pathlib.Path
        Configuration file to modify in place.
    applied_overrides : dict
        ``{name: (section, value, reason)}``, as returned by the parsers with
        ``return_overrides=True``. ``reason`` is "override" for parameters set on the
        command line or with ``overrides``, and "path" for relative file paths made
        absolute (``(section, value)`` entries are treated as overrides).
    use_toml : bool or None, optional
        Whether the file is in TOML (True) or legacy INI (False) format.
        Default: guessed from the extension of ``config_path``.
    """
    if not applied_overrides:
        return
    if use_toml is None:
        use_toml = is_toml_path(config_path)

    config_path = str(config_path)
    with open(config_path) as f:
        lines = f.read().splitlines()

    def norm_section(name):
        return name.replace("_", " ").strip().lower()

    entries = {k: (tuple(v) + ("override",))[:3] for k, v in applied_overrides.items()}
    for key, (section, value, reason) in entries.items():
        text = config_value_to_text(value, use_toml)
        key_re = re.compile(rf"^(\s*){re.escape(key)}\s*[=:]", re.IGNORECASE if not use_toml else 0)
        ind = next((i for i, line in enumerate(lines) if key_re.match(line)), None)

        if ind is not None:
            indent = key_re.match(lines[ind]).group(1)
            # TOML arrays may continue over several lines
            last = ind
            if use_toml:
                depth = lines[ind].split("=", 1)[1].count("[") - lines[ind].split("=", 1)[1].count("]")
                while depth > 0 and last + 1 < len(lines):
                    last += 1
                    depth += lines[last].count("[") - lines[last].count("]")
            old = ["# " + line.strip() for line in lines[ind:last + 1]]
            if reason == "path":
                old[-1] += "    <- path in the original file, written as an absolute path"
            else:
                old[-1] += "    <- value in the original file, overridden for this run"
            lines[ind:last + 1] = old + [f"{indent}{key} = {text}"]
        else:
            new = ["# added for this run (override, not in the original file)", f"{key} = {text}"]
            header = next((i for i, line in enumerate(lines)
                           if re.match(r"^\s*\[([^\[\]]+)\]\s*$", line)
                           and norm_section(re.match(r"^\s*\[([^\[\]]+)\]", line).group(1)) == norm_section(section)),
                          None)
            if header is not None:
                lines[header + 1:header + 1] = new
            else:
                name = section.replace(" ", "_") if use_toml else section.replace("_", " ")
                lines += ["", f"[{name}]"] + new

    header = ["# Copy of the configuration file used for this run."]
    summary = ", ".join(f"{k} = {config_value_to_text(v, use_toml)}"
                        for k, (s, v, reason) in entries.items() if reason == "override")
    if summary:
        header += [f"# Parameters overridden for this run (command line or Python): {summary}"]
    paths = ", ".join(k for k, (s, v, reason) in entries.items() if reason == "path")
    if paths:
        header += [f"# File paths written as absolute paths: {paths}"]
    lines = header + [""] + lines

    with open(config_path, "w") as f:
        f.write("\n".join(lines) + "\n")


def str2bool(v):
    """
    Convert a command-line style string (or a bool) to a bool.

    Parameters
    ----------
    v : str or bool
        Value to convert. Accepted strings (case-insensitive):
        true/false, t/f, yes/no, y/n, 1/0, on/off.

    Returns
    -------
    bool
    """
    if isinstance(v, bool):
        return v
    s = str(v).strip().lower()
    if s in ("true", "t", "yes", "y", "1", "on"):
        return True
    if s in ("false", "f", "no", "n", "0", "off"):
        return False
    raise argparse.ArgumentTypeError(f"Expected a boolean value (True/False), got '{v}'.")

def parse_all_input_iniFile(iniFile, argv=None, overrides=None, return_overrides=False):
    """
    Parse a TOML (new, preferred) file,
    or a legacy INI configuration file and command-line style arguments into a parameter dictionary.

    Parameters
    ----------
    iniFile : str or pathlib.Path
        Path to the TOML (or legacy INI) configuration file
    argv : list of str or None, optional
        Command-line style overrides (e.g. "-nsteps=2000"). If None (default),
        they are read from sys.argv, which is the behavior used by the command-line tools.
        Pass argv=[] when calling from Python (e.g. a script or Jupyter notebook)
        so that unrelated command-line arguments are ignored.
    overrides : dict or None, optional
        Parameter values that replace those read from the configuration file
        (e.g. ``{"nsteps": 2000, "ncpu": 8}``). Keys must be valid parameter names.
        Applied after ``argv``.
    return_overrides : bool, optional
        If True, also return the parameters set through ``argv`` or ``overrides``
        and the file paths made absolute (see Returns), e.g. to write them into the
        copy of the configuration file saved with the results
        (:func:`write_overrides_to_config`).

    Returns
    -------
    params : dict
        A dictionary where keys are parameter names and values are parsed from the INI file.
        This dictionary can be used directly in downstream modeling and fitting code (after a bit of further parsing).
        File paths are absolute: relative paths in the configuration file are relative to
        its folder (see :func:`resolve_config_paths`).
    applied_overrides : dict
        Only if ``return_overrides`` is True. ``{name: (section, value, reason)}`` for
        each parameter set through ``argv`` or ``overrides`` (``reason`` "override"),
        and each relative file path made absolute (``reason`` "path"), with ``section``
        the configuration file section it belongs to.
    """

    iniFile = str(iniFile)

    # Detect format (TOML, or legacy INI)
    use_toml = is_toml_path(iniFile)

    if use_toml:
        with open(iniFile, "rb") as f:
            cfg = tomli.load(f)
    else:
        # implementation for the previously used "ini" files
        cfp = configparser.ConfigParser()
        cfp.read(iniFile)
        # (keys are looked up case-insensitively, as configparser stores them in lower case)
        sections = {"paths_and_labels": "paths and labels", "stellar_params": "stellar params",
                    "stellar_models": "stellar models", "MCMC_params": "MCMC params",
                    "priors": "priors", "plotting": "plotting"}
        cfg = {name: CaseInsensitiveDict(cfp.items(sec) if cfp.has_section(sec) else {})
               for name, sec in sections.items()}
        # Cast booleans
        if "save_fit" in cfg["paths_and_labels"]:
            cfg["paths_and_labels"]["save_fit"] = cfp.getboolean("paths and labels", "save_fit")
        for k in (
        "parallel", "fitspot", "fitfac", "fitThet", "fitTphot", "fitlogg_phot", "fitlogg_het", "fitDscale"):
            if k in cfg["MCMC_params"]:
                cfg["MCMC_params"][k] = cfp.getboolean("MCMC params", k)

    # Build argparse using config defaults to enable CLI overrides
    parser = argparse.ArgumentParser(description='Inputs for stellar contamination retrieval.')

    # remember the configuration file section of each parameter
    key_sections = dict()
    def cget(section, key, **kwargs):
        key_sections[key] = section
        return config_get(cfg, section, key, **kwargs)

    # --- [paths_and_labels] ---
    parser.add_argument('-path_to_spec', default=cget('paths_and_labels', 'path_to_spec'))
    parser.add_argument('-spec_format', default=cget('paths_and_labels', 'spec_format'))
    parser.add_argument('-stmodfile', default=cget('paths_and_labels', 'stmodfile'))
    parser.add_argument('-save_fit', type=str2bool, default=bool(cget('paths_and_labels', 'save_fit')))
    parser.add_argument('-res_suffix', default=cget('paths_and_labels', 'res_suffix'))

    # --- [stellar_params] ---
    parser.add_argument('-Teffstar', type=float, default=float(cget('stellar_params', 'Teffstar')))
    parser.add_argument('-feh', type=float, default=float(cget('stellar_params', 'feh')))
    parser.add_argument('-loggstar', type=float, default=float(cget('stellar_params', 'loggstar')))
    parser.add_argument('-logg_phot_source', default=cget('stellar_params', 'logg_phot_source'))
    parser.add_argument('-logg_phot_value', type=float,
                        default=float(cget('stellar_params', 'logg_phot_value')))
    parser.add_argument('-logg_het_default_source',
                        default=cget('stellar_params', 'logg_het_default_source'))
    parser.add_argument('-logg_het_value', type=float,
                        default=float(cget('stellar_params', 'logg_het_value')))

    # --- [stellar_models] ---
    parser.add_argument('-logg_range', default=cget('stellar_models', 'logg_range'))
    parser.add_argument('-loggstep', type=float, default=float(cget('stellar_models', 'loggstep')))
    parser.add_argument('-Teff_range', default=cget('stellar_models', 'Teff_range'))
    parser.add_argument('-Teffstep', type=float, default=float(cget('stellar_models', 'Teffstep')))
    parser.add_argument('-resPower_target', type=int,
                        default=int(cget('stellar_models', 'resPower_target')))
    parser.add_argument('-wave_range', default=cget('stellar_models', 'wave_range'))

    # --- [MCMC_params] ---
    parser.add_argument('-parallel', type=str2bool, default=bool(cget('MCMC_params', 'parallel')))
    parser.add_argument('-ncpu', type=int, default=int(cget('MCMC_params', 'ncpu')))
    parser.add_argument('-nsteps', type=int, default=int(cget('MCMC_params', 'nsteps')))
    parser.add_argument('-frac_burnin', type=float, default=float(cget('MCMC_params', 'frac_burnin')))
    for param in ['fitspot', 'fitfac', 'fitThet', 'fitTphot', 'fitlogg_phot', 'fitlogg_het', 'fitDscale']:
        parser.add_argument(f'-{param}', type=str2bool, default=bool(cget('MCMC_params', param)))

    # --- [priors] ---
    parser.add_argument('-gaussparanames', default=cget('priors', 'gaussparanames'))
    parser.add_argument('-hyperp_gausspriors', default=cget('priors', 'hyperp_gausspriors'))
    parser.add_argument('-fitLogfSpotFac', default=cget('priors', 'fitLogfSpotFac'))
    parser.add_argument('-hyperp_logpriors', default=cget('priors', 'hyperp_logpriors'))

    # --- [plotting] ---
    parser.add_argument('-pad', type=float, default=float(cget('plotting', 'pad')))
    parser.add_argument('-target_resP', type=int, default=int(cget('plotting', 'target_resP')))

    # Parse (argv=None falls back to sys.argv, as for the command-line tools)
    args, unknown = parser.parse_known_args(argv)
    params = deepcopy(args.__dict__)

    # parameters given explicitly in argv: parse again without the defaults
    for action in parser._actions:
        if action.dest in params:
            action.default = argparse.SUPPRESS
    explicit, _ = parser.parse_known_args(argv)
    applied = dict(vars(explicit))

    # Apply overrides provided as arguments
    if overrides:
        bad_keys = [k for k in overrides if k not in params]
        if bad_keys:
            raise KeyError(f"Unknown parameter(s) in overrides: {bad_keys}. "
                           f"Valid names are: {sorted(params)}")
        for k, v in overrides.items():
            # keep True/False options as bools even if given as strings (e.g. "False")
            params[k] = str2bool(v) if isinstance(params[k], bool) else v
            applied[k] = params[k]

    # Normalize list-like fields
    for key in ("logg_range", "wave_range"):
        v = params[key]
        if isinstance(v, str):
            params[key] = v  # legacy "min_max" strings handled downstream
        else:
            params[key] = list(v)
    if isinstance(params["Teff_range"], (list, tuple)):
        params["Teff_range"] = list(params["Teff_range"])

    # Gaussian priors given as strings in legacy INI files ("Tphot", "2566_70")
    normalize_gaussian_inputs(params)

    if params["parallel"] is False:
        params["ncpu"] = 1

    # file paths: relative to the folder of the configuration file
    resolved_paths = resolve_config_paths(params, iniFile, overridden=applied)

    if return_overrides:
        return params, config_changes_for_run(applied, resolved_paths, key_sections)
    return params


def init_default_and_fitted_param(Tphot, met, logg_phot,
                                  fitspot=True, fitfac=True,
                                  fitThet=False, fitTphot=False, fitDscale=False,
                                  fitlogg_phot=False,
                                  fitlogg_het=False,
                                  fitLogfSpotFac=[0, 0],
                                  Dscale_guess=7000, logg_het_guess=None):
    """

    Initialize default and fitted parameters.

    Parameters
    ----------
    Tphot : float
        photosphere temperature in K.
    met : float
        log stellar metallicity.
    logg_phot : float
        log surface gravity of the star (photosphere)
    fitspot : bool
        True to include spots in the model.
    fitfac : bool
        True to include faculae in the mode.
    fitThet : bool
        True to fit temperature(s) of heterogeneity(ies).
    fitTphot : bool
        True to fit stellar photosphere temperature
    fitDscale : bool
        True to fit for the scaling factor D. Default is False.
    fitlogg_phot : bool
        True to fit for logg_phot. Default is False.
    fitlogg_het : bool
        True to fit for logg_het. Default is False.
    fitLogfSpotFac : list of bool
        list of two bools, first is True if fspot is fitted in log space, second is True if ffac is fitted in log space.
    Dscale_guess : float
        Initial guess for Dscale parameter. Default is 7000.
    logg_het_guess : float
        Initial guess for logg_het. Default is None.

    Returns
    -------
    dict of default param values and list of fitted parameters.

    """
    param = dict()
    fitparanames = []
    param["Tphot"] = Tphot
    param["met"] = met
    param['logg_phot'] = logg_phot
    if logg_het_guess is None:
        param["dlogg_het"] = 0.
        param['logg_het'] = logg_phot
    else:
        param['logg_het'] = logg_het_guess
        param["dlogg_het"] = logg_het_guess - logg_phot
    param["deltaTspot"] = -150.
    param["deltaTfac"] = 150.
    param["Tspot"] = param["Tphot"] - 150.
    param["Tfac"] = param["Tphot"] + 150.
    param["Dscale"] = Dscale_guess

    if fitspot:
        param["fspot"] = 0.02
        if fitLogfSpotFac[0]:
            param["log_fspot"] = np.log10(param["fspot"])
            fitparanames.append("log_fspot")
        else:
            fitparanames.append("fspot")
    else:
        param["fspot"] = 0.

    if fitfac:
        param["ffac"] = 0.05
        if fitLogfSpotFac[1]:
            param["log_ffac"] = np.log10(param["ffac"])
            fitparanames.append("log_ffac")
        else:
            fitparanames.append("ffac")
    else:
        param["ffac"] = 0.

    if fitTphot:
        fitparanames.append("Tphot")

    if fitThet:
        if fitspot:
            fitparanames.append("deltaTspot")
        if fitfac:
            fitparanames.append("deltaTfac")

    if fitDscale:
        fitparanames.append("Dscale")

    if fitlogg_phot:
        fitparanames.append("logg_phot")
    if fitlogg_het:
        fitparanames.append("dlogg_het")

    return param, fitparanames


def init_default_and_fitted_param_fromDict(input_para, Dscale_guess=7000):
    """

    Use an input dictionary to initialize default and fitted parameters

    Parameters
    ----------
    input_para : dict
        dictionary of input parameters
    Dscale_guess : float
        Initial guess for Dscale parameter. Default is 7000.

    Returns
    -------
    dict of default param values and list of fitted parameters.

    """

    param = dict()
    fitparanames = []
    param["Tphot"] = input_para["Teffstar"]
    param["met"] = input_para["feh"]
    param['logg_phot'] = input_para["logg_phot_default"]

    param['logg_het'] = input_para["logg_het_default"]
    param["dlogg_het"] = input_para["logg_het_default"] - input_para["logg_phot_default"]
    param["deltaTspot"] = -150.
    param["deltaTfac"] = 150.
    param["Tspot"] = param["Tphot"] - 150.
    param["Tfac"] = param["Tphot"] + 150.
    param["Dscale"] = Dscale_guess

    fitLogfSpotFac = parse_range_string(input_para["fitLogfSpotFac"], as_type=int)

    if input_para["fitspot"]:
        param["fspot"] = 0.02
        if fitLogfSpotFac[0]:
            param["log_fspot"] = np.log10(param["fspot"])
            fitparanames.append("log_fspot")
        else:
            fitparanames.append("fspot")
    else:
        param["fspot"] = 0.

    if input_para["fitfac"]:
        param["ffac"] = 0.05
        if fitLogfSpotFac[1]:
            param["log_ffac"] = np.log10(param["ffac"])
            fitparanames.append("log_ffac")
        else:
            fitparanames.append("ffac")
    else:
        param["ffac"] = 0.

    if input_para["fitTphot"]:
        fitparanames.append("Tphot")

    if input_para["fitThet"]:
        if input_para["fitspot"]:
            fitparanames.append("deltaTspot")
        if input_para["fitfac"]:
            fitparanames.append("deltaTfac")

    if input_para["fitDscale"]:
        fitparanames.append("Dscale")

    if input_para["fitlogg_phot"]:
        fitparanames.append("logg_phot")
    if input_para["fitlogg_het"]:
        fitparanames.append("dlogg_het")

    return param, fitparanames


def normalize_gaussian_inputs(params):
    """
    Bring the Gaussian prior settings to the shapes expected by :func:`parse_gaussian_inputs`,
    for both TOML (lists) and legacy INI (strings) configuration files.

    - gaussparanames: "" or None -> []; "A_B" -> ["A", "B"]; list/array -> list
    - hyperp_gausspriors: "" or None -> []; "m1_s1|m2_s2" -> [[m1, s1], [m2, s2]];
      [m, s] -> [[m, s]]; [[m1, s1], [m2, s2]] -> as is (as floats)

    Parameters
    ----------
    params : dict
        Parameter dictionary, modified in place.

    Returns
    -------
    None
    """
    # gaussparanames: "", None -> []; "A_B" -> ["A","B"]; list/array -> list
    names = params.get("gaussparanames")
    if names in (None, ""):
        params["gaussparanames"] = []
    elif isinstance(names, str):
        params["gaussparanames"] = [n for n in names.split("_") if n != ""]
    elif isinstance(names, (list, tuple, np.ndarray)):
        params["gaussparanames"] = list(names)
    else:
        raise TypeError(f"Unsupported gaussparanames type: {type(names)}")

    # hyperp_gausspriors: "", None -> [];
    # "m1_s1|m2_s2" -> [[m1,s1],[m2,s2]];
    # [m,s] -> [[m,s]];
    # [[m1,s1],[m2,s2]] -> as-is
    pri = params.get("hyperp_gausspriors")
    if pri in (None, ""):
        params["hyperp_gausspriors"] = []
    elif isinstance(pri, str):
        chunks = [c for c in pri.split("|") if c.strip() != ""]
        params["hyperp_gausspriors"] = [[float(a), float(b)] for (a, b) in
                                        [p.split("_") for p in chunks]]
    elif isinstance(pri, (list, tuple)):
        if len(pri) == 2 and all(isinstance(x, (int, float)) for x in pri):
            params["hyperp_gausspriors"] = [[float(pri[0]), float(pri[1])]]
        else:
            params["hyperp_gausspriors"] = [[float(p[0]), float(p[1])] for p in pri]
    else:
        raise TypeError(f"Unsupported hyperp_gausspriors type: {type(pri)}")


def parse_gaussian_inputs(input_para):
    """
    Parse Gaussian parameter names and corresponding hyperparameter priors.

    Parameters
    ----------
    input_para : dict
        dictionary of input parameters

    Returns
    -------
    tuple
        - gaussparanames : np.ndarray
            Array of parameter names.
        - hyperp_gausspriors : list of lists
            List of [mean, std] values for each parameter.
    """

    # Handle parameter names
    if len(input_para["gaussparanames"]) == 0:
        gaussparanames = np.array([])
    else:
        gaussparanames = np.array(input_para["gaussparanames"])

    # Handle hyperparameter priors
    if len(input_para["hyperp_gausspriors"]) == 0:
        hyperp_gausspriors = []
    else:
        hyperp_gausspriors = input_para["hyperp_gausspriors"]

    if len(hyperp_gausspriors) != len(gaussparanames):
        raise ValueError(f"Number of hyperparameter ranges ({len(hyperp_gausspriors)}) does not match "
                         f"number of Gaussian parameters ({len(gaussparanames)}).")

    if len(gaussparanames):
        print("** Using Gaussian prior on ", list(gaussparanames))

    return gaussparanames, hyperp_gausspriors


def get_derived_param(param):
    """
    Compute derived stellar/fit parameters from the input dictionary.

    Parameters
    ----------
    param : dict
        Dictionary of default/fitted parameter values.

    Returns
    -------
    dict
        Updated dictionary with derived parameters added/overwritten.
    """
    # Temperatures
    param["Tspot"] = param["Tphot"] + param["deltaTspot"]
    param["Tfac"] = param["Tphot"] + param["deltaTfac"]

    # Surface gravity offsets (for both TLS retrieval and exotune naming styles)
    if "logg_phot" in param and "dlogg_het" in param:
        param["logg_het"] = param["logg_phot"] + param["dlogg_het"]
    elif "loggphot" in param and "dlogghet" in param:
        param["logghet"] = param["loggphot"] + param["dlogghet"]

    # Flux scaling (ExoTUNE only)
    if "logFscale" in param:
        param["Fscale"] = 10 ** param["logFscale"]

    # Error inflation (ExoTUNE only)
    if "logErrInfl" in param:
        param["errInfl"] = 10 ** param["logErrInfl"]

    # Covering fractions
    if "log_fspot" in param:
        param["fspot"] = 10 ** param["log_fspot"]
    if "log_ffac" in param:
        param["ffac"] = 10 ** param["log_ffac"]

    return param


def get_default_logg(params):
    """
    Get the default values for the stellar and heterogeneity log g


    Parameters
    ----------
    params: dict
    Dictionary obtained when reading in the ini file

    Returns
    -------
    None (dictionary updated in place with 2 more entries)
    """

    # logg for MCMC
    if params["logg_phot_source"] == "loggstar":
        logg_phot = deepcopy(params["loggstar"])
    elif logg_phot_source == "value":
        logg_phot = deepcopy(params["logg_phot_value"])

    if params["logg_het_default_source"] == "logg_phot":
        logg_het_default = deepcopy(logg_phot)
    elif logg_het_default_source == "value":
        logg_het_default = deepcopy(params["logg_het_value"])

    params["logg_phot_default"] = logg_phot
    params["logg_het_default"] = logg_het_default



def _norm_keys(param):
    # accept both TLS retrieval and stellar spectrum retrieval key conventions
    """
    Normalize keys in the parameter dictionary to a common format.

    Parameters
    ----------
    param : dict

    Returns
    -------
    dict

    """
    p = dict(param)
    if "logg_phot" in p and "loggphot" not in p:
        p["loggphot"] = p["logg_phot"]
    if "logghet" not in p and "logg_het" in p:
        p["logghet"] = p["logg_het"]
    if "dlogghet" not in p and "dlogg_het" in p:
        p["dlogghet"] = p["dlogg_het"]
    return p

def get_param_priors_master(
    param, gaussparanames, hyperp_gausspriors=None,
    fitLogfSpotFac=(False, False), hyperp_logpriors=None,
    T_grid=(2300., 10000.), logg_grid=(2.5, 5.5),
    mode="flux",
    Fscale_guess=1.0,
    Dscale_guess=7000.0
):
    """
    Query for parameter prior values.

    Parameters
    ----------
    param : dict
        dictionary of default param values.
    gaussparanames : list of str
        list of the fitted parameters with Gaussian priors.
    hyperp_gausspriors : list of lists
        list of [mean, std] for all the Gauss prios
    fitLogfSpotFac : list of bool
        list of two bools, first is True if fspot is fitted in log space, second is True if ffac is fitted in log space.
    hyperp_logpriors : list of lists
        list of [min, max] for all the log priors
    T_grid: numpy 1d array
        grid of temperatures for the grid of models (models_grid)
    logg_grid: numpy 1d array
        grid of loggs for the grid of models (models_grid)
    mode: str
        "flux" for ExoTUNE, "depth" for TLS Retrieval.
    Fscale_guess: float
        Initial guess for Fscale parameter (for exotune). Default is 1.0.
    Dscale_guess: float
        Initial guess for Dscale parameter (for TLS retrieval). Default is 7000.

    Returns
    -------
    dictionary of parameter priors in the form of [low, high] for uniform priors.

    """
    hyperp_gausspriors = hyperp_gausspriors or []
    hyperp_logpriors = hyperp_logpriors or []

    p = _norm_keys(param)

    if mode == "flux":
        defaultpriors = dict(
            ffac=[0., 0.9],
            fspot=[0., 0.9],
            deltaTfac=[100., T_grid[-1] - p["Tphot"]],
            deltaTspot=[T_grid[0] - p["Tphot"], -100.],
            Tphot=[T_grid[0], T_grid[-1]],
            loggphot=[max(logg_grid[0], 2.5), min(5.5, logg_grid[-1])],
            dlogghet=[logg_grid[0] - p["loggphot"], 0.],
        )
    elif mode == "depth":
        defaultpriors = dict(
            ffac=[0., 0.9],
            fspot=[0., 0.9],
            deltaTfac=[100., T_grid[-1] - p["Tphot"]],
            deltaTspot=[T_grid[0] - p["Tphot"], -100.],
            Tphot=[T_grid[0], T_grid[-1]],
            logg_phot=[max(logg_grid[0], 2.5), min(5.5, logg_grid[-1])],
            dlogg_het=[logg_grid[0] - p["loggphot"], 0.],
        )
    if mode == "flux":
        defaultpriors["logFscale"] = [np.log10(Fscale_guess) - 5, np.log10(Fscale_guess) + 5]
        if "logErrInfl" in param.keys():
            defaultpriors["logErrInfl"] = [0., np.log10(50.)]
    elif mode == "depth":
        defaultpriors["Dscale"] = [0.8 * Dscale_guess, 1.2 * Dscale_guess]
    else:
        raise ValueError(f"Unknown mode '{mode}'; use 'flux' or 'depth'.")

    # list of names we will return priors for
    if mode == "flux":
        common = ['ffac', 'fspot', 'deltaTfac', 'deltaTspot', 'Tphot', 'loggphot', 'dlogghet']
    elif mode == "depth":
        common = ['ffac', 'fspot', 'deltaTfac', 'deltaTspot', 'Tphot', 'logg_phot', 'dlogg_het']

    mode_specific = ['logFscale','logErrInfl'] if mode == "flux" else ['Dscale']
    allparanames = common + mode_specific

    parampriors = {}
    for par in allparanames:
        if par not in ["fspot", "ffac"]:
            parampriors[par] = defaultpriors[par]
        else:
            # optionally log-prior for fspot/ffac
            if par == "fspot" and fitLogfSpotFac[0]:
                parampriors["log_fspot"] = [hyperp_logpriors[0], hyperp_logpriors[1]]
            elif par == "ffac" and fitLogfSpotFac[1]:
                parampriors["log_ffac"] = [hyperp_logpriors[0], hyperp_logpriors[1]]
            else:
                parampriors[par] = defaultpriors[par]

    # Gaussian priors where applicable
    if gaussparanames is not None:
        gaussparanames = np.array(gaussparanames)
        for par in p:
            if par in gaussparanames:
                idx = np.where(gaussparanames == par)[0][0]
                mean, std = hyperp_gausspriors[idx]
                lo, hi = parampriors[par]
                parampriors[par] = [max(mean - 5*std, lo), min(mean + 5*std, hi)]

    return parampriors

def get_param_priors(param, gaussparanames, hyperp_gausspriors=[],
                         fitLogfSpotFac=[False, False], hyperp_logpriors=[],
                         T_grid=[2300., 10000.], logg_grid=[2.5, 5.5],
                         Dscale_guess=7000.):
    """
    Get parameter priors for the stellar retrieval.

    Parameters
    ----------
    param : dict
        Dictionary of default parameter values.
    gaussparanames : list of str
        List of parameter names that have Gaussian priors.
    hyperp_gausspriors : list of lists, optional
        List of [mean, std] for each Gaussian prior parameter.
    fitLogfSpotFac : list of bool, optional
        List of two booleans indicating if fspot and ffac are fitted in log space.
    hyperp_logpriors : list of lists, optional
        List of [min, max] for log priors on heterogeneity fractions.
    T_grid : list of float, optional
        Temperature grid for the stellar models. Default is [2300., 10000.].
    logg_grid : list of float, optional
        Log g grid for the stellar models. Default is [2.5, 5.5].
    Dscale_guess : float, optional
        Initial guess for the Dscale parameter (for TLS retrieval). Default is 7000.

    Returns
    -------
    dict
        Dictionary of parameter priors in the form of [low, high] for uniform priors.

    """
    return get_param_priors_master(
        param, gaussparanames, hyperp_gausspriors,
        fitLogfSpotFac, hyperp_logpriors,
        T_grid, logg_grid,
        mode="depth", Dscale_guess=Dscale_guess
    )

def parse_range_string(s, as_type=float, sep=None, allow_single=False):
    """
    Convert a string representing numbers into a list of typed values.

    Parameters
    ----------
    s : str
        Typical forms: "1.4_5.4", "1.4 5.4", "1.4,5.4".
    as_type : type, optional
        Type to cast each token to (float or int). Default: float.
    sep : str or None, optional
        Explicit separator. If None, tries '_', then ',', then whitespace.
    allow_single : bool, optional
        If True, returns a one-element list if only one number is present.
        Otherwise, requires at least two numbers.

    Returns
    -------
    list
        List of numbers cast to `as_type`.

    Raises
    ------
    ValueError
        If input is empty, not a string, or cannot be parsed into the
        required number of values.
    """
    if s is None:
        raise ValueError("parse_range_string: input is None")

    if isinstance(s, (list, tuple, np.ndarray)):
        # Already a sequence: just cast and return
        try:
            return [as_type(x) for x in s]
        except Exception as e:
            raise ValueError(f"parse_range_string: cannot cast sequence {s!r} to {as_type}: {e}")

    if not isinstance(s, str):
        raise ValueError(f"parse_range_string: expected str, got {type(s).__name__}")

    s = s.strip()
    if s == "":
        raise ValueError("parse_range_string: empty string")

    # Choose a separator
    if sep is not None:
        tokens = [t for t in s.split(sep) if t != ""]
    else:
        if "_" in s:
            tokens = s.split("_")
        elif "," in s:
            tokens = s.split(",")
        else:
            tokens = s.split()  # whitespace

    try:
        vals = [as_type(t) for t in tokens]
    except Exception as e:
        raise ValueError(f"parse_range_string: cannot parse {s!r} as {as_type}: {e}")

    if not allow_single and len(vals) < 2:
        raise ValueError(f"parse_range_string: expected at least two values, got {len(vals)} from {s!r}")

    return vals


##  --- Loading models #


def make_wavelength_array(wv_min_um=0.2, wv_max_um=6.0, resPower=1000, use_pymsg=True):
    """
    Parameters
    ----------
    wv_min_um : float, optional
        min wavelength of the array, in um. The default is 0.2.
    wv_max_um : float, optional
        max wavelength of the array, in um. The default is 6.0.
    resPower : float, optional
        target resPower. The default is 1000.
    use_pymsg : bool, optional
        whether or not the wave edges should be returned for pymsg

    Returns
    -------
    wavelength array at the specified resolving power

    """
    wv_list = [wv_min_um]
    while wv_list[-1] < wv_max_um:
        dlam = wv_list[-1] / resPower
        wv_list.append(wv_list[-1] + dlam)
    wv_array = np.array(wv_list)
    if use_pymsg == False:
        return wv_array
    else:
        wv_edges = 0.5 * (wv_array[1:] + wv_array[:-1])
        return wv_array[1:-1], wv_edges


def import_pysynphot_phoenix():
    """
    Import pysynphot to load PHOENIX models (``use_pymsg=False``), after checking that
    its reference data are available.

    pysynphot reads its data from the folder given by the ``PYSYN_CDBS`` environment
    variable, which must contain the PHOENIX models in ``grid/phoenix/`` (from
    ``synphot5.tar.gz``, see the "Create a grid of stellar models" page of the documentation).

    Returns
    -------
    module
        The pysynphot module.
    """
    cdbs = os.environ.get("PYSYN_CDBS")
    if not cdbs:
        raise EnvironmentError(
            "Loading PHOENIX models with pysynphot (use_pymsg=False) requires the PYSYN_CDBS "
            "environment variable, pointing to the folder that contains grid/phoenix/ "
            "(the PHOENIX models from https://ssb.stsci.edu/trds/tarfiles/synphot5.tar.gz). "
            "Alternatively, use MSG (use_pymsg=True).")
    if not os.path.isdir(os.path.join(cdbs, "grid", "phoenix")):
        raise FileNotFoundError(
            f"PYSYN_CDBS is set to '{cdbs}', but '{os.path.join(cdbs, 'grid', 'phoenix')}' does not exist. "
            "Download and extract the PHOENIX models (https://ssb.stsci.edu/trds/tarfiles/synphot5.tar.gz) "
            "into the PYSYN_CDBS folder.")
    with warnings.catch_warnings():
        # pysynphot warns at import about missing reference files that are not needed
        # to load PHOENIX models (HST throughput, thermal and extinction tables)
        for msg in ("No graph or component tables found", "No thermal tables found",
                    "Extinction files not found"):
            warnings.filterwarnings("ignore", message=msg)
        import pysynphot as psp
    return psp


def load_phoenix_model(Teff, M, logG, wv_target=None, wv_edges=None, resPower_target=None,
                       wv_min_um=0.2, wv_max_um=6.0, use_pymsg=True, pymsg_specgrid=None):
    """
    Load a PHOENIX model given stellar model parameters

    Parameters
    ----------
    Teff : float
        Star effective temperature.
    M : float
        Star metallicity.
    logG : float
        Star log g.
    wv_target : array, optional
        Target wavelength array. The default is None.
    wv_edges : array, optional
        Wavelength edges for pymsg. The default is None.
    resPower_target : float, optional
        Target wavelength array resolving power
    wv_min_um : float, optional
        min wavelength of the array, in um. The default is 0.2.
    wv_max_um : float, optional
        max wavelength of the array, in um. The default is 6.0.
    use_pymsg : bool, optional
        whether or not to use pymsg to load the model
    pymsg_specgrid : msg.SpecGrid() object
        pymsg grid already loaded from file name

    Returns
    -------
    wavePhoenix : array
        wavelength array.
    fStarSurfPhoenix : array
        flux array.

    """
    if use_pymsg:
        x = {'Teff': Teff, 'log(g)': logG, "[Fe/H]": M}

        if wv_edges is None:
            if resPower_target is None:
                print("Error, resPower_target and wv_edges are both None")
                return np.nan
            else:
                wv_target, wv_edges = make_wavelength_array(wv_min_um=wv_min_um, wv_max_um=wv_max_um,
                                                            resPower=resPower_target, use_pymsg=use_pymsg)
                f_pymsg = pymsg_specgrid.flux(x, wv_edges * 1e4)
                fStarSurfPymsg = convertIntensity(f_pymsg, wv_target, InputUnit='(ergs/s)/(cm**2*A)',
                                                  WavelengthUnit='um', OutputUnit='W/(m**2*um)')
                return wv_target, fStarSurfPymsg
        else:
            f_pymsg = pymsg_specgrid.flux(x, wv_edges * 1e4)

            fStarSurfPymsg = convertIntensity(f_pymsg, wv_target, InputUnit='(ergs/s)/(cm**2*A)', WavelengthUnit='um',
                                              OutputUnit='W/(m**2*um)')

        return wv_target, fStarSurfPymsg
    else:
        # load Phoenix model with pysynphot (only needed for this option, so imported here)
        psp = import_pysynphot_phoenix()
        sp = psp.Icat('phoenix', Teff, M, logG)
        # get wave and flux in expected units
        wavePhoenix = convertWave(sp.wave, 'A', 'um')
        fStarSurfPhoenix = convertIntensity(sp.flux, wavePhoenix, InputUnit='(ergs/s)/(cm**2*A)', WavelengthUnit='um',
                                            OutputUnit='W/(m**2*um)')

        if wv_target is None:
            if resPower_target is None:
                return wavePhoenix, fStarSurfPhoenix
            else:
                wv_target = make_wavelength_array(wv_min_um=wv_min_um, wv_max_um=wv_max_um, resPower=resPower_target)
                fStarSurf = np.zeros_like(wv_target)
                fStarSurf = np.interp(wv_target, wavePhoenix, fStarSurfPhoenix)
                return wv_target, fStarSurf

        else:

            fStarSurf = np.zeros_like(wv_target)
            fStarSurf = np.interp(wv_target, wavePhoenix, fStarSurfPhoenix)
            return wv_target, fStarSurf


def get_stellar_model_grid(input_para, preprocessed=False):
    """
    Load a stellar model grid based on user-defined input parameters.


    Parameters
    ----------
    input_para : dict
        dictionary of input parameters
    preprocessed: bool
        whether or not the parameter ranges already have the right format

    Returns
    -------
    tuple
        A tuple containing:
        - wv_template_thisR: ndarray, wavelength array
        - wv_template_edges_thisR: ndarray, wavelength bin edges
        - models_grid_fixedR: ndarray, model grid values
    """
    if preprocessed == False:
        logg_range = parse_range_string(input_para["logg_range"])

        if input_para["Teff_range"] == "default":
            Teff_range = [np.max([input_para["Teffstar"]-1000., 2300.]),
                          input_para["Teffstar"] + 1000.]
        else:
            Teff_range = parse_range_string(input_para["Teff_range"])

        wave_range = parse_range_string(input_para["wave_range"])
    else:
        logg_range = input_para["logg_range"]
        wave_range = input_para["wave_range"]
        Teff_range = input_para["Teff_range"]
    print("Grid parameter ranges:")
    print("logg:", logg_range)
    print("Teff:", Teff_range)

    wv_template_thisR, wv_template_edges_thisR = make_wavelength_array(wv_min_um=wave_range[0], wv_max_um=wave_range[1],
                                                                       resPower=input_para["resPower_target"],
                                                                       use_pymsg=True)

    # check if the grid file exists
    if not os.path.exists(input_para["stmodfile"]):
        raise FileNotFoundError(
            f"The stellar models grid file '{input_para['stmodfile']}' does not exist "
            "(relative paths in the configuration file are relative to its folder). "
            "It needs to be created before running the retrieval, e.g. with "
            "create_fixedR_grid_pymsg_template.py (see the 'Create a grid of stellar models using MSG' page of the documentation)."
        )

    print("Stellar model grid file existed! Reading it in...")
    Teffs_grid = np.arange(Teff_range[0], Teff_range[1], input_para["Teffstep"])
    loggs_grid = np.arange(logg_range[0], logg_range[1], input_para["loggstep"])

    h5f = h5py.File(input_para["stmodfile"], 'r')

    models_grid_fixedR = h5f['model_grid'][:]
    h5f.close()
    print("Grid loaded, file closed.")

    print("Fixed resolution model grid shape:", models_grid_fixedR.shape)

    return wv_template_thisR, wv_template_edges_thisR, Teffs_grid, loggs_grid, models_grid_fixedR


def load_phoenix_models_from_param(param, resPower_target=10000, use_pymsg=True, pymsg_specgrid=None):
    """
    Load the Phoenix models for the photosphere, spots, and faculae from the parameter values

    Parameters
    ----------
    param : dict
        dictionary of default param values.
    resPower_target : int
        target resolution of the models
    use_pymsg : bool
        True to use the pymsg package to load the models
    pymsg_specgrid : msg.SpecGrid object
        pre-loaded from the file name

    Returns
    -------
    model_wv : numpy 1d array
        wavelength array of the models
    model_fl_phot_spot_fac : tuple of arrays
        tuple of arrays containing the photosphere, spots, and faculae models
    """
    param = get_derived_param(param)

    model_wv, model_spot_fl = load_phoenix_model(param['Tspot'], param["met"], param["logg_het"],
                                                 resPower_target=resPower_target, use_pymsg=use_pymsg,
                                                 pymsg_specgrid=pymsg_specgrid)
    _, model_phot_fl = load_phoenix_model(param['Tphot'], param["met"], param["logg_phot"],
                                          resPower_target=resPower_target, use_pymsg=use_pymsg,
                                          pymsg_specgrid=pymsg_specgrid)
    _, model_fac_fl = load_phoenix_model(param['Tfac'], param["met"], param["logg_het"],
                                         resPower_target=resPower_target, use_pymsg=use_pymsg,
                                         pymsg_specgrid=pymsg_specgrid)

    model_fl_phot_spot_fac = (model_spot_fl, model_phot_fl, model_fac_fl)
    return model_wv, model_fl_phot_spot_fac


def generate_PHOENIX_grid_fixedR(wv_target, wv_edges, feh=0.0, Teff_range=[], logg_range=[],
                                 Teffstep=20, loggstep=0.1, fname_save="", use_pymsg=True, pymsg_specgrid=None):
    """
    Generate a grid of PHOENIX models at fixed R for a range of temperatures and logg values

    Parameters
    ----------
    wv_target: numpy 1d array
        target wavelength array
    wv_edges: numpy 1d array
        wavelength edges of the target wavelength array
    feh: float
        metallicity of the models
    Teff_range: list of float
        range of temperatures for the grid (min, max)
    logg_range: list of float
        range of logg values for the grid (min, max)
    Teffstep: float
        step size in temperature
    loggstep: float
        step size in logg
    fname_save: str
        file name to save the grid
    use_pymsg: bool
        True to use the pymsg package to load the models
    pymsg_specgrid: msg.SpecGrid object
        pre-loaded from the file name of the targeted spectral models grid


    Returns
    -------

    Teffs_grid : numpy 1d array
        grid of temperatures
    loggs_grid : numpy 1d array
        grid of logg values
    models_grid : 3d array
        grid of models with varying temperatures and loggs, at fixed R
    """

    nwave = len(wv_target)
    Teffs_grid = np.arange(Teff_range[0], Teff_range[1], Teffstep)
    loggs_grid = np.arange(logg_range[0], logg_range[1], loggstep)

    models_grid = np.zeros((Teffs_grid.size, loggs_grid.size, nwave))
    for i, Teff in enumerate(Teffs_grid):
        if i % 10 == 0:
            print(str(i) + "/" + str(len(Teffs_grid)))
        for j, logg in enumerate(loggs_grid):
            wvl, flx = load_phoenix_model(Teffs_grid[i], feh, loggs_grid[j], wv_target=wv_target, wv_edges=wv_edges,
                                          use_pymsg=use_pymsg, pymsg_specgrid=pymsg_specgrid)
            models_grid[i, j, :] = flx
    h5f = h5py.File(fname_save, 'w')

    h5f.create_dataset('model_grid', data=models_grid)
    h5f.close()
    return Teffs_grid, loggs_grid, models_grid


##  --- Unit conversions #


def convertWaveToSi(inp, unit1):
    """
    adapted from auxbenneke/radutils.py

    Parameters
    ----------
    inp: input array
    unit1: input unit (str)

    Returns
    -------
    wavelength [m]
    f [Hz]
    wavenumber [1/m]
    """

    # WavelengthUnit
    if unit1 == 'Hz':  # Frequency
        f = inp
        wave = c / f
        wavenumber = 1 / wave
    elif unit1 == 'm':  # Wavelength
        wave = inp
        f = c / wave
        wavenumber = 1 / wave
    elif unit1 == 'um':
        wave = inp * 1e-6
        f = c / wave
        wavenumber = 1 / wave
    elif unit1 == 'nm':
        wave = inp * 1e-9
        f = c / wave
        wavenumber = 1 / wave
    elif unit1 == 'A':
        wave = inp * 1e-10
        f = c / wave
        wavenumber = 1 / wave
    elif unit1 == 'm**-1':  # Wavenumber
        wavenumber = inp
        f = wavenumber * c
        wave = 1 / wavenumber
    elif unit1 == 'cm**-1':
        wavenumber = inp * 1e2
        f = wavenumber * c
        wave = 1 / wavenumber
    else:
        print('Input Unit Error!!!')

    # **Now wave is in meters
    # **Now f is in 1/s
    # **Now wavenumber is in meters**-1

    return wave, f, wavenumber


def convertWave(inp, unit1, unit2):
    """
    adapted from auxbenneke/radutils.py

    Parameters
    ----------

    inp: input array
    unit1: input unit (str)
    unit2: output unit (str)

    Returns
    -------
    inp array converted to unit2
    """
    wave, f, wavenumber = convertWaveToSi(inp, unit1)

    # **Now wave is in meters
    # **Now f is in 1/s
    # **Now wavenumber is in meters**-1

    # WavelengthUnit
    if unit2 == 'Hz':  # Frequency
        output = f
    elif unit2 == 'm':  # Wavelength
        output = wave
    elif unit2 == 'um':
        output = wave * 1e6
    elif unit2 == 'nm':
        output = wave * 1e9
    elif unit2 == 'A':
        output = wave * 1e10
    elif unit2 == 'm**-1':  # Wavenumber
        output = wavenumber
    elif unit2 == 'cm**-1':
        output = wavenumber * 1e-2
    else:
        print('Output Unit Error!!!')

    return output


def convertIntensity(Iin, LambdaInput, InputUnit='W/(m**2*Hz)', WavelengthUnit='um', OutputUnit='W/(m**2*um)'):
    """
    adapted from auxbenneke/radutils.py

    Parameters
    ----------
    Iin: input intensity
    LambdaInput: input wavelength
    InputUnit: input unit (str)
    WavelengthUnit: input wavelength unit (str)
    OutputUnit: output unit (str)

    Returns
    -------
    Iout=Iin converted to OutputUnit
    """
    # **Unit converter for flux and intensity
    # **Ex: Iout = ConvertIntensityUnits(Iin,'W/(m**2*Hz)','W/(m**2*um)',wave,'m'
    # **    plot(wave*1e6,ConvertIntensityUnits(IncidentFlux,'W/(m**2*Hz)','W/(m**2*um)',wave,'m'
    # **    trapz(wave*1e6,ConvertIntensityUnits(IncidentFlux,'W/(m**2*Hz)','W/(m**2*um)',wave,'m'

    wave, f, wavenumber = convertWaveToSi(LambdaInput, WavelengthUnit)

    # **Now wave is in meters
    # **Now f is in 1/s
    # **Now wavenumber is in meters**-1

    # Convert Iin into 'W/(m**2*Hz)'
    if InputUnit == 'W/(m**2*Hz)':  # Frequency Bin
        I = Iin
    elif InputUnit == 'Jy':  # Frequency Bin
        I = Iin / (1e26)
    elif InputUnit == 'W/(m**2*m)':  # Wavelength Bin
        I = Iin / (c / (wave ** 2))
    elif InputUnit == 'W/(m**2*um)':
        I = Iin / (c / (wave ** 2) * 1e-6)  # checked!!!
    elif InputUnit == 'W/(m**2*nm)':
        I = Iin / (c / (wave ** 2) * 1e-9)  # checked!!!
    elif InputUnit == 'W/(m**2*A)':
        I = Iin / (c / (wave ** 2) * 1e-10)  # checked!!!

    elif InputUnit == '(ergs/s)/(m**2*A)':
        I = Iin / (c / (wave ** 2) * 1e-10 * 1e7)

    elif InputUnit == '(ergs/s)/(cm**2*A)':
        I = Iin / (c / (wave ** 2) * 1e-10 * 1e7 * 1e-4)

    elif InputUnit == '(ergs/s)/(cm**2*cm)':
        I = Iin / (c / (wave ** 2) * 1e-10 * 1e7 * 1e-4 * 10 * 1e3 * 1e3 * 10)

    elif InputUnit == 'W/(m**2*m**-1)':  # = W*m**-1 = W/m          #Wavenumber Bin
        I = Iin / (c)
    elif InputUnit == 'W/(cm**2*cm**-1)':  # = W*cm**-1 = W/cm
        I = Iin / (c * 1e-2)  # checked
    elif InputUnit == 'W/(m**2*cm**-1)':
        I = Iin / (c * 1e-2 * 1e4)
    elif InputUnit == '(photons/s)/(m**2*Hz)':  # -----Photon count------
        I = Iin / (1 / (h * f))
    elif InputUnit == '(photons/s)/(m**2*um)':  # -----Photon count------
        I = Iin / (c / (wave ** 2) * 1e-6 / (h * f))
    elif InputUnit == '(photons/s)/(m**2*cm**-1)':  # -----Photon count------
        I = Iin / (c * 1e-2 * 1e4 / (h * f))
    elif InputUnit == '(photons/s)/(cm**2*A)':  # -----Photon count------  #checked
        I = Iin / ((c / (wave ** 2) * 1e-6 / (h * f)) * 1e-4 * 1e-4)
    elif InputUnit == '(photons/s)/(m**2*cm**-1)':  # -----Photon count------ #checked
        I = Iin / (c * 1e-2 * 1e4 / (h * f))
    else:
        print('Input Unit Error!!!')

    # Now:   I is in 'W/(m**2*Hz)'

    # Convert I into selected Output Unit
    if OutputUnit == 'W/(m**2*Hz)':  # Frequency Bin
        Iout = I
    elif OutputUnit == 'Jy':  # Frequency Bin
        Iout = I * (1e26)
    elif OutputUnit == 'W/(m**2*m)':  # Wavelength Bin
        Iout = I * (c / (wave ** 2))
    elif OutputUnit == 'W/(m**2*um)':
        Iout = I * (c / (wave ** 2) * 1e-6)  # checked!!!
    elif OutputUnit == 'W/(m**2*nm)':
        Iout = I * (c / (wave ** 2) * 1e-9)  # checked!!!
    elif OutputUnit == 'W/(m**2*A)':
        Iout = I * (c / (wave ** 2) * 1e-10)  # checked!!!
    # elif OutputUnit=='W/(m**2*DeltaLogLambda800)'                               #Wavelength Bin
    #     R=800
    #     Iout=I  *  (c/(wave)/log(R+1))

    elif OutputUnit == '(ergs/s)/(m**2*A)':
        Iout = I * (c / (wave ** 2) * 1e-10 * 1e7)
    elif OutputUnit == '(ergs/s)/(cm**2*A)':  # checked!!!
        Iout = I * (c / (wave ** 2) * 1e-10 * 1e7 * 1e-4)

    elif OutputUnit == 'W/(m**2*m**-1)':  # = W*m**-1 = W/m          #Wavenumber Bin
        Iout = I * (c)
    elif OutputUnit == 'W/(cm**2*cm**-1)':  # = W*cm**-1 = W/cm
        Iout = I * (c * 1e-2)  # checked
    elif OutputUnit == 'W/(m**2*cm**-1)':
        Iout = I * (c * 1e-2 * 1e4)
    elif OutputUnit == '(photons/s)/(m**2*Hz)':  # -----Photon count------
        Iout = I * (1 / (h * f))
    elif OutputUnit == '(photons/s)/(m**2*um)':  # -----Photon count------  #checked
        Iout = I * (c / (wave ** 2) * 1e-6 / (h * f))
    elif OutputUnit == '(photons/s)/(m**2*A)':  # -----Photon count------  #checked
        Iout = I * (c / (wave ** 2) * 1e-6 / (h * f)) * 1e-4
    elif OutputUnit == '(photons/s)/(cm**2*A)':  # -----Photon count------  #checked
        Iout = I * (c / (wave ** 2) * 1e-6 / (h * f)) * 1e-4 * 1e-4
    elif OutputUnit == '(photons/s)/(m**2*cm**-1)':  # -----Photon count------ #checked
        Iout = I * (c * 1e-2 * 1e4 / (h * f))
    elif OutputUnit == '(photons/s)/(cm**2*cm**-1)':  # -----Photon count------ #checked
        Iout = I * (c * 1e-2 * 1e4 / (h * f)) * 1e-4
    else:
        print('Output Unit Error!!!')

    return Iout


##  --- MCMC fitting functions #


def lnlike(theta, param, fitparanames, spec, models_baseline, T_grid, logg_grid, model_wv, models_grid):
    """
    log-likelihood function

    Parameters
    ----------
    theta : array
        array of fitted parameter values.
    param : dict
        dictionary of values for all the model parameters.
    fitparanames : list of str
        list of the fitted parameters.
    spec : spectrum data
    models_baseline : list of arrays
        baseline models for the photosphere, spots, and faculae at fixed R.
    T_grid: numpy 1d array
        grid of temperatures for the grid of models (models_grid)
    logg_grid: numpy 1d array
        grid of loggs for the grid of models (models_grid)
    model_wv: numpy 1d array
        wavelength array of fixed R models
    models_grid: 3d array
        grid of models with varying temperatures and loggs, at fixed R

    Returns
    -------
    int
        ln likelihood value for parameters theta.

    """
    waveMin, waveMax, yval, yerrUpp = spec

    # expand models from the baseline models tuple
    model_phot_baseline, model_spot_baseline, model_fac_baseline = models_baseline

    for i, paraname in enumerate(fitparanames):
        param[paraname] = theta[i]
    param = get_derived_param(param)

    if "deltaTspot" in fitparanames:
        ind_Tspot = np.argmin(np.abs(T_grid - param["Tspot"]))
        ind_logg_het = np.argmin(np.abs(logg_grid - param["logg_het"]))
        model_spot_fixR = models_grid[ind_Tspot, ind_logg_het]
    else:
        model_spot_fixR = model_spot_baseline

    if "deltaTfac" in fitparanames:
        ind_Tfac = np.argmin(np.abs(T_grid - param["Tfac"]))
        ind_logg_het = np.argmin(np.abs(logg_grid - param["logg_het"]))
        model_fac_fixR = models_grid[ind_Tfac, ind_logg_het]

    else:
        model_fac_fixR = model_fac_baseline

    if "Tphot" in fitparanames:
        ind_Tphot = np.argmin(np.abs(T_grid - param["Tphot"]))
        ind_logg_phot = np.argmin(np.abs(logg_grid - param["logg_phot"]))
        model_phot_fixR = models_grid[ind_Tphot, ind_logg_phot]

    else:
        model_phot_fixR = model_phot_baseline

    if "Dscale" in fitparanames:
        Dscale = param["Dscale"]
    else:
        Dscale = np.median(yval)

    # pdb.set_trace()
    model_int, _ = calc_stctm_model_and_integrate(Dscale, param['fspot'], param['ffac'],
                                                  spec, model_wv, model_phot_fixR, model_spot_fixR, model_fac_fixR)

    lnlk = -0.5 * (np.sum((yval - model_int) ** 2. / yerrUpp ** 2.))

    return lnlk, model_int


def lnprior(theta, param, fitparanames, gaussparanames, hyperp_gausspriors,
            fitLogfSpotFac, hyperp_logpriors,
            T_grid, logg_grid, Dscale_guess):
    """
    log-prior function

    Parameters
    ----------
    theta : array
        array of fitted parameter values.
    param : dict
        dictionary of values for all the model parameters.
    fitparanames : list of str
        list of the fitted parameters.
    gaussparanames : list of str
        list of the fitted parameters with Gaussian priors.
    hyperp_gausspriors : list of lists
        list of [mean, std] for all the Gauss prios
    fitLogfSpotFac : [True/False, True/False]
        first item is True if fspot is fitted in log space, second item is True if ffac is fitted in log space.
    hyperp_logpriors : list of lists
        list of [min, max] for all the log priors
    T_grid: numpy 1d array
        grid of temperatures for the grid of models (models_grid)
    logg_grid: numpy 1d array
        grid of loggs for the grid of models (models_grid)
    Dscale_guess: float
        initial guess for Dscale

    Returns
    -------
    int
        ln prior value for parameters theta.

    """
    lp = 0.

    for i, paraname in enumerate(fitparanames):
        param[paraname] = theta[i]
    param = get_derived_param(param)

    parampriors = get_param_priors(param, gaussparanames, hyperp_gausspriors=hyperp_gausspriors,
                                   fitLogfSpotFac=fitLogfSpotFac, hyperp_logpriors=hyperp_logpriors,
                                   T_grid=T_grid, logg_grid=logg_grid, Dscale_guess=Dscale_guess)
    for i, paraname in enumerate(fitparanames):
        if parampriors[paraname][0] < theta[i] < parampriors[paraname][1]:
            if paraname in gaussparanames:
                ind_gaussparam = np.where(gaussparanames == paraname)[0][0]
                mean_gaussparam = hyperp_gausspriors[ind_gaussparam][0]
                std_gaussparam = hyperp_gausspriors[ind_gaussparam][1]
                # ind_gaussparam = np.where(list(gaussparanames) == paraname)
                lp = lp - 0.5 * ((theta[i] - mean_gaussparam) ** 2. / (std_gaussparam ** 2.))
            else:
                lp = lp + 0.0
        else:
            lp = - np.inf

    if param["fspot"] + param["ffac"] > 1:
        lp = - np.inf

    return lp


def lnprob(theta, spec, param, fitparanames, gaussparanames, hyperp_gausspriors,
           fitLogfSpotFac, hyperp_logpriors, models_baseline_fixR, T_grid, logg_grid,
           model_wv, models_grid_fixR):
    """
    log-probability function

    Parameters
    ----------
    theta : array
        array of fitted parameter values.
    spec : transmission spectrum data
    param : dict
        dictionary of values for all the model parameters.
    fitparanames : list of str
        list of the fitted parameters.
    gaussparanames : list of str
        list of the fitted parameters with Gaussian priors.
    hyperp_gausspriors : list of lists
        list of [mean, std] for all the Gauss prios
    fitLogfSpotFac : [True/False, True/False]
        first item is True if fspot is fitted in log space, second item is True if ffac is fitted in log space.
    hyperp_logpriors : list of lists
        list of [min, max] for all the log priors
    models_baseline_fixR : list of arrays
        baseline models for the photosphere, spots, and faculae at fixed R.
    T_grid: numpy 1d array
        grid of temperatures for the grid of models (models_grid)
    logg_grid: numpy 1d array
        grid of loggs for the grid of models (models_grid)
    model_wv: numpy 1d array
        wavelength array of fixed R models
    models_grid_fixR: 3d array
        grid of models with varying temperatures and loggs, at fixed R

    Returns
    -------
    float
        ln probability value for parameters theta.
    """
    waveMin, waveMax, yval, yerrUpp = spec

    lp = lnprior(theta, param, fitparanames, gaussparanames, hyperp_gausspriors,
                 fitLogfSpotFac, hyperp_logpriors,
                 T_grid, logg_grid, Dscale_guess=np.median(yval))

    if not np.isfinite(lp):
        return -np.inf, np.zeros_like(np.array(yval)) * np.nan
    else:
        lnlk, model = lnlike(theta, param, fitparanames, spec, models_baseline_fixR, T_grid,
                             logg_grid, model_wv, models_grid_fixR)
        lnprb = lp + lnlk
        return lnprb, model


def integ_model(lam_min, lam_max, wave, F):
    """
    Integrate model in wavelength range (bin-averaged)

    Parameters
    ----------
    - lam_min: lower edge of wavelength range
    - lam_max: upper edge of wavelength range
    - wave: wavelength array
    - F: flux array

    Returns
    -------
    integral of F over the wavelength range
    """
    F_int = []
    dwave = wave[1:] - wave[:-1]

    for i in range(lam_min.size):
        ind = np.where((wave >= lam_min[i]) * (wave < lam_max[i]))
        numerator = np.trapz(F[ind] * dwave[ind], x=wave[ind])
        denominator = np.trapz(dwave[ind], x=wave[ind])
        F_int.append(numerator / denominator)
    #        F_int.append(np.trapz(F[ind],x=wave[ind]))
    return np.array(F_int)

def combine_components(mode, base, fspot, ffac, Fphot, Fspot, Ffac, *,
                       allow_excess=False, eps=1e-12):
    """
    Combine photosphere, spot, and facula components in either flux or depth space.

    Parameters
    ----------
    mode : {"flux","depth"}
        - "flux": return scaled flux model:
            base * [(1 - fspot - ffac) * Fphot + fspot * Fspot + ffac * Ffac]
        - "depth": return contaminated transit depth:
            base * 1 / (1 - fspot*(1 - Fspot/Fphot) - ffac*(1 - Ffac/Fphot))
            (Rackham+2018)
    base : float
        Scaling value:
        - flux mode: Fscale
        - depth mode: Dlam (bare/true transit depth)
    fspot, ffac : float
        Covering fractions in [0,1). If fspot+ffac >= 1 and allow_excess=False,
        raises ValueError.
    Fphot, Fspot, Ffac : array_like
        Component flux arrays on the same wavelength grid (for "flux") or
        arrays already integrated to the observed bins (for "depth").
    allow_excess : bool, optional
        If True, skip the fspot+ffac < 1 check.
    eps : float, optional
        Small number to avoid division-by-zero when normalizing by Fphot.

    Returns
    -------
    ndarray
        Combined model (flux or contaminated depth), shape broadcast with inputs.
    """
    if (not allow_excess) and (fspot + ffac >= 1.0):
        raise ValueError(f"fspot+ffac must be < 1 (got {fspot+ffac:.3f}).")

    if mode == "flux":
        phot = (1.0 - fspot - ffac) * Fphot
        if fspot > 0:
            phot = phot + fspot * Fspot
        if ffac > 0:
            phot = phot + ffac * Ffac
        return base * phot

    elif mode == "depth":
        # epsilon(lambda) = 1 / (1 - fspot*(1 - S/F) - ffac*(1 - Q/F))
        Fphot_safe = np.asarray(Fphot) + eps
        spot_term = fspot * (1.0 - (np.asarray(Fspot) / Fphot_safe))
        fac_term  = ffac  * (1.0 - (np.asarray(Ffac)  / Fphot_safe))
        epsilon = 1.0 / (1.0 - spot_term - fac_term)
        return base * epsilon

    else:
        raise ValueError("mode must be 'flux' or 'depth'")


def Dlam_obs(Dlam, fspot, ffac, Fphot_int, Fspot_int, Ffac_int):
    """
    model for observed transit depth (Rackham+2018)
    wrapper around combine_components(..., mode='depth').
    """
    return combine_components("depth", Dlam, fspot, ffac, Fphot_int, Fspot_int, Ffac_int)


def calc_stctm_model_and_integrate(Dlam, fspot, ffac, spec, model_wv, model_phot_fixR, model_spot_fixR, model_fac_fixR):
    """
    Same as Dlam_obs but returns both the model integrated in each obs. bandpass and the fixed-R model

    Parameters
    ----------
    Dlam: bare-rock transit depth
    fspot: spot covering fraction
    ffac: facula covering fraction
    spec: planet spectrum
    model_wv: model wavelength array
    model_phot_fixR: photosphere model at fixed R
    model_spot_fixR: spot model at fixed R
    model_fac_fixR: faculae model at fixed R

    Returns
    -------
    model integrated in each obs. bandpass, the fixed-R contaminated transit depth model
    """
    waveMin, waveMax, _, _ = spec

    # calculate stellar contamination model
    spot = fspot * (1. - (model_spot_fixR / model_phot_fixR))
    fac = ffac * (1. - (model_fac_fixR / model_phot_fixR))
    epsilon = 1. / (1. - spot - fac)

    # integrate in bandpass
    # pdb.set_trace()

    epsilon_int = integ_model(waveMin, waveMax, model_wv, epsilon)

    return Dlam * epsilon_int, Dlam * epsilon


def _pget(d, *alts):
    """
    This function allows for compatibility of get_closest_models_from_grid() with both
    TLS retrievals and exotune retrievals.

    Parameters
    ----------
    d : dict
        dictionary of default param values.
    alts : str
        alternative keys to look for in the dictionary.

    Returns
    -------
    First present key from alts; raise if none.
    """

    for k in alts:
        if k in d:
            return d[k]
    raise KeyError(f"None of the keys {alts} found in param dict.")

def get_closest_models_from_grid(param, models_grid_fixedR, T_grid, logg_grid):
    """
    Given the parameter values, get the closest stellar model in terms of Teff, logg

    Parameters
    ----------
    param : dict
        dictionary of default param values.
    grid_models_fixedresP : numpy array
        grid of fixed-resolution models to choose from.
    T_grid: numpy 1d array
        grid of temperatures for the grid of models (models_grid)
    logg_grid: numpy 1d array
        grid of loggs for the grid of models (models_grid)

    Returns
    -------
    tuple containing photosphere, spot, and faculae model flux
    """
    Tphot = _pget(param, "Tphot")
    Tspot = _pget(param, "Tspot")
    Tfac  = _pget(param, "Tfac")

    logg_phot = _pget(param, "logg_phot", "loggphot")
    logg_het  = _pget(param, "logg_het",  "logghet")

    i_Tphot = int(np.argmin(np.abs(T_grid   - Tphot)))
    i_Tspot = int(np.argmin(np.abs(T_grid   - Tspot)))
    i_Tfac  = int(np.argmin(np.abs(T_grid   - Tfac)))
    i_gphot = int(np.argmin(np.abs(logg_grid - logg_phot)))
    i_ghet  = int(np.argmin(np.abs(logg_grid - logg_het)))

    model_phot = models_grid_fixedR[i_Tphot, i_gphot]
    model_spot = models_grid_fixedR[i_Tspot, i_ghet]
    model_fac  = models_grid_fixedR[i_Tfac,  i_ghet]

    return model_phot, model_spot, model_fac

##  --- Post-processing stats #


def samp2bestfit(samp):
    """
    Parameters
    ----------
    samp: pandas dataframe containing the posterior samples

    Returns
    -------
    pandas dataframe containing statistical info on the posterior
    """

    x50 = samp.quantile(0.50)
    x50.name = '50'
    x16 = samp.quantile(0.16)
    x16.name = '16'
    x84 = samp.quantile(0.84)
    x84.name = '84'
    x025 = samp.quantile(0.025)
    x025.name = '2.5'
    x975 = samp.quantile(0.975)
    x975.name = '97.5'

    ind = np.asarray(samp.lnprobability).argmax()
    MaxProb = samp.iloc[ind]
    MaxProb.name = 'MaxProb'

    ind_bestfit = np.asarray(samp.lnlike).argmax()
    MaxLike = samp.iloc[ind_bestfit]
    MaxLike.name = 'MaxLike'

    bestfit = pd.concat([x50, x16, x84, x025, x975, MaxLike, MaxProb], axis=1)
    bestfit['-1sigma'] = bestfit['50'] - bestfit['16']
    bestfit['+1sigma'] = bestfit['84'] - bestfit['50']
    bestfit['-2sigma'] = bestfit['50'] - bestfit['2.5']
    bestfit['+2sigma'] = bestfit['97.5'] - bestfit['50']

    return bestfit, ind_bestfit, ind


def BIC(chi2, nDataPoints, nPara):
    '''
    Calculate BIC

    Adapted from auxbenneke/utilities.py
    Liddle, A.R., 2007. Information criteria for astrophysical model selection. Monthly Notices of the Royal Astronomical Society: Letters 377, L74–L78. https://doi.org/10.1111/j.1745-3933.2007.00306.x
    The BIC assumes that the data points are independent and identically distributed, which may or may not be valid depending on the data set under consideration

    Parameters
    ----------
    chi2: float
        chi2 of the model
    nDataPoints: int
        number of data points
    nPara: int
        number of fitted parameters

    Returns
    -------
    BIC: float
        BIC value
    '''
    return chi2 + nPara * np.log(nDataPoints)


##  --- Saving #


def save_ref_files(this_dir, this_script, iniFile, utils_script, res_dir,
                   names=None, verbose=True, preserve_meta=True):
    """
    Copy the main run script, INI file, and a utilities script into `res_dir`.

    Parameters
    ----------
    this_dir : str
        Directory where the source files live (may be '' if paths are absolute).
    this_script : str
        Filename of the main run script (e.g., 'stellar_retrieval_runfile.py').
    iniFile : str
        Filename of the INI file.
    utils_script : str
        Filename or path to the utilities script.
    res_dir : str
        Destination directory (created if missing).
    names : dict or None
        Optional mapping for target filenames:
        {
          "script_name": "stellar_retrieval_runfile_thisrun.py",
          "utils_script_name": "stellar_retrieval_utilities_thisrun.py",
          "ini_name": "iniFile_thisrun.py"
        }
        If None, SRU-style defaults are used.
    verbose : bool
        Print what’s happening.
    preserve_meta : bool
        Use shutil.copy2 (preserve metadata) if True, else shutil.copy.
    """
    # Defaults (SRU style)
    defaults = dict(
        script_name="stellar_retrieval_runfile_thisrun.py",
        utils_script_name="stellar_retrieval_utilities_thisrun.py",
        ini_name="iniFile_thisrun.py",
    )
    if names:
        defaults.update(names)
    copier = shutil.copy2 if preserve_meta else shutil.copy

    # Normalize paths
    os.makedirs(res_dir, exist_ok=True)
    src_script = this_script if os.path.isabs(this_script) else os.path.join(this_dir, this_script)
    src_ini    = iniFile   if os.path.isabs(iniFile)    else os.path.join(this_dir, iniFile)
    src_utils  = utils_script if os.path.isabs(utils_script) else os.path.join(this_dir, utils_script)

    dst_script = os.path.join(res_dir, defaults["script_name"])
    dst_ini    = os.path.join(res_dir, defaults["ini_name"])
    dst_utils  = os.path.join(res_dir, defaults["utils_script_name"])

    if verbose:
        print("\nSaving files...")
        print("-- Run-analysis file")
        print("  **Source:", src_script)
        print("  ->", dst_script)
    copier(src_script, dst_script)

    if verbose:
        print("\n-- INI file")
        print("  **Source:", src_ini)
        print("  ->", dst_ini)
    copier(src_ini, dst_ini)

    if verbose:
        print("\n-- Utilities file")
        print("  **Source:", src_utils)
        print("  ->", dst_utils)
    copier(src_utils, dst_utils)

    if verbose:
        print("... Done.**")

    return dict(script=dst_script, ini=dst_ini, utils=dst_utils)



def save_mcmc_to_pandas(results_folder, runname, sampler, burnin, ndim,
                        fitparanames, save_fit, prefix="stctm"):
    """
    Save the MCMC results to Pandas DataFrame, Astropy Table, and CSVs.

    Parameters
    ----------
    results_folder : str
        Path to the directory where output files should be saved.
    runname : str
        Identifier for this run.
    sampler : emcee.EnsembleSampler
        The MCMC sampler containing the chains and log-probabilities.
    burnin : int
        Number of steps per walker to discard as burn-in.
    ndim : int
        Number of fitted parameters.
    fitparanames : list of str
        Names of the fitted parameters.
    save_fit : bool
        If True, write CSV files for the samples and best-fit parameters.
    prefix : str, optional
        Prefix to use in output filenames ("stctm" or "exotune").

    Returns
    -------
    bestfit : pandas.DataFrame
        DataFrame containing best-fit parameter values (including MaxLike).
    ind_bestfit : int
        Index of the median/quantile-based best fit sample.
    ind_maxprob : int
        Index of the maximum-likelihood sample.
    parabestfit : ndarray
        Parameter values corresponding to the MaxLike sample.
    samples : pandas.DataFrame
        Flattened MCMC samples after burn-in.
    t_res : astropy.table.Table
        Astropy table representation of the samples.
    """
    # flatten samples across walkers and steps
    samples = pd.DataFrame(
        sampler.chain[:, burnin:, :].reshape((-1, ndim)),
        columns=fitparanames
    )
    lnprobability = pd.Series(
        sampler.lnprobability[:, burnin:].reshape(-1),
        name="lnprobability"
    )
    lnlikesave = pd.Series(
        sampler.lnprobability[:, burnin:].reshape(-1),
        name="lnlike"
    )

    panda = pd.concat([lnprobability, lnlikesave, samples], axis=1)
    t_res = table.Table.from_pandas(panda)

    if save_fit:
        aio.ascii.write(
            t_res,
            f"{results_folder}{prefix}_pandas_{runname}.csv",
            format="csv", overwrite=True
        )

    # derive best fit
    bestfit, ind_bestfit, ind_maxprob = samp2bestfit(panda)
    if save_fit:
        bestfit.to_csv(f"{results_folder}{prefix}_bestfit_{runname}.csv")

    print("\nMax Likelihood:\n")
    print(bestfit["MaxLike"])
    print("\n")

    parabestfit = np.array(bestfit["MaxLike"][2:])

    return bestfit, ind_bestfit, ind_maxprob, parabestfit, samples, t_res



def save_bestfit_stats(spec, ind_bestfit, fitparanames, flat_models,
                       results_folder, runname, prefix="stctm", save_fit=True):
    """
    Compute and save summary statistics (chi2, red-chi2, BIC) for the best-fit model.

    Parameters
    ----------
    spec : dict-like or object
        Observed spectrum. Must provide observed values and uncertainties as
        either keys ("yval", "yerrLow") or attributes (yval, yerrLow).
    ind_bestfit : int
        Index of the best-fit model.
    fitparanames : list of str
        Names of the fit parameters (used for degrees of freedom).
    flat_models : ndarray
        Array of model spectra (post-burn-in).
    results_folder : str
        Path to save the output.
    runname : str
        Identifier for this run.
    prefix : str, default="stctm"
        Filename prefix to distinguish different pipelines ("stctm", "exotune").
    save_fit : bool, default=True
        If True, writes results to CSV.

    Returns
    -------
    astropy.table.Table
        Table with chi2, redchi2, BIC, etc.
    """

    yval = _get(spec, "yval")
    yerr = _get(spec, "yerrLow")

    print("\nSaving stats on the best fit...")
    bestfit_stats = dict()
    best_model = flat_models[ind_bestfit]
    nPara = len(fitparanames)
    nDataPoints = len(yval)
    n_dof = nDataPoints - nPara
    bestfit_stats["ind_postburnin"] = ind_bestfit
    bestfit_stats["chi2"] = np.sum((yval - best_model) ** 2. / yerr ** 2.)
    bestfit_stats["redchi2"] = bestfit_stats["chi2"] / n_dof
    bestfit_stats["BIC"] = BIC(bestfit_stats["chi2"], nDataPoints, nPara)
    t_bestfit_stats = table.Table([bestfit_stats])

    if save_fit:
        print("Writing to file...")
        aio.ascii.write(
            t_bestfit_stats,
            f"{results_folder}{prefix}_bestfit_stats_{runname}.csv",
            format="csv", overwrite=True
        )

    return t_bestfit_stats



##  --- Plotting #


def setAxesFontSize(ax, fontsize):
    """
    Set the font size of the axes
    adapted from auxbenneke/utilities.py

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        axis to set the font size
    fontsize : int
        font size to set

    Returns
    -------
    None
    """
    for item in ([ax.title, ax.xaxis.label, ax.yaxis.label] +
                 ax.get_xticklabels() + ax.get_yticklabels()):
        item.set_fontsize(fontsize)


def chainplot(samples, labels=None, nwalkers=None, fontsize=None, lw=1, stepRange=None):
    """
    Create a chain plot from the samples
    adapted from auxbenneke/utilities.py

    Parameters
    ----------
    samples : numpy array
        array of shape (nsamp, npara) or (nwalkers, nsamp, npara)
    labels : list of str, optional
        list of parameter names
    nwalkers : int, optional
        number of walkers (if samples is of shape (nsamp, npara))
    fontsize : int, optional
        font size to set
    lw : int, optional
        line width
    stepRange : list of two int, optional
        range of steps to plot (if None, plot all steps)

    Returns
    -------
    fig : matplotlib.figure.Figure
        figure object
    axes : numpy array of matplotlib.axes.Axes
    """
    if samples.ndim == 2:
        nsamp = samples.shape[0]
        npara = samples.shape[1]
    elif samples.ndim == 3:
        npara = samples.shape[2]

    if nwalkers is not None:
        samples = samples.reshape([nwalkers, int(nsamp / nwalkers), npara])

    nx = int(np.sqrt(npara)) + 1
    ny = int(npara * 1.0 / nx) + 1

    fig, axes = plt.subplots(nx, ny, sharex=True, figsize=(20, 12))
    if axes.ndim == 1:
        axes = np.array([axes])

    if stepRange is not None:
        steps = np.linspace(stepRange[0], stepRange[1], samples.shape[1])

    for i in range(npara):
        setAxesFontSize(axes[int(i / ny), i % ny], fontsize)
        if samples.ndim == 2:
            axes[int(i / ny), i % ny].plot(samples[:, i].T, color="k", alpha=0.4, lw=lw, rasterized=False)
        elif samples.ndim == 3:
            if stepRange is not None:
                axes[int(i / ny), i % ny].plot(steps, samples[:, :, i].T, color="k", alpha=0.4, lw=lw, rasterized=False)
            else:
                axes[int(i / ny), i % ny].plot(samples[:, :, i].T, color="k", alpha=0.4, lw=lw, rasterized=False)

        if labels is not None:
            axes[int(i / ny), i % ny].set_ylabel(labels[i])

    return fig, axes


def xspeclog(ax, xlim=None, level=1, fmt="%2.1f"):
    """
    Set the x-axis to a log scale with major and minor ticks
    adapted from auxbenneke/utilities.py

    Parameters
    ----------
    ax : matplotlib.axes.Axes
        axis to set the x-axis to log scale
    xlim : list of two float, optional
        x-axis limits
    level : int, optional
        level of detail for the ticks (0.5, 1, 2, 3, 4)
    fmt : str, optional
        format for the major ticks

    Returns
    -------
    None
    """

    if level == 0.5:
        majorticks = np.arange(0.2, 6, 0.2)
        minorticks = np.arange(0.2, 6, 0.1)
    if level == 1:
        majorticks = [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0, 8.0]
        minorticks = np.arange(0.3, 6, 0.1)
    if level == 2:
        majorticks = np.r_[1.0, 1.5, np.arange(2, 9)]
        minorticks = None
    if level == 3:
        majorticks = np.r_[1.0, 1.5, 2, 3, 4, 6, 8]
        minorticks = np.r_[5, 7, 9.0]
    if level == 4:
        majorticks = np.r_[1, 2, 3, 4, 6, 8]
        minorticks = np.r_[5, 7, 9]

    ax.set_xscale('log')
    ax.minorticks_on()

    if majorticks is not None:
        ax.xaxis.set_major_locator(ticker.LogLocator(subs=majorticks))
        ax.xaxis.set_major_formatter(ticker.FormatStrFormatter(fmt))
    if minorticks is not None:
        ax.xaxis.set_minor_locator(ticker.LogLocator(subs=minorticks))
        ax.xaxis.set_minor_formatter(ticker.FormatStrFormatter(''))

    if xlim is not None:
        ax.set_xlim(xlim)





def _get(obj, key, default=None):
    """Dict-or-attr getter used across SRU functions."""
    if isinstance(obj, dict) + isinstance(obj, ptspec.TransSpec):
        return obj[key]
    else:
        return getattr(obj, key)

def plot_blobs_spectrum(
    spec,
    model_blobs,
    ind_bestfit,
    *,
    ax=None,
    kind="stctm",                # "stctm" (depth) or "exotune" (flux); only affects CSV label/prefix if desired
    bestfit_color="k",
    color="b",
    plot3sig=True,
    plot2sig=True,
    plot1sig=True,
    plotmedian=True,
    plotbestfit=True,
    legend_loc=1,
    save_csv=False,
    results_folder="",
    runname="",
    percentiles=(0.2, 2.3, 15.9, 50.0, 84.1, 97.7, 99.8),
):
    """
    Plot spectra obtained from the retrieval with uncertainty from blobs.

    Parameters
    ----------
    spec : TransSpec-like or StellSpec-like object
        Must support .plot(ax=...) and expose wavelength as either spec['wave'] or spec.wave.
    model_blobs : array-like
        array of model outputs sampled from the posterior distribution.
    ind_bestfit : int
        Index of the max-like model in `stctm_models_blobs`
    ax : matplotlib.axes.Axes, optional
        Matplotlib axis object to plot on. If None, a new axis is created.
    bestfit_color : str, default 'k'
        Color used to plot the best-fit model.
    color : str, default 'b'
        Color used for median, 1, 2, 3 sigma contours.
    plot3sig : bool, default True
        If True, plot the 3-sigma uncertainty region.
    plot2sig : bool, default True
        If True, plot the 2-sigma uncertainty region.
    plot1sig : bool, default True
        If True, plot the 1-sigma uncertainty region.
    plotmedian : bool, default True
        If True, plot the median model prediction.
    plotbestfit : bool, default True
        If True, plot the best-fit model.
    legend_loc : int, default 1
        Location of the legend in the plot (uses matplotlib legend location codes).
    save_csv : bool, default False
        If True, save a CSV file with the quantiles and best-fit predictions.
    results_folder : str, optional
        Directory path where the CSV file should be saved (if `save_csv=True`).
    runname : str, optional
        Base name used for the saved CSV file (if `save_csv=True`).

    Returns
    -------
    ax : matplotlib.axes.Axes
        The axis object with the plot drawn on it.

    """
    wave = _get(spec,"wave")

    # Determine whether ybands are samples or precomputed percentiles
    ybands = np.asarray(model_blobs)
    if ybands.ndim != 2:
        raise ValueError("ybands must be 2D: (nsamples or npercentiles, n_wave).")

    if ybands.shape[0] == len(percentiles):
        # Treat as precomputed percentiles
        pct = ybands
        best = None if ind_bestfit is None else ybands[ind_bestfit]  # not typical if already percentiles
    else:
        # Compute percentiles from samples axis
        pct = np.nanpercentile(ybands, percentiles, axis=0)
        best = None if ind_bestfit is None else ybands[ind_bestfit, :]

    # Plot base spectrum (spec knows how to draw itself)
    if ax is None:
        fig, ax = spec.plot()
    else:
        fig = None
        spec.plot(ax=ax)

    # Shade bands
    if plot1sig:
        ax.fill_between(wave, pct[2], pct[4], color=color, alpha=0.5, zorder=-9, label=r'1$\sigma$')
    if plot2sig:
        ax.fill_between(wave, pct[1], pct[5], color=color, alpha=0.3, zorder=-10, label=r'2$\sigma$')
    if plot3sig:
        ax.fill_between(wave, pct[0], pct[6], color=color, alpha=0.2, zorder=-10, label=r'3$\sigma$')

    # Median and best-fit lines
    if plotmedian:
        ax.plot(wave, pct[3], color=color, zorder=-8, label='Median')
    if plotbestfit and best is not None:
        ax.plot(wave, best, color=bestfit_color, zorder=-8, label='Max. likelihood')

    ax.legend(loc=legend_loc)

    if save_csv:
        dct = dict()
        dct["wave"] = deepcopy(wave)
        if best is not None:
            dct["bestfit"] = best
        dct["median"]   = pct[3]
        dct["+1 sigma"] = pct[4]
        dct["-1 sigma"] = pct[2]
        dct["+2 sigma"] = pct[5]
        dct["-2 sigma"] = pct[1]
        dct["+3 sigma"] = pct[6]
        dct["-3 sigma"] = pct[0]

        t = table.Table(data=dct)
        # keep the same filename pattern the old utilities wrote
        t.write(results_folder + "blobs_1_2_3_sigma" + runname + ".csv", overwrite=True)

    return fig, ax

def plot_stctm_blobs(spec, stctm_models_blobs,
                     ind_bestfit, ax=None,
                     bestfit_color='k', color="b",
                     plot3sig=True, plot2sig=True, plot1sig=True, plotmedian=True,
                     plotbestfit=True, legend_loc=1, save_csv=False,
                     results_folder="", runname=""):
    """
    Plot spectra obtained from the retrieval with uncertainty from blobs.

    Parameters
    ----------
    spec: TransSpec object
        (planet atmosphere observations in transmission)
    stctm_models_blobs : array-like
        array of model outputs sampled from the posterior distribution.
    ind_bestfit : int
        Index of the max-like model in `stctm_models_blobs`
    ax : matplotlib.axes.Axes, optional
        Matplotlib axis object to plot on. If None, a new axis is created.
    bestfit_color : str, default 'k'
        Color used to plot the best-fit model.
    color : str, default 'b'
        Color used for median, 1, 2, 3 sigma contours.
    plot3sig : bool, default True
        If True, plot the 3-sigma uncertainty region.
    plot2sig : bool, default True
        If True, plot the 2-sigma uncertainty region.
    plot1sig : bool, default True
        If True, plot the 1-sigma uncertainty region.
    plotmedian : bool, default True
        If True, plot the median model prediction.
    plotbestfit : bool, default True
        If True, plot the best-fit model.
    legend_loc : int, default 1
        Location of the legend in the plot (uses matplotlib legend location codes).
    save_csv : bool, default False
        If True, save a CSV file with the quantiles and best-fit predictions.
    results_folder : str, optional
        Directory path where the CSV file should be saved (if `save_csv=True`).
    runname : str, optional
        Base name used for the saved CSV file (if `save_csv=True`).

    Returns
    -------
    fig : matplotlib.figure.Figure
    ax : matplotlib.axes.Axes
        The axis object with the plot drawn on it.

    """

    return plot_blobs_spectrum(
        spec,
        stctm_models_blobs,
        ind_bestfit,
        ax=ax,
        kind="stctm",
        bestfit_color=bestfit_color,
        color=color,
        plot3sig=plot3sig,
        plot2sig=plot2sig,
        plot1sig=plot1sig,
        plotmedian=plotmedian,
        plotbestfit=plotbestfit,
        legend_loc=legend_loc,
        save_csv=save_csv,
        results_folder=results_folder,
        runname=runname)

def plot_stctm_samples_res(spec, param, fitparanames,
                           ind_bestfit, post_burnin_samples, T_grid, logg_grid,
                           modelgrid_wave,
                           grid_models_fixedresP,
                           sample_spectra=None, modelgrid_resP=10000,
                           target_resP=100, N_samp=1000, ax=None,
                           bestfit_color='k', color="b", plot3sig=True,
                           plot2sig=True, plot1sig=True, plotmedian=True,
                           plotbestfit=True, legend_loc=1, save_csv=True,
                           results_folder="", runname=""):
    """
    Plot model spectra at chosen fixed R from a stellar contamination retrieval

    This function generates a forward-modeled stellar contamination spectrum using either provided sample spectra or
    by computing spectra from posterior samples. It plots the median, 1/2/3-sigma confidence intervals, and optionally the
    maximum likelihood (best-fit) spectrum.

    Parameters
    ----------
    spec: TransSpec object
        (planet atmosphere observations in transmission)
    param : dict
        Dictionary of default or initialized model parameters.
    fitparanames : list of str
        Names of parameters varied in the fit.
    ind_bestfit : int
        Index of the maximum likelihood (best-fit) sample in `post_burnin_samples`.
    post_burnin_samples : pandas.DataFrame
        Posterior samples (after burn-in)
    T_grid : array-like
        Grid of stellar temperatures used to interpolate model spectra
    logg_grid : array-like
        Grid of surface gravities used to index model spectra.
    modelgrid_wave : array-like
        Wavelength grid corresponding to the model grid spectra.
    grid_models_fixedresP : ndarray
        Array containing model spectra at fixed resolution, indexed by temperature and gravity.
    sample_spectra : ndarray, optional
        Pre-computed array of posterior model spectra (shape: [N_samp, n_wave]). If None, spectra are generated from samples.
    modelgrid_resP : int, default 10000
        Resolving power of the model grid (used to determine convolution kernel width).
    target_resP : int, default 100
        Target resolving power for the final spectrum, used for spectral convolution.
    N_samp : int, default 1000
        Number of posterior samples to draw for uncertainty estimation.
    ax : matplotlib.axes.Axes, optional
        Matplotlib axis object to plot on. If None, a new figure and axis are created.
    bestfit_color : str, default 'k'
        Line color for the best-fit model spectrum.
    color : str, default 'b'
        Base color for uncertainty shading and median spectrum line.
    plot3sig : bool, default True
        If True, plot the 3-sigma (99.8%) confidence region.
    plot2sig : bool, default True
        If True, plot the 2-sigma (95.4%) confidence region.
    plot1sig : bool, default True
        If True, plot the 1-sigma (68.3%) confidence region.
    plotmedian : bool, default True
        If True, plot the median model spectrum.
    plotbestfit : bool, default True
        If True, plot the best-fit (maximum likelihood) spectrum.
    legend_loc : int, default 1
        Location of the legend (matplotlib legend code).
    save_csv : bool, default True
        If True, save a CSV file with the best-fit and quantile spectra.
    results_folder : str, optional
        Path to the folder where results (CSV) should be saved.
    runname : str, optional
        Custom string used in the saved CSV file name.

    Returns
    -------
    fig : matplotlib.figure.Figure or None
        The matplotlib figure object. None if an existing axis was passed.
    ax : matplotlib.axes.Axes
        The axis containing the plot.
    sample_spectra : ndarray
        Array of model spectra generated from posterior samples.

    """

    # get the target wavelength array
    kernel = Gaussian1DKernel(modelgrid_resP / target_resP / 2.35)  # *2 because FWHM = 2 standard deviation
    l = int(kernel.shape[0] / 2)
    wv_array = modelgrid_wave[l:-l]
    # ind = np.where((wv_array>spec["waveMin"][0])*(wv_array<spec["waveMax"][-1]))

    if sample_spectra is None:  # unless the grid of sample spectra is provided
        # draw random samples from the post-burnin samples
        if len(post_burnin_samples) < N_samp:
            N_samp = len(post_burnin_samples)
            print("Too few samples, using N_samp=", N_samp)

        ind_samples = np.random.choice(np.arange(len(post_burnin_samples)), size=N_samp, replace=False)

        # calculate array of sample spectra
        sample_spectra = np.zeros((N_samp, wv_array.size))
        print("Calculating sample spectra for plotting...")
        for i in range(N_samp):
            if i % 100 == 0:
                print("i=", i + 1, "/", N_samp)
            theta = post_burnin_samples.iloc[ind_samples[i]]
            for j, paraname in enumerate(fitparanames):
                param[paraname] = theta.loc[paraname]
            param = get_derived_param(param)

            ind_Tspot = np.argmin(np.abs(T_grid - param["Tspot"]))
            ind_Tfac = np.argmin(np.abs(T_grid - param["Tfac"]))
            ind_Tphot = np.argmin(np.abs(T_grid - param["Tphot"]))
            ind_logg_phot = np.argmin(np.abs(logg_grid - param["logg_phot"]))
            ind_logg_het = np.argmin(np.abs(logg_grid - param["logg_het"]))

            model_spot = grid_models_fixedresP[ind_Tspot, ind_logg_het]
            model_phot = grid_models_fixedresP[ind_Tphot, ind_logg_phot]
            model_fac = grid_models_fixedresP[ind_Tfac, ind_logg_het]

            model_stctm = Dlam_obs(param["Dscale"], param['fspot'], param['ffac'],
                                   model_phot, model_spot, model_fac)

            # convolve the model to the target resolving power
            kernel = Gaussian1DKernel(modelgrid_resP / target_resP / 2.35)  # *2 because FWHM = 2 standard deviation
            l = int(kernel.shape[0] / 2)
            # x = wave[l:-l]
            model_stctm = convolve(model_stctm, kernel)[l:-l]
            # pdb.set_trace()
            sample_spectra[i] = deepcopy(model_stctm)

    # calculate spectrum for best-fit parameters
    theta = post_burnin_samples.iloc[ind_bestfit]
    for i, paraname in enumerate(fitparanames):
        param[paraname] = theta.loc[paraname]
    param = get_derived_param(param)

    ind_Tspot = np.argmin(np.abs(T_grid - param["Tspot"]))
    ind_Tfac = np.argmin(np.abs(T_grid - param["Tfac"]))
    ind_Tphot = np.argmin(np.abs(T_grid - param["Tphot"]))
    ind_logg_phot = np.argmin(np.abs(logg_grid - param["logg_phot"]))
    ind_logg_het = np.argmin(np.abs(logg_grid - param["logg_het"]))

    model_spot = grid_models_fixedresP[ind_Tspot, ind_logg_het]
    model_phot = grid_models_fixedresP[ind_Tphot, ind_logg_phot]
    model_fac = grid_models_fixedresP[ind_Tfac, ind_logg_het]

    model_stctm = Dlam_obs(param["Dscale"], param['fspot'], param['ffac'],
                           model_phot, model_spot, model_fac)

    # convolve the model to the target resolving power
    kernel = Gaussian1DKernel(modelgrid_resP / target_resP / 2.35)  # *2 because FWHM = 2 standard deviation
    l = int(kernel.shape[0] / 2)
    # x = wave[l:-l]
    stctm_best = convolve(model_stctm, kernel)[l:-l]

    # calculate percentiles from sample spectra
    perc_spectra = get_stctm_blobs(sample_spectra, percentiles=[0.2, 2.3, 15.9, 50., 84.1, 97.7, 99.8])

    lowest_z = 1000

    if ax is None:
        fig, ax = spec.plot(zorder=lowest_z + 3)
    else:
        fig = None
        spec.plot(ax=ax, zorder=lowest_z + 3)


    if plot1sig:
        ax.fill_between(wv_array, perc_spectra[2], perc_spectra[4], color=color, alpha=0.5, zorder=lowest_z + 1,
                        label=r'1$\sigma$')

    if plot2sig:
        ax.fill_between(wv_array, perc_spectra[1], perc_spectra[5], color=color, alpha=0.3, zorder=lowest_z,
                        label=r'2$\sigma$')

    if plot3sig:
        ax.fill_between(wv_array, perc_spectra[0], perc_spectra[6], color=color, alpha=0.2, zorder=lowest_z,
                        label=r'3$\sigma$')

    if plotmedian:
        ax.plot(wv_array, perc_spectra[3], color=color, zorder=lowest_z + 2, label=r'Median')

    if plotbestfit:
        ax.plot(wv_array, stctm_best, color=bestfit_color, zorder=lowest_z + 2, label=r'Max. likelihood')

    ax.legend(loc=legend_loc, ncol=2)

    if save_csv:
        dct = dict()
        dct["wave"] = deepcopy(wv_array)
        dct["bestfit"] = stctm_best
        dct["median"] = perc_spectra[3]
        dct["+1 sigma"] = perc_spectra[4]
        dct["-1 sigma"] = perc_spectra[2]
        dct["+2 sigma"] = perc_spectra[5]
        dct["-2 sigma"] = perc_spectra[1]
        dct["+3 sigma"] = perc_spectra[6]
        dct["-3 sigma"] = perc_spectra[0]

        t = table.Table(data=dct)
        t.write(results_folder + "fixedR_1_2_3_sigma" + runname + ".csv", overwrite=True)

    return fig, ax, sample_spectra

    # return fig, ax, sample_spectra

def get_percentile_blobs(arr, percentiles=(0.2, 2.3, 15.9, 50.0, 84.1, 97.7, 99.8), axis=0):
    """
    Compute percentile envelopes along a samples axis.

    Parameters
    ----------
    arr : ndarray
        Array of model outputs with the samples dimension along `axis`.
    percentiles : sequence of float, optional
        Percentiles (0–100) to compute. Defaults to ~±1/2/3σ plus median for a Gaussian.
    axis : int, optional
        Axis corresponding to samples (default 0).

    Returns
    -------
    ndarray
        Percentile slices with shape:
        (len(percentiles), ...) where the samples axis is reduced.
    """
    return np.nanpercentile(arr, percentiles, axis=axis)


def get_stctm_blobs(stctm_models_blobs, percentiles=[0.2, 2.3, 15.9, 84.1, 97.7, 99.8]):
    """
    Get the median, 1, 2 and 3sigma prediction spectrum from the blobs

    Parameters
    ----------
    stctm_models_blobs: array of blobs
    percentiles: list of percentiles to compute

    Returns
    -------
    spectrum corresponding to each percentile
    """

    return get_percentile_blobs(stctm_models_blobs, percentiles=percentiles)


def get_stctm_amplitude(spec, stctm_percentiles):
    """
    Get amplitude of stellar contamination signature from the retrieval

    Parameters
    ----------
    spec: TransSpec object
    stctm_percentiles: spectra obtained for each of the computed percentiles

    Returns
    -------
    amplitude of the stellar contamination component at 1, 2, 3 sigma
    """
    med = np.median(spec['yval'])
    stctm_percentiles = stctm_percentiles - med
    ampl_3sig = np.max(np.array([np.abs(stctm_percentiles[0]), np.abs(stctm_percentiles[-1])]), axis=0)
    ampl_2sig = np.max(np.array([np.abs(stctm_percentiles[1]), np.abs(stctm_percentiles[-2])]), axis=0)
    ampl_1sig = np.max(np.array([np.abs(stctm_percentiles[2]), np.abs(stctm_percentiles[-3])]), axis=0)
    return ampl_1sig, ampl_2sig, ampl_3sig


def plot_stctm_amplitude(spec, stctm_models_blobs,
                         ax=None, color="b",
                         plot3sig=True, plot2sig=True, plot1sig=True):
    """
    Plot the amplitude of the stellar contamination signature from the retrieval

    Parameters
    ----------
    spec: TransSpec object
        Observed planet spectrum
    stctm_models_blobs: array
        Blobs containing the models integrated within the bandpass of each data point
    ax : matplotlib.axes.Axes, optional
        Matplotlib axis object to plot on. If None, a new figure and axis are created.
    color : str, default 'b'
        Base color for uncertainty shading and median spectrum line.
    plot3sig : bool, default True
        If True, plot the 3-sigma (99.8%) confidence region.
    plot2sig : bool, default True
        If True, plot the 2-sigma (95.4%) confidence region.
    plot1sig : bool, default True
        If True, plot the 1-sigma (68.3%) confidence region.

    Returns
    -------
    fig : matplotlib.figure.Figure or None
        The matplotlib figure object. None if an existing axis was passed.
    ax : matplotlib.axes.Axes
        The axis containing the plot.
    """

    if ax is None:
        fig, ax = plt.subplots(1, 1)
    else:
        fig = None
    stctm_percentiles = get_stctm_blobs(stctm_models_blobs)
    ampl_1sig, ampl_2sig, ampl_3sig = get_stctm_amplitude(spec, stctm_percentiles)
    zeros = np.zeros_like(ampl_1sig)

    if plot1sig:
        ax.fill_between(spec["wave"], ampl_1sig, zeros, color=color, alpha=0.5, zorder=-9, label=r'1$\sigma$')

    if plot2sig:
        ax.fill_between(spec["wave"], ampl_2sig, zeros, color=color, alpha=0.3, zorder=-10, label=r'2$\sigma$')

    if plot3sig:
        ax.fill_between(spec["wave"], ampl_3sig, zeros, color=color, alpha=0.2, zorder=-10, label=r'3$\sigma$')

    ax.legend(loc=1)
    ax.set_xlabel(r'Wavelength [$\mu m$]')
    ax.set_ylabel(r'|$A_\mathrm{contam}|$ [ppm]')

    return fig, ax


# corner plot function

def plot_corner_master(
    samples,
    *,
    labels=None,
    color="coral",
    plot_datapoints=False,
    smooth=1.0,
    quantiles=(0.16, 0.5, 0.84),
    title_kwargs=None,
    hist_kwargs=None,
    rg=None,
    show_titles=True,
    levels=(0.393, 0.865, 0.989),
    truths=None,
    truth_color="k",
    **kwargs
):
    """
    One master for both TLS and exotune retrieval corner plots.

    Parameters largely mirror `corner.corner`.
    - `samples` can be a numpy array or a pandas DataFrame.
    - `labels`: if None and `samples` is a DataFrame, uses DataFrame columns.

    Returns
    -------
    fig : matplotlib.figure.Figure
    """
    # Accept pandas DataFrame or ndarray
    try:
        import pandas as _pd  # local import to avoid hard dep
        if isinstance(samples, _pd.DataFrame):
            if labels is None:
                labels = list(samples.columns)
            samples = samples.to_numpy()
    except Exception:
        pass

    # Labels sanity
    if labels is None:
        raise ValueError("plot_corner_master: `labels` must be provided or use a DataFrame with column names.")
    if len(labels) != (samples.shape[1] if samples.ndim == 2 else samples.shape[-1]):
        raise ValueError("plot_corner_master: `labels` length must match number of columns in samples.")

    # Defaults
    if title_kwargs is None:
        title_kwargs = {"fontsize": 12}
    if hist_kwargs is None:
        hist_kwargs = {"linewidth": 3}
    # enforce color into hist_kwargs
    hist_kwargs = dict(hist_kwargs)
    hist_kwargs["color"] = color

    # Call corner
    fig = corner.corner(
        samples,
        labels=labels,
        plot_datapoints=plot_datapoints,
        smooth=smooth,
        show_titles=show_titles,
        quantiles=quantiles,
        title_kwargs=title_kwargs,
        color=color,
        hist_kwargs=hist_kwargs,
        range=rg,
        levels=levels,
        truths=truths,
        truth_color=truth_color,
        **kwargs,
    )
    return fig


def plot_corner(samples, plotparams, plot_datapoints=False, smooth=1.,
                quantiles=[0.16, 0.5, 0.84], title_kwargs={'fontsize': 12},
                hist_kwargs={"linewidth": 3}, rg=None,
                show_titles=True, levels=(0.393, 0.865, 0.989), **kwargs):
    """
    Corner plot for an emcee fit of the water mass fraction that matches
    the observed planet params

    Parameters
    ----------
    samples: generated by emcee sampler
    plotparams: plot params
    other args: args for the corner function


    Returns
    -------
    figure with the corner plot
    """
    return plot_corner_master(
        samples,
        labels=plotparams["labels"],
        color=plotparams["hist_color"],
        plot_datapoints=plot_datapoints,
        smooth=smooth,
        quantiles=quantiles,
        title_kwargs=title_kwargs,
        hist_kwargs=hist_kwargs,
        rg=rg,
        show_titles=show_titles,
        levels=levels,
        **kwargs
    )


def plot_custom_corner(samples, fitparanames, parabestfit):
    """
    Plot a custom corner plot with the parameters in a specific order

    Parameters
    ----------
    samples: array of posterior samples
    fitparanames: labels for the fitted parameters
    parabestfit: fitted parameters for the best-fit model

    Returns
    -------
    fig : matplotlib.figure.Figure
        The matplotlib figure object.
    """
    # reorder samples
    ordered_samples = np.zeros_like(samples)
    ordered_fitparanames_all = ["fspot", "log_fspot", "deltaTspot", "ffac", "log_ffac", "deltaTfac", "dlogg_het",
                                "Tphot", "logg_phot", "Dscale"]
    ordered_fitparanames = []
    for p in ordered_fitparanames_all:
        if p in fitparanames:
            ordered_fitparanames.append(p)
    ordered_parabestfit = np.zeros_like(parabestfit)
    for i, p in enumerate(ordered_fitparanames):
        ind = np.where(np.array(fitparanames) == p)
        # print(ind)
        ordered_samples[:, i] = np.array(samples)[:, ind[0][0]]
        ordered_parabestfit[i] = parabestfit[ind[0][0]]

    plotparams = dict()
    plotparams["hist_color"] = "coral"
    plotparams["labels"] = get_labels_from_fitparanames(ordered_fitparanames)
    # pdb.set_trace()

    fig = plot_corner(ordered_samples, plotparams, smooth=0.2, fill_contours=True,
                      truths=ordered_parabestfit, truth_color="k")

    fig.set_dpi(50)
    fig.set_figheight(11)
    fig.set_figwidth(15)

    return fig




def format_param_str(
        param,
        fitparanames=None,
        *,
        mode=None,  # "flux" (ExoTUNE) | "depth" (TLS STCTM) | None (auto)
        include_fit_list=False,  # prepend a line listing the fitted param names
        wrap_at=None  # e.g. 50 -> wrap long "Fitted params" line
):
    """
    Format a compact, human-readable summary of stellar and fitted parameters.

    Works for both TLS retrieval (depth mode) and ExoTUNE (flux mode). If `mode` is
    not provided, it is inferred from the available keys in `param`.

    Parameters
    ----------
    param : dict
        Dictionary of default/fitted parameter values.
    fitparanames : list[str] or None
        Names of the parameters varied in the fit (optional, used only if
        include_fit_list=True).
    mode : {"flux","depth",None}, optional
        "flux" for ExoTUNE (may include Fscale/errInfl), "depth" for TLS (may include Dscale).
        If None, inferred from keys present in `param`.
    include_fit_list : bool
        If True, include a first line "Fitted params: [...]".
    wrap_at : int or None
        If set, wraps the "Fitted params" line at ~wrap_at characters.

    Returns
    -------
    str
        A multi-line summary string.
    """
    # Expand any derived values (Fscale from logFscale, errInfl from logErrInfl, temps, etc.)
    p = get_derived_param(param)
    # Normalize key naming across TLS/exotune retrievals
    p = _norm_keys(p)

    # Infer mode if not provided
    if mode is None:
        if ("logFscale" in p) or ("Fscale" in p) or ("logErrInfl" in p) or ("errInfl" in p):
            mode = "flux"
        elif "Dscale" in p:
            mode = "depth"
        else:
            # default to depth if ambiguous
            mode = "depth"

    def _fmt_num(x, n=4):
        """

        String formatter to avoid long floats
        Parameters
        ----------
        x: float
            Number to change to str
        n: int
            Number of points after the decimal to keep

        Returns
        -------
        str(int(x * (10 ** n)) / (10 ** n))

        """
        try:
            return str(int(x * (10 ** n)) / (10 ** n))
        except Exception:
            return str(x)

    def _wrap(text, nchar):
        """
        Make sure that str do not go over a certain length for printing to fig

        Parameters
        ----------
        text:
            text to wrap
        nchar:
            N characters to do wrapping at

        Returns
        -------
        full string with line breaks
        """
        if not nchar:
            return text
        words = text.split()
        line, lines = "", []
        for w in words:
            if len((line + " " + w).strip()) <= nchar:
                line = (line + " " + w).strip()
            else:
                lines.append(line)
                line = w
        if line:
            lines.append(line)
        return "\n".join(lines)

    lines = []

    # Optional header with fitted parameter names
    if include_fit_list and fitparanames:
        lines.append(_wrap("Fitted params: " + str(list(fitparanames)), wrap_at))

    # Stellar params block
    lines.append(
        "Stellar params: Tphot=" + _fmt_num(p["Tphot"], 1) +
        "  met=" + str(p.get("met", ""))
    )
    # use normalized keys
    lines.append(
        "logg_phot=" + _fmt_num(p.get("loggphot", p.get("logg_phot", np.nan)), 2) +
        "  logg_het=" + _fmt_num(p.get("logghet", p.get("logg_het", np.nan)), 2)
    )
    lines.append(
        "Tspot=" + _fmt_num(p["Tspot"], 1) +
        "  Tfac=" + _fmt_num(p["Tfac"], 1)
    )
    lines.append(
        "fspot=" + _fmt_num(p.get("fspot", 0.0), 4) +
        "  ffac=" + _fmt_num(p.get("ffac", 0.0), 4)
    )

    # Mode-specific extras
    if mode == "flux":
        # Only include if present (exotune runs)
        if "Fscale" in p:
            lines.append("Fscale=" + _fmt_num(p["Fscale"], 4))
        if "errInfl" in p:
            lines.append("errInfl=" + _fmt_num(p["errInfl"], 4))
    elif mode == "depth":
        if "Dscale" in p:
            lines.append("Dscale=" + _fmt_num(p["Dscale"], 4))

    return "\n" + "\n".join(lines)


def get_labels_from_fitparanames_master(fitparanames, include_units=False):
    """
    Build LaTeX labels for corner/trace plots, accepting SRU and XTU param names.

    Parameters
    ----------
    fitparanames : list[str]
    include_units : bool
        If True, include [K] on temperature-related labels (XTU style).
        If False, omit units (SRU style).

    Returns
    -------
    list[str] : labels aligned with `fitparanames`
    """
    # Fix differences between the two naming conventions
    alias = {
        "loggphot": "logg_phot",
        "logghet": "logg_het",
        "dlogghet": "dlogg_het",
    }

    def norm(p):
        return alias.get(p, p)

    k_unit = " [K]" if include_units else ""

    labels_map = {
        "fspot":       r"$f_\mathrm{spot}$",
        "log_fspot":   r"$\log_{10} f_\mathrm{spot}$",
        "ffac":        r"$f_\mathrm{fac}$",
        "log_ffac":    r"$\log_{10} f_\mathrm{fac}$",
        "deltaTfac":   r"$\Delta T_\mathrm{fac}$" + k_unit,
        "deltaTspot":  r"$\Delta T_\mathrm{spot}$" + k_unit,
        "Tphot":       r"$T_\mathrm{phot}$" + k_unit,
        "Dscale":      r"$D$",
        "logFscale":   r"$\log_{10} F$",
        "logErrInfl":  r"$\log_{10}\ \mathrm{err.\ factor}$",
        "logg_het":    r"$\log g_\mathrm{het}$",
        "dlogg_het":   r"$\Delta \log g_\mathrm{het}$",
        "logg_phot":   r"$\log g_\mathrm{phot}$",
    }

    labels = []
    for p in fitparanames:
        key = norm(p)
        labels.append(labels_map.get(key, p))  # fall back to raw name if unknown
    return labels


def get_labels_from_fitparanames(fitparanames):
    """
    Get the labels for the corner plot from the fit parameter names

    Parameters
    ----------
    fitparanames: labels of fitted parameters in the retrieval

    Returns
    -------
    labels to use in the corner plot
    """

    return get_labels_from_fitparanames_master(fitparanames, include_units=False)




def plot_maxlike_and_maxprob(spec,param,parabestfit,ind_maxprob,ind_bestfit,fitparanames,
        models_flat,*,pad=0.25,legend_loc=4,title="Best-fit model",best_label="Max. Likelihood",prob_label="Max. Probability",
        best_color="r",prob_color="slateblue",best_alpha=0.6,prob_alpha=1.0,best_marker=".",prob_marker="o",best_ms=50,
        prob_ms=30,show_param_text=True,formatter=None,  include_units=False,
        # choose ONE of (text_xy) or (text_rel); if neither, defaults to axes-fraction near top-left
        text_xy=None,  text_rel=(0.02, 0.92),  text_fontsize=10,text_color="k",text_bbox=None,text_ha="left",text_va="top"):
    """
    Plot the maximum likelihood and maximum probability stellar contamination model spectra.
    Works with TLS retrieval dict-like spec (spec["wave"]) or exotune-retrieval attribute spec (spec.wave).

    Parameters
    ----------
    spec : TransSpec object
        Observed spectrum object
    param : dict
        Default parameter dictionary to be updated with the best-fit values.
    parabestfit : array-like
        Best-fit parameter values from the retrieval.
    ind_maxprob : int
        Index of the highest posterior probability model in `flat_st_ctm_models`.
    ind_bestfit : int
        Index of the maximum likelihood model in `flat_st_ctm_models`.
    fitparanames : list of str
        Names of parameters included in the fit.
    flat_st_ctm_models : array-like
        Array of stellar contamination models from the posterior.
    pad : float, default 0.25
        Padding around wavelength range for plot limits.

    Returns
    -------
    fig : matplotlib.figure.Figure
        The matplotlib figure object.
    ax : matplotlib.axes.Axes
        The axis with the plotted spectrum.
    """


    wave = _get(spec, "wave")
    yval = _get(spec, "yval")
    waveMin = _get(spec, "waveMin")
    waveMax = _get(spec, "waveMax")

    fig, ax = spec.plot()

    # fill best-fit dict
    param_bestfit = deepcopy(param)
    for i, p in enumerate(fitparanames):
        param_bestfit[p] = parabestfit[i]

    # plot points
    ax.scatter(wave, models_flat[ind_maxprob], label=prob_label,
               color=prob_color, alpha=prob_alpha, marker=prob_marker, s=prob_ms)
    ax.scatter(wave, models_flat[ind_bestfit], label=best_label,
               color=best_color, alpha=best_alpha, marker=best_marker, s=best_ms)

    # annotate parameters
    if show_param_text and callable(formatter):
        try:
            txt = formatter(param_bestfit, fitparanames, include_units=include_units)
        except TypeError:
            txt = formatter(param_bestfit, fitparanames)

        if text_xy is not None:
            ax.text(text_xy[0], text_xy[1], txt,
                    fontsize=text_fontsize, color=text_color,
                    bbox=text_bbox, ha=text_ha, va=text_va)
        else:
            ax.annotate(txt, xy=text_rel, xycoords="axes fraction",
                        fontsize=text_fontsize, color=text_color,
                        bbox=text_bbox, ha=text_ha, va=text_va)

    # limits, title, legend
    med_y = np.median(yval)
    ax.set_xlim(np.min(waveMin) - pad / 2, np.max(waveMax) + pad)
    ax.set_ylim(0.8 * med_y, 1.15 * med_y)
    ax.set_title(title)
    ax.legend(loc=legend_loc)
    return fig, ax


def get_and_plot_residual_spec(spec, flat_st_ctm_models, ind_bestfit):
    """
    Compute and plot the residual spectrum after subtracting the best-fit stellar contamination model.

    Parameters
    ----------
    spec : TransSpec object
        Observed spectrum object
    flat_st_ctm_models : array-like
        Array of stellar contamination models from the posterior.
    ind_bestfit : int
        Index of the best-fit model to subtract.

    Returns
    -------
    fig : matplotlib.figure.Figure
        The matplotlib figure object.
    ax : matplotlib.axes.Axes
        The axis with the plotted residual spectrum.
    residual_spec : object
        The spectrum object with residual values (original - best-fit model).
    """

    best_fit_dppm = flat_st_ctm_models[ind_bestfit]

    residual_spec = deepcopy(spec)
    for i in range(len(residual_spec["yval"])):
        residual_spec[i]['yval'] = residual_spec[i]['yval'] - best_fit_dppm[i]

    waveunit = "um"
    residual_spec['wave'].unit = waveunit
    residual_spec['waveMin'].unit = waveunit
    residual_spec['waveMax'].unit = waveunit
    # Meta data
    residual_spec.meta['waveunit'] = waveunit

    # Plot best fit stellar contamination model
    fig, ax = residual_spec.plot(pretty=True)
    return fig, ax, residual_spec


def get_and_plot_bestfitcorr_spec(spec, flat_st_ctm_models, bestfit, ind_bestfit, pad=0.25):
    """
    Correct the observed spectrum using the best-fit stellar contamination model and plot the corrected spectrum.

    Parameters
    ----------
    spec : TransSpec object
        Observed spectrum object
    flat_st_ctm_models : array-like
        Array of stellar contamination models from the posterior.
    bestfit : pandas.Series or DataFrame
        DataFrame containing best-fit parameter values including 'Dscale'.
    ind_bestfit : int
        Index of the best-fit model in `flat_st_ctm_models`.
    pad : float, default 0.25
        Padding to extend the x-axis plot limits.

    Returns
    -------
    fig : matplotlib.figure.Figure
        The matplotlib figure object.
    ax : matplotlib.axes.Axes
        The axis with the corrected spectrum.
    corrected_spec : object
        Spectrum object corrected by dividing out the best-fit model.
    """

    best_fit_stctm_spec = flat_st_ctm_models[ind_bestfit]

    # divide this best-fitting stellar contamination spectrum by the best-fitting Dscale to get e_lambda
    if "Dscale" in list(bestfit.index):
        ind_Dscale = np.where(np.array(list(bestfit.index)) == "Dscale")[0][0]
        best_fit_Dscale = bestfit["MaxLike"][ind_Dscale]
        best_fit_elambda = best_fit_stctm_spec / best_fit_Dscale
    else:
        best_fit_elambda = best_fit_stctm_spec

    # divide the observed spectrum by e_lambda
    corrected_spec = deepcopy(spec)
    for i in range(len(corrected_spec["yval"])):
        corrected_spec[i]['yval'] = corrected_spec[i]['yval'] / best_fit_elambda[i]

    waveunit = "um"
    corrected_spec['wave'].unit = waveunit
    corrected_spec['waveMin'].unit = waveunit
    corrected_spec['waveMax'].unit = waveunit
    # Meta data
    corrected_spec.meta['waveunit'] = waveunit
    corrected_spec.meta['color'] = "k"

    # Plot best fit stellar contamination model
    fig, ax = corrected_spec.plot(pretty=True)
    ax.set_xlim(np.min(spec["waveMin"]) - pad / 2, np.max(spec["waveMax"]) + pad)
    ax.set_ylim(0.8 * np.median(corrected_spec['yval']), 1.15 * np.median(corrected_spec['yval']))
    ax.set_title("Corrected by the max. likelihood model")
    return fig, ax, corrected_spec


def get_and_plot_stctmcorr_spec(spec, flat_st_ctm_models, samples, fitparanames, nsamp=1000, pad=0.25):
    """
    Correct the observed spectrum using an ensemble of posterior stellar contamination models and plot the result.

    Parameters
    ----------
    spec : TransSpec object
        Observed spectrum object
    flat_st_ctm_models : ndarray
        Array of stellar contamination spectra from the posterior.
    samples : pandas.DataFrame
        Posterior samples, including 'Dscale' values.
    fitparanames : list of str
        Names of the fitted parameters (not directly used but included for consistency).
    nsamp : int, default 1000
        Number of posterior samples to use for correction.
    pad : float, default 0.25
        Padding to extend the x-axis plot limits.

    Returns
    -------
    fig : matplotlib.figure.Figure
        The matplotlib figure object.
    ax : matplotlib.axes.Axes
        Axis with the plotted corrected spectrum.
    spec_stctmcorr : object
        Corrected spectrum object, updated with uncertainty from posterior correction.
    """

    spec_stctmcorr = deepcopy(spec)

    random_indices = np.random.randint(0, flat_st_ctm_models.shape[0], nsamp)

    random_corr_spectra = np.zeros((nsamp, flat_st_ctm_models[0].shape[0]))

    yvals = np.array([spec_stctmcorr[i]["yval"] for i in range(len(spec_stctmcorr["yval"]))])
    yerrUpps = np.array([spec_stctmcorr[i]["yerrUpp"] for i in range(len(spec_stctmcorr["yval"]))])
    yerrLows = np.array([spec_stctmcorr[i]["yerrLow"] for i in range(len(spec_stctmcorr["yval"]))])

    for i in range(nsamp):  # iterate to get distribution
        # get st ctm model
        this_model = flat_st_ctm_models[random_indices[i]]
        this_Dlam = samples["Dscale"][random_indices[i]]

        # transform to e_lambda
        this_elambda = this_model / this_Dlam

        # correct yval with this
        # record this sample yval
        random_corr_spectra[i, :] = yvals / this_elambda

    # get the median and standard deviation in each wavelength bin
    median_corr_yval = np.nanmedian(random_corr_spectra, axis=0)
    std_corr_yval = np.nanstd(random_corr_spectra, axis=0)

    # add standard deviation in quadrature with original yErr to get new error bars
    full_yerrUpp = np.sqrt(std_corr_yval ** 2. + yerrUpps ** 2.)
    full_yerrLow = np.sqrt(std_corr_yval ** 2. + yerrLows ** 2.)

    for i in range(len(spec_stctmcorr["yval"])):
        spec_stctmcorr[i]['yval'] = median_corr_yval[i]
        spec_stctmcorr[i]['yerrUpp'] = full_yerrUpp[i]
        spec_stctmcorr[i]['yerrLow'] = full_yerrLow[i]

    # Plot best fit stellar contamination model
    fig, ax = spec_stctmcorr.plot(pretty=True, label="Corrected spectrum")
    spec.plot(ax=ax, color="blue", zorder=-1000, alpha=0.2, label="Initial spectrum")
    ax.set_xlim(np.min(spec["waveMin"]) - pad / 2, np.max(spec["waveMax"]) + pad)
    ax.set_ylim(0.9 * np.median(spec_stctmcorr['yval']), 1.1 * np.median(spec_stctmcorr['yval']))
    ax.set_title("Corrected by the distribution of models")
    ax.legend()

    return fig, ax, spec_stctmcorr


