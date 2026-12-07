# stctm/initialize.py
"""
Set up the folders and the configuration file of a new TLS or *exotune* analysis.

Command line::

    stctm_init tls my_retrieval
    stctm_init exotune my_star --spectrum path/to/spectrum.csv --grid path/to/grid.h5

Python::

    import stctm
    config = stctm.init_tls("my_retrieval")
    config = stctm.init_exotune("my_star", spectrum="path/to/spectrum.csv")

This creates, in the current folder (or ``folder``)::

    stellar_contamination_analysis/my_retrieval/my_retrieval.toml   (exotune_analysis/... for exotune)
    stellar_contamination_results/                                  (exotune_results/ for exotune)
    observations/
    stellar_model_grids/

The configuration file is a copy of the template, with ``res_suffix`` set to the
name of the analysis, and the paths to the spectrum and the stellar models grid
pointing to the files given (or to placeholders in ``observations/`` and
``stellar_model_grids/``, to be edited).
"""

import argparse
import json
import os
import re
import sys
from importlib import resources
from pathlib import Path

__all__ = ["init_tls", "init_exotune", "init_analysis"]

# folders and template of each type of analysis
ANALYSIS_TYPES = {
    "tls": dict(label="TLS", analysis="stellar_contamination_analysis",
                results="stellar_contamination_results", template="template_ini_stctm.toml",
                command="stctm_TLS", python="stctm.run_tls",
                spectrum_placeholder="your_transmission_spectrum_file"),
    "exotune": dict(label="exotune", analysis="exotune_analysis",
                    results="exotune_results", template="template_ini_exotune.toml",
                    command="stctm_exotune", python="stctm.run_exotune",
                    spectrum_placeholder="your_stellar_spectrum_file.csv"),
}
# folders shared by both types of analyses
DATA_FOLDER = "observations"
GRID_FOLDER = "stellar_model_grids"
GRID_PLACEHOLDER = "your_stellar_models_grid.h5"


def read_template(template_name):
    """Read a configuration file template packaged with stctm (in ``stctm/templates/``)."""
    return resources.files("stctm").joinpath("templates", template_name).read_text()


def set_toml_value(text, key, value, comment=None):
    """
    Set the value of ``key`` in the text of a TOML file (first occurrence),
    keeping the rest of the file (comments, order) unchanged.
    """
    line = f"{key} = {json.dumps(value)}"
    if comment:
        line += f"  # {comment}"
    new_text, count = re.subn(rf"^{re.escape(key)}\s*=.*$", lambda match: line, text,
                              count=1, flags=re.MULTILINE)
    if count != 1:
        raise KeyError(f"'{key}' not found in the configuration file template.")
    return new_text


def path_for_config(path, config_dir, root):
    """
    Path to write in the configuration file for a file given by the user (relative
    to the current working directory): relative to the folder of the configuration
    file if the file is inside the project folder ``root``, absolute otherwise.
    """
    # absolute path, keeping symbolic links (e.g. a grid linked into stellar_model_grids/)
    path = Path(os.path.abspath(Path(path).expanduser()))
    if not path.exists():
        print(f"Note: '{path}' does not exist (yet).")
    if path.is_relative_to(root):
        return Path(os.path.relpath(path, config_dir)).as_posix()
    return str(path)


def init_analysis(kind, name, folder=".", spectrum=None, grid=None):
    """
    Create the folders and the configuration file of a new analysis.

    Parameters
    ----------
    kind : str
        "tls" or "exotune".
    name : str
        Name of the analysis: used for the analysis folder, the configuration file
        (``<name>.toml``) and as the initial value of ``res_suffix``. Letters, digits,
        "_", "-" and "." only.
    folder : str or pathlib.Path, optional
        Folder in which the folders of the analysis are created (created if needed).
        Default: the current working directory.
    spectrum : str or pathlib.Path or None, optional
        Path to the spectrum to fit. If None, a placeholder in ``observations/`` is
        written in the configuration file, to be edited.
    grid : str or pathlib.Path or None, optional
        Path to the stellar models grid file (HDF5). If None, a placeholder in
        ``stellar_model_grids/`` is written in the configuration file, to be edited.

    Returns
    -------
    pathlib.Path
        Path to the configuration file created.
    """
    kind = str(kind).lower()
    if kind not in ANALYSIS_TYPES:
        raise ValueError(f"Unknown type of analysis '{kind}': use 'tls' or 'exotune'.")
    if not re.fullmatch(r"[A-Za-z0-9_.\-]+", str(name)) or set(str(name)) == {"."}:
        raise ValueError(f"Invalid analysis name '{name}': use letters, digits, '_', '-' and '.' only.")
    info = ANALYSIS_TYPES[kind]

    root = Path(os.path.abspath(Path(folder).expanduser()))
    analysis_dir = root / info["analysis"] / name
    if analysis_dir.exists():
        raise FileExistsError(f"The analysis folder '{analysis_dir}' already exists: "
                              "choose another name, or remove that folder.")
    config_path = analysis_dir / f"{name}.toml"

    # configuration file: the template, with the name and paths of this analysis
    text = read_template(info["template"])
    text = set_toml_value(text, "res_suffix", name)
    if spectrum is None:
        text = set_toml_value(text, "path_to_spec", f"../../{DATA_FOLDER}/{info['spectrum_placeholder']}",
                              comment="<- replace with the path to your spectrum")
    else:
        text = set_toml_value(text, "path_to_spec", path_for_config(spectrum, analysis_dir, root))
    if grid is None:
        text = set_toml_value(text, "stmodfile", f"../../{GRID_FOLDER}/{GRID_PLACEHOLDER}",
                              comment="<- replace with the path to your stellar models grid")
    else:
        text = set_toml_value(text, "stmodfile", path_for_config(grid, analysis_dir, root))
    if kind == "exotune":
        text = set_toml_value(text, "path_save_median_spectrum",
                              f"../../{DATA_FOLDER}/{name}_median_spectrum.csv")
    header = (f"# Configuration file of the {info['label']} analysis '{name}' (created with stctm_init).\n"
              "# Relative paths are relative to the folder of this file.\n\n")

    # folders
    created = dict()
    for sub in [info["analysis"], info["results"], DATA_FOLDER, GRID_FOLDER]:
        created[sub] = not (root / sub).exists()
    analysis_dir.mkdir(parents=True)
    for sub in [info["results"], DATA_FOLDER, GRID_FOLDER]:
        (root / sub).mkdir(exist_ok=True)
    config_path.write_text(header + text)

    # summary and next steps
    def status(sub):
        return "" if created[sub] else "  (already existed)"
    config_rel = Path(info["analysis"]) / name / f"{name}.toml"
    print(f"Set up the {info['label']} analysis '{name}' in {root}:")
    print(f"  {config_rel}   <- configuration file")
    print(f"  {info['results']}/   <- results of each run{status(info['results'])}")
    print(f"  {DATA_FOLDER}/   <- spectra{status(DATA_FOLDER)}")
    print(f"  {GRID_FOLDER}/   <- stellar models grids{status(GRID_FOLDER)}")
    print("\nNext steps:")
    step = 1
    if spectrum is None or grid is None:
        missing = [what for what, given in [("spectrum (path_to_spec)", spectrum), ("stellar models grid (stmodfile)", grid)]
                   if given is None]
        print(f"  {step}. In {config_rel}, give the paths to your {' and '.join(missing)}.")
        step += 1
    print(f"  {step}. Edit the other settings in {config_rel} (stellar parameters, fitted parameters, priors, ...).")
    try:  # path to the configuration file from the current folder, for the commands below
        config_cmd = Path(os.path.relpath(config_path, Path.cwd())).as_posix()
    except ValueError:
        config_cmd = str(config_path)
    print(f"  {step + 1}. Run the retrieval:  {info['command']} {config_cmd}")
    print(f"     (or from Python: {info['python']}(\"{config_cmd}\"))")
    return config_path


def init_tls(name, folder=".", spectrum=None, grid=None):
    """
    Create the folders and the configuration file of a new TLS analysis.

    Equivalent to ``stctm_init tls <name>`` on the command line. See
    :func:`init_analysis` for the parameters.

    Returns
    -------
    pathlib.Path
        Path to the configuration file created
        (``stellar_contamination_analysis/<name>/<name>.toml``).
    """
    return init_analysis("tls", name, folder=folder, spectrum=spectrum, grid=grid)


def init_exotune(name, folder=".", spectrum=None, grid=None):
    """
    Create the folders and the configuration file of a new *exotune* analysis.

    Equivalent to ``stctm_init exotune <name>`` on the command line. See
    :func:`init_analysis` for the parameters.

    Returns
    -------
    pathlib.Path
        Path to the configuration file created (``exotune_analysis/<name>/<name>.toml``).
    """
    return init_analysis("exotune", name, folder=folder, spectrum=spectrum, grid=grid)


def main(argv=None):
    """Command-line interface: ``stctm_init {tls,exotune} NAME [--dir DIR] [--spectrum PATH] [--grid PATH]``."""
    parser = argparse.ArgumentParser(
        prog="stctm_init",
        description="Set up the folders and the configuration file of a new TLS or exotune analysis.")
    parser.add_argument("kind", choices=sorted(ANALYSIS_TYPES), help="type of retrieval")
    parser.add_argument("name", help="name of the analysis (folder, configuration file and res_suffix)")
    parser.add_argument("--dir", default=".",
                        help="folder in which to set up the analysis (default: current folder)")
    parser.add_argument("--spectrum", default=None, help="path to the spectrum to fit")
    parser.add_argument("--grid", default=None, help="path to the stellar models grid file (HDF5)")
    args = parser.parse_args(sys.argv[1:] if argv is None else argv)
    try:
        init_analysis(args.kind, args.name, folder=args.dir, spectrum=args.spectrum, grid=args.grid)
    except (FileExistsError, ValueError) as err:
        parser.exit(1, f"stctm_init: error: {err}\n")
    return 0
