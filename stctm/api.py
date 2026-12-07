# -*- coding: utf-8 -*-
"""
Python interface to the stctm retrievals.

Run a retrieval from a script or notebook and work with the results directly,
or reload the results of a finished run for post-processing.

Example
-------
>>> import stctm
>>> run = stctm.run_tls("my_retrieval.toml", overrides={"nsteps": 3000})
>>> run.bestfit                         # summary of the posteriors
>>> fig = run.plot_corner()
>>> fig, ax = run.plot_models()

>>> run = stctm.load_tls_results("../../stellar_contamination_results/fit_fspot_Tphot_...")

Notes
-----
- Relative paths in the configuration files (spectrum, stellar models grid, ...) are
  relative to the folder of the configuration file, as for the command-line tools.
  Paths given in ``overrides`` are relative to the current working directory.
- Parallel runs (``parallel = true``) use multiprocessing. In a Python script
  (not a notebook), put the calls under an ``if __name__ == "__main__":`` block,
  which is required on macOS and Windows.
"""

import os
from copy import deepcopy
from pathlib import Path

import numpy as np
import pandas as pd
import astropy.io as aio
import astropy.table as table

import stctm.stellar_retrieval_utilities as sru
from stctm.runners import tls_runner, exotune_runner

# same TOML parser as used to read the configuration files
tomli = sru.tomli


__all__ = ["run_tls", "run_exotune", "load_tls_results", "load_exotune_results"]


## Run retrievals

def run_tls(config, overrides=None, results_dir=None, make_plots=True, progress=True):
    """
    Run a TLS (transit light source) stellar contamination retrieval on a
    transmission spectrum.

    Equivalent to ``stctm_TLS config`` on the command line, but returns the
    results as a :class:`~stctm.runners.tls_runner.TLSRun` object.

    Parameters
    ----------
    config : str or pathlib.Path
        Path to the TOML (or legacy INI) configuration file.
    overrides : dict or None, optional
        Parameter values replacing those in the configuration file,
        e.g. ``{"nsteps": 3000, "res_suffix": "test"}``.
    results_dir : str or pathlib.Path or None, optional
        Parent folder for the results. Default: ``../../stellar_contamination_results``
        relative to the configuration file (as for the command-line tool).
    make_plots : bool, optional
        Make and save the standard figures (default True).
    progress : bool, optional
        Show the MCMC progress bar (default True).

    Returns
    -------
    TLSRun
        Samples (``run.samples``), best fit (``run.bestfit``, ``run.parabestfit``),
        stellar contamination models for each sample (``run.st_ctm_models``),
        the emcee sampler (``run.sampler``), the inputs, and plotting helpers
        (``run.plot_corner()``, ``run.plot_models()``, ``run.plot_chains()``).
    """
    run = tls_runner.setup(config, argv=[], overrides=overrides, results_dir=results_dir)
    tls_runner.run_mcmc(run, progress=progress)
    tls_runner.extract_results(run)
    if make_plots:
        tls_runner.make_plots(run)
    return run


def run_exotune(config, overrides=None, results_dir=None, make_plots=True, progress=True):
    """
    Run an exotune retrieval on an out-of-transit stellar spectrum.

    Equivalent to ``stctm_exotune config`` on the command line, but returns the
    results as an :class:`~stctm.runners.exotune_runner.ExotuneRun` object.

    If ``optimize_param`` is True in the configuration (or in ``overrides``), only the
    pre-processing is done and the returned object has ``preprocess_only=True``;
    its pre-processing figures are in ``run.preprocessing_figs``.

    Parameters
    ----------
    config : str or pathlib.Path
        Path to the TOML (or legacy INI) configuration file.
    overrides : dict or None, optional
        Parameter values replacing those in the configuration file,
        e.g. ``{"nsteps": 3000, "res_suffix": "test"}``.
    results_dir : str or pathlib.Path or None, optional
        Parent folder for the results. Default: ``../../exotune_results``
        relative to the configuration file (as for the command-line tool).
    make_plots : bool, optional
        Make and save the standard figures (default True).
    progress : bool, optional
        Show the MCMC progress bar (default True).

    Returns
    -------
    ExotuneRun
        Samples (``run.samples``), best fit (``run.bestfit``, ``run.parabestfit``),
        stellar spectrum models for each sample (``run.oot_spec_models``),
        the emcee sampler (``run.sampler``), the inputs, and plotting helpers
        (``run.plot_corner()``, ``run.plot_models()``, ``run.plot_chains()``).
    """
    run = exotune_runner.setup(config, argv=[], overrides=overrides, results_dir=results_dir)
    if run.preprocess_only:
        return run
    exotune_runner.run_mcmc(run, progress=progress)
    exotune_runner.extract_results(run)
    if make_plots:
        exotune_runner.make_plots(run)
    return run


## Load finished retrievals

def load_tls_results(results_folder, config=None, overrides=None, load_inputs=True):
    """
    Load the results of a finished TLS retrieval for post-processing.

    Reads the samples, best fit, stellar contamination models and best-fit
    statistics saved in ``results_folder``. With ``load_inputs=True`` (default), the
    observed spectrum, stellar models grid and parameter settings are also rebuilt
    from the configuration file, so that the plotting functions can be used.

    Parameters
    ----------
    results_folder : str or pathlib.Path
        Results folder of the run (the one containing ``stctm_pandas_<runname>.csv``).
    config : str or pathlib.Path or None, optional
        Configuration file used to rebuild the inputs. Default: the copy saved in
        the results folder (``iniFile_thisrun.py``), which includes any overrides
        given for the run.
    overrides : dict or None, optional
        Parameter values replacing those in the configuration file, e.g. to point
        to moved files (``{"path_to_spec": "..."}``), or to repeat the overrides of
        runs made with earlier versions of stctm, which did not save them.
    load_inputs : bool, optional
        Rebuild the spectrum, stellar models grid and settings (default True). If
        False, only the saved results are loaded, and ``spec``, ``params`` and the
        grid attributes are None.

    Returns
    -------
    TLSRun
        As returned by :func:`run_tls`, except that ``sampler`` is None (the full
        chains are not saved), so ``plot_chains()`` is not available.

    Notes
    -----
    The copy of the configuration file saved in the results folder contains absolute
    file paths, so results can be loaded from any folder. If a file was moved, use
    ``overrides`` to give its new path. Runs from earlier versions of *stctm* saved
    relative paths: load them from the folder in which the retrieval was run.
    """
    folder = Path(results_folder).resolve()
    runname = find_runname(folder, prefix="stctm")
    res = read_saved_results(folder, runname, prefix="stctm",
                              blobs_name="st_ctm_model_blobs", delimiter=",")

    if load_inputs:
        run = setup_without_saving(tls_runner, folder, config, overrides,
                                    default_config_name="iniFile_thisrun.py")
        check_fitparanames(run.fitparanames, res["fitparanames"], folder)
    else:
        run = tls_runner.TLSRun(config_path=None, params=None, runname=runname,
                                results_folder=None, spec=None, param=res["defaultparams"],
                                fitparanames=res["fitparanames"],
                                gaussparanames=None, hyperp_gausspriors=None,
                                fitLogfSpotFac=None, hyperp_logpriors=None,
                                wv_template_thisR=None, wv_template_edges_thisR=None,
                                Teffs_grid=None, loggs_grid=None, models_grid_fixedR=None,
                                fl_targetR_phot_spot_fac_baseline=None, burnin=None)

    run.runname = runname
    run.results_folder = str(folder) + os.sep
    run.samples = res["samples"]
    run.t_res = res["t_res"]
    run.bestfit = res["bestfit"]
    run.parabestfit = res["parabestfit"]
    run.ind_bestfit = res["ind_bestfit"]
    run.ind_maxprob = res["ind_maxprob"]
    run.st_ctm_models = res["models"]
    run.bestfit_stats = res["bestfit_stats"]
    return run


def load_exotune_results(results_folder, config=None, overrides=None, load_inputs=True):
    """
    Load the results of a finished exotune retrieval for post-processing.

    Reads the samples, best fit, stellar spectrum models and best-fit statistics
    saved in ``results_folder``. With ``load_inputs=True`` (default), the
    pre-processed spectrum, stellar models grid and parameter settings are also
    rebuilt from the configuration file (redoing the pre-processing), so that the
    plotting functions can be used.

    Parameters
    ----------
    results_folder : str or pathlib.Path
        Results folder of the run (the one containing ``exotune_pandas_<runname>.csv``).
    config : str or pathlib.Path or None, optional
        Configuration file used to rebuild the inputs. Default: the copy saved in
        the results folder (``iniFile_exotune_thisrun.py``), which includes any
        overrides given for the run.
    overrides : dict or None, optional
        Parameter values replacing those in the configuration file, e.g. to point
        to moved files (``{"path_to_spec": "..."}``), or to repeat the overrides of
        runs made with earlier versions of stctm, which did not save them.
    load_inputs : bool, optional
        Rebuild the spectrum, stellar models grid and settings (default True). If
        False, only the saved results are loaded, and ``spec``, ``params`` and the
        grid attributes are None.

    Returns
    -------
    ExotuneRun
        As returned by :func:`run_exotune`, except that ``sampler`` is None (the full
        chains are not saved), so ``plot_chains()`` is not available.

    Notes
    -----
    The copy of the configuration file saved in the results folder contains absolute
    file paths, so results can be loaded from any folder. If a file was moved, use
    ``overrides`` to give its new path. Runs from earlier versions of *stctm* saved
    relative paths: load them from the folder in which the retrieval was run.
    """
    folder = Path(results_folder).resolve()
    runname = find_runname(folder, prefix="exotune")
    res = read_saved_results(folder, runname, prefix="exotune",
                              blobs_name="oot_spec_model_blobs", delimiter=" ")

    if load_inputs:
        # the run being loaded did the MCMC fit, so skip the "pre-processing only" exit
        ov = {"optimize_param": False}
        ov.update(overrides or {})
        run = setup_without_saving(exotune_runner, folder, config, ov,
                                    default_config_name="iniFile_exotune_thisrun.py")
        check_fitparanames(run.fitparanames, res["fitparanames"], folder)
        run.pre_results_folder = None
    else:
        run = exotune_runner.ExotuneRun(config_path=None, params=None, label_run=None,
                                        pre_results_folder=None, spec=None, preprocessing_figs=None,
                                        param=res["defaultparams"], fitparanames=res["fitparanames"],
                                        Fscale_guess=None, fl_phot_spot_fac=None,
                                        wv_template_thisR=None, wv_template_edges_thisR=None,
                                        Teffs_grid=None, loggs_grid=None, models_grid_fixedR=None,
                                        burnin=None)

    run.runname = runname
    run.results_folder = str(folder) + os.sep
    run.samples = res["samples"]
    run.t_res = res["t_res"]
    run.bestfit = res["bestfit"]
    run.parabestfit = res["parabestfit"]
    run.ind_bestfit = res["ind_bestfit"]
    run.ind_maxprob = res["ind_maxprob"]
    run.oot_spec_models = res["models"]
    run.bestfit_stats = res["bestfit_stats"]
    return run


## Helpers

def find_runname(folder, prefix):
    """Get the run name from the ``<prefix>_pandas_<runname>.csv`` file in ``folder``."""
    if not folder.is_dir():
        raise FileNotFoundError(f"Results folder '{folder}' does not exist.")

    # the results folder is normally named after the run
    if (folder / f"{prefix}_pandas_{folder.name}.csv").is_file():
        return folder.name

    files = sorted(folder.glob(f"{prefix}_pandas_*.csv"))
    if len(files) == 1:
        return files[0].name[len(f"{prefix}_pandas_"):-len(".csv")]
    if len(files) == 0:
        raise FileNotFoundError(
            f"No '{prefix}_pandas_*.csv' file in '{folder}'. Is this the results folder of a "
            f"finished {'TLS' if prefix == 'stctm' else 'exotune'} retrieval run with save_fit = true?")
    raise ValueError(f"Several '{prefix}_pandas_*.csv' files in '{folder}': "
                     f"{[f.name for f in files]}. Cannot tell which run to load.")


def read_saved_results(folder, runname, prefix, blobs_name, delimiter):
    """Read the files written by ``extract_results`` for one run."""
    # (round_trip: read back exactly the values computed during the run)
    panda = pd.read_csv(folder / f"{prefix}_pandas_{runname}.csv", float_precision="round_trip")
    fitparanames = list(panda.columns[2:])  # after lnprobability and lnlike

    # same quantities as computed by save_mcmc_to_pandas at the end of the run
    bestfit, ind_bestfit, ind_maxprob = sru.samp2bestfit(panda)
    parabestfit = np.array(bestfit["MaxLike"][2:])

    res = dict(fitparanames=fitparanames,
               samples=panda[fitparanames],
               t_res=table.Table.from_pandas(panda),
               bestfit=bestfit, parabestfit=parabestfit,
               ind_bestfit=ind_bestfit, ind_maxprob=ind_maxprob,
               models=None, bestfit_stats=None, defaultparams=None)

    blobs_file = folder / f"{blobs_name}_{runname}.npy"
    if blobs_file.is_file():
        flat = np.load(blobs_file, allow_pickle=True)
        res["models"] = np.array([flat[i] for i in range(flat.size)])

    stats_file = folder / f"{prefix}_bestfit_stats_{runname}.csv"
    if stats_file.is_file():
        res["bestfit_stats"] = aio.ascii.read(stats_file, format="csv")

    default_file = folder / f"{prefix}_defaultparams_{runname}.csv"
    if default_file.is_file():
        t = aio.ascii.read(default_file, delimiter=delimiter)
        res["defaultparams"] = {k: t[k][0].item() for k in t.colnames}

    return res


def setup_without_saving(runner, folder, config, overrides, default_config_name):
    """
    Rebuild the inputs of a run with ``runner.setup(..., save=False)``: nothing is
    written to the results folders.
    """
    if config is None:
        config = folder / default_config_name
    config = Path(config)
    if not config.is_file():
        raise FileNotFoundError(
            f"Configuration file '{config}' not found. Pass config=... with the path to the "
            "configuration file of the run, or load_inputs=False to load only the saved results.")

    try:
        run = runner.setup(config, argv=[], overrides=deepcopy(overrides), save=False)
    except FileNotFoundError as err:
        raise FileNotFoundError(
            f"{err}\nWhile rebuilding the inputs of the run from '{config}'. If a file was "
            "moved, give its new path with overrides={...}, or use load_inputs=False to load "
            "only the saved results. (Runs from earlier versions of stctm saved relative paths: "
            "load them from the folder in which the retrieval was run.)"
        ) from err

    run.config_path = str(config)
    return run


def check_fitparanames(from_config, from_results, folder):
    """Check that the fitted parameters rebuilt from the configuration match the saved results."""
    if list(from_config) != list(from_results):
        raise ValueError(
            f"The fitted parameters from the configuration file ({list(from_config)}) do not "
            f"match those in the saved results in '{folder}' ({list(from_results)}). "
            "Pass the configuration file of this run with config=.... For runs made with "
            "earlier versions of stctm, which did not save the overrides in the copy of the "
            "configuration file, also pass the overrides used for the run with overrides={...}.")
