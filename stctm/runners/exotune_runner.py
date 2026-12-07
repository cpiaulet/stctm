# -*- coding: utf-8 -*-
"""
Created on Thu Oct 31 12:40:05 2019

@author: caroline

Fit a stellar spectrum using combination of stellar models
v5: split into setup / run_mcmc / extract_results / make_plots stages
    sharing an ExotuneRun object, so that retrievals can be run from Python
v4: with ini file for inputs
v4: implement custom pool for multiprocessing
v3: implement log priors
v2: implement error inflation
v1: implement parallelization
CLEAN_v0: move functions to utilities scripts

"""
## ------------------- Import modules ------------------#
import os

import numpy as np
import matplotlib.pyplot as plt
os.environ["OMP_NUM_THREADS"] = "1"

import stctm.pystellspec as psspec
import stctm.exotune_utilities as xtu
import stctm.stellar_retrieval_utilities as sru
import emcee
import astropy.table as table
import sys
import astropy.io as aio
from matplotlib.gridspec import GridSpec
from pathlib import Path
from copy import deepcopy


## Container for one retrieval

class ExotuneRun:
    """
    Everything needed to run, post-process and plot one exotune retrieval
    (fit of an out-of-transit stellar spectrum).

    Created by :func:`setup`; the MCMC-related attributes are filled in by
    :func:`run_mcmc` and :func:`extract_results`.

    Attributes
    ----------
    config_path : str
        Path to the TOML/INI configuration file.
    params : dict
        Parsed user inputs (see ``xtu.parse_all_input_exotune_iniFile``).
    label_run : str
        Label built from the observation, model grid and mask names.
    preprocess_only : bool
        True if ``optimize_param`` was set: only the pre-processing was done and
        its figures were saved to ``pre_results_folder``; no MCMC can be run.
    runname : str
        Name of the run (also used in output file names). None if ``preprocess_only``.
    results_folder : str
        Folder where outputs are written (ends with a path separator). None if ``preprocess_only``.
    pre_results_folder : str
        Folder for the pre-processing-only outputs (ends with a path separator).
        None unless ``preprocess_only``.
    spec : psspec.StellSpec
        Observed stellar spectrum (after masking).
    preprocessing_figs : dict
        Pre-processing figures ("select_time" if starting from a time series,
        "select_wave", "get_fscale"). They are closed; use ``display(fig)`` in a notebook.
    param : dict
        Default values of all model parameters.
    fitparanames : list of str
        Names of the fitted parameters.
    Fscale_guess : float
        Initial guess for the flux scaling factor.
    burnin : int
        Number of steps per walker discarded as burn-in.
    sampler : emcee.EnsembleSampler
        The MCMC sampler (after :func:`run_mcmc`).
    samples : pandas.DataFrame
        Post-burn-in samples of the fitted parameters.
    bestfit : pandas.DataFrame
        Best-fit summary (median, quantiles, MaxLike) for each parameter.
    parabestfit : numpy.ndarray
        Maximum-likelihood values of the fitted parameters.
    ind_bestfit, ind_maxprob : int
        Indices (in ``samples`` / ``oot_spec_models``) of the max-likelihood
        and max-probability samples.
    oot_spec_models : numpy.ndarray
        Stellar spectrum model for each post-burn-in sample,
        shape (n_samples, n_wavelengths) at the resolution of the data.
    bestfit_stats : astropy.table.Table
        chi2, reduced chi2 and BIC of the best-fit model.
    """

    def __init__(self, config_path, params, label_run, pre_results_folder, spec, preprocessing_figs,
                 param, fitparanames, Fscale_guess, fl_phot_spot_fac,
                 wv_template_thisR, wv_template_edges_thisR, Teffs_grid, loggs_grid,
                 models_grid_fixedR, burnin, preprocess_only=False, runname=None, results_folder=None):
        # inputs and setup (filled by setup())
        self.config_path = config_path
        self.params = params
        self.label_run = label_run
        self.preprocess_only = preprocess_only
        self.runname = runname
        self.results_folder = results_folder
        self.pre_results_folder = pre_results_folder
        self.spec = spec
        self.preprocessing_figs = preprocessing_figs
        self.param = param
        self.fitparanames = fitparanames
        self.Fscale_guess = Fscale_guess
        self.fl_phot_spot_fac = fl_phot_spot_fac
        self.wv_template_thisR = wv_template_thisR
        self.wv_template_edges_thisR = wv_template_edges_thisR
        self.Teffs_grid = Teffs_grid
        self.loggs_grid = loggs_grid
        self.models_grid_fixedR = models_grid_fixedR
        self.burnin = burnin

        # filled by run_mcmc()
        self.sampler = None

        # filled by extract_results()
        self.samples = None
        self.t_res = None
        self.bestfit = None
        self.parabestfit = None
        self.ind_bestfit = None
        self.ind_maxprob = None
        self.oot_spec_models = None
        self.bestfit_stats = None

        # filled by make_plots()
        self.sample_spectra = None

    def __repr__(self):
        if self.preprocess_only:
            return (f"ExotuneRun(label_run='{self.label_run}', status='preprocessing only', "
                    f"pre_results_folder='{self.pre_results_folder}')")
        status = "set up"
        if self.sampler is not None:
            status = "MCMC done"
        if self.samples is not None:
            status = "results extracted"
        return (f"ExotuneRun(runname='{self.runname}', fitted={self.fitparanames}, "
                f"status='{status}', results_folder='{self.results_folder}')")

    # --- convenience plotting (do not save anything) ---

    def plot_chains(self, include_burnin=False):
        """Plot the MCMC chains. Returns (fig, axes)."""
        start = 0 if include_burnin else self.burnin
        return xtu.chainplot(self.sampler.chain[:, start:, :], labels=self.fitparanames)

    def plot_corner(self):
        """Corner plot of the post-burn-in samples. Returns fig."""
        params = self.params
        return xtu.plot_custom_corner(self.samples, self.fitparanames, self.parabestfit, deepcopy(self.param),
                                      params["gaussparanames"], params["hyperp_gausspriors"],
                                      params["fitLogfSpotFac"], params["hyperp_logpriors"],
                                      self.Teffs_grid, self.loggs_grid)

    def plot_models(self, ax=None, color="coral", **kwargs):
        """
        Plot the data with the 1, 2, 3 sigma ranges of the stellar spectrum
        models at the resolution of the data. Extra kwargs go to ``xtu.plot_exotune_blobs``.
        Returns (fig, ax); fig is None if ``ax`` is given.
        """
        kw = dict(bestfit_color='k', color=color, plot3sig=True, plot2sig=True, plot1sig=True,
                  plotmedian=True, plotbestfit=True, legend_loc=4, save_csv=False)
        kw.update(kwargs)
        return xtu.plot_exotune_blobs(self.spec, self.oot_spec_models, self.ind_bestfit, ax=ax, **kw)


## Stages of the retrieval

def setup(config_path, argv=None, overrides=None, results_dir=None, save=True):
    """
    Read the inputs, pre-process the observed spectrum, load the stellar model grid,
    create the results folder and copy the reference files into it.

    If ``optimize_param`` is True, only the pre-processing is done: its figures and the
    reference files are saved to the "preprocessOnly" folder, and the returned object
    has ``preprocess_only=True``.

    Parameters
    ----------
    config_path : str or pathlib.Path
        Path to the TOML (or legacy INI) configuration file. Relative file paths in it
        are relative to its folder; they are written as absolute paths in the copy
        saved in the results folder.
    argv : list of str or None, optional
        Command-line style overrides (e.g. ``["-nsteps=2000"]``). None reads them from
        ``sys.argv``; pass ``[]`` from Python.
    overrides : dict or None, optional
        Parameter values replacing those in the configuration file.
        Overrides (from ``argv`` or ``overrides``) are written into the copy of the
        configuration file saved in the results folder. File paths given as overrides
        are relative to the current working directory.
    results_dir : str or pathlib.Path or None, optional
        Parent folder for the results. Default: ``../../exotune_results``
        relative to the configuration file. The results folder of the run is created
        in it, named after the run, with the date and time appended.
    save : bool, optional
        If False, only read and pre-process the inputs: no results folder is created and
        nothing is saved (``results_folder`` and ``pre_results_folder`` are then None).
        Used to rebuild the inputs of a finished run (see
        :func:`stctm.load_exotune_results`). Default: True.

    Returns
    -------
    ExotuneRun
    """
    iniFile = str(config_path)
    if not os.path.exists(iniFile):
        raise FileNotFoundError('USER ERROR: iniFile does not exist.')

    params, label_run, applied_overrides = xtu.parse_all_input_exotune_iniFile(iniFile, argv=argv,
                                                                               overrides=overrides,
                                                                               return_overrides=True)
    # parameters set on the command line or with overrides (the other entries are file paths)
    overridden = {k: v for k, (s, v, reason) in applied_overrides.items() if reason == "override"}
    if overridden:
        print("Overridden parameters:", overridden)
    print("\nStarting Run:", label_run)

    ini_path = Path(iniFile).resolve()
    if results_dir is None:
        results_root = (ini_path.parent / "../../exotune_results").resolve()
    else:
        results_root = Path(results_dir).resolve()

    # name of the folder for the early "optimize_param" exit
    res_suffix = params["res_suffix"]  # used later
    pre_runname = f"preprocessOnly{label_run}_{res_suffix}"

    ## Pre-processing
    preprocessing_figs = dict()
    if params["start_from_timeseries"]:
        #  Reading in the observed spectrum
        timeUnique, waveUnique, optspec2D = xtu.read_in_2d_spec(params["path_to_stellar_spec_ts"])

        # Remove time intervals from 2D array to calculate median
        fig1, timeUnique, optspec2D = xtu.calc_and_plot_timeMasked_mednorm_lc(timeUnique, optspec2D, params)
        preprocessing_figs["select_time"] = fig1

        print("\nCalculating median out-of-transit spectrum and use to initialize StellSpec object...")
        spec = xtu.get_StellSpec_from_spec_timeseries(waveUnique,optspec2D, params, flux_calibrated=True)

    else:
        print("\nRead in median out-of-transit spectrum and use to initialize StellSpec object...")
        t = aio.ascii.read(params["path_to_spec"]) # read in the spectrum that was provided
        spec = psspec.StellSpec(t, inputtype=params["spec_format"])

    ##  Apply operations to the StellSpec object

    spec, fig2 = xtu.prep_spec_waveMasked(spec, params)
    preprocessing_figs["select_wave"] = fig2

    ## Stellar params and models
    # Get default log g for the heterogeneity and photosphere
    xtu.get_default_logg(params)

    # grid of stellar models
    wv_template_thisR, wv_template_edges_thisR, Teffs_grid, loggs_grid, models_grid_fixedR = sru.get_stellar_model_grid(params,preprocessed=True)

    ##  Visualize nominal model in grid on top of observations (scaled)

    param, fitparanames = xtu.init_default_and_fitted_param_fromDict(params)
    param = xtu.get_derived_param(param)

    Fscale_guess, fl_phot_spot_fac, fig3 = xtu.calc_and_plot_Fscale_guess(param, Teffs_grid, loggs_grid,  wv_template_thisR, models_grid_fixedR, spec)
    preprocessing_figs["get_fscale"] = fig3

    # MCMC: where the burn-in starts in the chains
    burnin = int(params["nsteps"] * params["frac_burnin"])

    common = dict(config_path=iniFile, params=params, label_run=label_run,
                  pre_results_folder=None, spec=spec,
                  preprocessing_figs=preprocessing_figs,
                  wv_template_thisR=wv_template_thisR, wv_template_edges_thisR=wv_template_edges_thisR,
                  Teffs_grid=Teffs_grid, loggs_grid=loggs_grid, models_grid_fixedR=models_grid_fixedR,
                  Fscale_guess=Fscale_guess, fl_phot_spot_fac=fl_phot_spot_fac, burnin=burnin)

    ##  Stop here if you just wanted to update your data selection
    # Early exit
    if params["optimize_param"]:
        if not save:
            return ExotuneRun(param=param, fitparanames=fitparanames, preprocess_only=True, **common)
        # preprocessOnly<label>_<res_suffix>_<date and time>
        pre_results_folder = sru.make_results_folder(results_root, pre_runname)
        print("Pre-processing results folder:", str(pre_results_folder))
        common["pre_results_folder"] = str(pre_results_folder) + os.sep
        print("\nSaving previously-created figures (preprocessOnly)...")
        if params["start_from_timeseries"]:
            fig1.savefig(str(pre_results_folder / f"exotune_select_time_{res_suffix}_preprocessOnly.png"))
        fig2.savefig(str(pre_results_folder / f"exotune_select_wave_{res_suffix}_preprocessOnly.png"))
        fig3.savefig(str(pre_results_folder / f"exotune_get_fscale_{res_suffix}_preprocessOnly.png"))
        for fig in preprocessing_figs.values():
            plt.close(fig)

        # snapshot the runner/ini/util files here as well
        ref_files = xtu.save_ref_files("", str(Path(__file__).resolve()), str(ini_path),
                                       str(Path(xtu.__file__).resolve()), str(pre_results_folder) + os.sep)
        sru.write_overrides_to_config(ref_files["ini"], applied_overrides, use_toml=sru.is_toml_path(ini_path))
        if overridden:
            print("Overridden parameters also written to the saved configuration file:",
                  os.path.basename(ref_files["ini"]))

        print("\nStopping here, parameters were optimized!")
        return ExotuneRun(param=param, fitparanames=fitparanames, preprocess_only=True, **common)

    for fig in preprocessing_figs.values():
        plt.close(fig)

    ##  Initialize for MCMC
    print("\nInitializing params for MCMC...")
    param, fitparanames = xtu.init_default_and_fitted_param_fromDict(params,
                                                        Fscale_guess = Fscale_guess,
                                                        dlogg_het_guess = 0.0)
    print("\n** Fitparanames:", fitparanames)
    print("\n** Param: ", param)

    runname = "fit" + label_run
    for p in fitparanames:
        runname = runname + "_" + p
    runname = runname + "_" + res_suffix

    # only reading the inputs (e.g. to reload a finished run): stop here
    if not save:
        return ExotuneRun(param=param, fitparanames=fitparanames, runname=runname,
                          results_folder=None, **common)

    # --- results path location rel. to ini file (or results_dir) ---
    # results folder: <runname>_<date and time>
    results_folder = sru.make_results_folder(results_root, runname)
    print("\nResults folder:", str(results_folder))

    # save directory
    res_dir = str(results_folder) + os.sep

    # --- reference files to save (absolute paths) ---
    ref_files = xtu.save_ref_files("", str(Path(__file__).resolve()), str(ini_path),
                                   str(Path(xtu.__file__).resolve()), res_dir)
    # the saved copy of the configuration file includes the overrides for this run
    sru.write_overrides_to_config(ref_files["ini"], applied_overrides, use_toml=sru.is_toml_path(ini_path))
    if overridden:
        print("Overridden parameters also written to the saved configuration file:",
              os.path.basename(ref_files["ini"]))

    ##  Plot fitted spectrum
    print("\nPlotting fitted spectrum...")
    fig, ax = spec.plot()
    fig.savefig(str(results_folder / "exotune_fitted_spectrum.pdf"))
    plt.close(fig)

    return ExotuneRun(param=param, fitparanames=fitparanames, runname=runname,
                      results_folder=res_dir, **common)


def run_mcmc(run, progress=True):
    """
    Run the emcee MCMC fit (serial or parallel, depending on ``run.params["parallel"]``).
    Stores the sampler in ``run.sampler``.

    Parameters
    ----------
    run : ExotuneRun
        Output of :func:`setup`.
    progress : bool, optional
        Show the emcee progress bar.

    Returns
    -------
    ExotuneRun
        The same object, with ``sampler`` filled in.
    """
    if run.preprocess_only:
        raise RuntimeError("This run was set up with optimize_param=True (pre-processing only). "
                           "Set optimize_param to False to run the MCMC.")

    params = run.params
    spec = run.spec
    fitparanames = run.fitparanames

    print("\nObtain values from spec object to save as picklable object for MCMC...")
    # get the values we need from the spec object while keeping it picklable (only numpy arrays)
    waveMin = np.array(spec.waveMin)
    waveMax = np.array(spec.waveMax)
    yval = np.array(spec.yval)
    yerrUpp = np.array(spec.yerrUpp)
    spec_pickleformat = (waveMin, waveMax, yval, yerrUpp )

    print("\nSetting up MCMC...")
    ndim, nwalkers = len(fitparanames), len(fitparanames) * 20
    print("\nUsing N walkers = 20x N para...")

    defaultpara=np.zeros(len(fitparanames))
    for i, p in enumerate(fitparanames):
        defaultpara[i] = run.param[p]

    pos = [defaultpara+ 1e-2*np.random.randn(ndim) for i in range(nwalkers)]

    # dtype and names of blobs
    dtype = [("oot_spec_model", object)]

    # define sampler
    # take fixed-R baseline spectra as inputs
    # (pass a copy of param: lnprob writes each sample's values into it, which
    # would otherwise overwrite the default values in serial runs)
    other_args = (spec_pickleformat, deepcopy(run.param), fitparanames, params["gaussparanames"], params["hyperp_gausspriors"],
                  params["fitLogfSpotFac"], params["hyperp_logpriors"],
                  run.fl_phot_spot_fac, run.Teffs_grid, run.loggs_grid,
                  run.wv_template_thisR, run.models_grid_fixedR, run.Fscale_guess)

    print("\nCreating sampler...")

    if params["parallel"] is False:
        print("Running serial version of the MCMC fit!")
        sampler = emcee.EnsembleSampler(nwalkers, ndim, xtu.lnprob,
                                        args=other_args,
                                        blobs_dtype=dtype)
        print("\nRunning MCMC...")
        sampler.run_mcmc(pos, params["nsteps"], progress=progress, store=True)
    else:
        print("Running parallel version of the MCMC fit on", params["ncpu"], "CPUs!")
        # the pool is closed when leaving the "with" block; the chains and blobs
        # stay stored in the sampler
        with xtu.MyPool(processes=params["ncpu"], lnprob=xtu.lnprob, lnprob_args=other_args) as pool:
            sampler = emcee.EnsembleSampler(
                nwalkers, ndim, None,  # lnprob is handled internally via the pool
                pool=pool,
                blobs_dtype=dtype
            )
            print("\nRunning MCMC...")
            sampler.run_mcmc(pos, params["nsteps"], progress=progress, store=True)

    run.sampler = sampler
    return run


def extract_results(run):
    """
    Get the post-burn-in samples, best fit, stellar spectrum models (blobs) and
    best-fit statistics from the sampler. If ``save_fit`` is True, also write them to
    the results folder (pandas/bestfit/bestfit_stats/defaultparams files and blobs .npy).

    Parameters
    ----------
    run : ExotuneRun
        Output of :func:`run_mcmc`.

    Returns
    -------
    ExotuneRun
        The same object, with the result attributes filled in.
    """
    params = run.params
    fitparanames = run.fitparanames
    res_dir = run.results_folder
    runname = run.runname

    print("\nRecall -- MCMC setup:")
    print("\n** Fitparanames:", fitparanames)
    print("\n** Param: ", run.param)

    print("\nSaving results to pandas DataFrame...")
    rs = xtu.save_mcmc_to_pandas(res_dir, runname, run.sampler, run.burnin, len(fitparanames),
                                 fitparanames, params["save_fit"])
    run.bestfit, run.ind_bestfit, run.ind_maxprob, run.parabestfit, run.samples, run.t_res = rs

    print("\nSaving blobs...")
    blobs = run.sampler.get_blobs()
    flat_oot_spec_models = blobs.T[:, run.burnin:]["oot_spec_model"].reshape((-1))
    if params["save_fit"]:
        np.save(res_dir + f"oot_spec_model_blobs_{runname}.npy", flat_oot_spec_models)

    print("\nComputing statistics (chi-squared, BIC) on the run results...")
    run.bestfit_stats = xtu.save_bestfit_stats(run.spec, run.ind_bestfit, fitparanames, flat_oot_spec_models,
                                               res_dir, runname, save_fit=params["save_fit"])

    print("\nSaving default parameters to file...")
    t_defaultparam = table.Table([run.param])
    if params["save_fit"]:
        aio.ascii.write(t_defaultparam, res_dir + f"exotune_defaultparams_{runname}.csv", overwrite=True)

    run.oot_spec_models = np.array([flat_oot_spec_models[i] for i in range(flat_oot_spec_models.size)])
    return run


def make_plots(run, close=True):
    """
    Make the standard diagnostic and publication figures (and the CSV files of
    sample spectra written by the plotting functions). Figures are saved to the
    results folder if ``save_fit`` is True.

    Parameters
    ----------
    run : ExotuneRun
        Output of :func:`extract_results`.
    close : bool, optional
        Close each figure after saving it (default True), so that figures do not
        pile up when running from a script or notebook.

    Returns
    -------
    ExotuneRun
        The same object, with ``sample_spectra`` (fixed-resolution sample spectra) filled in.
    """
    params = run.params
    spec = run.spec
    fitparanames = run.fitparanames
    res_dir = run.results_folder
    runname = run.runname
    save_fit = params["save_fit"]
    samples = run.samples
    pad = params["pad"]
    target_resP = params["target_resP"]

    def finish_figure(fig):
        """Close the figure once saved, if requested."""
        if close:
            plt.close(fig)

    ## Chain plots
    print("\nGenerating chain plot...")
    fig, axes = xtu.chainplot(run.sampler.chain[:, run.burnin:, :], labels=fitparanames)
    if save_fit:
        fig.savefig(res_dir + f"exotune_chainplot_noburnin_{runname}.png")
    finish_figure(fig)

    fig, axes = xtu.chainplot(run.sampler.chain[:, :, :], labels=fitparanames)
    if save_fit:
        fig.savefig(res_dir + f"exotune_chainplot_{runname}.png")
    finish_figure(fig)

    ##  plot 1,2,3 sigma from fixed resolution spectra
    print("\nPlotting 1,2,3 sigma percentiles for the models superimposed with the data...")

    # (copy of param: the function writes sample values into it)
    fig, ax, run.sample_spectra = xtu.plot_exotune_samples_res(spec, deepcopy(run.param), fitparanames,
                              run.ind_bestfit, samples, run.Teffs_grid, run.loggs_grid,
                              run.wv_template_thisR,
                              run.models_grid_fixedR,
                              sample_spectra=None, modelgrid_resP=10000,
                              target_resP=target_resP,N_samp=1000, ax=None,
                              bestfit_color = 'k', color="coral",plot3sig=True,
                              plot2sig=True, plot1sig=True, plotmedian=True,
                              plotbestfit=True, legend_loc=4, save_csv=True,
                              results_folder=res_dir, runname=runname)

    ax.set_xlim(np.min(spec.waveMin)-pad/2, np.max(spec.waveMax)+pad)

    if save_fit:
        fig.savefig(res_dir + "exotune_resP"+str(target_resP)+"_1_2_3sigma_"+runname+'.png')
        fig.savefig(res_dir + "exotune_resP"+str(target_resP)+"_1_2_3sigma_"+runname+'.pdf')
    xtu.xspeclog(ax,level=1)
    if save_fit:
        fig.savefig(res_dir + "exotune_resP"+str(target_resP)+"_logwave_1_2_3sigma_"+runname+'.png')
        fig.savefig(res_dir + "exotune_resP"+str(target_resP)+"_logwave_1_2_3sigma_"+runname+'.pdf')
    finish_figure(fig)

    ## Best fit
    print("\nPlotting best fit model with observations...")
    fig, ax = xtu.plot_maxlike_and_maxprob(spec, run.param, run.parabestfit, run.ind_maxprob,
                                           run.ind_bestfit, fitparanames, run.oot_spec_models, pad=pad)
    if save_fit:
        fig.savefig(res_dir+"exotune_bestfit_model_with_obs_"+runname+".png")
    finish_figure(fig)

    ## plot 1,2,3 sigma with blobs
    fig, ax = xtu.plot_exotune_blobs(spec, run.oot_spec_models,
                                   run.ind_bestfit,
                                   bestfit_color='k', color="coral",
                                   plot3sig=True, plot2sig=True, plot1sig=True, plotmedian=True,
                                   plotbestfit=True, legend_loc=4, save_csv=True,
                                   results_folder=res_dir, runname=runname)

    ax.set_xlim(np.min(spec.waveMin) - pad / 2, np.max(spec.waveMax) + pad)

    if save_fit:
        fig.savefig(res_dir + "exotune_1_2_3_sigma_" + runname + ".pdf")
        fig.savefig(res_dir + "exotune_1_2_3_sigma_" + runname + ".png")
    finish_figure(fig)

    ##  joint plot
    print("\nCreating combo plot with spectra and parameter distributions...")
    nparaplot = len(fitparanames)
    if "logErrInfl" in fitparanames:
        nparaplot = nparaplot -1
    if "logFscale" in fitparanames:
        nparaplot = nparaplot -1
    fig = plt.figure(figsize=(10,8))
    gs = GridSpec(2, nparaplot,left=0.1, hspace=0.25,right=0.95,bottom=0.1,top=0.95,height_ratios=[5,1.5])
    axspec = fig.add_subplot(gs[0,:])

    # plot the spectrum (re-using the sample spectra computed above; their CSV
    # was already saved above, and save_csv=True here would write a stray
    # "fixedR_1_2_3_sigma.csv" into the current working directory)
    xtu.plot_exotune_samples_res(spec, deepcopy(run.param), fitparanames,
                              run.ind_bestfit, samples, run.Teffs_grid, run.loggs_grid,
                              run.wv_template_thisR,
                              run.models_grid_fixedR,
                              sample_spectra=run.sample_spectra, ax=axspec, modelgrid_resP=10000,
                              target_resP=target_resP,N_samp=1000,
                              bestfit_color = 'k', color="C1",plot3sig=True,
                              plot2sig=True, plot1sig=True, plotmedian=True,
                              plotbestfit=True, legend_loc=4, save_csv=False)

    axspec.set_xlabel(r"Wavelength [$\mu$m]")
    axspec.set_ylabel(r'Stellar flux [$\times$ 10$^{-10}$ erg/s/cm$^2$/$\mu$m]')

    axspec.set_xlim(np.min(spec.waveMin)-pad/2, np.max(spec.waveMax)+pad)
    plotlabels = xtu.get_labels_from_fitparanames(fitparanames)

    iplot = 0

    parampriors = xtu.get_param_priors(deepcopy(run.param),[],Fscale_guess=run.Fscale_guess)

    # bottom panels: distributions on the parameters
    for i in range(len(fitparanames)):
        if fitparanames[i]!="logErrInfl":
            if fitparanames[i]!="logFscale":
                axi = fig.add_subplot(gs[1,iplot])

                axi.hist(samples[fitparanames[i]], ec="k", color="C1", alpha=0.7, histtype="stepfilled",bins=20)
                axi.tick_params(axis='x', labelsize=8,rotation=45)
                axi.set_yticks([])
                axi.set_xlabel(plotlabels[i])

                min_samples = np.percentile(samples[fitparanames[i]], 0.05)
                max_samples = np.percentile(samples[fitparanames[i]], 99.95)
                low_range = np.max([min_samples, parampriors[fitparanames[i]][0]])
                upp_range = np.min([max_samples, parampriors[fitparanames[i]][1]])
                perc_16 = np.percentile(samples[fitparanames[i]], 16)
                perc_50 = np.percentile(samples[fitparanames[i]], 50)
                perc_84 = np.percentile(samples[fitparanames[i]], 84)
                m1sig = perc_50 - perc_16
                p1sig = perc_84 - perc_50

                perc_50_str = str(int(perc_50*10)/10)
                m1sig_str = str(int(m1sig*10)/10)
                p1sig_str = str(int(p1sig*10)/10)
                str_label = perc_50_str+"$^{+"+p1sig_str+"}_{-"+m1sig_str+"}$"
                axi.set_title(str_label,fontsize=10)

                axi.set_xlim([low_range, upp_range])
                iplot += 1

    if save_fit:
        fig.savefig(res_dir + "exotune_combo_resP"+str(target_resP)+"_1_2_3sigma_"+runname+'.png')
        fig.savefig(res_dir + "exotune_combo_resP"+str(target_resP)+"_1_2_3sigma_"+runname+'.pdf')
    xtu.xspeclog(axspec,level=1)
    if save_fit:
        fig.savefig(res_dir + "exotune_combo_resP"+str(target_resP)+"_logwave_1_2_3sigma_"+runname+'.png')
        fig.savefig(res_dir + "exotune_combo_resP"+str(target_resP)+"_logwave_1_2_3sigma_"+runname+'.pdf')
    finish_figure(fig)

    ##  Corner plot
    print("\nCreating corner plot...")
    fig = run.plot_corner()
    suffix = "_custom"
    if save_fit:
        fig.savefig(res_dir+"exotune_corner_bestfit_"+runname+suffix+".pdf")
    finish_figure(fig)

    print("\nPost-processing done!")
    return run


## The main code starts here

def main(argv):
    '''
    Run a full exotune retrieval (setup, MCMC, results, plots) from a configuration file.

    Example:
        python exotune_runner.py template_ini_exotune.toml -nsteps=2000

    Parameters
    ----------
    argv : list of str
        [program name, configuration file, optional "-key=value" overrides]
    '''

    if len(argv) > 1:
        iniFile = argv[1]
    else:
        iniFile = 'template_ini_exotune.ini'

    run = setup(iniFile, argv=list(argv[2:]))
    if run.preprocess_only:
        return 0
    run_mcmc(run)
    extract_results(run)
    make_plots(run)
    return 0


# To use instead the CLI entry point
def run_from_ini(ini_path=None):
    argv = ["stctm_exotune"]
    if ini_path:
        argv.append(ini_path)
    return int(main(argv) or 0)


if __name__ == "__main__":
    main(sys.argv)
