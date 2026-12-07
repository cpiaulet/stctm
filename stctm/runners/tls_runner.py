# -*- coding: utf-8 -*-
"""
Created on Fri Mar 21 12:40:05 2025

@author: caroline

fit a model assuming a flat planet spectrum and stellar
contribution (M2V) as from Rackham et al. 2018 with
spots and faculae.

plot the observed spectrum with the best fit + the mean
prediction from Rackham+ (2018)
v11: add option to fit photosphere log g
v12: add possibility to fit fhet in log space
v13: change for ffac, fspot
v14: implement ini file for user inputs
v15: implement parallel runs for TLS retrievals
v16: split into setup / run_mcmc / extract_results / make_plots stages
     sharing a TLSRun object, so that retrievals can be run from Python
"""

##------------------- Import modules ------------------#
import os
import numpy as np
import matplotlib.pyplot as plt

import stctm.pytransmspec as ptspec
import emcee
import astropy.table as table
import sys
import astropy.io as aio

import stctm.stellar_retrieval_utilities as sru
import stctm.exotune_utilities as xtu

import matplotlib.gridspec as gridspec
from pathlib import Path
from copy import deepcopy


## Container for one retrieval

class TLSRun:
    """
    Everything needed to run, post-process and plot one TLS retrieval.

    Created by :func:`setup`; the MCMC-related attributes are filled in by
    :func:`run_mcmc` and :func:`extract_results`.

    Attributes
    ----------
    config_path : str
        Path to the TOML/INI configuration file.
    params : dict
        Parsed user inputs (see ``sru.parse_all_input_iniFile``).
    runname : str
        Name of the run (also used in output file names).
    results_folder : str
        Folder where outputs are written (ends with a path separator).
    spec : ptspec.TransSpec
        Observed transmission spectrum.
    param : dict
        Default values of all model parameters.
    fitparanames : list of str
        Names of the fitted parameters.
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
        Indices (in ``samples`` / ``st_ctm_models``) of the max-likelihood
        and max-probability samples.
    st_ctm_models : numpy.ndarray
        Stellar contamination model for each post-burn-in sample,
        shape (n_samples, n_wavelengths) at the resolution of the data.
    bestfit_stats : astropy.table.Table
        chi2, reduced chi2 and BIC of the best-fit model.
    """

    def __init__(self, config_path, params, runname, results_folder, spec, param, fitparanames,
                 gaussparanames, hyperp_gausspriors, fitLogfSpotFac, hyperp_logpriors,
                 wv_template_thisR, wv_template_edges_thisR, Teffs_grid, loggs_grid,
                 models_grid_fixedR, fl_targetR_phot_spot_fac_baseline, burnin):
        # inputs and setup (filled by setup())
        self.config_path = config_path
        self.params = params
        self.runname = runname
        self.results_folder = results_folder
        self.spec = spec
        self.param = param
        self.fitparanames = fitparanames
        self.gaussparanames = gaussparanames
        self.hyperp_gausspriors = hyperp_gausspriors
        self.fitLogfSpotFac = fitLogfSpotFac
        self.hyperp_logpriors = hyperp_logpriors
        self.wv_template_thisR = wv_template_thisR
        self.wv_template_edges_thisR = wv_template_edges_thisR
        self.Teffs_grid = Teffs_grid
        self.loggs_grid = loggs_grid
        self.models_grid_fixedR = models_grid_fixedR
        self.fl_targetR_phot_spot_fac_baseline = fl_targetR_phot_spot_fac_baseline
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
        self.st_ctm_models = None
        self.bestfit_stats = None

        # filled by make_plots()
        self.sample_spectra = None

    def __repr__(self):
        status = "set up"
        if self.sampler is not None:
            status = "MCMC done"
        if self.samples is not None:
            status = "results extracted"
        return (f"TLSRun(runname='{self.runname}', fitted={self.fitparanames}, "
                f"status='{status}', results_folder='{self.results_folder}')")

    # --- convenience plotting (do not save anything) ---

    def plot_chains(self, include_burnin=False):
        """Plot the MCMC chains. Returns (fig, axes)."""
        start = 0 if include_burnin else self.burnin
        return sru.chainplot(self.sampler.chain[:, start:, :], labels=self.fitparanames)

    def plot_corner(self):
        """Corner plot of the post-burn-in samples. Returns fig."""
        return sru.plot_custom_corner(self.samples, self.fitparanames, self.parabestfit)

    def plot_models(self, ax=None, color="coral", **kwargs):
        """
        Plot the data with the 1, 2, 3 sigma ranges of the stellar contamination
        models at the resolution of the data. Extra kwargs go to ``sru.plot_stctm_blobs``.
        Returns (fig, ax); fig is None if ``ax`` is given.
        """
        kw = dict(bestfit_color='k', color=color, plot3sig=True, plot2sig=True, plot1sig=True,
                  plotmedian=True, plotbestfit=True, legend_loc=4, save_csv=False)
        kw.update(kwargs)
        return sru.plot_stctm_blobs(self.spec, self.st_ctm_models, self.ind_bestfit, ax=ax, **kw)


## Stages of the retrieval

def setup(config_path, argv=None, overrides=None, results_dir=None, save=True):
    """
    Read the inputs, load the observed spectrum and stellar model grid,
    create the results folder and copy the reference files into it.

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
        Parent folder for the results. Default: ``../../stellar_contamination_results``
        relative to the configuration file. The results folder of the run is created
        in it, named after the run, with the date and time appended.
    save : bool, optional
        If False, only read the inputs: no results folder is created and nothing is
        saved (``results_folder`` is then None). Used to rebuild the inputs of a
        finished run (see :func:`stctm.load_tls_results`). Default: True.

    Returns
    -------
    TLSRun
    """
    iniFile = str(config_path)
    if not os.path.exists(iniFile):
        raise FileNotFoundError('USER ERROR: iniFile does not exist.')

    params, applied_overrides = sru.parse_all_input_iniFile(iniFile, argv=argv, overrides=overrides,
                                                            return_overrides=True)
    # parameters set on the command line or with overrides (the other entries are file paths)
    overridden = {k: v for k, (s, v, reason) in applied_overrides.items() if reason == "override"}
    if overridden:
        print("Overridden parameters:", overridden)

    ## Stellar params
    # Get default log g for the heterogeneity and photosphere
    sru.get_default_logg(params)

    # grid of stellar models
    wv_template_thisR, wv_template_edges_thisR, Teffs_grid, loggs_grid, models_grid_fixedR = sru.get_stellar_model_grid(params)

    ## MCMC params

    # where the burn-in starts in the chains
    burnin = int(params["nsteps"] * params["frac_burnin"])

    # gaussian priors
    gaussparanames, hyperp_gausspriors = sru.parse_gaussian_inputs(params) # mean and std of the Gaussian prior on Tphot

    # specify whether we want to fit fspot/ffac with prior uniform in log or lin space
    fitLogfSpotFac = sru.parse_range_string(params["fitLogfSpotFac"], as_type=int)
    hyperp_logpriors = sru.parse_range_string(params["hyperp_logpriors"])

    ## Load observed spectrum
    spec = ptspec.TransSpec(params["path_to_spec"], inputtype=params["spec_format"])

    ## Prepare for MCMC
    print("Initializing params for MCMC...")

    param, fitparanames = sru.init_default_and_fitted_param_fromDict(params,
                                                        Dscale_guess=np.median(spec["yval"]))
    print("\n** Fitparanames:", fitparanames)
    print("\n** Param: ", param)

    # save the fixed R spectra as baseline specs to do the integration after the fact
    fl_targetR_phot_spot_fac_baseline = sru.get_closest_models_from_grid(param, models_grid_fixedR, Teffs_grid, loggs_grid)

    runname = "fit"
    for p in fitparanames:
        runname = runname + "_" + p
    runname = runname + "_" + params["res_suffix"]

    common = dict(config_path=iniFile, params=params, runname=runname,
                  spec=spec, param=param, fitparanames=fitparanames,
                  gaussparanames=gaussparanames, hyperp_gausspriors=hyperp_gausspriors,
                  fitLogfSpotFac=fitLogfSpotFac, hyperp_logpriors=hyperp_logpriors,
                  wv_template_thisR=wv_template_thisR, wv_template_edges_thisR=wv_template_edges_thisR,
                  Teffs_grid=Teffs_grid, loggs_grid=loggs_grid, models_grid_fixedR=models_grid_fixedR,
                  fl_targetR_phot_spot_fac_baseline=fl_targetR_phot_spot_fac_baseline,
                  burnin=burnin)

    # only reading the inputs (e.g. to reload a finished run): stop here
    if not save:
        return TLSRun(results_folder=None, **common)

    if results_dir is None:
        # ../../stellar_contamination_results/ starting from
        # stellar_contamination_analysis/your_analysis_path/
        ini_dir = Path(iniFile).resolve().parent
        results_root = (ini_dir / "../../stellar_contamination_results").resolve()
    else:
        results_root = Path(results_dir).resolve()

    # results folder: <runname>_<date and time>
    results_folder = sru.make_results_folder(results_root, runname)
    print("Results folder:", str(results_folder))
    res_dir = str(results_folder) + os.sep

    # Hand full paths to save_ref_files
    ref_files = sru.save_ref_files("", str(Path(__file__).resolve()), str(Path(iniFile).resolve()),
                                   str(Path(sru.__file__).resolve()), res_dir)
    # the saved copy of the configuration file includes the overrides for this run
    sru.write_overrides_to_config(ref_files["ini"], applied_overrides, use_toml=sru.is_toml_path(iniFile))
    if overridden:
        print("Overridden parameters also written to the saved configuration file:",
              os.path.basename(ref_files["ini"]))

    print("Plotting fitted spectrum...")

    # plot spectrum
    fig, ax = spec.plot()
    fig.savefig(str(results_folder / "stctm_fitted_spectrum.pdf"))
    plt.close(fig)

    return TLSRun(results_folder=res_dir, **common)


def run_mcmc(run, progress=True):
    """
    Run the emcee MCMC fit (serial or parallel, depending on ``run.params["parallel"]``).
    Stores the sampler in ``run.sampler``.

    Parameters
    ----------
    run : TLSRun
        Output of :func:`setup`.
    progress : bool, optional
        Show the emcee progress bar.

    Returns
    -------
    TLSRun
        The same object, with ``sampler`` filled in.
    """
    params = run.params
    spec = run.spec
    fitparanames = run.fitparanames

    # define parameters for emcee run
    print("Setting up MCMC...")
    ndim, nwalkers = len(fitparanames), len(fitparanames) * 20

    defaultpara = np.zeros(len(fitparanames))
    for i, p in enumerate(fitparanames):
        defaultpara[i] = run.param[p]

    pos = [defaultpara + 1e-2*np.random.randn(ndim) for i in range(nwalkers)]

    # dtype and names of blobs
    dtype = [("st_ctm_model", object)]

    print("\nObtain values from spec object to save as picklable object for MCMC...")
    # get the values we need from the spec object while keeping it picklable (only numpy arrays)
    waveMin = np.array(spec["waveMin"])
    waveMax = np.array(spec["waveMax"])
    yval = np.array(spec["yval"])
    yerrUpp = np.array(spec["yerrUpp"])
    spec_pickleformat = (waveMin, waveMax, yval, yerrUpp)

    # define sampler
    # take fixed-R baseline spectra as inputs
    # (pass a copy of param: lnprob writes each sample's values into it, which
    # would otherwise overwrite the default values in serial runs)
    other_args = (spec_pickleformat, deepcopy(run.param), fitparanames, run.gaussparanames, run.hyperp_gausspriors,
                  run.fitLogfSpotFac, run.hyperp_logpriors,
                  run.fl_targetR_phot_spot_fac_baseline, run.Teffs_grid, run.loggs_grid,
                  run.wv_template_thisR, run.models_grid_fixedR)

    print("\nCreating sampler...")

    if params["parallel"] is False:
        print("Running serial version of the MCMC fit!")
        sampler = emcee.EnsembleSampler(nwalkers, ndim, sru.lnprob,
                                        args=other_args,
                                        blobs_dtype=dtype)
        print("\nRunning MCMC...")
        sampler.run_mcmc(pos, params["nsteps"], progress=progress, store=True)
    else:
        print("Running parallel version of the MCMC fit on", params["ncpu"], "CPUs!")
        # the pool is closed when leaving the "with" block; the chains and blobs
        # stay stored in the sampler
        with xtu.MyPool(processes=params["ncpu"], lnprob=sru.lnprob, lnprob_args=other_args) as pool:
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
    Get the post-burn-in samples, best fit, stellar contamination models (blobs) and
    best-fit statistics from the sampler. If ``save_fit`` is True, also write them to
    the results folder (pandas/bestfit/bestfit_stats/defaultparams CSVs and blobs .npy).

    Parameters
    ----------
    run : TLSRun
        Output of :func:`run_mcmc`.

    Returns
    -------
    TLSRun
        The same object, with the result attributes filled in.
    """
    params = run.params
    fitparanames = run.fitparanames
    results_folder = run.results_folder
    runname = run.runname

    print("\nRecall -- MCMC setup:")
    print("\n** Fitparanames:", fitparanames)
    print("\n** Param: ", run.param)

    rs = sru.save_mcmc_to_pandas(results_folder, runname, run.sampler, run.burnin, len(fitparanames),
                                 fitparanames, params["save_fit"])
    run.bestfit, run.ind_bestfit, run.ind_maxprob, run.parabestfit, run.samples, run.t_res = rs

    # Blobs
    blobs = run.sampler.get_blobs()
    flat_st_ctm_models = blobs.T[:, run.burnin:]["st_ctm_model"].reshape((-1))
    if params["save_fit"]:
        np.save(results_folder+"st_ctm_model_blobs_"+runname+".npy", flat_st_ctm_models)

    run.bestfit_stats = sru.save_bestfit_stats(run.spec, run.ind_bestfit, fitparanames, flat_st_ctm_models,
                                               results_folder, runname, save_fit=params["save_fit"])

    t_defaultparam = table.Table([run.param])
    if params["save_fit"]:
        aio.ascii.write(t_defaultparam, results_folder + "stctm_defaultparams_" + runname + '.csv', format='csv',
                        overwrite=True)

    run.st_ctm_models = np.array([flat_st_ctm_models[i] for i in range(flat_st_ctm_models.size)])
    return run


def make_plots(run, close=True):
    """
    Make the standard diagnostic and publication figures (and the CSV files of
    sample spectra written by the plotting functions). Figures are saved to the
    results folder if ``save_fit`` is True.

    Parameters
    ----------
    run : TLSRun
        Output of :func:`extract_results`.
    close : bool, optional
        Close each figure after saving it (default True), so that figures do not
        pile up when running from a script or notebook.

    Returns
    -------
    TLSRun
        The same object, with ``sample_spectra`` (fixed-resolution sample spectra) filled in.
    """
    params = run.params
    spec = run.spec
    fitparanames = run.fitparanames
    results_folder = run.results_folder
    runname = run.runname
    save_fit = params["save_fit"]
    st_ctm_models = run.st_ctm_models

    def finish_figure(fig):
        """Close the figure once saved, if requested."""
        if close:
            plt.close(fig)

    ## Chain plots
    fig, axes = sru.chainplot(run.sampler.chain[:, run.burnin:, :], labels=fitparanames)
    if save_fit:
        fig.savefig(results_folder+ "stctm_chainplot_noburnin_"+runname+'.png')
    finish_figure(fig)

    fig, axes = sru.chainplot(run.sampler.chain[:, :, :], labels=fitparanames)
    if save_fit:
        fig.savefig(results_folder + "stctm_chainplot_"+runname+'.png')
    finish_figure(fig)

    ## plot 1,2,3 sigma from fixed resolution contamination spectra
    spec.meta["color"] = "k"

    # (copy of param: the function writes sample values into it)
    fig, ax, run.sample_spectra = sru.plot_stctm_samples_res(spec, deepcopy(run.param), fitparanames,
                              run.ind_bestfit, run.samples, run.Teffs_grid, run.loggs_grid,
                              run.wv_template_thisR,
                              run.models_grid_fixedR,
                              sample_spectra=None, modelgrid_resP=10000,
                              target_resP=params["target_resP"],N_samp=1000, ax=None,
                              bestfit_color = 'k', color="coral",plot3sig=True,
                              plot2sig=True, plot1sig=True, plotmedian=True,
                              plotbestfit=True, legend_loc=4, save_csv=True,
                              results_folder=results_folder, runname=runname)

    ax.set_xlim(np.min(spec["waveMin"])-params["pad"]/2, np.max(spec["waveMax"])+params["pad"])
    ax.set_ylim(0.8*np.median(spec['yval']), 1.15*np.median(spec['yval']))

    if save_fit:
        fig.savefig(results_folder+ "stctm_resP"+str(params["target_resP"])+"_1_2_3sigma_"+runname+'.png')
        fig.savefig(results_folder +"stctm_resP"+str(params["target_resP"])+"_1_2_3sigma_"+runname+'.pdf')

    sru.xspeclog(ax,level=1)
    if save_fit:
        fig.savefig(results_folder+ "stctm_resP"+str(params["target_resP"])+"_logwave_1_2_3sigma_"+runname+'.png')
        fig.savefig(results_folder+ "stctm_resP"+str(params["target_resP"])+"_logwave_1_2_3sigma_"+runname+'.pdf')
    finish_figure(fig)

    ## Corner plot
    fig = sru.plot_custom_corner(run.samples, fitparanames, run.parabestfit)
    suffix = "_custom"
    if save_fit:
        fig.savefig(results_folder+ "stctm_corner_bestfit_"+runname+suffix+".pdf")
    finish_figure(fig)

    ## Best fit
    fig, ax = sru.plot_maxlike_and_maxprob(spec, run.param, run.parabestfit, run.ind_maxprob,
                                           run.ind_bestfit, fitparanames, st_ctm_models, pad=params["pad"])
    if save_fit:
        fig.savefig(results_folder + "stctm_bestfit_model_with_obs_"+runname+".png")
    finish_figure(fig)

    ## plot 1,2,3 sigma with blobs
    fig, ax = sru.plot_stctm_blobs(spec, st_ctm_models,
                              run.ind_bestfit,
                              bestfit_color = 'k', color="coral",
                              plot3sig=True,plot2sig=True, plot1sig=True, plotmedian=True,
                              plotbestfit=True, legend_loc=4, save_csv=True,
                              results_folder=results_folder, runname=runname)

    ax.set_xlim(np.min(spec["waveMin"])-params["pad"]/2, np.max(spec["waveMax"])+params["pad"])
    ax.set_ylim(0.8*np.median(spec['yval']), 1.15*np.median(spec['yval']))

    if save_fit:
        fig.savefig(results_folder+ "stctm_1_2_3_sigma_"+runname+".pdf")
        fig.savefig(results_folder +"stctm_1_2_3_sigma_"+runname+".png")
    finish_figure(fig)

    ## plot 1,2,3 sigma with the amplitude of stellar contamination
    fig = plt.figure()
    gs = gridspec.GridSpec(3, 1)
    ax = fig.add_subplot(gs[:2, :])

    sru.plot_stctm_blobs(spec, st_ctm_models,
                              run.ind_bestfit,ax=ax,
                              bestfit_color = 'k', color="coral",
                              plot2sig=True,plot3sig=True, plot1sig=True, plotmedian=True,
                              plotbestfit=True, legend_loc=4)
    ax.set_ylabel(r'Transit Depth [ppm]')
    sru.xspeclog(ax,level=1)
    ax.axhline(np.median(spec["yval"]), ls="--", color="k", label="Flat spectrum")
    ax.legend(ncol=2)

    ax2 = fig.add_subplot(gs[2, :], sharex=ax)
    sru.plot_stctm_amplitude(spec, st_ctm_models,
                              ax=ax2,color="coral")
    ax2.axhline(100., color="grey", ls=":", label="100 ppm")
    sru.xspeclog(ax2,level=1)

    ax2.legend()
    fig.tight_layout()

    ax2.set_ylim(ymin=0)
    if save_fit:
        fig.savefig(results_folder+ "stctm_1_2_3_sigma_withamplitude_noprint"+runname+".pdf")
    finish_figure(fig)

    return run


## The main code starts here

def main(argv):
    '''
    Run a full TLS retrieval (setup, MCMC, results, plots) from a configuration file.

    Example:
        python tls_runner.py template_ini_stctm.toml -nsteps=2000

    Parameters
    ----------
    argv : list of str
        [program name, configuration file, optional "-key=value" overrides]
    '''

    if len(argv) > 1:
        iniFile = argv[1]
    else:
        iniFile = 'template_ini_stctm.ini'

    run = setup(iniFile, argv=list(argv[2:]))
    run_mcmc(run)
    extract_results(run)
    make_plots(run)
    return 0


## CLI add-on
# small convenience wrapper
def run_from_ini(ini_path = None):
    """
    Entry point equivalent to:
        python stellar_retrieval_runfile.py <ini_file.ini>
    """
    argv = ["stctm_TLS"]
    if ini_path:
        argv.append(ini_path)
    return int(main(argv) or 0)


if __name__ == "__main__":
    main(sys.argv)
