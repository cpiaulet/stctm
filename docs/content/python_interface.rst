.. _pythoninterface:

Running and post-processing retrievals from Python
==================================================

In addition to the command-line tools ``stctm_TLS`` and ``stctm_exotune``, you can run *stctm* and *exotune* retrievals from a Python script or a Jupyter notebook.
The results are returned as a Python object, which you can continue the analysis from: it contains posteriors, allowing to calculate derived quantities or make your own figures.
You can also reload the results of any finished run without running the MCMC again.

The same ``.toml`` files are used as for the command-line tools (see :ref:`runningTLS` and :ref:`running_exotune`), and the same files are saved to the results folder.

.. note::
    Relative paths in the ``.toml`` files (to the spectrum, the stellar models grid, etc.) are relative to the **folder of the** ``.toml`` **file**, so scripts and notebooks can be run from any folder.
    Paths given in ``overrides`` are relative to the current working directory.

Example notebooks
-----------------

Two example notebooks walk through a full run and its post-processing, on the same TRAPPIST-1 examples as the command-line tutorials.
They are in the ``example/notebooks/`` folder of the repository, and are shown here with their outputs:

.. toctree::
   :maxdepth: 1

   examples/python_interface_TLS
   examples/python_interface_exotune

Setting up an analysis
----------------------

``stctm.init_tls()`` and ``stctm.init_exotune()`` are the Python equivalents of ``stctm_init tls`` and ``stctm_init exotune`` (see :ref:`runningTLS`).
They create the analysis folder and its ``.toml`` file from the template, and return the path to the ``.toml`` file::

    import stctm

    config = stctm.init_tls("trappist1b",
                            spectrum="observations/TRAPPIST_1_b_NIRISS_SOSS/Visit1_Order1And2.spec",
                            grid="R10000_model_grids/TRAPPIST_1_pymsg.h5")
    # -> stellar_contamination_analysis/trappist1b/trappist1b.toml

* ``spectrum``, ``grid`` (optional): paths to the spectrum and the stellar models grid (relative to the current working directory). If not given, placeholders are written in the ``.toml`` file, to be edited.
* ``folder`` (optional): the folder in which the analysis is set up (default: the current working directory).

Running a TLS retrieval
-----------------------

Here is the Python equivalent of the command-line ``stctm_TLS stellar_contamination_analysis/trappist1b/trappist1b.toml -nsteps=3000 -res_suffix=second_test``::

    import stctm

    run = stctm.run_tls("stellar_contamination_analysis/trappist1b/trappist1b.toml",
                        overrides={"nsteps": 3000, "res_suffix": "second_test"})

* ``overrides`` (optional): a dictionary of parameters replacing the values in the ``.toml`` file. Any parameter of the ``.toml`` file can be used.
* ``results_dir`` (optional): the folder under which the results folder of the run is created. By default, this is ``../../stellar_contamination_results/`` relative to the ``.toml`` file, as for ``stctm_TLS``.
* ``make_plots`` (optional, default ``True``): set to ``False`` to skip the standard figures, e.g. if you only want the samples.
* ``progress`` (optional, default ``True``): whether to show the MCMC progress bar.

The parameters overridden with ``overrides`` (or on the command line) are written into the copy of the ``.toml`` file saved in the results folder, so it always records the inputs actually used for the run.

.. warning::
    Parallel runs (``parallel = true``) use Python's ``multiprocessing``. In a Python **script**, put the code that runs the retrieval under an ``if __name__ == "__main__":`` block (this is required on macOS and Windows)::

        import stctm

        if __name__ == "__main__":
            run = stctm.run_tls("stellar_contamination_analysis/trappist1b/trappist1b.toml")

    This is not needed in Jupyter notebooks.

Running an *exotune* retrieval
------------------------------

*exotune* retrievals work in the same way::

    run = stctm.run_exotune("exotune_analysis/trappist1/trappist1.toml", overrides={"nsteps": 3000})

If ``optimize_param = true``, only the pre-processing is performed, and the MCMC is not run.
The pre-processing figures are then saved to the ``preprocessOnly...`` folder as for ``stctm_exotune``, and are also available in Python, so you can inspect them and adjust masks accordingly::

    pre = stctm.run_exotune("exotune_analysis/trappist1/trappist1.toml", overrides={"optimize_param": True})
    print(pre.preprocess_only)          # True
    pre.preprocessing_figs              # dict of figures: "select_time" (from a time series only), "select_wave", "get_fscale"

In a notebook, use ``display(pre.preprocessing_figs["select_wave"])`` to display one of the figures to screen.

The results object
-----------------------------

``stctm.run_tls()`` returns a ``TLSRun`` object, and ``stctm.run_exotune()`` an ``ExotuneRun`` object. ``print(run)`` gives a short summary.
Here are key attributes:

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - Attribute
     - Content
   * - ``samples``
     - post-burn-in samples of the fitted parameters (``pandas.DataFrame``, one column per parameter)
   * - ``bestfit``
     - summary of the posteriors (``pandas.DataFrame``, one row per parameter): percentiles (50, 16, 84, 2.5, 97.5), maximum-likelihood (``MaxLike``) and maximum-probability (``MaxProb``) samples, and the corresponding 1 and 2 sigma uncertainties, as in the ``bestfit`` CSV file
   * - ``parabestfit``
     - maximum-likelihood values of the fitted parameters (array, in the order of ``fitparanames``)
   * - ``ind_bestfit``, ``ind_maxprob``
     - indices of the maximum-likelihood and maximum-probability samples (in ``samples`` and in the models below)
   * - ``st_ctm_models`` (TLS) / ``oot_spec_models`` (*exotune*)
     - model spectrum for each post-burn-in sample, at the resolution of the data (array of shape number of samples × number of data points). For TLS, this is the transit depth (ppm) including the stellar contamination
   * - ``bestfit_stats``
     - chi-squared, reduced chi-squared and BIC of the best-fit model (``astropy.table.Table``)
   * - ``fitparanames``
     - names of the fitted parameters
   * - ``param``
     - default values of all model parameters (used to initialize the fit, and for the parameters that are not fitted)
   * - ``params``
     - all the inputs read from the ``.toml`` file (after ``overrides``)
   * - ``spec``
     - the observed spectrum that was fitted (``TransSpec`` for TLS, ``StellSpec`` for *exotune*). For *exotune*, the data points used in the fit (after masking), which match the models, are ``spec.wave``, ``spec.yval`` and ``spec.yerrLow``
   * - ``sampler``
     - the ``emcee.EnsembleSampler``, including the full chains (``None`` for reloaded runs)
   * - ``runname``, ``results_folder``
     - name of the run (used in the names of the output files), and folder where its outputs were saved (the name of the run followed by the date and time of the run)

For example, to quote the median and 1-sigma uncertainties of each fitted parameter, or compute a derived quantity from the samples::

    q = run.samples.quantile([0.16, 0.5, 0.84]) # for median and 1-sigma unc.
    for p in run.fitparanames:
        print(f"{p} = {q[p][0.5]:.4g} +{q[p][0.84] - q[p][0.5]:.2g} -{q[p][0.5] - q[p][0.16]:.2g}")

    # e.g. TLS: peak-to-peak amplitude (ppm) of the stellar contamination model in each sample
    import numpy as np
    amplitude = np.nanmax(run.st_ctm_models, axis=1) - np.nanmin(run.st_ctm_models, axis=1)

Plotting
--------

All the standard figures are saved to the results folder (unless ``make_plots=False``).
The results object also has a few plotting methods that return the figure instead of saving it, so you can customize it or combine it with your own figures:

* ``run.plot_corner()``: corner plot of the post-burn-in samples (returns the figure)
* ``run.plot_models(ax=None, color="coral", **kwargs)``: the data with the median and 1, 2, 3 sigma ranges of the models, at the resolution of the data (returns ``(fig, ax)``; pass an existing ``ax`` to plot into your own figure)
* ``run.plot_chains(include_burnin=False)``: chain plots (returns ``(fig, axes)``; not available for reloaded runs)

For example::

    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(8, 4))
    run.plot_models(ax=ax, color="teal")
    ax.set_xscale("log")
    fig.savefig("my_figure.pdf")

All the plotting functions used to make the saved figures are available in ``stctm.stellar_retrieval_utilities`` (TLS) and ``stctm.exotune_utilities`` (*exotune*), and can be used with the attributes above (see :ref:`api`).

Loading the results of a finished run
-------------------------------------

To post-process a run that has already finished, load it from its results folder::

    run = stctm.load_tls_results("stellar_contamination_results/fit_fspot_ffac_..._second_test_20261202_15h43m31s")
    run = stctm.load_exotune_results("exotune_results/fitObs_..._trappist1_20261202_16h05m12s")

This returns the same object as ``stctm.run_tls()`` / ``stctm.run_exotune()``, with all the attributes listed above except ``sampler`` (note: only the post-burn-in samples are saved).

* The samples, best fit, models and statistics are also loaded, from the files saved in the results folder.
* The observed spectrum, the stellar models grid and the other inputs are rebuilt from the copy of the ``.toml`` file saved in the results folder (for *exotune*, this repeats the pre-processing). This copy contains absolute file paths, so results can be loaded from any folder. Runs made with earlier versions of *stctm* saved the paths as written in the ``.toml`` file: these are looked for relative to the results folder, which works for the standard folder structure, and then relative to the current working directory.
* ``config`` (optional): use another ``.toml`` file to rebuild the inputs.
* ``overrides`` (optional): parameters replacing those in the ``.toml`` file, e.g. ``{"path_to_spec": "..."}`` if a file was moved. Runs made with earlier versions of *stctm* did not save the parameters overridden on the command line in the copy of the ``.toml`` file: for these, pass them again here.
* ``load_inputs=False``: only read the saved results (samples, best fit, models, statistics), without needing the spectrum or the stellar models grid. ``spec``, ``params`` and the grid attributes are then ``None``, and ``param`` is read from the ``defaultparams`` file.

Running the retrieval step by step
----------------------------------

``stctm.run_tls()`` includes four steps, which can be called one by one, e.g. to inspect the inputs before starting the MCMC::

    from stctm.runners import tls_runner

    run = tls_runner.setup("stellar_contamination_analysis/trappist1b/trappist1b.toml", argv=[], overrides={"nsteps": 3000})
    print(run.fitparanames, run.param)     # check the setup
    tls_runner.run_mcmc(run)               # emcee fit
    tls_runner.extract_results(run)        # samples, best fit, models, statistics (and files)
    tls_runner.make_plots(run)             # standard figures

The same steps exist for *exotune* in ``stctm.runners.exotune_runner``.
Pass ``argv=[]`` to ``setup()`` when calling it from Python, so that the command-line arguments of the Python process (e.g. those of the Jupyter kernel) are not read as overrides.
