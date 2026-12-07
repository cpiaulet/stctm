.. _api_python_interface:

Python interface
================

See :ref:`pythoninterface` for examples.

.. automodule:: stctm.api
   :members: run_tls, run_exotune, load_tls_results, load_exotune_results

Setting up an analysis
----------------------

.. automodule:: stctm.initialize
   :members: init_tls, init_exotune, init_analysis

Results objects and retrieval steps
-----------------------------------

.. autoclass:: stctm.runners.tls_runner.TLSRun
   :members: plot_chains, plot_corner, plot_models

.. autofunction:: stctm.runners.tls_runner.setup
.. autofunction:: stctm.runners.tls_runner.run_mcmc
.. autofunction:: stctm.runners.tls_runner.extract_results
.. autofunction:: stctm.runners.tls_runner.make_plots

.. autoclass:: stctm.runners.exotune_runner.ExotuneRun
   :members: plot_chains, plot_corner, plot_models

.. autofunction:: stctm.runners.exotune_runner.setup
.. autofunction:: stctm.runners.exotune_runner.run_mcmc
.. autofunction:: stctm.runners.exotune_runner.extract_results
.. autofunction:: stctm.runners.exotune_runner.make_plots
