*stctm* retrievals: basic orienteering
======================================


Two types of retrievals
-----------------------

With ``stctm``, you can either fit **transmission spectra** to obtain constraints on the TLSE (assuming it can explain all of the spectral variations), or fit **stellar spectra** to infer the mixtures of spectral components that can reproduce an observed flux-calibrated stellar spectrum (``exotune`` sub-module).

* The basic setup of ``stctm`` allows you to obtain posterior distributions on stellar surface parameters and ranges of transmission spectra that best match an observed transmission spectrum from the effect of unocculted stellar surface heterogeneities **alone** (TLS retrieval). To set up such a retrieval, use ``stctm_init tls your_analysis_name`` (results to be populated in a ``stellar_contamination_results/`` folder).
* For stellar spectrum retrievals with ``exotune``, use ``stctm_init exotune your_analysis_name`` (results to be populated in a ``exotune_results/`` folder).

See :ref:`which_retrieval` for the differences between the two types of retrievals, and when to use one or the other.

I provide below the basics of the folder structure that should be adopted for all retrieval types, and custom instructions are provided in other derivative pages.

Detailed instructions on how to run TLS retrievals are available :ref:`here <runningTLS>`, while the information to run stellar spectrum retrievals with *exotune* can be consulted :ref:`here <running_exotune>`.


Input structure
---------------

* The inputs required to run a retrieval are structured into a file with a ``.toml`` extension. A template is provided with *stctm* for each type of retrieval (in ``stctm/templates/``). You can refer to the relevant page for details on how to structure inputs for each type of retrievals to create your own TOML file.

* Each analysis has its own folder (say, ``your_analysis_name/``) containing its TOML file, which is a subfolder of either of the analysis directories depending on the type of retrieval: either ``stellar_contamination_analysis/your_analysis_name/`` or ``exotune_analysis/your_analysis_name/``. The results folders (``stellar_contamination_results/`` or ``exotune_results/``) and the ``observations/`` and ``stellar_model_grids/`` folders are next to the analysis directories. The ``stctm_init`` command sets up this structure and a TOML file from the template for you::

   stctm_init tls your_analysis_name

  (or ``stctm_init exotune your_analysis_name``, see :ref:`runningTLS` for the options).

* Relative paths in the TOML file (to the spectrum, the stellar models grid, etc.) are relative to the folder of the TOML file, so retrievals can be started from any folder. In the copy of the TOML file saved with the results, they are written as absolute paths. (If a path is not found relative to the TOML file but is relative to the current working directory, as was required in earlier versions of *stctm*, the latter is used and a message is printed.) Paths given on the command line are relative to the current working directory.

* You will likely create one "master" TOML file per retrieval, which can be saved under the ``stellar_contamination_analysis/your_analysis_name/`` or the ``exotune_analysis/your_analysis_name/`` subfolder, depending on the retrieval type, with the possibility to make minor variations without creating a brand new file each time for different retrieval flavors! Again, this is documented in the section on TOML files specific to each type of retrievals.

Running a retrieval
-------------------

Typically, running a retrieval should only entail the following steps:

1. Set up the analysis with ``stctm_init``, and edit its TOML file.
2. Run using the neat ``stctm_TLS``/``stctm_exotune`` CLI utility and with the TOML file as an argument, from the analysis directory (or give the path to the TOML file, e.g. ``stctm_TLS stellar_contamination_analysis/your_analysis_name/your_analysis_name.toml``),

so in the command line, this looks like e.g.::

   stctm_TLS your_toml_file.toml

or for the stellar spectrum retrievals::

   stctm_exotune your_toml_file.toml

Typically, you should not need to edit these run scripts to run standard retrievals as intended by the current code structure.

3. Inspect the output files generated in the corresponding results folder (under ``stellar_contamination_results/`` or ``exotune_results/``).

Retrieval outputs
-----------------

The outputs will be saved in a new folder created for each run in ``stellar_contamination_results/`` or ``exotune_results/``. It is named after the run (fitted parameters and ``res_suffix``), followed by the date and time at which the run was started (e.g. ``fit_fspot_ffac_..._second_test_20261202_15h43m31s``), so that a new run never overwrites earlier results. You will find more details in the following pages on the outputs produced for each retrieval type.
