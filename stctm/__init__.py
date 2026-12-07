# stctm/__init__.py
"""
stctm: stellar contamination retrievals on transmission spectra (TLS) and
out-of-transit stellar spectra (exotune).

Python interface (see :mod:`stctm.api` and :mod:`stctm.initialize`)::

    import stctm
    config = stctm.init_tls("my_retrieval")     # set up the folders and configuration file
    run = stctm.run_tls(config, overrides={"nsteps": 3000})
    run = stctm.run_exotune("my_star.toml")
    run = stctm.load_tls_results("path/to/results_folder")
    run = stctm.load_exotune_results("path/to/results_folder")
"""

__version__ = "2.2.0"

__all__ = ["run_tls", "run_exotune", "load_tls_results", "load_exotune_results",
           "init_tls", "init_exotune"]


def __getattr__(name):
    # Import stctm.api (or stctm.initialize) only when one of its functions is first
    # used, so that "import stctm" (and the command-line tools) stay fast.
    if name in ("init_tls", "init_exotune"):
        from . import initialize
        return getattr(initialize, name)
    if name in __all__:
        from . import api
        return getattr(api, name)
    raise AttributeError(f"module 'stctm' has no attribute '{name}'")


def __dir__():
    return sorted(list(globals()) + __all__)
