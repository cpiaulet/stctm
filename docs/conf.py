# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

# -- Path setup --------------------------------------------------------------

# If extensions (or modules to document with autodoc) are in another directory,
# add these directories to sys.path here. If the directory is relative to the
# documentation root, use os.path.abspath to make it absolute, like shown here.
#
import os
import sys
import shutil
sys.path.insert(0, os.path.abspath('../'))

# -- Example notebooks -------------------------------------------------------
# The example notebooks are in ../example/notebooks/.
# Copy them here at build time so that nbsphinx can render them. They are saved
# with their outputs, and are not re-executed when building the docs.
docs_dir = os.path.dirname(os.path.abspath(__file__))
example_notebooks = [
    "notebooks/python_interface_TLS.ipynb",
    "notebooks/python_interface_exotune.ipynb",
]
os.makedirs(os.path.join(docs_dir, "content", "examples"), exist_ok=True)
for nb in example_notebooks:
    shutil.copy(os.path.join(docs_dir, "..", "example", nb),
                os.path.join(docs_dir, "content", "examples"))

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

project = 'STCTM'
copyright = '2025, Caroline Piaulet-Ghorayeb'
author = 'Caroline Piaulet-Ghorayeb'
master_doc = 'index'

# The full version, including alpha/beta/rc tags
release = '2025'

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = ['sphinx_rtd_theme',
              'sphinx.ext.autodoc',
              'sphinx.ext.napoleon',
              'sphinx.ext.mathjax',
              'nbsphinx']

templates_path = ['_templates']

nbsphinx_execute = 'never'
# List of patterns, relative to source directory, that match files and
# directories to ignore when looking for source files.
# This pattern also affects html_static_path and html_extra_path.
exclude_patterns = ['_build']

source_suffix = '.rst'


# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

# The theme to use for HTML and HTML Help pages.  See the documentation for
# a list of builtin themes.
#
html_theme = 'sphinx_rtd_theme'
html_logo = 'figures/stctm_logo.png'

# Add any paths that contain custom static files (such as style sheets) here,
# relative to this directory. They are copied after the builtin static files,
# so a file named "default.css" will overwrite the builtin "default.css".
html_static_path = ['figures']

