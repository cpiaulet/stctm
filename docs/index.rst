Welcome to STCTM's Documentation!
=================================

STCTM: the STellar ConTamination Modeling framework

**stctm** performs spectral retrievals on **exoplanet transmission spectra** and (out of transit) **stellar spectra** assuming the stellar surface can be explained by a combination of spectral components.

The package supports two types of retrievals, on two kinds of data:

- **TLS retrievals** (on transmission spectra): the retrievals **stctm** was initially developed around. They assess to what extent a planet's transmission spectrum can be explained by stellar contamination alone (the transit light source effect, TLSE), and constrain the stellar surface heterogeneity parameters (covering fractions and temperatures of spots and faculae) this would require.
- **exotune retrievals** (on out-of-transit stellar spectra): they fit a flux-calibrated spectrum of the star itself, with the same model of the stellar surface (photosphere, spots and faculae). They can be used to:

  - estimate the temperature of the quiet photosphere empirically, which TLS retrievals have to assume;
  - constrain the range of heterogeneity configurations consistent with the stellar spectrum, independently of the out-of-transit heterogeneity constrained by TLS retrievals;
  - cross-check TLS results: are the heterogeneities needed to explain the transmission spectrum consistent with the observed stellar spectrum?

.. _which_retrieval:

Which retrieval should I use?
-----------------------------

- If you only have a transmission spectrum, use a TLS retrieval.
- If you also have the out-of-transit stellar spectrum (e.g. from the same JWST time series), run both. The two are complementary: a TLS retrieval can attribute features of the transmission spectrum to the star, while *exotune* tests whether the star's own spectrum supports that picture. Its results can be compared with the TLS posteriors, or used as priors in the TLS retrieval (e.g. a Gaussian prior on the photosphere temperature).
- Both types of retrievals are limited by the accuracy of stellar models. For *exotune* retrievals, an error inflation parameter is available to account for the mismatch between the data and the models.

Previous Uses of the Code
-------------------------

- Lim et al., 2023 (`TRAPPIST-1 b <https://ui.adsabs.harvard.edu/abs/2023ApJ...955L..22L/abstract>`_)
- Roy et al., 2023 (`GJ 9827 d - HST <https://ui.adsabs.harvard.edu/abs/2023ApJ...954L..52R/abstract>`_)
- Piaulet-Ghorayeb et al., 2024 (`GJ 9827 d - JWST/NIRISS SOSS <https://ui.adsabs.harvard.edu/abs/2024ApJ...974L..10P/abstract>`_)
- Radica et al., 2025 (`TRAPPIST-1 c <https://ui.adsabs.harvard.edu/abs/2025ApJ...979L...5R/abstract>`_)
- Ahrer et al., 2025 (`GJ 3090 b <https://ui.adsabs.harvard.edu/abs/2025arXiv250420428A/abstract>`_)
- Piaulet-Ghorayeb et al., 2025 (`TRAPPIST-1 d <https://ui.adsabs.harvard.edu/abs/2025arXiv250808416P/abstract>`_)
- Adamski et al., 2026 (`TOI-1685 b <https://scixplorer.org/abs/2026arXiv261135331A/abstract>`_)


Table of Contents
=================

.. toctree::
   :maxdepth: 2
   :caption: Contents:

   content/installation
   content/grid
   content/retrieval_basics
   content/running_TLS
   content/running_exotune
   content/python_interface
   content/citations
   content/contributions
   api/api

*Have fun!*