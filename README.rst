=====
climt
=====


.. image:: https://img.shields.io/pypi/v/climt.svg
    :target: https://pypi.python.org/pypi/climt
    :alt: PyPI

.. image:: https://zenodo.org/badge/74854230.svg
    :target: https://zenodo.org/badge/latestdoi/74854230
    :alt: Zenodo DOI


.. image:: https://raw.githubusercontent.com/CliMT/climt/develop/docs/climt_logo.jpg
    :height: 512px
    :width: 512px
    :align: center

**climt** is a toolkit for building Earth system models in Python. climt stands for *Climate Modelling
and Diagnostics Toolkit*: it is meant both for creating models and for generating diagnostics
(radiative fluxes for an atmospheric column, for example).

climt hopes to enable researchers to easily perform online analysis and make modifications to existing
models by increasing the ease with which models can be understood and modified. It also enables
educators to write accessible models that serve as an entry point for students into Earth system
modeling, while also containing state-of-the-art components.

climt has components for radiation, convection, clouds, boundary layers, land, ocean, sea ice and ice
sheets, and a coupler that lets the air and the surfaces exchange the same heat and water. They run as
single columns or, with a dynamical core, as global models, of Earth and of other planets. Many also
run compiled, with numba or JAX.

climt builds on sympl_, which provides the base classes and the handling of arrays and constants.
Thanks to sympl_ and Pint_, climt is also fully units aware. It is useful to know how sympl_ works to
use climt better. Read more about sympl_ at https://sympl.readthedocs.io.

* Free software: BSD license
* Documentation: https://climt.github.io/climt/ (sources: https://github.com/CliMT/climt-docs)

Installation
------------

climt needs Python 3.11 or newer::

    pip install climt

climt itself is pure Python. The Fortran-backed components (RRTMG, SOCRATES and the Fortran Emanuel
convection scheme) come from the companion package ``climt-fortran``, which pip installs
automatically. It has binaries for Python 3.11 to 3.15, on Linux (x86_64) and macOS 15 or newer
(Apple silicon); elsewhere those components are missing unless you build ``climt-fortran`` from source.
Run ``climt.list_components()`` to see which components are available on your system.

Optional parts::

    pip install "climt[numba]"   # fast Python components
    pip install "climt[jax]"     # compiled, differentiable models
    pip install "climt[io]"      # output to zarr and parquet, restarts
    pip install "climt[lbl]"     # line-by-line radiation

The dynamical core for global models is a separate package, gfs_dynamical_core_ (0.3.6 or
newer). Its page says how to install it.

See the documentation_ for more.

Features
--------

* climt is fully units-aware!
* Uses the xarray_ `DataArray` abstraction to build self describing model arrays. 
* Provides different levels of abstraction towards building a climate model.
* Like sympl_, climt consciously uses descriptive names in the user API to ensure
  model scripts are self-documenting.
* Allows for quick prototyping of earth system model components.
* Provides a clean and convenient interface to add new components.

Citing climt
------------

If you use climt in your research, please cite the following paper documenting sympl_ and climt

    https://www.geosci-model-dev.net/11/3781/2018/

Credits
-------

This package was created with Cookiecutter_ and the `audreyr/cookiecutter-pypackage`_ project template.

.. _Cookiecutter: https://github.com/audreyr/cookiecutter
.. _`audreyr/cookiecutter-pypackage`: https://github.com/audreyr/cookiecutter-pypackage
.. _sympl: https://github.com/mcgibbon/sympl
.. _Pint: https://pint.readthedocs.io
.. _xarray: http://xarray.pydata.org
.. _documentation: https://climt.github.io/climt/
.. _gfs_dynamical_core: https://github.com/CliMT/gfs_dynamical_core

