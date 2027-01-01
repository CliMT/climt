"""TiedtkeForbesClouds: a port of ECMWF's cloud scheme CLOUDSC.

``kernel.py`` and ``params.py`` derive from ECMWF's code, (C) Copyright 1988- ECMWF, under the Apache Licence 2.0
(``LICENSE-APACHE-2.0`` in this folder). Each says what was changed.
"""
from .component import TiedtkeForbesClouds

__all__ = ["TiedtkeForbesClouds"]
