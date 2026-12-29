"""Tables shared by the data layer and the file writers."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np


@dataclass
class PlanckTable:
    """Block 6 table: ``values[n_band, n]`` at ``theta = T / t_ref`` (as stored
    in the ``_k`` file, read_spectrum.F90:1838)."""
    t_ref: float
    theta: np.ndarray
    values: np.ndarray
