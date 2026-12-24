# -*- coding: utf-8 -*-
"""Write dem.csv, the artificial landscape of the comparison (30 x 40 cells, 25 m).

No step is steeper than 45 %, the limit of the slopes that Minetti et al. measured.
"""

from pathlib import Path

import numpy as np

row, col = np.mgrid[0:30, 0:40]
dem = (
    300
    + 55 * np.exp(-((col - 14) ** 2 / 60 + (row - 12) ** 2 / 40))  # a hill
    + 50 * np.exp(-((col - 28) ** 2 / 45 + (row - 20) ** 2 / 70))  # a second one
    - 14 * np.exp(-((col - 21 - 0.25 * row) ** 2) / 14)  # a valley
    + 1.3 * col  # rising to the east
    + 1.5 * np.sin(1.7 * col + 0.9 * row)  # bumps
    + 1.5 * np.cos(2.3 * row - 0.6 * col))
np.savetxt(Path(__file__).with_name("dem.csv"), dem, fmt="%.2f", delimiter=",")
