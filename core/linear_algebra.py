# -*- coding: utf-8 -*-
"""Is the linear algebra library of this computer sound?

numpy and scipy hand their matrix work to a BLAS library, usually OpenBLAS, which
picks its routines by processor type. OpenBLAS 0.3.20 (Ubuntu 22.04) solves
triangular systems wrongly on newer Intel Xeon processors with AVX-512: errors as
large as the numbers themselves, and no message. The tools that solve sparse systems
check their results. This module tells whether the library is to blame.
"""

import numpy as np
from scipy.linalg.blas import dtrsm

BROKEN_BLAS = (
    "the linear algebra library (BLAS) of this Python installation computes wrong "
    "results on this processor. This is known of OpenBLAS 0.3.20, as in Ubuntu 22.04, "
    "on newer Intel Xeon processors. Update OpenBLAS, or set the environment variable "
    "OPENBLAS_CORETYPE to Haswell before starting QGIS or Python")


def blas_is_broken():
    """True if BLAS fails to solve small, harmless triangular systems."""
    rng = np.random.default_rng(0)
    for n in range(1, 41):
        a = np.tril(rng.random((n, n)), -1) * 0.1 + np.eye(n)
        x = rng.random((n, 5))
        for lower, m in ((1, a), (0, a.T)):
            # The right-hand side is summed without BLAS.
            b = (m[:, :, None] * x[None, :, :]).sum(axis=1)
            got = dtrsm(1.0, np.asfortranarray(m), b, lower=lower, diag=1)
            if not np.max(np.abs(got - x)) < 1e-8:
                return True
    return False
