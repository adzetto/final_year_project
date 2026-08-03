"""Gauss quadrature points."""

from __future__ import annotations

import numpy as np


def gauss_points(n_gp: int) -> tuple[np.ndarray, np.ndarray]:
    if n_gp == 1:
        gp = np.array([0.0], dtype=float)
        gw = np.array([2.0], dtype=float)
    elif n_gp == 2:
        gp = np.array([-0.577350269, 0.577350269], dtype=float)
        gw = np.array([1.0, 1.0], dtype=float)
    elif n_gp == 3:
        gp = np.array([-np.sqrt(3.0 / 5.0), 0.0, np.sqrt(3.0 / 5.0)], dtype=float)
        gw = np.array([5.0 / 9.0, 8.0 / 9.0, 5.0 / 9.0], dtype=float)
    elif n_gp == 4:
        gp = np.array(
            [
                -0.861136311594953,
                -0.339981043584856,
                0.339981043584856,
                0.861136311594953,
            ],
            dtype=float,
        )
        gw = np.array(
            [
                0.347854845137454,
                0.652145154862546,
                0.652145154862546,
                0.347854845137454,
            ],
            dtype=float,
        )
    else:
        gp = np.array(
            [-0.9061798459, -0.5384693101, 0.0, 0.5384693101, 0.9061798459], dtype=float
        )
        gw = np.array(
            [0.2369268851, 0.4786286705, 0.5688888889, 0.4786286705, 0.2369268851],
            dtype=float,
        )

    return gp, gw
