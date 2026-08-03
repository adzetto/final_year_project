"""Shape functions for 1D Lagrange polynomials."""

from __future__ import annotations

import numpy as np


def shape_functions_lagrange_1d(
    node_nums: np.ndarray,
    coords: np.ndarray,
    degree: int,
    xi: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, float, float]:
    nen = degree + 1

    N = np.zeros(nen, dtype=float)
    dN_dxi = np.zeros(nen, dtype=float)
    d2N_dxi2 = np.zeros(nen, dtype=float)

    if degree == 1:
        N[0] = 0.5 * (1.0 - xi)
        N[1] = 0.5 * (1.0 + xi)

        dN_dxi[0] = -0.5
        dN_dxi[1] = 0.5
    elif degree == 2:
        val = xi * xi

        N[0] = -0.5 * (xi - val)
        N[1] = 1.0 - val
        N[2] = 0.5 * (xi + val)

        val = 2.0 * xi

        dN_dxi[0] = -0.5 * (1.0 - val)
        dN_dxi[1] = -val
        dN_dxi[2] = 0.5 * (1.0 + val)

        d2N_dxi2[0] = 1.0
        d2N_dxi2[1] = -2.0
        d2N_dxi2[2] = 1.0
    elif degree == 3:
        fact1 = 9.0 / 16.0
        fact2 = 27.0 / 16.0
        val1 = xi * xi

        N[0] = -fact1 * (1.0 - xi) * (1.0 / 9.0 - val1)
        N[1] = fact2 * (1.0 - val1) * (1.0 / 3.0 - xi)
        N[2] = fact2 * (1.0 - val1) * (1.0 / 3.0 + xi)
        N[3] = -fact1 * (1.0 + xi) * (1.0 / 9.0 - val1)

        val2 = 3.0 * val1

        dN_dxi[0] = -fact1 * (-1.0 / 9.0 - 2.0 * xi + val2)
        dN_dxi[1] = fact2 * (-1.0 - 2.0 / 3.0 * xi + val2)
        dN_dxi[2] = fact2 * (1.0 - 2.0 / 3.0 * xi - val2)
        dN_dxi[3] = -fact1 * (1.0 / 9.0 - 2.0 * xi - val2)

        val2 = 6.0 * xi

        d2N_dxi2[0] = -fact1 * (-2.0 + val2)
        d2N_dxi2[1] = fact2 * (-2.0 / 3.0 + val2)
        d2N_dxi2[2] = fact2 * (-2.0 / 3.0 - val2)
        d2N_dxi2[3] = -fact1 * (-2.0 - val2)
    elif degree == 4:
        fact1 = 2.0 / 3.0
        fact2 = 8.0 / 3.0
        val1 = xi * xi
        val2 = val1 * xi
        val3 = val2 * xi

        N[0] = fact1 * (0.25 * xi - 0.25 * val1 - val2 + val3)
        N[1] = -fact2 * (0.5 * xi - val1 - 0.5 * val2 + val3)
        N[2] = 4.0 * (0.25 - 1.25 * val1 + val3)
        N[3] = fact2 * (0.5 * xi + val1 - 0.5 * val2 - val3)
        N[4] = -fact1 * (0.25 * xi + 0.25 * val1 - val2 - val3)

        val4 = 4.0 * val2

        dN_dxi[0] = fact1 * (0.25 - 0.5 * xi - 3.0 * val1 + val4)
        dN_dxi[1] = -fact2 * (0.5 - 2.0 * xi - 1.5 * val1 + val4)
        dN_dxi[2] = 4.0 * (-2.5 * xi + val4)
        dN_dxi[3] = fact2 * (0.5 + 2.0 * xi - 1.5 * val1 - val4)
        dN_dxi[4] = -fact1 * (0.25 + 0.5 * xi - 3.0 * val1 - val4)

        val4 = 12.0 * val1

        d2N_dxi2[0] = fact1 * (-0.5 - 6.0 * xi + val4)
        d2N_dxi2[1] = -fact2 * (-2.0 - 3.0 * xi + val4)
        d2N_dxi2[2] = 4.0 * (-2.5 + val4)
        d2N_dxi2[3] = fact2 * (2.0 - 3.0 * xi - val4)
        d2N_dxi2[4] = -fact1 * (0.5 - 6.0 * xi - val4)
    else:
        raise ValueError(f"No basis functions defined for degree {degree}")

    Jx = 0.0
    Jy = 0.0
    xcoord = 0.0
    for kk in range(nen):
        node = node_nums[kk]
        Jx += dN_dxi[kk] * coords[node, 0]
        Jy += dN_dxi[kk] * coords[node, 1]
        xcoord += N[kk] * coords[node, 0]

    J = float(np.sqrt(Jx * Jx + Jy * Jy))
    dN_dx = dN_dxi / J
    d2N_dx2 = d2N_dxi2 / (J * J)

    return N, dN_dx, d2N_dx2, J, xcoord
