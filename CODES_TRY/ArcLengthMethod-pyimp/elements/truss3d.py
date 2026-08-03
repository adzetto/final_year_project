"""3D truss element models."""

from __future__ import annotations

import numpy as np


def truss3d_model2(
    elem_data: np.ndarray,
    coords: np.ndarray,
    disp_nodes: np.ndarray,
    node_ids: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    A0 = elem_data[2]
    E = elem_data[3]

    node1, node2 = int(node_ids[0]), int(node_ids[1])
    x1, y1, z1 = coords[node1]
    x2, y2, z2 = coords[node2]

    u1, v1, w1 = disp_nodes[node1]
    u2, v2, w2 = disp_nodes[node2]

    dx0 = x2 - x1
    dy0 = y2 - y1
    dz0 = z2 - z1
    L0 = float(np.sqrt(dx0 * dx0 + dy0 * dy0 + dz0 * dz0))

    x1d = x1 + u1
    y1d = y1 + v1
    z1d = z1 + w1
    x2d = x2 + u2
    y2d = y2 + v2
    z2d = z2 + w2

    dx = x2d - x1d
    dy = y2d - y1d
    dz = z2d - z1d
    L = float(np.sqrt(dx * dx + dy * dy + dz * dz))

    B = np.array([-dx, -dy, -dz, dx, dy, dz], dtype=float) / (L0 * L0)

    H = np.zeros((6, 6), dtype=float)
    H[0, 0] = 1.0
    H[0, 3] = -1.0
    H[1, 1] = 1.0
    H[1, 4] = -1.0
    H[2, 2] = 1.0
    H[2, 5] = -1.0

    H[3, 0] = -1.0
    H[3, 3] = 1.0
    H[4, 1] = -1.0
    H[4, 4] = 1.0
    H[5, 2] = -1.0
    H[5, 5] = 1.0

    strain = (L * L / (L0 * L0) - 1.0) / 2.0
    axial_force = A0 * E * strain

    Flocal = -(axial_force * L0) * B
    Klocal = (E * A0 * L0) * np.outer(B, B) + (axial_force / L0) * H

    return Klocal, Flocal
