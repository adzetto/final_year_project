"""2D truss element models."""

from __future__ import annotations

import numpy as np


def truss2d_model1(
    elem_data: np.ndarray,
    coords: np.ndarray,
    disp_nodes: np.ndarray,
    node_ids: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    A0 = elem_data[2]
    E = elem_data[3]

    node1, node2 = int(node_ids[0]), int(node_ids[1])
    x1, y1 = coords[node1]
    x2, y2 = coords[node2]

    u1, v1 = disp_nodes[node1]
    u2, v2 = disp_nodes[node2]

    dx0 = x2 - x1
    dy0 = y2 - y1
    L0 = float(np.sqrt(dx0 * dx0 + dy0 * dy0))

    x1d = x1 + u1
    y1d = y1 + v1
    x2d = x2 + u2
    y2d = y2 + v2

    dx = x2d - x1d
    dy = y2d - y1d
    L = float(np.sqrt(dx * dx + dy * dy))

    B = np.array([-dx, -dy, dx, dy], dtype=float)

    H = np.array(
        [
            [1.0, 0.0, -1.0, 0.0],
            [0.0, 1.0, 0.0, -1.0],
            [-1.0, 0.0, 1.0, 0.0],
            [0.0, -1.0, 0.0, 1.0],
        ],
        dtype=float,
    )

    strain = L / L0 - 1.0
    axial_force = A0 * E * strain

    Flocal = -(axial_force / L) * B
    Klocal = (E * A0 / (L * L * L)) * np.outer(B, B) + (axial_force / L) * H

    return Klocal, Flocal


def truss2d_model2(
    elem_data: np.ndarray,
    coords: np.ndarray,
    disp_nodes: np.ndarray,
    node_ids: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    A0 = elem_data[2]
    E = elem_data[3]

    node1, node2 = int(node_ids[0]), int(node_ids[1])
    x1, y1 = coords[node1]
    x2, y2 = coords[node2]

    u1, v1 = disp_nodes[node1]
    u2, v2 = disp_nodes[node2]

    dx0 = x2 - x1
    dy0 = y2 - y1
    L0 = float(np.sqrt(dx0 * dx0 + dy0 * dy0))

    x1d = x1 + u1
    y1d = y1 + v1
    x2d = x2 + u2
    y2d = y2 + v2

    dx = x2d - x1d
    dy = y2d - y1d
    L = float(np.sqrt(dx * dx + dy * dy))

    B = np.array([-dx, -dy, dx, dy], dtype=float) / (L0 * L0)

    H = np.array(
        [
            [1.0, 0.0, -1.0, 0.0],
            [0.0, 1.0, 0.0, -1.0],
            [-1.0, 0.0, 1.0, 0.0],
            [0.0, -1.0, 0.0, 1.0],
        ],
        dtype=float,
    )

    strain = (L * L / (L0 * L0) - 1.0) / 2.0
    axial_force = A0 * E * strain

    Flocal = -(axial_force * L0) * B
    Klocal = (E * A0 * L0) * np.outer(B, B) + (axial_force / L0) * H

    return Klocal, Flocal
