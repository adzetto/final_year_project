"""Global assembly routines for the arc-length solver."""

from __future__ import annotations

import numpy as np

from .elements.beam2d_geom_exact import beam2d_geom_exact
from .elements.truss2d import truss2d_model1
from .elements.truss3d import truss3d_model2
from .io import ModelData


def assemble_matrix(
    global_matrix: np.ndarray, local_matrix: np.ndarray, lm: np.ndarray
) -> None:
    indices = np.ix_(lm, lm)
    global_matrix[indices] += local_matrix


def assemble_vector(
    global_vector: np.ndarray, local_vector: np.ndarray, lm: np.ndarray
) -> None:
    global_vector[lm] += local_vector


def assemble_global(
    model: ModelData, disp: np.ndarray, body_force: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    neq = model.neq
    Kglobal = np.zeros((neq, neq), dtype=float)
    Rglobal = np.zeros(neq, dtype=float)

    disp_nodes = disp.reshape(model.nnode, model.ndof)

    for e in range(model.nelem):
        data_id = model.elem_conn[e, 0]
        node_ids = model.elem_conn[e, 2:4]
        elem_data = model.elem_data[data_id]

        if model.ndim == 2 and model.ndof == 2:
            Klocal, Flocal = truss2d_model1(
                elem_data, model.coords, disp_nodes, node_ids
            )
        elif model.ndim == 2 and model.ndof == 3:
            Klocal, Flocal = beam2d_geom_exact(
                elem_data, model.coords, disp_nodes, node_ids, body_force
            )
        elif model.ndim == 3 and model.ndof == 3:
            Klocal, Flocal = truss3d_model2(
                elem_data, model.coords, disp_nodes, node_ids
            )
        else:
            raise ValueError(
                f"Unsupported element configuration: ndim={model.ndim}, ndof={model.ndof}"
            )

        assemble_matrix(Kglobal, Klocal, model.lm[e])
        assemble_vector(Rglobal, Flocal, model.lm[e])

    return Kglobal, Rglobal
