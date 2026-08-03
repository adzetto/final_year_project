"""Input parsing and output helpers for the arc-length solver."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, List

import numpy as np


@dataclass(frozen=True)
class ModelData:
    ndim: int
    ndof: int
    nnode: int
    nelem: int
    coords: np.ndarray
    elem_conn: np.ndarray
    elem_data: np.ndarray
    lm: np.ndarray
    neq: int
    free_dofs: np.ndarray
    force_dofs: np.ndarray
    fext: np.ndarray
    max_load_steps: int
    load_incr: float
    output_dofs: np.ndarray
    arclength: bool


def _split_line(line: str) -> List[str]:
    return [part.strip() for part in line.strip().split(",") if part.strip()]


def _next_tokens(lines: Iterable[str]) -> List[str]:
    for line in lines:
        if not line.strip():
            continue
        return _split_line(line)
    raise ValueError("Unexpected end of input file")


def _parse_bool(value: str) -> bool:
    value = value.strip().lower()
    return value in {"1", "true", "on", "yes"}


def load_model(path: str | Path) -> ModelData:
    path = Path(path)
    with path.open("r", encoding="utf-8") as handle:
        lines = iter(handle.readlines())

    tokens = _next_tokens(lines)
    ndim = int(tokens[1])

    tokens = _next_tokens(lines)
    ndof = int(tokens[1])

    tokens = _next_tokens(lines)
    nnode = int(tokens[1])

    coords = np.zeros((nnode, ndim), dtype=float)
    for _ in range(nnode):
        tokens = _next_tokens(lines)
        node_id = int(tokens[0]) - 1
        coords[node_id, 0] = float(tokens[1])
        coords[node_id, 1] = float(tokens[2])
        if ndim == 3:
            coords[node_id, 2] = float(tokens[3])

    tokens = _next_tokens(lines)
    nelem_data = int(tokens[1])

    elem_data = np.zeros((nelem_data, 10), dtype=float)
    for _ in range(nelem_data):
        tokens = _next_tokens(lines)
        data_id = int(tokens[0]) - 1
        values = [float(value) for value in tokens[1:]]
        if len(values) < 10:
            values = values + [0.0] * (10 - len(values))
        elem_data[data_id, :] = np.array(values[:10], dtype=float)

    tokens = _next_tokens(lines)
    nelem = int(tokens[1])

    elem_conn = np.zeros((nelem, 4), dtype=int)
    for _ in range(nelem):
        tokens = _next_tokens(lines)
        elem_id = int(tokens[0]) - 1
        data_id = int(tokens[1]) - 1
        elem_type = int(tokens[2])
        node1 = int(tokens[3]) - 1
        node2 = int(tokens[4]) - 1
        elem_conn[elem_id, :] = [data_id, elem_type, node1, node2]

    tokens = _next_tokens(lines)
    ndbc = int(tokens[1])

    fixed_dofs: List[int] = []
    for _ in range(ndbc):
        tokens = _next_tokens(lines)
        node_id = int(tokens[0]) - 1
        dof = int(tokens[1]) - 1
        fixed_dofs.append(node_id * ndof + dof)

    neq = nnode * ndof
    fixed_dofs = sorted(set(fixed_dofs))
    fixed_set = set(fixed_dofs)
    free_dofs = np.array([idx for idx in range(neq) if idx not in fixed_set], dtype=int)

    tokens = _next_tokens(lines)
    nfbc = int(tokens[1])

    force_dofs: List[int] = []
    fext = np.zeros(neq, dtype=float)
    for _ in range(nfbc):
        tokens = _next_tokens(lines)
        node_id = int(tokens[0]) - 1
        dof = int(tokens[1]) - 1
        value = float(tokens[2])
        index = node_id * ndof + dof
        force_dofs.append(index)
        fext[index] = value

    tokens = _next_tokens(lines)
    noutput = int(tokens[1])

    output_dofs: List[int] = []
    for _ in range(noutput):
        tokens = _next_tokens(lines)
        node_id = int(tokens[0]) - 1
        dof = int(tokens[1]) - 1
        output_dofs.append(node_id * ndof + dof)

    tokens = _next_tokens(lines)
    arclength = _parse_bool(tokens[1]) if len(tokens) > 1 else False

    tokens = _next_tokens(lines)
    max_load_steps = int(tokens[0])

    tokens = _next_tokens(lines)
    load_incr = float(tokens[0])

    lm = np.zeros((nelem, ndof * 2), dtype=int)
    for e in range(nelem):
        node_ids = elem_conn[e, 2:4]
        for local_node, node_id in enumerate(node_ids):
            start = local_node * ndof
            global_start = node_id * ndof
            lm[e, start : start + ndof] = np.arange(global_start, global_start + ndof)

    return ModelData(
        ndim=ndim,
        ndof=ndof,
        nnode=nnode,
        nelem=nelem,
        coords=coords,
        elem_conn=elem_conn,
        elem_data=elem_data,
        lm=lm,
        neq=neq,
        free_dofs=free_dofs,
        force_dofs=np.array(force_dofs, dtype=int),
        fext=fext,
        max_load_steps=max_load_steps,
        load_incr=load_incr,
        output_dofs=np.array(output_dofs, dtype=int),
        arclength=arclength,
    )


def write_solution(path: str | Path, disp_history: List[np.ndarray]) -> None:
    path = Path(path)
    data = np.concatenate(disp_history, axis=0)
    with path.open("w", encoding="utf-8") as handle:
        for value in data:
            handle.write(f"{value:.16e}\n")


def write_path(
    path: str | Path, load_factors: List[float], output_history: List[np.ndarray]
) -> None:
    path = Path(path)
    with path.open("w", encoding="utf-8") as handle:
        for load_factor, outputs in zip(load_factors, output_history):
            row = [load_factor] + outputs.tolist()
            handle.write("\t ".join(f"{value:.16e}" for value in row) + "\n")
