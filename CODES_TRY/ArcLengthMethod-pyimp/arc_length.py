"""Arc-length driver based on the original MATLAB implementation."""

from __future__ import annotations

from dataclasses import dataclass
from typing import List, Optional

import numpy as np

from .assembly import assemble_global
from .io import ModelData
from .solver import ArcLengthSettings, solve_arclength_split


@dataclass
class ArcLengthResult:
    disp_history: List[np.ndarray]
    load_factors: List[float]
    output_history: List[np.ndarray]


def run_arclength(
    model: ModelData,
    max_iters: int = 10,
    settings: Optional[ArcLengthSettings] = None,
    body_force: Optional[np.ndarray] = None,
    verbose: bool = True,
) -> ArcLengthResult:
    if settings is None:
        settings = ArcLengthSettings()

    if body_force is None:
        body_force = np.zeros(2, dtype=float)

    disp = np.zeros(model.neq, dtype=float)
    disp_prev = disp.copy()
    disp_prev2 = disp.copy()

    ds = model.load_incr
    ds_prev = ds
    ds_max = ds
    ds_min = ds

    loadfactor = model.load_incr
    loadfactor_prev = 0.0
    loadfactor_prev2 = 0.0

    converged = False
    converged_prev = False

    disp_history = [disp.copy()]
    output_history = [disp[model.output_dofs].copy()]
    load_factors = [0.0]

    def report(message: str) -> None:
        if verbose:
            print(message)

    for load_step in range(1, model.max_load_steps + 1):
        if verbose:
            print(f"load step = {load_step}")
            print(f"loadfactor = {loadfactor:.6f}")

        if load_step > 1:
            ds_factor = ds / ds_prev
            disp = (1.0 + ds_factor) * disp_prev - ds_factor * disp_prev2
            loadfactor = (
                1.0 + ds_factor
            ) * loadfactor_prev - ds_factor * loadfactor_prev2

        du = disp - disp_prev
        dl = loadfactor - loadfactor_prev

        converged_prev = converged
        converged = False

        for iteration in range(1, max_iters + 1):
            Kglobal, Rglobal = assemble_global(model, disp, body_force)
            Rglobal = Rglobal + loadfactor * model.fext

            converged, du_corr, dl_corr = solve_arclength_split(
                load_step,
                iteration,
                Kglobal,
                Rglobal,
                model.free_dofs,
                model.fext,
                du,
                dl,
                ds,
                settings,
                report=report,
            )

            if converged:
                break

            disp[model.free_dofs] += du_corr
            loadfactor += dl_corr

            du[model.free_dofs] += du_corr
            dl += dl_corr

        if converged:
            if load_step == 1:
                ds = float(
                    np.sqrt(
                        du @ du + (loadfactor * loadfactor) * (model.fext @ model.fext)
                    )
                )
                ds_max = ds
                ds_min = ds / 1024.0

            loadfactor_prev2 = loadfactor_prev
            loadfactor_prev = loadfactor
            disp_prev2 = disp_prev
            disp_prev = disp.copy()

            ds_prev = ds
            if converged_prev:
                ds = min(max(2.0 * ds, ds_min), ds_max)

            disp_history.append(disp.copy())
            output_history.append(disp[model.output_dofs].copy())
            load_factors.append(loadfactor)
        else:
            if converged_prev:
                ds = max(ds * 0.5, ds_min)
            else:
                ds = max(ds * 0.25, ds_min)

    return ArcLengthResult(
        disp_history=disp_history,
        load_factors=load_factors,
        output_history=output_history,
    )
