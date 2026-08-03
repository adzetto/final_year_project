"""Arc-length solver routines."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Callable, Optional

import numpy as np


@dataclass(frozen=True)
class ArcLengthSettings:
    tol: float = 1.0e-6
    psi: float = 1.0


def solve_arclength_split(
    time_step: int,
    iteration: int,
    Kglobal: np.ndarray,
    Rglobal: np.ndarray,
    free_dofs: np.ndarray,
    fext: np.ndarray,
    du: np.ndarray,
    dl: float,
    ds: float,
    settings: ArcLengthSettings,
    report: Optional[Callable[[str], None]] = None,
) -> tuple[bool, np.ndarray, float]:
    fext_reduced = fext[free_dofs]
    ftf = float(fext @ fext)

    if time_step > 1:
        A = float(du @ du + settings.psi * dl * dl * ftf - ds * ds)
        a = 2.0 * du[free_dofs]
        b = 2.0 * settings.psi * dl * ftf
    else:
        A = 0.0
        a = np.zeros_like(fext_reduced)
        b = 1.0

    R = Rglobal[free_dofs]

    rnorm = float(np.linalg.norm(R))
    rnorm = float(np.sqrt(rnorm * rnorm + A * A))

    if report is not None:
        report(f" rNorm : {iteration:5d} ...  {rnorm:12.6E} ")

    if rnorm < settings.tol:
        return True, np.zeros_like(R), 0.0

    K1 = Kglobal[np.ix_(free_dofs, free_dofs)]
    rhs = np.column_stack([fext_reduced, R])
    sol = np.linalg.solve(K1, rhs)

    du1 = sol[:, 0]
    du2 = -sol[:, 1]

    denom = float(b + a @ du1)
    if abs(denom) < 1.0e-14:
        raise ZeroDivisionError(
            "Arc-length denominator is too small; check constraint setup."
        )

    dl_new = float((a @ du2 - A) / denom)
    du_new = -du2 + dl_new * du1

    return False, du_new, dl_new
