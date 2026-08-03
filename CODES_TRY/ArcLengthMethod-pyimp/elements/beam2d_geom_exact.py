"""Geometrically exact 2D beam element."""

from __future__ import annotations

import numpy as np

from .gauss import gauss_points
from .shape_functions import shape_functions_lagrange_1d


def beam2d_geom_exact(
    elem_data: np.ndarray,
    coords: np.ndarray,
    disp_nodes: np.ndarray,
    node_ids: np.ndarray,
    body_force: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    af = 1.0
    degree = 1
    nlocal = 2
    ndof = 3
    nsize = 6

    rho = elem_data[1]
    area = elem_data[2]
    inertia = elem_data[3]
    young = elem_data[4]
    poisson = elem_data[5]
    kappa = elem_data[6]

    shear = young / (2.0 * (1.0 + poisson))
    EA = young * area
    EI = young * inertia
    GA = shear * area * kappa

    Klocal = np.zeros((nsize, nsize), dtype=float)
    Flocal = np.zeros(nsize, dtype=float)

    node1, node2 = int(node_ids[0]), int(node_ids[1])
    x0 = np.array([coords[node1, 0], coords[node2, 0]], dtype=float)
    y0 = np.array([coords[node1, 1], coords[node2, 1]], dtype=float)

    dx = x0[1] - x0[0]
    dy = y0[1] - y0[0]
    h0 = float(np.sqrt(dx * dx + dy * dy))

    cth0 = dx / h0
    sth0 = dy / h0

    rot = np.zeros((6, 6), dtype=float)
    rot[0, 0] = cth0
    rot[0, 1] = -sth0
    rot[1, 0] = sth0
    rot[1, 1] = cth0
    rot[2, 2] = 1.0
    rot[3, 3] = cth0
    rot[3, 4] = -sth0
    rot[4, 3] = sth0
    rot[4, 4] = cth0
    rot[5, 5] = 1.0

    uxn = np.zeros(2, dtype=float)
    uzn = np.zeros(2, dtype=float)
    btn = np.zeros(2, dtype=float)

    uxn[0], uzn[0], btn[0] = disp_nodes[node1]
    uxn[1], uzn[1], btn[1] = disp_nodes[node2]

    local_disp = rot.T @ np.array(
        [uxn[0], uzn[0], btn[0], uxn[1], uzn[1], btn[1]], dtype=float
    )
    uxn[0], uzn[0], btn[0], uxn[1], uzn[1], btn[1] = local_disp

    n_gp = 1
    gpvec, gwvec = gauss_points(n_gp)

    for gp, gw in zip(gpvec, gwvec):
        N, dN_dx, _, J, _ = shape_functions_lagrange_1d(node_ids, coords, degree, gp)

        ux = 0.0
        uz = 0.0
        bt = 0.0
        dux = 0.0
        duz = 0.0
        dbt = 0.0

        for ii in range(nlocal):
            ux += uxn[ii] * N[ii]
            uz += uzn[ii] * N[ii]
            bt += btn[ii] * N[ii]
            dux += uxn[ii] * dN_dx[ii]
            duz += uzn[ii] * dN_dx[ii]
            dbt += btn[ii] * dN_dx[ii]

        sbt = float(np.sin(bt))
        cbt = float(np.cos(bt))

        fact = (1.0 + dux) * cbt - duz * sbt

        strain = dux + 0.5 * (dux * dux + duz * duz)
        shear_strain = (1.0 + dux) * sbt + duz * cbt
        curvature = dbt * fact

        normal_force = EA * strain
        shear_force = GA * shear_strain
        bending_moment = EI * curvature

        dvol = J * gw
        fact1 = dvol * af
        normal_force *= dvol
        shear_force *= dvol
        bending_moment *= dvol

        EAdv = EA * fact1
        GAdv = GA * fact1
        EIdv = EI * fact1

        B = np.zeros((3, 6), dtype=float)
        D = np.zeros((3, 3), dtype=float)

        B[0, 0] = (1.0 + dux) * dN_dx[0]
        B[0, 1] = duz * dN_dx[0]
        B[0, 2] = 0.0

        B[1, 0] = sbt * dN_dx[0]
        B[1, 1] = cbt * dN_dx[0]
        B[1, 2] = fact * N[0]

        B[2, 0] = dbt * cbt * dN_dx[0]
        B[2, 1] = -dbt * sbt * dN_dx[0]
        B[2, 2] = fact * dN_dx[0] - shear_strain * dbt * N[0]

        B[0, 3] = (1.0 + dux) * dN_dx[1]
        B[0, 4] = duz * dN_dx[1]
        B[0, 5] = 0.0

        B[1, 3] = sbt * dN_dx[1]
        B[1, 4] = cbt * dN_dx[1]
        B[1, 5] = fact * N[1]

        B[2, 3] = dbt * cbt * dN_dx[1]
        B[2, 4] = -dbt * sbt * dN_dx[1]
        B[2, 5] = fact * dN_dx[1] - shear_strain * dbt * N[1]

        D[0, 0] = EAdv
        D[1, 1] = GAdv
        D[2, 2] = EIdv

        res = np.array([normal_force, shear_force, bending_moment], dtype=float)

        Klocal += B.T @ D @ B
        Flocal -= B.T @ res

        fact1_geo = (shear_force * cbt - bending_moment * dbt * sbt) * af
        fact2_geo = (-shear_force * sbt - bending_moment * dbt * cbt) * af

        for ii in range(nlocal):
            ti = 3 * ii
            tip1 = ti + 1
            tip2 = ti + 2

            for jj in range(nlocal):
                tj = 3 * jj
                tjp1 = tj + 1
                tjp2 = tj + 2

                Klocal[ti, tj] += dN_dx[ii] * normal_force * dN_dx[jj] * af
                Klocal[tip1, tjp1] += dN_dx[ii] * normal_force * dN_dx[jj] * af

                fact3 = dN_dx[ii] * bending_moment * cbt * dN_dx[jj] * af
                fact4 = -dN_dx[ii] * bending_moment * sbt * dN_dx[jj] * af

                Klocal[ti, tjp2] += fact3 + dN_dx[ii] * fact1_geo * N[jj]
                Klocal[tip1, tjp2] += fact4 + dN_dx[ii] * fact2_geo * N[jj]
                Klocal[tip2, tj] += fact3 + N[ii] * fact1_geo * dN_dx[jj]
                Klocal[tip2, tjp1] += fact4 + N[ii] * fact2_geo * dN_dx[jj]

                Klocal[tip2, tjp2] += (
                    N[ii]
                    * (-shear_force * shear_strain - bending_moment * dbt * fact)
                    * N[jj]
                    - dN_dx[ii] * bending_moment * shear_strain * N[jj]
                    - N[ii] * bending_moment * shear_strain * dN_dx[jj]
                ) * af

    h = coords[node2, 0] - coords[node1, 0]
    Flocal[0] += 0.5 * h * body_force[0]
    Flocal[3] += 0.5 * h * body_force[0]
    Flocal[1] += 0.5 * h * body_force[1]
    Flocal[4] += 0.5 * h * body_force[1]

    Flocal = rot @ Flocal
    Klocal = rot @ Klocal @ rot.T

    return Klocal, Flocal
