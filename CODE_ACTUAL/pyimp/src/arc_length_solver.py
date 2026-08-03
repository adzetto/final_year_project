"""
Arc Length Newton-Raphson solver for nonlinear structural analysis.
Implements Crisfield's arc-length method with adaptive radius control.
"""

import numpy as np
from scipy.sparse.linalg import spsolve
from dataclasses import dataclass
from typing import Tuple, Optional, List, Callable
import sys


@dataclass
class ArcLengthState:
    """State variables for arc-length method."""

    arcln: float  # Current arc length radius
    xincr: np.ndarray  # Accumulated incremental displacement
    iterold: int = 5  # Previous iteration count
    afail: bool = False  # Failure flag
    farcl: bool = False  # Fixed arc length flag


@dataclass
class SolverState:
    """Overall solver state."""

    xlamb: float = 0.0  # Current load factor
    dlamb: float = 0.0  # Current load increment
    incrm: int = 0  # Increment counter
    niter: int = 0  # Iteration counter


@dataclass
class OutputRecord:
    """Record for single node output history."""

    increment: int
    displacement: float
    force: float
    load_factor: float
    arc_length: float


def linear_solver(
    K, rhs: np.ndarray, fixed_dofs: np.ndarray, free_dofs: np.ndarray
) -> np.ndarray:
    """
    Solve the linear system K * u = rhs with boundary conditions.

    Args:
        K: Stiffness matrix (sparse)
        rhs: Right-hand side vector
        fixed_dofs: Array of fixed DOF indices
        free_dofs: Array of free DOF indices

    Returns:
        Solution vector (full size, zeros at fixed DOFs)
    """
    n_dofs = rhs.shape[0]
    u = np.zeros(n_dofs)

    # Extract submatrices for free DOFs
    K_ff = K[np.ix_(free_dofs, free_dofs)]
    rhs_f = rhs[free_dofs]

    # Solve reduced system
    u_f = spsolve(K_ff, rhs_f)
    u[free_dofs] = u_f

    return u


def arclen_update(
    state: SolverState, arc_state: ArcLengthState, displ: np.ndarray, dispf: np.ndarray
) -> Tuple[np.ndarray, SolverState, ArcLengthState]:
    """
    Implement the arc-length constraint to obtain the load factor.

    Args:
        state: Current solver state
        arc_state: Arc-length state variables
        displ: Iterative displacement from residual
        dispf: Displacement for nominal load

    Returns:
        Updated displacement, solver state, and arc-length state
    """
    arc_state.afail = False

    # Compute dot products
    ufuf = np.dot(dispf, dispf)
    urur = np.dot(displ, displ)
    ufur = np.dot(dispf, displ)
    ufdx = np.dot(dispf, arc_state.xincr)

    if state.niter == 1:
        # First iteration: reset accumulated displacement
        urdx = 0.0
        dxdx = 0.0
        arc_state.xincr = np.zeros_like(displ)
        # Patch: don't include K^(-1)*residual in first iteration
        displ = np.zeros_like(displ)
    else:
        urdx = np.dot(displ, arc_state.xincr)
        dxdx = np.dot(arc_state.xincr, arc_state.xincr)

    # Set up arcln for first increment, first iteration
    if not arc_state.farcl and state.incrm * state.niter == 1:
        arc_state.arcln = np.sqrt(urur) if urur > 0 else arc_state.arcln

    # Finding gamma (load factor increment)
    if state.niter == 1:
        # First iteration: use simple formula
        gamma = np.abs(arc_state.arcln) / np.sqrt(ufuf) if ufuf > 0 else 0.0
        if ufdx != 0:
            gamma = gamma * np.sign(ufdx)
    else:
        # Subsequent iterations: solve quadratic equation
        a1 = ufuf
        a2 = 2 * (ufdx + ufur)
        a3 = dxdx + 2 * urdx + urur - arc_state.arcln**2

        discr = a2**2 - 4 * a1 * a3

        if discr < 0:
            arc_state.afail = True
            return displ, state, arc_state

        discr = np.sqrt(discr)
        if a2 < 0:
            discr = -discr

        discr_term = -(a2 + discr) / 2

        if np.abs(discr_term) < 1e-14:
            arc_state.afail = True
            return displ, state, arc_state

        gamm1 = discr_term / a1 if np.abs(a1) > 1e-14 else 0.0
        gamm2 = a3 / discr_term if np.abs(discr_term) > 1e-14 else 0.0

        # Determine which solution is better using Crisfield's cosine check
        cos1 = urdx + gamm1 * ufdx
        cos2 = urdx + gamm2 * ufdx

        gamma = gamm2 if cos2 > cos1 else gamm1

    # Update displacements and accumulated displacements
    displ = displ + gamma * dispf
    arc_state.xincr = arc_state.xincr + displ

    # Update load factors
    state.dlamb = state.dlamb + gamma
    state.xlamb = state.xlamb + gamma

    # Check for NaN
    if np.isnan(state.xlamb):
        arc_state.afail = True

    return displ, state, arc_state


def check_residual_norm(
    residual: np.ndarray, external_load: np.ndarray, free_dofs: np.ndarray
) -> float:
    """
    Compute the residual norm for convergence check.

    Args:
        residual: Global residual vector
        external_load: External load vector
        free_dofs: Free DOF indices

    Returns:
        Normalized residual norm
    """
    # Residual at free DOFs
    res_free = residual[free_dofs]
    load_free = external_load[free_dofs]

    res_norm = np.linalg.norm(res_free)
    load_norm = np.linalg.norm(load_free)

    if load_norm > 1e-14:
        return res_norm / load_norm
    else:
        return res_norm


class ArcLengthSolver:
    """
    Arc-Length Newton-Raphson solver for nonlinear truss analysis.
    """

    def __init__(
        self,
        X0: np.ndarray,
        elements,
        materials: dict,
        dof_nodes: np.ndarray,
        fixed_dofs: np.ndarray,
        free_dofs: np.ndarray,
        nominal_load: np.ndarray,
        control,
        output_node: int = None,
        output_dof: int = None,
    ):
        """
        Initialize the solver.

        Args:
            X0: Reference coordinates (3, n_nodes)
            elements: List of elements
            materials: Material dictionary
            dof_nodes: DOF numbering
            fixed_dofs: Fixed DOF indices
            free_dofs: Free DOF indices
            nominal_load: Nominal external load vector
            control: Control parameters
            output_node: Node index for output (1-indexed)
            output_dof: DOF for output (1=x, 2=y, 3=z)
        """
        self.X0 = X0.copy()
        self.x = X0.copy()  # Current coordinates
        self.elements = elements
        self.materials = materials
        self.dof_nodes = dof_nodes
        self.fixed_dofs = fixed_dofs
        self.free_dofs = free_dofs
        self.nominal_load = nominal_load.copy()
        self.control = control

        # Output tracking
        self.output_node = output_node
        self.output_dof = output_dof
        if output_node is not None and output_dof is not None:
            self.output_global_dof = (output_node - 1) * 3 + (output_dof - 1)
        else:
            self.output_global_dof = None

        # Initialize plastic states for all elements
        from .truss_element import PlasticState

        self.plastic_states = [PlasticState() for _ in elements]

        # Initialize state
        self.state = SolverState(xlamb=0.0, dlamb=control.dlamb, incrm=0, niter=0)

        n_dofs = X0.shape[1] * 3
        self.arc_state = ArcLengthState(
            arcln=control.arcln,
            xincr=np.zeros(n_dofs),
            iterold=control.itarget,
            afail=False,
            farcl=(control.arcln != 0),  # Fixed arc length if specified
        )

        # Output history
        self.output_history: List[OutputRecord] = []

    def solve(self, verbose: bool = True, max_retries: int = 10) -> List[OutputRecord]:
        """
        Run the arc-length Newton-Raphson algorithm.

        Args:
            verbose: Print progress information
            max_retries: Maximum number of retries per increment

        Returns:
            Output history records
        """
        from .truss_element import (
            assemble_global_system,
            build_sparse_matrix,
            PlasticState,
        )
        import copy

        control = self.control
        state = self.state
        arc_state = self.arc_state

        n_dofs = self.X0.shape[1] * 3
        external_load = np.zeros(n_dofs)
        T_int = np.zeros(n_dofs)

        arcln_orig = arc_state.arcln
        retry_count = 0

        # Main increment loop
        while state.xlamb < control.xlmax and state.incrm < control.nincr:
            # Save checkpoint before increment
            x_checkpoint = self.x.copy()
            plastic_checkpoint = [
                PlasticState(ep=p.ep, epbar=p.epbar) for p in self.plastic_states
            ]
            xlamb_checkpoint = state.xlamb
            dlamb_checkpoint = state.dlamb
            xincr_checkpoint = arc_state.xincr.copy()

            state.incrm += 1

            # Adjust arc length based on previous iteration count (adaptive)
            if retry_count == 0 and not arc_state.farcl:
                if arc_state.iterold > 0:
                    arc_state.arcln = (
                        arc_state.arcln * (control.itarget / arc_state.iterold) ** 0.7
                    )

            arcln_current = arc_state.arcln

            # Update external load
            external_load = state.xlamb * self.nominal_load

            # Assemble global system
            T_int, K_coo, temp_plastic, _ = assemble_global_system(
                self.elements,
                self.materials,
                self.X0,
                self.x,
                self.plastic_states,
                self.dof_nodes,
            )
            K = build_sparse_matrix(K_coo)

            # Compute residual
            residual = T_int - external_load

            # Newton-Raphson iteration
            state.niter = 0
            rnorm = 2 * control.cnorm
            converged = False

            while rnorm > control.cnorm and state.niter < control.miter:
                state.niter += 1

                # Solve for iterative displacement
                displ = linear_solver(K, -residual, self.fixed_dofs, self.free_dofs)

                # Solve for displacement due to nominal load
                dispf = linear_solver(
                    K, self.nominal_load, self.fixed_dofs, self.free_dofs
                )

                # Arc-length update
                displ, state, arc_state = arclen_update(state, arc_state, displ, dispf)

                if arc_state.afail:
                    break

                # Update coordinates
                self.x = self.x + displ.reshape(3, -1, order="F")

                # Update external load
                external_load = state.xlamb * self.nominal_load

                # Reassemble with updated geometry
                T_int, K_coo, updated_plastic, _ = assemble_global_system(
                    self.elements,
                    self.materials,
                    self.X0,
                    self.x,
                    self.plastic_states,
                    self.dof_nodes,
                )
                K = build_sparse_matrix(K_coo)

                # Update residual
                residual = T_int - external_load

                # Check convergence
                rnorm = check_residual_norm(residual, external_load, self.free_dofs)

                # Break if residual becomes unrealistic
                if np.abs(rnorm) > 1e7 or np.isnan(rnorm):
                    arc_state.afail = True
                    break

                arc_state.iterold = state.niter

            # Check convergence
            if (
                state.niter < control.miter
                and not arc_state.afail
                and rnorm <= control.cnorm
            ):
                converged = True

            if not converged:
                if verbose:
                    print(
                        f"Increment {state.incrm}: NOT CONVERGED (iter={state.niter}, rnorm={rnorm:.2e}, arcln={arc_state.arcln:.4f})"
                    )

                retry_count += 1

                if retry_count > max_retries:
                    if verbose:
                        print(
                            f"Max retries ({max_retries}) reached at increment {state.incrm}. Stopping."
                        )
                    break

                # Restore checkpoint
                self.x = x_checkpoint
                self.plastic_states = plastic_checkpoint
                state.xlamb = xlamb_checkpoint
                state.dlamb = dlamb_checkpoint
                arc_state.xincr = xincr_checkpoint
                arc_state.afail = False

                # Reduce arc length and retry
                arc_state.arcln = arcln_current / 2
                state.incrm -= 1
                continue

            # Convergence achieved
            retry_count = 0  # Reset retry counter
            self.plastic_states = updated_plastic

            # Record output
            if self.output_global_dof is not None:
                coord_val = self.x.flatten(order="F")[self.output_global_dof]
                force_val = external_load[self.output_global_dof]

                record = OutputRecord(
                    increment=state.incrm,
                    displacement=coord_val,  # Current y-coordinate (matching MATLAB output)
                    force=force_val,
                    load_factor=state.xlamb,
                    arc_length=arc_state.arcln,
                )
                self.output_history.append(record)

            if verbose:
                print(
                    f"Increment {state.incrm:3d}: lambda={state.xlamb:10.4f}, "
                    f"iter={state.niter:2d}, rnorm={rnorm:.2e}, arcln={arc_state.arcln:.4f}"
                )

        if verbose:
            print(f"\nSolution completed. Final load factor: {state.xlamb:.4f}")

        return self.output_history

    def get_output_array(self) -> np.ndarray:
        """
        Get output history as numpy array.

        Returns:
            Array of shape (n_increments, 5) with columns:
            [increment, displacement, force, load_factor, arc_length]
        """
        if not self.output_history:
            return np.array([])

        data = np.array(
            [
                [r.increment, r.displacement, r.force, r.load_factor, r.arc_length]
                for r in self.output_history
            ]
        )
        return data

    def write_output_file(self, filename: str):
        """
        Write output in FLAGOUT format.

        Args:
            filename: Output file path
        """
        with open(filename, "w") as f:
            for r in self.output_history:
                f.write(
                    f"{r.increment:1.4E}  {r.displacement:1.4E} {r.force:1.4E}  "
                    f"{r.load_factor:1.4E}  {r.arc_length:1.4E}\n"
                )
