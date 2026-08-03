"""
Truss element force and stiffness computation for 3D truss elements.
Includes elastoplastic material model with Von Mises yield and linear hardening.
"""

import numpy as np
from dataclasses import dataclass
from typing import Tuple


@dataclass
class PlasticState:
    """Plastic state variables for a truss element."""

    ep: float = 0.0  # Plastic strain
    epbar: float = 0.0  # Equivalent plastic strain


def truss_element_force_stiffness(
    X_local: np.ndarray,  # Reference coordinates [3, 2]
    x_local: np.ndarray,  # Current coordinates [3, 2]
    E: float,  # Young's modulus
    nu: float,  # Poisson's ratio
    area: float,  # Cross-sectional area
    ty0: float,  # Initial yield stress
    H: float,  # Hardening modulus
    plast: PlasticState,
) -> Tuple[np.ndarray, np.ndarray, PlasticState, float]:
    """
    Compute the element internal force vector and tangent stiffness matrix
    for a 3D truss element with elastoplastic material.

    Uses logarithmic strain and Kirchhoff stress.

    Args:
        X_local: Reference nodal coordinates, shape (3, 2) for 2 nodes
        x_local: Current nodal coordinates, shape (3, 2)
        E: Young's modulus
        nu: Poisson's ratio
        area: Cross-sectional area
        ty0: Initial yield stress
        H: Hardening modulus
        plast: Current plastic state

    Returns:
        T_internal: Element internal force vector (6,)
        K_internal: Element stiffness matrix (6, 6)
        plast_new: Updated plastic state
        cauchy_stress: Cauchy stress for output
    """
    # Extract plastic variables
    ep = plast.ep
    epbar = plast.epbar

    # Reference length
    dX = X_local[:, 1] - X_local[:, 0]
    L = np.linalg.norm(dX)

    # Current length and direction
    dx = x_local[:, 1] - x_local[:, 0]
    l = np.linalg.norm(dx)
    n = dx / l  # Current unit direction vector

    # Reference volume
    V = area * L

    # Stretch ratio and logarithmic strain
    lam = l / L  # lambda = stretch
    epsilon = np.log(lam)

    # =========================================================================
    # Return mapping algorithm for trusses (Von Mises with linear hardening)
    # =========================================================================

    # Trial stage
    epsilon_trial = epsilon - ep
    tau_trial = E * epsilon_trial

    # Check yield criterion: f = |tau_trial| - (ty0 + H*epbar)
    f = np.abs(tau_trial) - (ty0 + H * epbar)

    # Return mapping
    if f > 0:
        # Plastic step
        Dgamma = f / (E + H)  # Plastic multiplier increment
        E_comp = E * H / (E + H)  # Algorithmic tangent modulus
    else:
        # Elastic step
        Dgamma = 0.0
        E_comp = E

    # Update plastic strain
    Dep = Dgamma * np.sign(tau_trial)
    tau = tau_trial - E * Dep  # Kirchhoff stress
    ep_new = ep + Dep
    epbar_new = epbar + Dgamma

    # =========================================================================
    # Computation of internal force vector
    # =========================================================================
    T = tau * V / l  # Axial force
    Tb = T * n  # Force vector at node 2
    T_internal = np.concatenate([-Tb, Tb])  # 6-DOF internal force vector

    # =========================================================================
    # Computation of stiffness matrix
    # =========================================================================
    # K = material stiffness + geometric stiffness
    k = (V / l**2) * (E_comp - 2 * tau)  # Material coefficient
    I3 = np.eye(3)

    # Stiffness submatrix
    Kbb = k * np.outer(n, n) + (T / l) * I3

    # Full 6x6 element stiffness matrix
    K_internal = np.block([[Kbb, -Kbb], [-Kbb, Kbb]])

    # Create updated plastic state
    plast_new = PlasticState(ep=ep_new, epbar=epbar_new)

    # Cauchy stress for output (tau/J where J = lambda^(1-2*nu))
    J = lam ** (1 - 2 * nu)
    cauchy_stress = tau / J

    return T_internal, K_internal, plast_new, cauchy_stress


def assemble_global_system(
    elements,
    materials,
    X0: np.ndarray,  # Reference coordinates (3, n_nodes)
    x: np.ndarray,  # Current coordinates (3, n_nodes)
    plastic_states: list,
    dof_nodes: np.ndarray,
) -> Tuple[np.ndarray, np.ndarray, list, list]:
    """
    Assemble global internal force vector and stiffness matrix.

    Args:
        elements: List of Element objects
        materials: Dict mapping material_id to Material
        X0: Reference coordinates, shape (3, n_nodes)
        x: Current coordinates, shape (3, n_nodes)
        plastic_states: List of PlasticState for each element
        dof_nodes: DOF numbering array, shape (3, n_nodes)

    Returns:
        T_int: Global internal force vector
        K_global: Global stiffness matrix (sparse-friendly COO format data)
        updated_plastic_states: Updated plastic states
        cauchy_stresses: Cauchy stress for each element
    """
    n_nodes = X0.shape[1]
    n_dofs = n_nodes * 3

    # Initialize global vectors
    T_int = np.zeros(n_dofs)

    # COO format for sparse matrix
    row_indices = []
    col_indices = []
    data = []

    updated_plastic_states = []
    cauchy_stresses = []

    for i, elem in enumerate(elements):
        # Get material properties
        mat = materials[elem.material_id]

        # Get element node indices (0-indexed)
        node_ids = [n - 1 for n in elem.nodes]  # Convert to 0-indexed

        # Get coordinates
        X_local = X0[:, node_ids]  # Shape (3, 2)
        x_local = x[:, node_ids]  # Shape (3, 2)

        # Get element DOFs
        elem_dofs = dof_nodes[:, node_ids].flatten(
            order="F"
        )  # Column-major for [node1_dofs, node2_dofs]

        # Compute element force and stiffness
        T_elem, K_elem, plast_new, cauchy = truss_element_force_stiffness(
            X_local,
            x_local,
            E=mat.E,
            nu=mat.nu,
            area=mat.area,
            ty0=mat.ty0,
            H=mat.H,
            plast=plastic_states[i],
        )

        # Assemble internal force
        T_int[elem_dofs] += T_elem

        # Store stiffness in COO format
        for ii in range(6):
            for jj in range(6):
                row_indices.append(elem_dofs[ii])
                col_indices.append(elem_dofs[jj])
                data.append(K_elem[ii, jj])

        updated_plastic_states.append(plast_new)
        cauchy_stresses.append(cauchy)

    return (
        T_int,
        (row_indices, col_indices, data, n_dofs),
        updated_plastic_states,
        cauchy_stresses,
    )


def build_sparse_matrix(coo_data):
    """
    Build sparse matrix from COO format data.

    Args:
        coo_data: Tuple of (row_indices, col_indices, data, n_dofs)

    Returns:
        Sparse CSR matrix
    """
    from scipy.sparse import coo_matrix

    row_indices, col_indices, data, n_dofs = coo_data
    K = coo_matrix((data, (row_indices, col_indices)), shape=(n_dofs, n_dofs))
    return K.tocsr()
