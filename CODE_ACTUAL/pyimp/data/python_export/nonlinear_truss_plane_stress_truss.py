"""
FLagSHyP data from: nonlinear_truss_plane_stress_truss.dat
Title: one element truss/fixed arc length/17-8-2015
Element type: quad4
Nodes: 4, Elements: 1, Materials: 1
"""

import numpy as np

# ============================================================
# Job metadata
# ============================================================
TITLE = "one element truss/fixed arc length/17-8-2015"
ELEMENT_TYPE = "quad4"
N_NODES = 4
N_ELEMS = 1
N_DIMS = 2
N_NODES_ELEM = 4
N_DOFS = 8
N_MATS = 1

# ============================================================
# Node coordinates (n_dims x n_nodes)
# ============================================================
COORD = np.array([
    [0, 99, 98, -1],
    [0, 99, 100, 1],
])

# ============================================================
# Element connectivity (n_nodes_elem x n_elems), 1-indexed
# ============================================================
CONNECTIVITY = np.array([
    [1],
    [2],
    [3],
    [4],
])

# ============================================================
# DOFs per node
# ============================================================
DOF_NODES = np.array([
    [1, 3, 5, 7],
    [2, 4, 6, 8],
])

# ============================================================
# Boundary condition codes (0=free, 1=fix x, 2=fix y, 3=fix xy, 4=fix z, 7=all)
# ============================================================
BOUNDARY_CODES = np.array([3, 1, 0, 0])

# ============================================================
# Fixed DOF indices (1-indexed)
# ============================================================
FIXED_DOFS = np.array([1, 2, 3])

# ============================================================
# Free DOF indices (1-indexed)
# ============================================================
FREE_DOFS = np.array([4, 5, 6, 7, 8])

# ============================================================
# Prescribed displacements (n_dims x n_nodes)
# ============================================================
PRESCRIBED_DISP = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0])

# ============================================================
# Material number for each element (n_elems,)
# ============================================================
MAT_NUMBERS = np.array([1])

# ============================================================
# Material types per material (n_mats,)
# ============================================================
MAT_TYPES = np.array([8])

# ============================================================
# Material properties (max_props x n_mats)
# ============================================================
MAT_PROPS = np.array([
    [0],
    [0.33333],
    [0.7071],
    [0],
    [0],
    [0],
])

# ============================================================
# Gravity vector (n_dims,)
# ============================================================
GRAVITY = np.array([0.0, 0.0])

# ============================================================
# External point loads (n_dims x n_nodes)
# ============================================================
EXTERNAL_LOAD = np.array([0.0, 0.0, 0.0, -0.01, 0.0, 0.0, 0.0, 0.0])

# ============================================================
# Pressure load data
# ============================================================
N_PRESSURE_LOADS = 0
PRESSURE = np.array([0.0])
PRESSURE_ELEMENTS = np.array([0])

# ============================================================
# Solution control parameters
# ============================================================
NINCR = 200  # Number of load increments
XLMAX = 1000.0  # Maximum load parameter
DLAMB = 1.0  # Load increment
MITER = 20  # Maximum iterations
CNORM = 1e-06  # Convergence tolerance
SEARC = 0.0  # Line search parameter
ARCLN = -5.0  # Arc-length parameter
