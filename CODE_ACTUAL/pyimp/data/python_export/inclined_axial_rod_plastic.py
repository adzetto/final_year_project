"""
FLagSHyP data from: inclined_axial_rod_plastic.dat
Title: one truss element test 6 Aug 2006
Element type: truss2
Nodes: 2, Elements: 1, Materials: 1
"""

import numpy as np

# ============================================================
# Job metadata
# ============================================================
TITLE = "one truss element test 6 Aug 2006"
ELEMENT_TYPE = "truss2"
N_NODES = 2
N_ELEMS = 1
N_DIMS = 3
N_NODES_ELEM = 2
N_DOFS = 6
N_MATS = 1

# ============================================================
# Node coordinates (n_dims x n_nodes)
# ============================================================
COORD = np.array([
    [0, 100],
    [0, 100],
    [0, 0],
])

# ============================================================
# Element connectivity (n_nodes_elem x n_elems), 1-indexed
# ============================================================
CONNECTIVITY = np.array([
    [1],
    [2],
])

# ============================================================
# DOFs per node
# ============================================================
DOF_NODES = np.array([
    [1, 4],
    [2, 5],
    [3, 6],
])

# ============================================================
# Boundary condition codes (0=free, 1=fix x, 2=fix y, 3=fix xy, 4=fix z, 7=all)
# ============================================================
BOUNDARY_CODES = np.array([7, 5])

# ============================================================
# Fixed DOF indices (1-indexed)
# ============================================================
FIXED_DOFS = np.array([1, 2, 3, 4, 6])

# ============================================================
# Free DOF indices (1-indexed)
# ============================================================
FREE_DOFS = np.array([5])

# ============================================================
# Prescribed displacements (n_dims x n_nodes)
# ============================================================
PRESCRIBED_DISP = np.array([0.0, 0.0, 0.0, 0.0, 0.0, 0.0])

# ============================================================
# Material number for each element (n_elems,)
# ============================================================
MAT_NUMBERS = np.array([1])

# ============================================================
# Material types per material (n_mats,)
# ============================================================
MAT_TYPES = np.array([2])

# ============================================================
# Material properties (max_props x n_mats)
# ============================================================
MAT_PROPS = np.array([
    [0],
    [210000],
    [0.3],
    [1],
    [25000],
    [1],
])

# ============================================================
# Gravity vector (n_dims,)
# ============================================================
GRAVITY = np.array([0.0, 0.0, 0.0])

# ============================================================
# External point loads (n_dims x n_nodes)
# ============================================================
EXTERNAL_LOAD = np.array([0.0, 0.0, 0.0, 0.0, -1.0, 0.0])

# ============================================================
# Pressure load data
# ============================================================
N_PRESSURE_LOADS = 0
PRESSURE = np.array([0.0])
PRESSURE_ELEMENTS = np.array([0])

# ============================================================
# Solution control parameters
# ============================================================
NINCR = 600  # Number of load increments
XLMAX = 40000.0  # Maximum load parameter
DLAMB = 0.01  # Load increment
MITER = 10  # Maximum iterations
CNORM = 1e-06  # Convergence tolerance
SEARC = 0.0  # Line search parameter
ARCLN = -0.5  # Arc-length parameter
