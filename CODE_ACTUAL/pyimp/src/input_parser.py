"""
Input file parser for FLagSHyp truss analysis.
Reads the .dat input file format.
"""

import numpy as np
from dataclasses import dataclass, field
from typing import List, Tuple


@dataclass
class Node:
    """Node data structure."""

    id: int
    boundary_code: int  # 0-7 encoding fixed DOFs (binary: [z,y,x])
    coords: np.ndarray  # [x, y, z]


@dataclass
class Element:
    """Element data structure."""

    id: int
    material_id: int
    nodes: List[int]  # Node IDs (1-indexed from input)


@dataclass
class Material:
    """Material properties for truss elements."""

    id: int
    mat_type: int  # Material type (2 = truss elastic/plastic)
    density: float
    E: float  # Young's modulus
    nu: float  # Poisson's ratio
    area: float  # Cross-sectional area
    ty0: float  # Initial yield stress
    H: float  # Hardening modulus


@dataclass
class PointLoad:
    """Point load data."""

    node_id: int
    force: np.ndarray  # [fx, fy, fz]


@dataclass
class ControlParams:
    """Solution control parameters."""

    nincr: int  # Max number of increments
    xlmax: float  # Max load factor
    dlamb: float  # Initial load increment
    miter: int  # Max iterations per increment
    cnorm: float  # Convergence tolerance
    searc: float  # Line search parameter
    arcln: float  # Arc length radius (0 = standard NR)
    incout: int  # Output frequency
    itarget: int  # Target iterations for arc length
    nwant: int  # Node for single-DOF output
    iwant: int  # DOF for single-DOF output (1=x, 2=y, 3=z)


@dataclass
class Problem:
    """Complete problem definition."""

    title: str
    element_type: str
    nodes: List[Node]
    elements: List[Element]
    materials: List[Material]
    point_loads: List[PointLoad]
    gravity: np.ndarray
    control: ControlParams
    n_prescribed_displacements: int = 0
    n_pressure_loads: int = 0


def parse_input_file(filename: str) -> Problem:
    """
    Parse a FLagSHyp .dat input file.

    Args:
        filename: Path to the input file

    Returns:
        Problem data structure containing all input data
    """
    with open(filename, "r") as f:
        lines = [line.strip() for line in f.readlines() if line.strip()]

    idx = 0

    # Line 1: Title
    title = lines[idx]
    idx += 1

    # Line 2: Element type
    element_type = lines[idx]
    idx += 1

    # Line 3: Number of nodes
    n_nodes = int(lines[idx])
    idx += 1

    # Parse nodes
    nodes = []
    for _ in range(n_nodes):
        parts = lines[idx].split()
        node_id = int(parts[0])
        boundary_code = int(parts[1])
        coords = np.array([float(parts[2]), float(parts[3]), float(parts[4])])
        nodes.append(Node(node_id, boundary_code, coords))
        idx += 1

    # Number of elements
    n_elements = int(lines[idx])
    idx += 1

    # Parse elements
    elements = []
    for _ in range(n_elements):
        parts = lines[idx].split()
        elem_id = int(parts[0])
        mat_id = int(parts[1])
        elem_nodes = [int(parts[2]), int(parts[3])]
        elements.append(Element(elem_id, mat_id, elem_nodes))
        idx += 1

    # Number of materials
    n_materials = int(lines[idx])
    idx += 1

    # Parse materials
    materials = []
    for _ in range(n_materials):
        # Material ID and type
        parts = lines[idx].split()
        mat_id = int(parts[0])
        mat_type = int(parts[1])
        idx += 1

        # Material properties
        props = lines[idx].split()
        density = float(props[0])
        E = float(props[1])
        nu = float(props[2])
        area = float(props[3])
        ty0 = float(props[4])
        H = float(props[5])
        materials.append(Material(mat_id, mat_type, density, E, nu, area, ty0, H))
        idx += 1

    # Load section header: n_point_loads n_prescribed_displacements n_pressure_loads gx gy gz
    parts = lines[idx].split()
    n_point_loads = int(parts[0])
    n_prescribed_displacements = int(parts[1])
    n_pressure_loads = int(parts[2])
    gravity = np.array([float(parts[3]), float(parts[4]), float(parts[5])])
    idx += 1

    # Parse point loads
    point_loads = []
    for _ in range(n_point_loads):
        parts = lines[idx].split()
        node_id = int(parts[0])
        force = np.array([float(parts[1]), float(parts[2]), float(parts[3])])
        point_loads.append(PointLoad(node_id, force))
        idx += 1

    # Control parameters
    parts = lines[idx].split()
    control = ControlParams(
        nincr=int(parts[0]),
        xlmax=float(parts[1]),
        dlamb=float(parts[2]),
        miter=int(parts[3]),
        cnorm=float(parts[4]),
        searc=float(parts[5]),
        arcln=float(parts[6]),
        incout=int(parts[7]),
        itarget=int(parts[8]),
        nwant=int(parts[9]),
        iwant=int(parts[10]),
    )

    return Problem(
        title=title,
        element_type=element_type,
        nodes=nodes,
        elements=elements,
        materials=materials,
        point_loads=point_loads,
        gravity=gravity,
        control=control,
        n_prescribed_displacements=n_prescribed_displacements,
        n_pressure_loads=n_pressure_loads,
    )


def get_fixed_and_free_dofs(
    nodes: List[Node], ndim: int = 3
) -> Tuple[np.ndarray, np.ndarray]:
    """
    Determine fixed and free DOFs from boundary codes.

    Boundary code is a binary encoding:
    - bit 0 (value 1): x-direction fixed
    - bit 1 (value 2): y-direction fixed
    - bit 2 (value 4): z-direction fixed

    Args:
        nodes: List of nodes
        ndim: Number of dimensions (3 for 3D)

    Returns:
        Tuple of (fixed_dofs, free_dofs) as 0-indexed arrays
    """
    fixed_dofs = []
    free_dofs = []

    for node in nodes:
        base_dof = (node.id - 1) * ndim  # 0-indexed DOF for this node
        code = node.boundary_code

        # Check each direction
        if code & 1:  # x fixed
            fixed_dofs.append(base_dof)
        else:
            free_dofs.append(base_dof)

        if code & 2:  # y fixed
            fixed_dofs.append(base_dof + 1)
        else:
            free_dofs.append(base_dof + 1)

        if code & 4:  # z fixed
            fixed_dofs.append(base_dof + 2)
        else:
            free_dofs.append(base_dof + 2)

    return np.array(fixed_dofs, dtype=int), np.array(free_dofs, dtype=int)


def build_dof_nodes(n_nodes: int, ndim: int = 3) -> np.ndarray:
    """
    Build DOF numbering matrix.

    Args:
        n_nodes: Number of nodes
        ndim: Number of dimensions

    Returns:
        DOF numbering array of shape (ndim, n_nodes), 0-indexed
    """
    dof_nodes = np.zeros((ndim, n_nodes), dtype=int)
    for i in range(n_nodes):
        for j in range(ndim):
            dof_nodes[j, i] = i * ndim + j
    return dof_nodes


def build_nominal_load_vector(problem: Problem) -> np.ndarray:
    """
    Build the nominal (reference) external load vector.

    Args:
        problem: Problem data structure

    Returns:
        Nominal load vector
    """
    n_dofs = len(problem.nodes) * 3
    load_vector = np.zeros(n_dofs)

    for pl in problem.point_loads:
        base_dof = (pl.node_id - 1) * 3  # 0-indexed
        load_vector[base_dof : base_dof + 3] = pl.force

    return load_vector
