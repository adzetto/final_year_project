"""
FLagSHyp Python Implementation
A nonlinear finite element solver with arc-length method.
"""

from .src.input_parser import (
    parse_input_file,
    get_fixed_and_free_dofs,
    build_dof_nodes,
    build_nominal_load_vector,
)
from .src.arc_length_solver import ArcLengthSolver
from .src.truss_element import truss_element_force_stiffness, assemble_global_system

__version__ = "1.0.0"
__all__ = [
    "parse_input_file",
    "get_fixed_and_free_dofs",
    "build_dof_nodes",
    "build_nominal_load_vector",
    "ArcLengthSolver",
    "truss_element_force_stiffness",
    "assemble_global_system",
]
