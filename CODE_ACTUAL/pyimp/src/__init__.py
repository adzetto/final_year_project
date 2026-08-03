"""
FLagSHyp Python Implementation

A Python port of the FLagSHyp MATLAB finite element code for truss analysis
with arc-length Newton-Raphson solver.
"""

__version__ = "1.0.0"
__author__ = "FLagSHyp Python Port"

from .input_parser import parse_input_file, Problem
from .truss_element import truss_element_force_stiffness, PlasticState
from .arc_length_solver import ArcLengthSolver, OutputRecord

# .dat file parser for FLagSHyP input files
from .dat_parser import (
    parse_dat_file,
    parse_all_dat_files,
    export_to_numpy,
    summary,
    get_nodes,
    get_elements,
    get_fixed_nodes,
    FLagSHyPData,
    GeometryData,
    FEMData,
    BoundaryConditions,
    MaterialData,
    LoadData,
    ControlParameters,
)
