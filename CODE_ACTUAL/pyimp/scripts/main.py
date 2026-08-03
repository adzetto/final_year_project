#!/usr/bin/env python3
"""
FLagSHyp Python Implementation - Truss Element Solver with Arc Length Analysis

This is a Python port of the FLagSHyp MATLAB code focusing on:
- 3D truss elements (truss2)
- Elastoplastic material with Von Mises yield and linear hardening
- Arc-length Newton-Raphson nonlinear solver

Usage:
    python main.py <input_file.dat> [--verbose]
"""
import sys
import os
import numpy as np

# Add parent directory to path for imports
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.input_parser import (
    parse_input_file,
    get_fixed_and_free_dofs,
    build_dof_nodes,
    build_nominal_load_vector,
)
from src.arc_length_solver import ArcLengthSolver


def run_analysis(input_file: str, verbose: bool = True):
    """
    Run truss analysis with arc-length method.

    Args:
        input_file: Path to input .dat file
        verbose: Print progress information

    Returns:
        Solver instance with results
    """
    if verbose:
        print("=" * 70)
        print("FLagSHyp Python - Truss Element Solver with Arc Length Analysis")
        print("=" * 70)

    # Parse input file
    if verbose:
        print(f"\nReading input file: {input_file}")

    problem = parse_input_file(input_file)

    if verbose:
        print(f"  Title: {problem.title}")
        print(f"  Element type: {problem.element_type}")
        print(f"  Nodes: {len(problem.nodes)}")
        print(f"  Elements: {len(problem.elements)}")
        print(f"  Materials: {len(problem.materials)}")
        print(f"  Point loads: {len(problem.point_loads)}")

    # Validate element type
    if problem.element_type != "truss2":
        raise ValueError(
            f"Only 'truss2' elements are supported, got '{problem.element_type}'"
        )

    # Build coordinate array (3 x n_nodes)
    n_nodes = len(problem.nodes)
    X0 = np.zeros((3, n_nodes))
    for node in problem.nodes:
        X0[:, node.id - 1] = node.coords

    # Build DOF numbering
    dof_nodes = build_dof_nodes(n_nodes, ndim=3)

    # Get fixed and free DOFs
    fixed_dofs, free_dofs = get_fixed_and_free_dofs(problem.nodes, ndim=3)

    if verbose:
        print(f"  Total DOFs: {n_nodes * 3}")
        print(f"  Fixed DOFs: {len(fixed_dofs)}")
        print(f"  Free DOFs: {len(free_dofs)}")

    # Build material dictionary
    materials = {mat.id: mat for mat in problem.materials}

    # Build nominal load vector
    nominal_load = build_nominal_load_vector(problem)

    if verbose:
        load_mag = np.linalg.norm(nominal_load)
        print(f"  Nominal load magnitude: {load_mag:.2f}")

    # Control parameters
    ctrl = problem.control
    if verbose:
        print(f"\nControl parameters:")
        print(f"  Max increments: {ctrl.nincr}")
        print(f"  Max load factor: {ctrl.xlmax}")
        print(f"  Initial load increment: {ctrl.dlamb}")
        print(f"  Max iterations: {ctrl.miter}")
        print(f"  Convergence tolerance: {ctrl.cnorm}")
        print(f"  Arc length radius: {ctrl.arcln}")
        print(f"  Target iterations: {ctrl.itarget}")
        print(f"  Output node: {ctrl.nwant}, DOF: {ctrl.iwant}")

    # Create solver
    solver = ArcLengthSolver(
        X0=X0,
        elements=problem.elements,
        materials=materials,
        dof_nodes=dof_nodes,
        fixed_dofs=fixed_dofs,
        free_dofs=free_dofs,
        nominal_load=nominal_load,
        control=ctrl,
        output_node=ctrl.nwant,
        output_dof=ctrl.iwant,
    )

    if verbose:
        print("\n" + "-" * 70)
        print("Starting Arc-Length Newton-Raphson Analysis")
        print("-" * 70)

    # Run analysis
    history = solver.solve(verbose=verbose)

    return solver, problem


def compare_with_matlab(solver, matlab_output_file: str, verbose: bool = True):
    """
    Compare Python results with MATLAB output.

    Args:
        solver: Solver instance with results
        matlab_output_file: Path to MATLAB output file
        verbose: Print comparison details
    """
    # Read MATLAB output
    matlab_data = []
    with open(matlab_output_file, "r") as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 5:
                matlab_data.append([float(p) for p in parts])

    matlab_data = np.array(matlab_data)

    # Get Python output
    python_data = solver.get_output_array()

    if verbose:
        print("\n" + "=" * 70)
        print("Comparison with MATLAB Results")
        print("=" * 70)
        print(f"MATLAB increments: {len(matlab_data)}")
        print(f"Python increments: {len(python_data)}")

    # Compare common increments
    n_compare = min(len(matlab_data), len(python_data))

    if n_compare == 0:
        print("No data to compare!")
        return

    # Compute differences
    disp_diff = []
    force_diff = []
    lambda_diff = []

    for i in range(n_compare):
        m = matlab_data[i]
        p = python_data[i]

        disp_diff.append(abs(m[1] - p[1]))
        force_diff.append(abs(m[2] - p[2]))
        lambda_diff.append(abs(m[3] - p[3]))

    disp_diff = np.array(disp_diff)
    force_diff = np.array(force_diff)
    lambda_diff = np.array(lambda_diff)

    if verbose:
        print(f"\nFirst {min(10, n_compare)} increments comparison:")
        print(f"{'Inc':>4} {'MATLAB disp':>12} {'Python disp':>12} {'Diff':>10}")
        print("-" * 42)
        for i in range(min(10, n_compare)):
            m = matlab_data[i]
            p = python_data[i]
            print(f"{int(m[0]):4d} {m[1]:12.4f} {p[1]:12.4f} {disp_diff[i]:10.2e}")

        print(f"\nStatistics over {n_compare} increments:")
        print(
            f"  Displacement: max diff = {disp_diff.max():.2e}, mean = {disp_diff.mean():.2e}"
        )
        print(
            f"  Force:        max diff = {force_diff.max():.2e}, mean = {force_diff.mean():.2e}"
        )
        print(
            f"  Load factor:  max diff = {lambda_diff.max():.2e}, mean = {lambda_diff.mean():.2e}"
        )

        # Check relative errors
        rel_disp = disp_diff / (np.abs(matlab_data[:n_compare, 1]) + 1e-10)
        rel_force = force_diff / (np.abs(matlab_data[:n_compare, 2]) + 1e-10)
        rel_lambda = lambda_diff / (np.abs(matlab_data[:n_compare, 3]) + 1e-10)

        print(f"\nRelative errors:")
        print(
            f"  Displacement: max = {rel_disp.max():.2e}, mean = {rel_disp.mean():.2e}"
        )
        print(
            f"  Force:        max = {rel_force.max():.2e}, mean = {rel_force.mean():.2e}"
        )
        print(
            f"  Load factor:  max = {rel_lambda.max():.2e}, mean = {rel_lambda.mean():.2e}"
        )

    return {
        "displacement_diff": disp_diff,
        "force_diff": force_diff,
        "lambda_diff": lambda_diff,
        "n_compared": n_compare,
    }


def main():
    """Main entry point."""
    if len(sys.argv) < 2:
        print(
            "Usage: python main.py <input_file.dat> [--verbose] [--compare <matlab_output.txt>]"
        )
        sys.exit(1)

    input_file = sys.argv[1]
    verbose = "--verbose" in sys.argv or "-v" in sys.argv

    # Check for comparison mode
    compare_file = None
    if "--compare" in sys.argv:
        idx = sys.argv.index("--compare")
        if idx + 1 < len(sys.argv):
            compare_file = sys.argv[idx + 1]

    # Run analysis
    solver, problem = run_analysis(input_file, verbose=True)

    # Write output
    base_name = os.path.splitext(os.path.basename(input_file))[0]
    output_file = os.path.join(
        os.path.dirname(input_file), f"{base_name}-PYTHON_OUTPUT.txt"
    )
    solver.write_output_file(output_file)
    print(f"\nOutput written to: {output_file}")

    # Compare with MATLAB if specified
    if compare_file and os.path.exists(compare_file):
        compare_with_matlab(solver, compare_file, verbose=True)

    return solver


if __name__ == "__main__":
    main()
