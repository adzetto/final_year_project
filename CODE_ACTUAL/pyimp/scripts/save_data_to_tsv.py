#!/usr/bin/env python3
"""
Save analysis data to TSV files for later plotting.
"""
import sys
import os
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.input_parser import (
    parse_input_file,
    get_fixed_and_free_dofs,
    build_dof_nodes,
    build_nominal_load_vector,
)
from src.arc_length_solver import ArcLengthSolver


def run_solver(input_file, max_incr, verbose=False):
    """Run solver for given input file."""
    problem = parse_input_file(input_file)
    problem.control.nincr = max_incr
    n_nodes = len(problem.nodes)
    X0 = np.zeros((3, n_nodes))
    for node in problem.nodes:
        X0[:, node.id - 1] = node.coords

    dof_nodes = build_dof_nodes(n_nodes)
    fixed_dofs, free_dofs = get_fixed_and_free_dofs(problem.nodes)
    materials = {mat.id: mat for mat in problem.materials}
    nominal_load = build_nominal_load_vector(problem)

    solver = ArcLengthSolver(
        X0,
        problem.elements,
        materials,
        dof_nodes,
        fixed_dofs,
        free_dofs,
        nominal_load,
        problem.control,
        problem.control.nwant,
        problem.control.iwant,
    )
    solver.solve(verbose=verbose, max_retries=15)
    return solver


def save_force_displacement_data(solver, filename, initial_y=120.0):
    """Save force-displacement data to TSV."""
    data = solver.get_output_array()
    disp = initial_y - data[:, 1]
    force = -data[:, 2]

    with open(filename, "w") as f:
        f.write("displacement\tforce\n")
        for d, f_val in zip(disp, force):
            f.write(f"{d:.6f}\t{f_val:.6f}\n")
    print(f"Saved: {filename}")


def save_deformed_shape(solver, filename):
    """Save deformed node coordinates to TSV."""
    x_def = solver.x
    n_nodes = x_def.shape[1]

    with open(filename, "w") as f:
        f.write("x\ty\tz\n")
        for i in range(n_nodes):
            f.write(f"{x_def[0, i]:.6f}\t{x_def[1, i]:.6f}\t{x_def[2, i]:.6f}\n")
    print(f"Saved: {filename}")


def save_reference_geometry(solver, filename):
    """Save reference node coordinates to TSV."""
    X0 = solver.X0
    n_nodes = X0.shape[1]

    with open(filename, "w") as f:
        f.write("x\ty\tz\n")
        for i in range(n_nodes):
            f.write(f"{X0[0, i]:.6f}\t{X0[1, i]:.6f}\t{X0[2, i]:.6f}\n")
    print(f"Saved: {filename}")


def save_element_connectivity(solver, filename):
    """Save element connectivity to TSV."""
    with open(filename, "w") as f:
        f.write("node1\tnode2\n")
        for elem in solver.elements:
            f.write(f"{elem.nodes[0]}\t{elem.nodes[1]}\n")
    print(f"Saved: {filename}")


def main():
    # Ensure data directory exists
    data_dir = os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data"
    )
    os.makedirs(data_dir, exist_ok=True)

    # Check if data files already exist
    elastic_file = os.path.join(data_dir, "elastic_force_disp.tsv")
    plastic_file = os.path.join(data_dir, "plastic_force_disp.tsv")

    if os.path.exists(elastic_file) and os.path.exists(plastic_file):
        print("Data files already exist. Skipping solver runs.")
        print("Delete TSV files to regenerate data.")
        return

    print("=== Running Elastic Analysis (400 increments) ===")
    base_dir = os.path.dirname(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    )
    elastic_input = os.path.join(
        base_dir, "job_folder", "trussed_frame_elastic", "trussed_frame_elastic.dat"
    )
    elastic_solver = run_solver(elastic_input, 400, verbose=True)

    print("\n=== Running Plastic Analysis (500 increments) ===")
    plastic_input = os.path.join(
        base_dir, "job_folder", "trussed_frame_plastic", "trussed_frame_plastic.dat"
    )
    plastic_solver = run_solver(plastic_input, 500, verbose=True)

    # Save data
    print("\n=== Saving data to TSV files ===")
    save_force_displacement_data(
        elastic_solver, os.path.join(data_dir, "elastic_force_disp.tsv")
    )
    save_force_displacement_data(
        plastic_solver, os.path.join(data_dir, "plastic_force_disp.tsv")
    )
    save_deformed_shape(elastic_solver, os.path.join(data_dir, "elastic_deformed.tsv"))
    save_deformed_shape(plastic_solver, os.path.join(data_dir, "plastic_deformed.tsv"))
    save_reference_geometry(
        elastic_solver, os.path.join(data_dir, "reference_geometry.tsv")
    )
    save_element_connectivity(
        elastic_solver, os.path.join(data_dir, "element_connectivity.tsv")
    )

    print("\n=== Data saved successfully! ===")


if __name__ == "__main__":
    main()
