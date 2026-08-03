#!/usr/bin/env python3
"""
Run extended analysis to get displacement up to 95mm.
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


def run_extended_analysis(input_file, max_increments=300, verbose=True):
    """Run analysis with extended increments."""
    problem = parse_input_file(input_file)

    # Override max increments
    problem.control.nincr = max_increments

    n_nodes = len(problem.nodes)
    X0 = np.zeros((3, n_nodes))
    for node in problem.nodes:
        X0[:, node.id - 1] = node.coords

    dof_nodes = build_dof_nodes(n_nodes, ndim=3)
    fixed_dofs, free_dofs = get_fixed_and_free_dofs(problem.nodes, ndim=3)
    materials = {mat.id: mat for mat in problem.materials}
    nominal_load = build_nominal_load_vector(problem)

    solver = ArcLengthSolver(
        X0=X0,
        elements=problem.elements,
        materials=materials,
        dof_nodes=dof_nodes,
        fixed_dofs=fixed_dofs,
        free_dofs=free_dofs,
        nominal_load=nominal_load,
        control=problem.control,
        output_node=problem.control.nwant,
        output_dof=problem.control.iwant,
    )

    history = solver.solve(verbose=verbose, max_retries=15)
    return solver


def main():
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    job_folder = os.path.join(base_dir, "job_folder")

    # Run elastic case with more increments
    print("=" * 70)
    print("EXTENDED ELASTIC ANALYSIS")
    print("=" * 70)
    elastic_input = os.path.join(
        job_folder, "trussed_frame_elastic", "trussed_frame_elastic.dat"
    )
    elastic_solver = run_extended_analysis(
        elastic_input, max_increments=200, verbose=True
    )

    # Save elastic output
    elastic_output = os.path.join(os.path.dirname(__file__), "elastic_extended.txt")
    elastic_solver.write_output_file(elastic_output)
    print(f"\nElastic output saved to: {elastic_output}")

    # Run plastic case with more increments
    print("\n" + "=" * 70)
    print("EXTENDED PLASTIC ANALYSIS")
    print("=" * 70)
    plastic_input = os.path.join(
        job_folder, "trussed_frame_plastic", "trussed_frame_plastic.dat"
    )
    plastic_solver = run_extended_analysis(
        plastic_input, max_increments=300, verbose=True
    )

    # Save plastic output
    plastic_output = os.path.join(os.path.dirname(__file__), "plastic_extended.txt")
    plastic_solver.write_output_file(plastic_output)
    print(f"\nPlastic output saved to: {plastic_output}")

    # Now create the plot
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # Get data
    elastic_data = elastic_solver.get_output_array()
    plastic_data = plastic_solver.get_output_array()

    initial_y = 120.0

    elastic_disp = initial_y - elastic_data[:, 1]
    elastic_force = -elastic_data[:, 2]

    plastic_disp = initial_y - plastic_data[:, 1]
    plastic_force = -plastic_data[:, 2]

    # Create figure
    plt.figure(figsize=(10, 7))

    plt.plot(elastic_disp, elastic_force, "b-", linewidth=2, label="Elastic")
    plt.plot(plastic_disp, plastic_force, "r-", linewidth=2, label="Plastic")

    plt.xlabel("Vertical Displacement (mm)", fontsize=12)
    plt.ylabel("Force (N)", fontsize=12)
    plt.title(
        "Force vs Displacement - Trussed Frame Analysis\n(Python FLagSHyp Solver)",
        fontsize=14,
    )
    plt.legend(loc="best", fontsize=11)
    plt.grid(True, linestyle="--", alpha=0.7)
    plt.xlim(0, 95)

    # Auto y-limit
    mask_elastic = elastic_disp <= 95
    mask_plastic = plastic_disp <= 95
    max_force = max(
        elastic_force[mask_elastic].max() if mask_elastic.any() else 0,
        plastic_force[mask_plastic].max() if mask_plastic.any() else 0,
    )
    plt.ylim(0, max_force * 1.1)

    plt.tight_layout()

    output_file = os.path.join(
        os.path.dirname(__file__), "force_displacement_extended.png"
    )
    plt.savefig(output_file, dpi=150, bbox_inches="tight")
    print(f"\nPlot saved to: {output_file}")

    # Print summary
    print("\n" + "=" * 50)
    print("Data Summary:")
    print("=" * 50)
    print(f"\nElastic case:")
    print(
        f"  Displacement range: {elastic_disp.min():.2f} - {elastic_disp.max():.2f} mm"
    )
    print(f"  Force range: {elastic_force.min():.2f} - {elastic_force.max():.2f} N")

    print(f"\nPlastic case:")
    print(
        f"  Displacement range: {plastic_disp.min():.2f} - {plastic_disp.max():.2f} mm"
    )
    print(f"  Force range: {plastic_force.min():.2f} - {plastic_force.max():.2f} N")
    print(f"  Max force (limit point): {plastic_force.max():.2f} N")


if __name__ == "__main__":
    main()
