"""
Generate elastic deformed configuration snapshots at specific iterations.
Based on save_data_to_tsv.py but saves intermediate states.
"""

import numpy as np
import sys
import os
from pathlib import Path

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.input_parser import (
    parse_input_file,
    get_fixed_and_free_dofs,
    build_dof_nodes,
    build_nominal_load_vector,
)
from src.arc_length_solver import ArcLengthSolver


def main():
    # Parse input
    base_path = Path(__file__).parent.parent.parent
    input_file = (
        base_path / "job_folder" / "trussed_frame_elastic" / "trussed_frame_elastic.dat"
    )

    print(f"Reading input from: {input_file}")
    problem = parse_input_file(str(input_file))
    problem.control.nincr = 150

    n_nodes = len(problem.nodes)
    X0 = np.zeros((3, n_nodes))
    for node in problem.nodes:
        X0[:, node.id - 1] = node.coords

    dof_nodes = build_dof_nodes(n_nodes)
    fixed_dofs, free_dofs = get_fixed_and_free_dofs(problem.nodes)
    materials = {mat.id: mat for mat in problem.materials}
    nominal_load = build_nominal_load_vector(problem)

    # Target iterations to capture
    target_iterations = [21, 50, 58, 94]

    # Storage for snapshots
    snapshots = {}

    # Create solver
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

    # Store original method
    original_solve_increment = solver.solve_increment

    # Wrapper to capture snapshots
    def solve_with_capture():
        result = original_solve_increment()
        if result:  # If increment was successful
            current_iter = solver.control_state.incrm

            if current_iter in target_iterations:
                # Get deformed coordinates (only x, y)
                x_def = solver.x.reshape(-1, 3)
                deformed_nodes = X0.T + x_def

                # Get current output values
                output_data = solver.get_output_array()
                if len(output_data) > 0:
                    last_row = output_data[-1]
                    disp = 120.0 - last_row[1]  # Initial Y - current Y
                    force = -last_row[2]  # Negative for downward force
                else:
                    disp = 0
                    force = 0

                snapshots[current_iter] = {
                    "nodes": deformed_nodes[:, :2].copy(),  # Only x, y
                    "displacement": disp,
                    "force": force,
                }
                print(
                    f"✓ Captured iteration {current_iter}: u2={disp:.1f} mm, F={force:.1f} N"
                )

        return result

    # Replace method
    solver.solve_increment = solve_with_capture

    # Run analysis
    print("\nRunning elastic analysis...")
    solver.solve(verbose=False, max_retries=15)
    print(f"Analysis complete")

    # Save snapshots
    data_dir = base_path / "pyimp" / "data"
    latex_dir = base_path / "pyimp" / "latex"

    for iteration in sorted(snapshots.keys()):
        data = snapshots[iteration]

        # Save node positions
        nodes_file = data_dir / f"elastic_iter_{iteration}_nodes.tsv"
        with open(nodes_file, "w") as f:
            f.write("x\ty\n")
            for node in data["nodes"]:
                f.write(f"{node[0]:.6f}\t{node[1]:.6f}\n")

        # Generate connectivity lines
        connectivity_file = latex_dir / f"elastic_iter_{iteration}_connectivity.tex"
        with open(connectivity_file, "w") as f:
            f.write(f"% Connectivity for iteration {iteration}\n")
            for elem in problem.elements:
                node1_idx = elem.nodes[0] - 1
                node2_idx = elem.nodes[1] - 1
                x1, y1 = data["nodes"][node1_idx]
                x2, y2 = data["nodes"][node2_idx]
                f.write(
                    f"\\draw[ultra thin] (axis cs:{x1:.6f},{y1:.6f}) -- (axis cs:{x2:.6f},{y2:.6f});\n"
                )

        print(
            f"✓ Saved iteration {iteration}: nodes and connectivity [u2={data['displacement']:.1f}, F={data['force']:.1f}]"
        )

    # Save metadata
    meta_file = data_dir / "elastic_snapshots_meta.tsv"
    with open(meta_file, "w") as f:
        f.write("iteration\tu2_mm\tF_N\n")
        for iteration in sorted(snapshots.keys()):
            data = snapshots[iteration]
            f.write(f"{iteration}\t{data['displacement']:.1f}\t{data['force']:.1f}\n")

    print(f"\n✓ All snapshots saved")
    print(f"✓ Metadata: {meta_file}")


if __name__ == "__main__":
    main()
