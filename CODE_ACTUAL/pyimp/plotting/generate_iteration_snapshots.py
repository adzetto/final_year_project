"""
Generate deformed configuration snapshots at specific iterations for elastic analysis.
"""

import numpy as np
import sys
from pathlib import Path

# Add src to path
sys.path.insert(0, str(Path(__file__).parent.parent / "src"))

from input_parser import parse_input_file
from arc_length_solver import ArcLengthSolver


def main():
    # Parse elastic input
    base_path = Path(__file__).parent.parent.parent
    input_file = (
        base_path / "job_folder" / "trussed_frame_elastic" / "trussed_frame_elastic.dat"
    )

    nodes, elements, materials, loads, bcs = parse_input_file(str(input_file))

    # Modify solver to capture iteration snapshots
    solver = ArcLengthSolver(
        nodes=nodes,
        elements=elements,
        materials=materials,
        loads=loads,
        boundary_conditions=bcs,
        max_increments=150,
        initial_arc_length=0.5,
        tolerance=1e-6,
        output_node=144,
        output_dof=1,
    )

    # Target iterations to capture
    target_iterations = [21, 50, 58, 94]
    snapshots = {}

    # Modify solver to save snapshots
    original_solve = solver.solve_increment

    def solve_with_snapshot(self):
        result = original_solve()
        increment = self.solver_state.incrm
        if increment in target_iterations:
            # Save current deformed configuration
            deformed_nodes = nodes[:, :2] + self.x.reshape(-1, 2)
            force = self.output_history[-1].force if self.output_history else 0
            disp = self.output_history[-1].displacement if self.output_history else 0
            snapshots[increment] = {
                "nodes": deformed_nodes.copy(),
                "displacement": disp,
                "force": force,
            }
            print(
                f"✓ Captured snapshot at iteration {increment}: u2={disp:.0f}, F={force:.0f}"
            )
        return result

    # Monkey patch
    import types

    solver.solve_increment = types.MethodType(solve_with_snapshot, solver)

    # Run solver
    print("Running elastic analysis...")
    history = solver.solve()

    # Save snapshots to files
    data_dir = base_path / "pyimp" / "data"
    for iteration, data in snapshots.items():
        filename = data_dir / f"elastic_iter_{iteration}.tsv"
        with open(filename, "w") as f:
            f.write("x\ty\n")
            for node in data["nodes"]:
                f.write(f"{node[0]:.6f}\t{node[1]:.6f}\n")
        print(
            f"✓ Saved: elastic_iter_{iteration}.tsv [u2={data['displacement']:.0f}, F={data['force']:.0f}]"
        )

    # Save metadata
    meta_file = data_dir / "elastic_iterations_meta.tsv"
    with open(meta_file, "w") as f:
        f.write("iteration\tdisplacement\tforce\n")
        for iteration, data in sorted(snapshots.items()):
            f.write(f"{iteration}\t{data['displacement']:.1f}\t{data['force']:.1f}\n")
    print(f"✓ Saved metadata: elastic_iterations_meta.tsv")


if __name__ == "__main__":
    main()
