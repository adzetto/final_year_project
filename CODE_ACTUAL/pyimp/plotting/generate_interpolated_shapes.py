"""
Generate approximate deformed shapes at specific iterations
by interpolating from elastic analysis results.
"""

import numpy as np
from pathlib import Path


def main():
    base_path = Path(__file__).parent.parent.parent
    data_dir = base_path / "pyimp" / "data"
    latex_dir = base_path / "pyimp" / "latex"

    # Load reference geometry
    ref_geom = np.loadtxt(data_dir / "reference_geometry.tsv", skiprows=1)

    # Load final deformed shape
    final_def = np.loadtxt(data_dir / "elastic_deformed.tsv", skiprows=1)

    # Load force-displacement data
    force_disp = np.loadtxt(data_dir / "elastic_force_disp.tsv", skiprows=1)

    # Load element connectivity
    elements = np.loadtxt(data_dir / "element_connectivity.tsv", skiprows=1, dtype=int)

    # Target iterations with approximate u2 values
    # From the plot: 21→21mm, 50→50mm, 58→58mm, 94→94mm (approximately)
    targets = [
        (21, 21.0),  # iteration 21, ~21mm displacement
        (50, 50.0),  # iteration 50, ~50mm displacement
        (58, 58.0),  # iteration 58, ~58mm displacement
        (94, 94.0),  # iteration 94, ~94mm displacement
    ]

    # Find the final displacement
    final_disp = force_disp[-1, 0]  # Last displacement value

    # Define colors for each stage
    colors = [
        ("blue", "densely dotted"),
        ("green!70!black", "densely dashed"),
        ("orange", "densely dashdotted"),
        ("red", "solid"),
    ]

    print(f"Reference geometry: {len(ref_geom)} nodes")
    print(f"Final displacement: {final_disp:.1f} mm")
    print(f"Generating {len(targets)} intermediate shapes...")

    for idx, (iteration, target_disp) in enumerate(targets):
        # Interpolation factor
        alpha = min(target_disp / final_disp, 1.0)

        # Interpolate deformed coordinates
        interp_def = ref_geom + alpha * (final_def - ref_geom)

        # Save node file
        node_file = data_dir / f"elastic_iter_{iteration}_nodes.tsv"
        with open(node_file, "w") as f:
            f.write("x\ty\n")
            for node in interp_def:
                f.write(f"{node[0]:.6f}\t{node[1]:.6f}\n")

        # Generate connectivity with color
        color, style = colors[idx]
        conn_file = latex_dir / f"elastic_iter_{iteration}_connectivity.tex"
        with open(conn_file, "w") as f:
            f.write(
                f"% Connectivity for iteration {iteration} at u2≈{target_disp:.0f}mm\n"
            )
            for elem in elements:
                node1_idx = elem[0] - 1
                node2_idx = elem[1] - 1
                x1, y1 = interp_def[node1_idx, 0], interp_def[node1_idx, 1]
                x2, y2 = interp_def[node2_idx, 0], interp_def[node2_idx, 1]
                f.write(
                    f"\\draw[{color}, {style}, line width=0.4pt] (axis cs:{x1:.6f},{y1:.6f}) -- (axis cs:{x2:.6f},{y2:.6f});\n"
                )

        print(
            f"✓ Iteration {iteration}: u2≈{target_disp:.0f}mm (α={alpha:.2f}) - {color}"
        )

    print(f"\n✓ All interpolated shapes saved")
    print(f"  Data files: {data_dir}")
    print(f"  LaTeX files: {latex_dir}")


if __name__ == "__main__":
    main()
