"""Generate line segment data for pgfplots from node and element connectivity data."""

import numpy as np
import sys
import os

# Add src to path
sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "src"))


def generate_line_data(nodes_file, elements_file, output_file):
    """Generate line segment endpoints for each truss element."""

    # Read node coordinates
    nodes = np.loadtxt(nodes_file, skiprows=1)

    # Read element connectivity
    elements = np.loadtxt(elements_file, skiprows=1, dtype=int)

    # Generate line segments
    with open(output_file, "w") as f:
        f.write("x1\ty1\tx2\ty2\n")
        for elem in elements:
            node1_idx = elem[0] - 1  # Convert to 0-based indexing
            node2_idx = elem[1] - 1

            x1, y1 = nodes[node1_idx, 0], nodes[node1_idx, 1]
            x2, y2 = nodes[node2_idx, 0], nodes[node2_idx, 1]

            f.write(f"{x1:.6f}\t{y1:.6f}\t{x2:.6f}\t{y2:.6f}\n")


if __name__ == "__main__":
    data_dir = os.path.join(os.path.dirname(__file__), "..", "data")

    # Generate for reference geometry
    generate_line_data(
        os.path.join(data_dir, "reference_geometry.tsv"),
        os.path.join(data_dir, "element_connectivity.tsv"),
        os.path.join(data_dir, "reference_lines.tsv"),
    )

    # Generate for elastic deformed
    generate_line_data(
        os.path.join(data_dir, "elastic_deformed.tsv"),
        os.path.join(data_dir, "element_connectivity.tsv"),
        os.path.join(data_dir, "elastic_lines.tsv"),
    )

    # Generate for plastic deformed
    generate_line_data(
        os.path.join(data_dir, "plastic_deformed.tsv"),
        os.path.join(data_dir, "element_connectivity.tsv"),
        os.path.join(data_dir, "plastic_lines.tsv"),
    )

    print("✓ Generated line segment files:")
    print("  - reference_lines.tsv")
    print("  - elastic_lines.tsv")
    print("  - plastic_lines.tsv")
