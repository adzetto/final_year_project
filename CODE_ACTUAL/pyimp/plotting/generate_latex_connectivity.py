"""Generate LaTeX macros for drawing truss connectivity."""

import numpy as np
import sys
import os


def generate_latex_lines(
    nodes_file, elements_file, output_file, line_style="black, ultra thin"
):
    """Generate LaTeX \draw commands for each truss element."""

    # Read node coordinates
    nodes = np.loadtxt(nodes_file, skiprows=1)

    # Read element connectivity
    elements = np.loadtxt(elements_file, skiprows=1, dtype=int)

    # Generate LaTeX draw commands
    with open(output_file, "w") as f:
        f.write(f"% Auto-generated LaTeX connectivity lines for {nodes_file}\n")
        for elem in elements:
            node1_idx = elem[0] - 1  # Convert to 0-based indexing
            node2_idx = elem[1] - 1

            x1, y1 = nodes[node1_idx, 0], nodes[node1_idx, 1]
            x2, y2 = nodes[node2_idx, 0], nodes[node2_idx, 1]

            f.write(
                f"\\draw[{line_style}] (axis cs:{x1:.6f},{y1:.6f}) -- (axis cs:{x2:.6f},{y2:.6f});\n"
            )


if __name__ == "__main__":
    data_dir = os.path.join(os.path.dirname(__file__), "..", "data")
    latex_dir = os.path.join(os.path.dirname(__file__), "..", "latex")

    # Generate for reference geometry
    generate_latex_lines(
        os.path.join(data_dir, "reference_geometry.tsv"),
        os.path.join(data_dir, "element_connectivity.tsv"),
        os.path.join(latex_dir, "reference_connectivity.tex"),
        "black, line width=0.6pt",
    )

    # Generate for elastic deformed - reference (gray dotted)
    generate_latex_lines(
        os.path.join(data_dir, "reference_geometry.tsv"),
        os.path.join(data_dir, "element_connectivity.tsv"),
        os.path.join(latex_dir, "elastic_reference_connectivity.tex"),
        "gray!40, dotted, line width=0.4pt",
    )

    # Generate for elastic deformed - deformed (black solid)
    generate_latex_lines(
        os.path.join(data_dir, "elastic_deformed.tsv"),
        os.path.join(data_dir, "element_connectivity.tsv"),
        os.path.join(latex_dir, "elastic_deformed_connectivity.tex"),
        "black, line width=0.6pt",
    )

    # Generate for plastic deformed - reference (gray dotted)
    generate_latex_lines(
        os.path.join(data_dir, "reference_geometry.tsv"),
        os.path.join(data_dir, "element_connectivity.tsv"),
        os.path.join(latex_dir, "plastic_reference_connectivity.tex"),
        "gray!40, dotted, line width=0.4pt",
    )

    # Generate for plastic deformed - deformed (black solid)
    generate_latex_lines(
        os.path.join(data_dir, "plastic_deformed.tsv"),
        os.path.join(data_dir, "element_connectivity.tsv"),
        os.path.join(latex_dir, "plastic_deformed_connectivity.tex"),
        "black, line width=0.6pt",
    )

    print("✓ Generated LaTeX connectivity files:")
    print("  - reference_connectivity.tex")
    print("  - elastic_reference_connectivity.tex")
    print("  - elastic_deformed_connectivity.tex")
    print("  - plastic_reference_connectivity.tex")
    print("  - plastic_deformed_connectivity.tex")
