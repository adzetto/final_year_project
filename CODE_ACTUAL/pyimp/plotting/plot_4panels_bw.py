#!/usr/bin/env python3
"""
Create 4-panel figure with black and white style, including deformed shapes.
Uses scienceplots for professional LaTeX-style formatting.
"""
import sys
import os
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Try to use scienceplots for latex style
try:
    import scienceplots

    plt.style.use(["science", "ieee"])
except ImportError:
    print("Note: scienceplots not installed. Install with: pip install scienceplots")
    print("Using default matplotlib style with LaTeX rendering")
    # Enable LaTeX rendering
    plt.rcParams.update(
        {
            "font.family": "serif",
            "font.size": 10,
            "axes.labelsize": 11,
            "axes.titlesize": 11,
            "legend.fontsize": 9,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "figure.dpi": 100,
            "savefig.dpi": 300,
        }
    )

# Add current directory to path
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


def main():
    # Run analyses
    print("=== Running Elastic Analysis (400 increments) ===")
    elastic_solver = run_solver(
        "../job_folder/trussed_frame_elastic/trussed_frame_elastic.dat",
        400,
        verbose=True,
    )

    print("\n=== Running Plastic Analysis (500 increments) ===")
    plastic_solver = run_solver(
        "../job_folder/trussed_frame_plastic/trussed_frame_plastic.dat",
        500,
        verbose=True,
    )

    # Extract data
    initial_y = 120.0
    elastic_data = elastic_solver.get_output_array()
    plastic_data = plastic_solver.get_output_array()

    elastic_disp = initial_y - elastic_data[:, 1]
    elastic_force = -elastic_data[:, 2]

    plastic_disp = initial_y - plastic_data[:, 1]
    plastic_force = -plastic_data[:, 2]

    print(f"\nElastic: {elastic_disp.min():.1f} - {elastic_disp.max():.1f} mm")
    print(f"Plastic: {plastic_disp.min():.1f} - {plastic_disp.max():.1f} mm")

    # Find specific deformed configurations
    elastic_max_idx = np.argmax(elastic_force)
    plastic_max_idx = np.argmax(plastic_force)

    print(
        f"\nElastic max force: {elastic_force[elastic_max_idx]:.1f} N at {elastic_disp[elastic_max_idx]:.1f} mm"
    )
    print(
        f"Plastic max force: {plastic_force[plastic_max_idx]:.1f} N at {plastic_disp[plastic_max_idx]:.1f} mm"
    )

    X0_coords = elastic_solver.X0
    x_elastic = elastic_solver.x
    x_plastic = plastic_solver.x

    # Create 4-subplot figure with black and white style
    fig = plt.figure(figsize=(12, 10))

    # ========== Subplot (a): Geometry ==========
    ax1 = plt.subplot(2, 2, 1)
    x_ref = X0_coords[0, :]
    y_ref = X0_coords[1, :]

    # Draw elements
    for elem in elastic_solver.elements:
        n1, n2 = elem.nodes[0] - 1, elem.nodes[1] - 1
        ax1.plot([x_ref[n1], x_ref[n2]], [y_ref[n1], y_ref[n2]], "k-", linewidth=1.5)

    # Draw nodes
    ax1.plot(x_ref, y_ref, "ko", markersize=5)

    # Add load arrow
    load_node_idx = 143  # Node 144 (0-indexed)
    ax1.annotate(
        "",
        xy=(x_ref[load_node_idx], y_ref[load_node_idx] - 3),
        xytext=(x_ref[load_node_idx], y_ref[load_node_idx] + 20),
        arrowprops=dict(arrowstyle="->", lw=2.5, color="black"),
    )
    ax1.text(x_ref[load_node_idx] + 8, y_ref[load_node_idx] + 8, r"$F$", fontsize=14)

    # Add support symbols
    base_nodes = np.where(y_ref < 5)[0]
    for node in base_nodes:
        ax1.plot(
            x_ref[node],
            y_ref[node],
            "^",
            markersize=10,
            markerfacecolor="white",
            markeredgecolor="black",
            markeredgewidth=1.5,
        )

    # Add dimension lines
    ax1.text(60, -15, "Dimensions in mm", fontsize=10, ha="center")

    ax1.set_xlabel(r"$X$ (mm)", fontsize=11)
    ax1.set_ylabel(r"$Y$ (mm)", fontsize=11)
    ax1.set_aspect("equal")
    ax1.grid(True, linestyle=":", alpha=0.3, color="gray")
    ax1.text(
        0.02,
        0.98,
        "(a)",
        transform=ax1.transAxes,
        fontsize=12,
        va="top",
        fontweight="bold",
    )
    ax1.set_xlim(-25, 145)
    ax1.set_ylim(-20, 135)

    # ========== Subplot (b): Force-Displacement curves ==========
    ax2 = plt.subplot(2, 2, 2)

    # Plot curves in black and white
    ax2.plot(elastic_disp, elastic_force, "k-", linewidth=1.5, label="Elastic")
    ax2.plot(plastic_disp, plastic_force, "k--", linewidth=1.5, label="Plastic")

    # Mark special points
    ax2.plot(
        elastic_disp[elastic_max_idx],
        elastic_force[elastic_max_idx],
        "o",
        markersize=8,
        markerfacecolor="white",
        markeredgecolor="black",
        markeredgewidth=1.5,
        label="Elastic max",
    )
    ax2.plot(
        plastic_disp[plastic_max_idx],
        plastic_force[plastic_max_idx],
        "^",
        markersize=8,
        markerfacecolor="black",
        markeredgecolor="black",
        markeredgewidth=1.5,
        label="Plastic limit",
    )

    ax2.set_xlabel(r"Vertical displacement (mm)", fontsize=11)
    ax2.set_ylabel(r"Force $F$ (N)", fontsize=11)
    ax2.set_xlim(0, 100)
    ax2.set_ylim(-400, 700)
    ax2.legend(loc="upper right", fontsize=9, frameon=True, edgecolor="black")
    ax2.grid(True, linestyle=":", alpha=0.3, color="gray")
    ax2.text(
        0.02,
        0.98,
        "(b)",
        transform=ax2.transAxes,
        fontsize=12,
        va="top",
        fontweight="bold",
    )

    # ========== Subplot (c): Elastic deformed shape ==========
    ax3 = plt.subplot(2, 2, 3)
    x_def_e = x_elastic[0, :]
    y_def_e = x_elastic[1, :]

    # Draw reference shape in light gray (dashed)
    for elem in elastic_solver.elements:
        n1, n2 = elem.nodes[0] - 1, elem.nodes[1] - 1
        ax3.plot(
            [x_ref[n1], x_ref[n2]],
            [y_ref[n1], y_ref[n2]],
            ":",
            color="gray",
            linewidth=1,
            alpha=0.6,
        )

    # Draw deformed shape in black
    for elem in elastic_solver.elements:
        n1, n2 = elem.nodes[0] - 1, elem.nodes[1] - 1
        ax3.plot(
            [x_def_e[n1], x_def_e[n2]], [y_def_e[n1], y_def_e[n2]], "k-", linewidth=1.5
        )

    ax3.plot(x_def_e, y_def_e, "ko", markersize=3)
    ax3.set_xlabel(r"$X1$ (mm)", fontsize=11)
    ax3.set_ylabel(r"$X2$ (mm)", fontsize=11)
    ax3.set_aspect("equal")
    ax3.grid(True, linestyle=":", alpha=0.3, color="gray")
    ax3.text(
        0.02,
        0.98,
        "(c)",
        transform=ax3.transAxes,
        fontsize=12,
        va="top",
        fontweight="bold",
    )
    ax3.set_title("Elastic deformed shape", fontsize=11)

    # ========== Subplot (d): Plastic deformed shape ==========
    ax4 = plt.subplot(2, 2, 4)
    x_def_p = x_plastic[0, :]
    y_def_p = x_plastic[1, :]

    # Draw reference shape in light gray (dashed)
    for elem in plastic_solver.elements:
        n1, n2 = elem.nodes[0] - 1, elem.nodes[1] - 1
        ax4.plot(
            [x_ref[n1], x_ref[n2]],
            [y_ref[n1], y_ref[n2]],
            ":",
            color="gray",
            linewidth=1,
            alpha=0.6,
        )

    # Draw deformed shape in black
    for elem in plastic_solver.elements:
        n1, n2 = elem.nodes[0] - 1, elem.nodes[1] - 1
        ax4.plot(
            [x_def_p[n1], x_def_p[n2]], [y_def_p[n1], y_def_p[n2]], "k-", linewidth=1.5
        )

    ax4.plot(x_def_p, y_def_p, "ko", markersize=3)
    ax4.set_xlabel(r"$X1$ (mm)", fontsize=11)
    ax4.set_ylabel(r"$X2$ (mm)", fontsize=11)
    ax4.set_aspect("equal")
    ax4.grid(True, linestyle=":", alpha=0.3, color="gray")
    ax4.text(
        0.02,
        0.98,
        "(d)",
        transform=ax4.transAxes,
        fontsize=12,
        va="top",
        fontweight="bold",
    )
    ax4.set_title("Elasto-plastic deformed shape", fontsize=11)

    plt.tight_layout()

    # Save as PDF
    output_pdf = "truss_frame_analysis.pdf"
    plt.savefig(output_pdf, format="pdf", bbox_inches="tight", dpi=300)
    print(f"\n✓ PDF plot saved: {output_pdf}")

    # Also save as PNG
    output_png = "truss_frame_analysis.png"
    plt.savefig(output_png, dpi=150, bbox_inches="tight")
    print(f"✓ PNG plot saved: {output_png}")

    print("\n=== Plot generation complete! ===")


if __name__ == "__main__":
    main()
