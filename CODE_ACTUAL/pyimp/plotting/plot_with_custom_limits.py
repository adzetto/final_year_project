#!/usr/bin/env python3
"""
Plot Force vs Displacement with custom axis limits and deformed shapes.
4-subplot figure with scienceplots latex style.
"""
import sys
import os
import numpy as np
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Try to use scienceplots for latex style
try:
    plt.style.use(["science", "no-latex"])
except:
    print("scienceplots not available, using default style")
    pass

# Add current directory to path
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from src.input_parser import (
    parse_input_file,
    get_fixed_and_free_dofs,
    build_dof_nodes,
    build_nominal_load_vector,
)
from src.arc_length_solver import ArcLengthSolver


def run(input_file, max_incr):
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
    solver.solve(verbose=True, max_retries=15)
    return solver


print("=== ELASTIC (400 increments) ===")
e = run("../job_folder/trussed_frame_elastic/trussed_frame_elastic.dat", 400)

print("\n=== PLASTIC (500 increments) ===")
p = run("../job_folder/trussed_frame_plastic/trussed_frame_plastic.dat", 500)

# Extract data
initial_y = 120.0
elastic_data = e.get_output_array()
plastic_data = p.get_output_array()

elastic_disp = initial_y - elastic_data[:, 1]
elastic_force = -elastic_data[:, 2]

plastic_disp = initial_y - plastic_data[:, 1]
plastic_force = -plastic_data[:, 2]

# Print displacement ranges
print(f"\nElastic: {elastic_disp.min():.1f} - {elastic_disp.max():.1f} mm")
print(f"Plastic: {plastic_disp.min():.1f} - {plastic_disp.max():.1f} mm")

# Find specific deformed configurations to plot
# For elastic: find max force point
elastic_max_idx = np.argmax(elastic_force)
# For plastic: find max force (limit point)
plastic_max_idx = np.argmax(plastic_force)

print(
    f"\nElastic max force: {elastic_force[elastic_max_idx]:.1f} N at {elastic_disp[elastic_max_idx]:.1f} mm"
)
print(
    f"Plastic max force: {plastic_force[plastic_max_idx]:.1f} N at {plastic_disp[plastic_max_idx]:.1f} mm"
)

# Get deformed coordinates at these points
elastic_deformed = e.x if elastic_max_idx == len(elastic_data) - 1 else None
plastic_deformed = p.x if plastic_max_idx == len(plastic_data) - 1 else None

# If not at last increment, need to re-extract from solver history
# For simplicity, use the final configurations
X0_coords = e.X0  # Reference configuration

# Create 4-subplot figure
fig = plt.figure(figsize=(12, 10))

# Subplot (a): Geometry
ax1 = plt.subplot(2, 2, 1)
# Draw reference geometry
x_ref = X0_coords[0, :]
y_ref = X0_coords[1, :]

# Draw nodes
ax1.plot(x_ref, y_ref, "ko", markersize=6, label="Nodes")

# Draw elements
for elem in e.elements:
    n1, n2 = elem.nodes[0] - 1, elem.nodes[1] - 1
    ax1.plot([x_ref[n1], x_ref[n2]], [y_ref[n1], y_ref[n2]], "k-", linewidth=1.5)

# Add dimensions and load
ax1.annotate(
    "",
    xy=(24, 120),
    xytext=(24, 95),
    arrowprops=dict(arrowstyle="->", lw=2, color="black"),
)
ax1.text(27, 107.5, r"$F$", fontsize=14)
ax1.text(60, -10, "Dimensions in mm", fontsize=10, ha="center")

# Add support symbol at base
base_nodes = np.where(y_ref < 5)[0]
for node in base_nodes:
    ax1.plot(x_ref[node], y_ref[node], "^", markersize=10, color="black")

ax1.set_xlabel(r"$X$ (mm)", fontsize=11)
ax1.set_ylabel(r"$Y$ (mm)", fontsize=11)
ax1.set_aspect("equal")
ax1.grid(True, linestyle=":", alpha=0.3)
ax1.text(
    0.05, 0.95, "(a)", transform=ax1.transAxes, fontsize=12, va="top", fontweight="bold"
)
ax1.set_xlim(-20, 140)
ax1.set_ylim(-10, 130)

# Subplot (b): Force-Displacement curves
ax2 = plt.subplot(2, 2, 2)
ax2.plot(elastic_disp, elastic_force, "k-", linewidth=1.5, label="Elastic")
ax2.plot(plastic_disp, plastic_force, "k--", linewidth=1.5, label="Plastic")

# Mark special points
ax2.plot(
    elastic_disp[elastic_max_idx],
    elastic_force[elastic_max_idx],
    "ko",
    markersize=8,
    fillstyle="none",
)
ax2.plot(
    plastic_disp[plastic_max_idx], plastic_force[plastic_max_idx], "k^", markersize=8
)

ax2.set_xlabel(r"Vertical displacement (mm)", fontsize=11)
ax2.set_ylabel(r"Force $F$ (N)", fontsize=11)
ax2.set_xlim(0, 100)
ax2.set_ylim(-400, 700)
ax2.legend(loc="upper right", fontsize=10, frameon=True)
ax2.grid(True, linestyle=":", alpha=0.3)
ax2.text(
    0.05, 0.95, "(b)", transform=ax2.transAxes, fontsize=12, va="top", fontweight="bold"
)

# Subplot (c): Elastic deformed shape
ax3 = plt.subplot(2, 2, 3)
x_def_e = e.x[0, :]
y_def_e = e.x[1, :]

# Draw reference shape in light gray
for elem in e.elements:
    n1, n2 = elem.nodes[0] - 1, elem.nodes[1] - 1
    ax3.plot(
        [x_ref[n1], x_ref[n2]], [y_ref[n1], y_ref[n2]], "gray", linewidth=0.5, alpha=0.5
    )

# Draw deformed shape
for elem in e.elements:
    n1, n2 = elem.nodes[0] - 1, elem.nodes[1] - 1
    ax3.plot(
        [x_def_e[n1], x_def_e[n2]], [y_def_e[n1], y_def_e[n2]], "k-", linewidth=1.5
    )

ax3.plot(x_def_e, y_def_e, "ko", markersize=4)
ax3.set_xlabel(r"$X1$ (mm)", fontsize=11)
ax3.set_ylabel(r"$X2$ (mm)", fontsize=11)
ax3.set_aspect("equal")
ax3.grid(True, linestyle=":", alpha=0.3)
ax3.text(
    0.05, 0.95, "(c)", transform=ax3.transAxes, fontsize=12, va="top", fontweight="bold"
)
ax3.set_title("Elastic deformed shape", fontsize=11)

# Subplot (d): Plastic deformed shape
ax4 = plt.subplot(2, 2, 4)
x_def_p = p.x[0, :]
y_def_p = p.x[1, :]

# Draw reference shape in light gray
for elem in p.elements:
    n1, n2 = elem.nodes[0] - 1, elem.nodes[1] - 1
    ax4.plot(
        [x_ref[n1], x_ref[n2]], [y_ref[n1], y_ref[n2]], "gray", linewidth=0.5, alpha=0.5
    )

# Draw deformed shape
for elem in p.elements:
    n1, n2 = elem.nodes[0] - 1, elem.nodes[1] - 1
    ax4.plot(
        [x_def_p[n1], x_def_p[n2]], [y_def_p[n1], y_def_p[n2]], "k-", linewidth=1.5
    )

ax4.plot(x_def_p, y_def_p, "ko", markersize=4)
ax4.set_xlabel(r"$X1$ (mm)", fontsize=11)
ax4.set_ylabel(r"$X2$ (mm)", fontsize=11)
ax4.set_aspect("equal")
ax4.grid(True, linestyle=":", alpha=0.3)
ax4.text(
    0.05, 0.95, "(d)", transform=ax4.transAxes, fontsize=12, va="top", fontweight="bold"
)
ax4.set_title("Elasto-plastic deformed shape", fontsize=11)

plt.tight_layout()

# Save as PDF
output_pdf = "truss_frame_analysis.pdf"
plt.savefig(output_pdf, format="pdf", bbox_inches="tight", dpi=300)
print(f"PDF plot saved: {output_pdf}")

# Also save as PNG
output_png = "truss_frame_analysis.png"
plt.savefig(output_png, dpi=150, bbox_inches="tight")
print(f"PNG plot saved: {output_png}")
