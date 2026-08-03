#!/usr/bin/env python3
"""
Plot Force vs Displacement curves for elastic and plastic trussed frame analyses.
"""
import numpy as np
import matplotlib.pyplot as plt
import os


def read_output_file(filename):
    """Read FLAGOUT format output file."""
    data = []
    with open(filename, "r") as f:
        for line in f:
            parts = line.strip().split()
            if len(parts) >= 5:
                data.append([float(p) for p in parts])
    return np.array(data)


def main():
    base_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    job_folder = os.path.join(base_dir, "job_folder")

    # Read Python outputs
    elastic_file = os.path.join(
        job_folder, "trussed_frame_elastic", "trussed_frame_elastic-PYTHON_OUTPUT.txt"
    )
    plastic_file = os.path.join(
        job_folder, "trussed_frame_plastic", "trussed_frame_plastic-PYTHON_OUTPUT.txt"
    )

    elastic_data = read_output_file(elastic_file)
    plastic_data = read_output_file(plastic_file)

    # Extract data
    # Column 0: increment
    # Column 1: y-coordinate of node 144 (initial y = 120)
    # Column 2: force (negative for downward)
    # Column 3: load factor
    # Column 4: arc length

    initial_y = 120.0  # Initial y-coordinate of node 144

    # Elastic case
    elastic_disp = (
        initial_y - elastic_data[:, 1]
    )  # Vertical displacement (positive downward)
    elastic_force = -elastic_data[:, 2]  # Force magnitude (positive)

    # Plastic case
    plastic_disp = initial_y - plastic_data[:, 1]
    plastic_force = -plastic_data[:, 2]

    # Create figure
    plt.figure(figsize=(10, 7))

    # Plot elastic curve
    plt.plot(
        elastic_disp,
        elastic_force,
        "b-o",
        linewidth=2,
        markersize=4,
        label="Elastic",
        markerfacecolor="blue",
    )

    # Plot plastic curve
    plt.plot(
        plastic_disp,
        plastic_force,
        "r-s",
        linewidth=2,
        markersize=4,
        label="Plastic",
        markerfacecolor="red",
    )

    # Formatting
    plt.xlabel("Vertical Displacement (mm)", fontsize=12)
    plt.ylabel("Force (N)", fontsize=12)
    plt.title(
        "Force vs Displacement - Trussed Frame Analysis\n(Python FLagSHyp Solver)",
        fontsize=14,
    )
    plt.legend(loc="best", fontsize=11)
    plt.grid(True, linestyle="--", alpha=0.7)
    plt.xlim(0, 95)

    # Set y-axis to show the full range
    max_force = max(elastic_force.max(), plastic_force.max())
    plt.ylim(0, max_force * 1.1)

    plt.tight_layout()

    # Save figure
    output_file = os.path.join(os.path.dirname(__file__), "force_displacement_plot.png")
    plt.savefig(output_file, dpi=150, bbox_inches="tight")
    print(f"Plot saved to: {output_file}")

    # Also save as PDF
    pdf_file = os.path.join(os.path.dirname(__file__), "force_displacement_plot.pdf")
    plt.savefig(pdf_file, bbox_inches="tight")
    print(f"PDF saved to: {pdf_file}")

    plt.show()

    # Print some statistics
    print("\n" + "=" * 50)
    print("Data Summary:")
    print("=" * 50)
    print(f"\nElastic case:")
    print(
        f"  Displacement range: {elastic_disp.min():.2f} - {elastic_disp.max():.2f} mm"
    )
    print(f"  Force range: {elastic_force.min():.2f} - {elastic_force.max():.2f} N")
    print(f"  Number of points: {len(elastic_disp)}")

    print(f"\nPlastic case:")
    print(
        f"  Displacement range: {plastic_disp.min():.2f} - {plastic_disp.max():.2f} mm"
    )
    print(f"  Force range: {plastic_force.min():.2f} - {plastic_force.max():.2f} N")
    print(
        f"  Max force (limit point): {plastic_force.max():.2f} N at disp = {plastic_disp[plastic_force.argmax()]:.2f} mm"
    )
    print(f"  Number of points: {len(plastic_disp)}")


if __name__ == "__main__":
    main()
