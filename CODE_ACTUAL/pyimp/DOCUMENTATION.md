# FLagSHyP Python Implementation - Documentation

## Project Overview

This is a Python implementation of nonlinear truss analysis using the arc-length method with elastoplastic material models. The code performs geometric and material nonlinear finite element analysis of truss structures.

## Directory Structure

```
pyimp/
├── src/                      # Core source code
│   ├── __init__.py
│   ├── arc_length_solver.py  # Arc-length Newton-Raphson solver
│   ├── input_parser.py       # Input file parser
│   ├── main.py              # Main driver
│   └── truss_element.py     # Truss element implementation
│
├── scripts/                  # Analysis scripts
│   ├── run_comparison.py    # Compare elastic vs elastoplastic
│   └── run_extended.py      # Extended analysis with more increments
│
├── plotting/                # Plotting and visualization
│   ├── plot_results.py      # Generate plots from TSV data
│   └── save_data_to_tsv.py  # Save analysis results to TSV format
│
├── data/                    # Generated data files (TSV format)
│   ├── elastic_force_disp.tsv
│   ├── plastic_force_disp.tsv
│   ├── elastic_deformed.tsv
│   ├── plastic_deformed.tsv
│   ├── reference_geometry.tsv
│   └── element_connectivity.tsv
│
├── latex/                   # LaTeX document with figures
│   └── truss_frame_figure.tex
│
├── figures/                 # Output figures
│   └── truss_frame_figure.pdf
│
└── compile_latex.sh         # Script to compile LaTeX document
```

## Workflow

### 1. Run Analysis and Generate Data

```bash
# Run elastic vs plastic comparison (saves TSV files to data/)
python scripts/run_comparison.py

# Or run extended analysis with more increments
python scripts/run_extended.py
```

This generates 6 TSV files in the `data/` directory:
- Force-displacement curves for elastic and elastoplastic analyses
- Deformed geometries for both cases
- Reference geometry and element connectivity

### 2. Generate Publication Figures

```bash
# Compile LaTeX document with TikZ/pgfplots
./compile_latex.sh
```

This creates a 3-page PDF with:
- **Page 1-2**: Theory section covering arc-length method and elastoplastic models
- **Page 3**: Four-panel figure showing:
  - (a) Reference geometry with applied load
  - (b) Force-displacement curves (elastic vs elastoplastic)
  - (c) Elastic deformed configuration
  - (d) Elastoplastic deformed configuration

The PDF is generated at:
- `latex/truss_frame_figure.pdf`
- `figures/truss_frame_figure.pdf` (copy)

## Theory

### Arc-Length Method

The arc-length method solves nonlinear equilibrium equations:

$$\mathbf{R}(\mathbf{u}, \lambda) = \lambda \mathbf{F}_{\text{ext}} - \mathbf{F}_{\text{int}}(\mathbf{u}) = \mathbf{0}$$

Using Crisfield's arc-length constraint:

$$\|\Delta \mathbf{u}\|^2 + \psi^2 \Delta \lambda^2 = \Delta l^2$$

### Elastoplastic Material

Von Mises yield criterion with linear hardening:

$$\phi = \sqrt{\frac{3}{2} \mathbf{s}:\mathbf{s}} - (\sigma_Y + H \bar{\epsilon}^p) \leq 0$$

Return mapping algorithm for stress update.

## Algorithm

The solver uses a predictor-corrector approach:

1. **Predictor**: Solve two auxiliary problems
   - $\mathbf{K}_T \delta \mathbf{u}_1 = \mathbf{R}$
   - $\mathbf{K}_T \delta \mathbf{u}_2 = \mathbf{F}_{\text{nom}}$

2. **Corrector**: Solve quadratic constraint equation
   - $a \delta \lambda^2 + b \delta \lambda + c = 0$

3. **Update**: Apply incremental solution
   - $\mathbf{u} \leftarrow \mathbf{u} + \delta \mathbf{u}_1 + \delta \lambda \delta \mathbf{u}_2$
   - $\lambda \leftarrow \lambda + \delta \lambda$

4. **Adapt**: Adjust arc-length based on convergence rate

## Key Features

- **Arc-length method**: Trace complete equilibrium paths including snap-through and snap-back
- **Elastoplastic analysis**: Von Mises plasticity with linear hardening
- **Material nonlinearity**: Return mapping algorithm for stress update
- **Geometric nonlinearity**: Total Lagrangian formulation with Green strain
- **Data persistence**: Save results to TSV for post-processing
- **Publication-ready figures**: LaTeX/TikZ/pgfplots integration

## Dependencies

- **Python**: NumPy, SciPy, Matplotlib
- **LaTeX**: pgfplots, TikZ, algorithmicx, amsmath

## Notes

- The LaTeX compilation may show "Dimension too large" warnings due to extreme deformations. These are non-fatal and the PDF is generated successfully.
- Use `latexmk -f` flag to force completion despite warnings.
- TSV format ensures easy data reuse without rerunning expensive analyses.

## Contact

Based on FLagSHyP (Finite Element Analysis using Galerkin Approximation for Structural Hysteretic Phenomena) MATLAB code.
