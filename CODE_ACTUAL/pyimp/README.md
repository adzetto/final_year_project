# FLagSHyp Python Implementation

A Python port of the FLagSHyp MATLAB finite element code with arc-length method for nonlinear truss analysis.

## Directory Structure

```
pyimp/
├── src/                    # Core solver modules
│   ├── __init__.py
│   ├── arc_length_solver.py    # Arc-length Newton-Raphson solver
│   ├── dat_parser.py           # FLagSHyP .dat file parser (NEW)
│   ├── input_parser.py         # Input file parser
│   └── truss_element.py        # Element force/stiffness computation
│
├── scripts/                # Analysis scripts
│   ├── main.py                  # Main CLI interface
│   ├── run_comparison.py        # Compare with MATLAB results
│   ├── run_extended.py          # Extended analysis runs
│   ├── save_data_to_tsv.py      # Export data to TSV files
│   ├── export_all_dat_files.py  # Batch export .dat to numpy (NEW)
│   ├── example_usage.py         # Example usage of exported data (NEW)
│   └── test_dat_parser.py       # Parser validation tests (NEW)
│
├── plotting/               # Plotting scripts
│   ├── plot_results.py          # Basic plotting
│   ├── plot_with_custom_limits.py   # Custom axis plots
│   └── plot_4panels_bw.py       # 4-panel publication figure
│
├── latex/                  # LaTeX figures
│   └── truss_frame_figure.tex   # TikZ/pgfplots figure
│
├── data/                   # Output data
│   ├── numpy_export/            # Numpy arrays from .dat files (NEW)
│   │   ├── trussed_frame_elastic/
│   │   ├── trussed_frame_plastic/
│   │   └── ... (14 job folders)
│   ├── elastic_force_disp.tsv
│   ├── plastic_force_disp.tsv
│   └── ...
│
├── figures/                # Output figures (PDF/PNG)
│   ├── truss_frame_analysis.pdf
│   └── truss_frame_analysis.png
│
├── __init__.py            # Package initialization
└── README.md              # This file
```

## Quick Start

### 1. Generate Data (Run Once)

```bash
# From the pyimp directory
python3 scripts/save_data_to_tsv.py
```

This will:
- Run elastic analysis (400 increments)
- Run plastic analysis (500 increments)  
- Save TSV files to `data/` directory
- Takes ~5-10 minutes to complete

### 2. Compile LaTeX Figure

```bash
# Using the compile script
./compile_latex.sh

# Or manually
cd latex
latexmk -pdf -interaction=nonstopmode truss_frame_figure.tex
```

### 3. Run Analysis

```bash
# From the scripts directory
cd scripts
python3 main.py ../../job_folder/trussed_frame_elastic/trussed_frame_elastic.dat
```

## Features

- **Arc-length method**: Crisfield's constraint for snap-through/snap-back
- **Elastoplastic material**: Von Mises yield with linear hardening
- **Large deformations**: Logarithmic strain formulation for truss elements
- **Sparse matrices**: Efficient assembly and solving with SciPy
- **Professional plotting**: LaTeX-quality figures with TikZ/pgfplots

## Dependencies

- Python 3.x
- NumPy
- SciPy
- Matplotlib (for Python plotting)
- LaTeX distribution with pgfplots (for LaTeX figures)

## .dat File Parser

The `dat_parser` module provides comprehensive parsing of FLagSHyP .dat input files and export to numpy arrays.

### Supported Element Types

| Type | Name | Nodes | Dimension |
|------|------|-------|-----------|
| 1 | truss2 | 2 | 3D |
| 2 | tria3 | 3 | 2D |
| 3 | quad4 | 4 | 2D |
| 4 | tetr4 | 4 | 3D |
| 5 | hexa8 | 8 | 3D |
| 6 | tria6 | 6 | 2D |
| 7 | tetr10 | 10 | 3D |

### Quick Usage

```python
from src.dat_parser import parse_dat_file

# Parse a .dat file
data = parse_dat_file('job_folder/trussed_frame_elastic/trussed_frame_elastic.dat')

# Access parsed data
print(data['title'])           # Job title
print(data['coordinates'])     # Node coordinates (n_nodes x n_dims)
print(data['connectivity'])    # Element connectivity (n_elems x nodes_per_elem)
print(data['material_props'])  # Material properties dict

# Save to numpy arrays
data.save_numpy('output_folder/')

# Load back
from src.dat_parser import DatFileParser
loaded = DatFileParser.load_numpy('output_folder/')
```

### Exported Arrays

Each parsed job exports the following numpy arrays:

| File | Description | Shape |
|------|-------------|-------|
| `coordinates.npy` | Node coordinates | (n_nodes, n_dims) |
| `connectivity.npy` | Element connectivity | (n_elems, nodes_per_elem) |
| `dof_nodes.npy` | DOFs per node | (n_nodes,) |
| `boundary_codes.npy` | Boundary condition codes | (n_nodes,) |
| `fixed_dofs.npy` | Fixed DOF indices | (n_fixed,) |
| `free_dofs.npy` | Free DOF indices | (n_free,) |
| `prescribed_displacement.npy` | Prescribed displacements | (n_nodes, n_dims) |
| `material_numbers.npy` | Element material IDs | (n_elems,) |
| `material_types.npy` | Material type per material | (n_mats,) |
| `material_properties.npy` | Material properties | (n_mats, max_props) |
| `gravity.npy` | Gravity vector | (n_dims,) |
| `external_load.npy` | External loads | (n_nodes, n_dims) |
| `pressure.npy` | Pressure data | (n_pressure, 4+) |
| `all_data.npz` | All arrays combined | - |
| `metadata.json` | Job metadata (title, etc.) | - |

### Batch Export

```bash
cd pyimp
python scripts/export_all_dat_files.py
```

This exports all 14 job files to `data/numpy_export/`.

### Example Usage Script

```bash
python scripts/example_usage.py
```

Demonstrates loading and using exported data for analysis.

## Usage Examples

### Basic Analysis

```python
from src.input_parser import parse_input_file
from src.arc_length_solver import ArcLengthSolver

# Parse input
problem = parse_input_file('input.dat')

# Run solver
solver = ArcLengthSolver(...)
solver.solve(verbose=True)
```

### Batch Comparison

```bash
cd scripts
python3 run_comparison.py
```

### Generate Publication Figure

```bash
# 1. Generate data
cd scripts
python3 save_data_to_tsv.py

# 2. Compile figure
cd ../latex
latexmk -pdf truss_frame_figure.tex
```

## Output

- **TSV files**: Tab-separated data files in `data/` directory
- **PDF figures**: High-resolution figures in `figures/` directory
- **LaTeX output**: Standalone PDF from TikZ compilation in `latex/` directory

## Notes

- The solver automatically adapts arc-length for convergence
- Data files are cached - delete to regenerate
- LaTeX compilation requires pgfplots and TikZ packages
