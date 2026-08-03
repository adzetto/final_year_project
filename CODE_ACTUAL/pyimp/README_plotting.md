# Truss Frame Analysis Plotting Instructions

## Step 1: Generate Data TSV Files

Run the data generation script once:

```bash
python3 save_data_to_tsv.py
```

This will create the following TSV files:
- `elastic_force_disp.tsv` - Force-displacement data for elastic case
- `plastic_force_disp.tsv` - Force-displacement data for plastic case
- `elastic_deformed.tsv` - Deformed node coordinates (elastic)
- `plastic_deformed.tsv` - Deformed node coordinates (plastic)
- `reference_geometry.tsv` - Reference node coordinates
- `element_connectivity.tsv` - Element connectivity

The script checks if files exist and skips re-running the solver if they're present.

## Step 2: Compile LaTeX Figure

Compile the TikZ/pgfplots figure:

```bash
pdflatex truss_frame_figure.tex
```

Or use LuaLaTeX for faster compilation:

```bash
lualatex truss_frame_figure.tex
```

This generates `truss_frame_figure.pdf` with 4 subplots:
- (a) Geometry with load and dimensions
- (b) Force-displacement curves (elastic solid, plastic dashed)
- (c) Elastic deformed shape
- (d) Elasto-plastic deformed shape

## Features

- **Black and white style**: All plots use black lines, suitable for publication
- **Small node markers**: Node markers are 1-1.5pt for clean appearance
- **LaTeX quality**: Professional typesetting with pgfplots
- **Efficient workflow**: Data generated once, plots compiled separately
- **TSV format**: Easy to edit or use in other tools

## Notes

- TSV files use tab-separated values with headers
- All coordinates and forces are in SI units (mm, N)
- To regenerate data, delete the TSV files and run the script again
- The LaTeX file is standalone and can be compiled independently
