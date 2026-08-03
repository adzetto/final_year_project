# Python/Numpy Arc-Length Implementation

This folder contains a Python/Numpy port of the GNU Octave arc-length solver in the root of this repository. It preserves the same input format, element routines, and arc-length predictor/corrector strategy as `main_arclength.m` + `solve_arclength_split.m`.

## What is included

- Input parser for the existing `input_*.txt` files.
- Truss (2D/3D) and geometrically exact 2D beam elements.
- Global assembly and arc-length solver (split formulation).
- CLI that writes `solution.dat` and `path.dat` like the MATLAB script.

## Usage

```bash
python -m pyimp input_Truss_2D_3members_model1.txt
```

Outputs are written to the current directory by default:

- `solution.dat` – concatenated displacement history
- `path.dat` – load factor and selected output DOFs

Use `--output-dir` to choose a different output location.

## Compare outputs

```bash
python -m pyimp.compare_outputs \
  --py-path pyimp/out/path.dat \
  --ref-path octave_out/path.dat \
  --py-solution pyimp/out/solution.dat \
  --ref-solution octave_out/solution.dat \
  --plot pyimp/out/compare.png
```

## Lee frame deformation + load path animation

```bash
python -m pyimp.plot_deformation \
  --input input_LeeFrame-nelem20.txt \
  --path pyimp/out_lee/path.dat \
  --solution pyimp/out_lee/solution.dat \
  --output pyimp/out_lee/lee_frame.mp4 \
  --path-plot pyimp/out_lee/lee_frame_path.png \
  --output-index 2
```
