"""Compare arc-length outputs and optionally plot the load path."""

from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Compare path.dat/solution.dat outputs."
    )
    parser.add_argument("--py-path", required=True, help="Python path.dat file.")
    parser.add_argument(
        "--ref-path", required=True, help="Reference path.dat file (Octave/MATLAB)."
    )
    parser.add_argument("--py-solution", help="Python solution.dat file.")
    parser.add_argument("--ref-solution", help="Reference solution.dat file.")
    parser.add_argument("--plot", help="Write a comparison plot (PNG/SVG).")
    parser.add_argument(
        "--output-index",
        type=int,
        default=1,
        help="1-based output column from path.dat to plot (default: 1).",
    )
    parser.add_argument(
        "--label-ref", default="kadapa", help="Legend label for reference data."
    )
    parser.add_argument(
        "--label-py", default="py", help="Legend label for python data."
    )
    parser.add_argument("--title", default="Lee frame load path", help="Plot title.")
    parser.add_argument(
        "--no-abs", action="store_true", help="Do not take absolute value of outputs."
    )
    return parser


def _compare_arrays(name: str, arr_a: np.ndarray, arr_b: np.ndarray) -> None:
    if arr_a.shape != arr_b.shape:
        raise ValueError(f"{name} shape mismatch: {arr_a.shape} vs {arr_b.shape}")
    diff = np.abs(arr_a - arr_b)
    print(f"{name} max abs diff: {diff.max()}")
    print(f"{name} mean abs diff: {diff.mean()}")


def _plot_path(
    ref_path: np.ndarray,
    py_path: np.ndarray,
    output_index: int,
    label_ref: str,
    label_py: str,
    title: str,
    output_path: Path,
    use_abs: bool,
) -> None:
    try:
        import matplotlib.pyplot as plt
    except ImportError as exc:
        raise SystemExit(
            "matplotlib is required for plotting. Install it with `pip install matplotlib`."
        ) from exc

    if output_index < 1:
        raise ValueError("output-index must be >= 1")

    if output_index >= ref_path.shape[1] or output_index >= py_path.shape[1]:
        raise ValueError("output-index is out of range for path.dat columns")

    ref_output = ref_path[:, output_index]
    py_output = py_path[:, output_index]
    if use_abs:
        ref_output = np.abs(ref_output)
        py_output = np.abs(py_output)

    ref_load = ref_path[:, 0]
    py_load = py_path[:, 0]

    fig, ax = plt.subplots(figsize=(6.5, 4.0))
    ax.plot(ref_output, ref_load, "o-", markersize=3, label=label_ref)
    ax.plot(py_output, py_load, "s-", markersize=3, label=label_py)
    ax.set_xlabel(f"output[{output_index}] displacement")
    ax.set_ylabel("load factor")
    ax.set_title(title)
    ax.grid(True, alpha=0.3)
    ax.legend()

    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    args = build_parser().parse_args()

    py_path = np.loadtxt(args.py_path)
    ref_path = np.loadtxt(args.ref_path)

    _compare_arrays("path.dat", py_path, ref_path)

    if args.py_solution and args.ref_solution:
        py_solution = np.loadtxt(args.py_solution)
        ref_solution = np.loadtxt(args.ref_solution)
        _compare_arrays("solution.dat", py_solution, ref_solution)

    if args.plot:
        _plot_path(
            ref_path=ref_path,
            py_path=py_path,
            output_index=args.output_index,
            label_ref=args.label_ref,
            label_py=args.label_py,
            title=args.title,
            output_path=Path(args.plot),
            use_abs=not args.no_abs,
        )


if __name__ == "__main__":
    main()
