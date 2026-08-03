"""Command line entrypoint for running the arc-length solver."""

from __future__ import annotations

import argparse
from pathlib import Path

from .arc_length import run_arclength
from .io import load_model, write_path, write_solution
from .solver import ArcLengthSettings


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Run the arc-length solver (Python/Numpy port)."
    )
    parser.add_argument("input", help="Input file (same format as the MATLAB version).")
    parser.add_argument(
        "--max-iters", type=int, default=10, help="Max Newton iterations per load step."
    )
    parser.add_argument(
        "--tol",
        type=float,
        default=1.0e-6,
        help="Convergence tolerance on residual norm.",
    )
    parser.add_argument(
        "--output-dir",
        default=".",
        help="Directory to write solution.dat and path.dat.",
    )
    parser.add_argument(
        "--quiet", action="store_true", help="Suppress iteration output."
    )
    return parser


def main() -> None:
    parser = build_parser()
    args = parser.parse_args()

    model = load_model(args.input)
    settings = ArcLengthSettings(tol=args.tol)

    result = run_arclength(
        model,
        max_iters=args.max_iters,
        settings=settings,
        verbose=not args.quiet,
    )

    output_dir = Path(args.output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    write_solution(output_dir / "solution.dat", result.disp_history)
    write_path(output_dir / "path.dat", result.load_factors, result.output_history)


if __name__ == "__main__":
    main()
