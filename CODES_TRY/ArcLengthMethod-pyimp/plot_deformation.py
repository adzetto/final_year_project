"""Animate deformations and load-path comparisons for arc-length results."""

from __future__ import annotations

import argparse
import shutil
from pathlib import Path

import numpy as np

from .io import load_model


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="Animate deformations and plot load-factor vs displacement using scienceplots/LaTeX."
    )
    parser.add_argument(
        "--input",
        default="input_LeeFrame-nelem20.txt",
        help="Input file (default: input_LeeFrame-nelem20.txt).",
    )
    parser.add_argument(
        "--path",
        default="pyimp/out_lee/path.dat",
        help="path.dat file from Python solver.",
    )
    parser.add_argument(
        "--solution",
        default="pyimp/out_lee/solution.dat",
        help="solution.dat file from Python solver.",
    )
    parser.add_argument(
        "--output",
        default="pyimp/out_lee/lee_frame.mp4",
        help="Output MP4 file.",
    )
    parser.add_argument(
        "--path-plot",
        default="pyimp/out_lee/lee_frame_path.png",
        help="Output load-path plot image.",
    )
    parser.add_argument(
        "--output-index",
        type=int,
        default=2,
        help="1-based output column from path.dat (default: 2).",
    )
    parser.add_argument(
        "--scale",
        type=float,
        default=1.0,
        help="Displacement scale factor for deformation plot.",
    )
    parser.add_argument(
        "--fps",
        type=int,
        default=20,
        help="Frames per second for the animation.",
    )
    parser.add_argument(
        "--frame-step",
        type=int,
        default=1,
        help="Stride for animation frames (default: 1).",
    )
    parser.add_argument(
        "--no-abs",
        action="store_true",
        help="Do not use absolute value for output displacement.",
    )
    parser.add_argument(
        "--no-latex",
        action="store_true",
        help="Disable LaTeX rendering.",
    )
    parser.add_argument(
        "--title",
        default="Lee frame load path",
        help="Plot title.",
    )
    return parser


def _load_history(
    path_file: Path, solution_file: Path, neq: int
) -> tuple[np.ndarray, np.ndarray]:
    path_data = np.loadtxt(path_file)
    solution = np.loadtxt(solution_file)

    nsteps = path_data.shape[0]
    expected = nsteps * neq
    if solution.size != expected:
        raise ValueError(
            f"solution.dat length mismatch: expected {expected}, got {solution.size}."
        )

    disp_history = solution.reshape((nsteps, neq))
    return path_data, disp_history


def _axis_limits(
    coords: np.ndarray, disp_history: np.ndarray, ndof: int, scale: float
) -> tuple[float, float, float, float]:
    nsteps = disp_history.shape[0]
    nnode = coords.shape[0]

    disp_nodes = disp_history.reshape((nsteps, nnode, ndof))
    x_hist = coords[:, 0][None, :] + scale * disp_nodes[:, :, 0]
    y_hist = coords[:, 1][None, :] + scale * disp_nodes[:, :, 1]

    xmin, xmax = float(x_hist.min()), float(x_hist.max())
    ymin, ymax = float(y_hist.min()), float(y_hist.max())

    pad = 0.05 * max(xmax - xmin, ymax - ymin)
    return xmin - pad, xmax + pad, ymin - pad, ymax + pad


def _setup_style(use_latex: bool) -> None:
    import matplotlib.pyplot as plt
    import scienceplots  # noqa: F401

    plt.style.use(["science", "grid"])

    latex_ok = use_latex and shutil.which("latex") is not None
    plt.rcParams.update(
        {
            "text.usetex": latex_ok,
            "font.family": "serif",
            "mathtext.fontset": "cm",
            "axes.formatter.use_mathtext": True,
        }
    )


def _make_labels(model, output_index: int, use_abs: bool) -> tuple[str, str]:
    if output_index < 1 or output_index > len(model.output_dofs):
        raise ValueError("output-index is out of range for this model")

    dof_index = int(model.output_dofs[output_index - 1])
    node_id = dof_index // model.ndof + 1
    local_dof = dof_index % model.ndof + 1

    if use_abs:
        x_label = f"$|u_{{{node_id},{local_dof}}}|$"
    else:
        x_label = f"$u_{{{node_id},{local_dof}}}$"

    return x_label, "$\\lambda$"


def _plot_path(
    path_data: np.ndarray,
    output_index: int,
    use_abs: bool,
    title: str,
    out_path: Path,
    x_label: str,
    y_label: str,
) -> None:
    import matplotlib.pyplot as plt

    output = path_data[:, output_index]
    if use_abs:
        output = np.abs(output)

    load_factor = path_data[:, 0]

    fig, ax = plt.subplots(figsize=(4.5, 4.0))
    ax.plot(output, load_factor, "o-", markersize=3, linewidth=1.2)
    ax.set_xlabel(x_label)
    ax.set_ylabel(y_label)
    ax.set_title(title)
    ax.grid(True, alpha=0.3)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def _animate(
    model,
    path_data: np.ndarray,
    disp_history: np.ndarray,
    output_index: int,
    use_abs: bool,
    output: Path,
    title: str,
    scale: float,
    fps: int,
    frame_step: int,
) -> None:
    if shutil.which("ffmpeg") is None:
        raise SystemExit("ffmpeg is required to write MP4 files.")

    import matplotlib.pyplot as plt
    from matplotlib.animation import FFMpegWriter, FuncAnimation

    x_label, y_label = _make_labels(model, output_index, use_abs)

    output_vals = path_data[:, output_index]
    if use_abs:
        output_vals = np.abs(output_vals)
    load_vals = path_data[:, 0]

    elem_nodes = model.elem_conn[:, 2:4].astype(int)
    nsteps = path_data.shape[0]
    nnode = model.coords.shape[0]

    xmin, xmax, ymin, ymax = _axis_limits(model.coords, disp_history, model.ndof, scale)

    fig, (ax_shape, ax_path) = plt.subplots(
        1, 2, figsize=(10.0, 4.5), gridspec_kw={"width_ratios": [2.0, 1.0]}
    )

    ax_shape.set_aspect("equal", adjustable="box")
    ax_shape.set_xlim(xmin, xmax)
    ax_shape.set_ylim(ymin, ymax)
    ax_shape.set_xlabel("x")
    ax_shape.set_ylabel("y")
    ax_shape.set_title("Deformation")

    ax_path.plot(output_vals, load_vals, "-", color="0.3", linewidth=1.0)
    (current_point,) = ax_path.plot([], [], "o", color="tab:red", markersize=4)
    ax_path.set_xlabel(x_label)
    ax_path.set_ylabel(y_label)
    ax_path.set_title(title)
    ax_path.grid(True, alpha=0.3)

    ax_shape.plot(
        model.coords[:, 0], model.coords[:, 1], "o", color="0.7", markersize=2
    )
    undeformed_lines = []
    for n1, n2 in elem_nodes:
        (line,) = ax_shape.plot(
            [model.coords[n1, 0], model.coords[n2, 0]],
            [model.coords[n1, 1], model.coords[n2, 1]],
            color="0.8",
            linewidth=1.0,
        )
        undeformed_lines.append(line)

    deformed_lines = []
    for _ in elem_nodes:
        (line,) = ax_shape.plot([], [], color="tab:blue", linewidth=1.5)
        deformed_lines.append(line)

    info_text = ax_shape.text(
        0.02,
        0.95,
        "",
        transform=ax_shape.transAxes,
        va="top",
        ha="left",
    )

    frames = list(range(0, nsteps, max(frame_step, 1)))

    def update(frame_index: int):
        disp = disp_history[frame_index].reshape((nnode, model.ndof))
        x_def = model.coords[:, 0] + scale * disp[:, 0]
        y_def = model.coords[:, 1] + scale * disp[:, 1]

        for line, (n1, n2) in zip(deformed_lines, elem_nodes):
            line.set_data([x_def[n1], x_def[n2]], [y_def[n1], y_def[n2]])

        current_point.set_data([output_vals[frame_index]], [load_vals[frame_index]])

        info_text.set_text(
            f"step {frame_index + 1}/{nsteps}\n"
            f"load $\\lambda$ = {load_vals[frame_index]:.3f}\n"
            f"scale = {scale:g}"
        )

        return deformed_lines + [current_point, info_text]

    anim = FuncAnimation(fig, update, frames=frames, interval=1000 / fps, blit=False)

    output.parent.mkdir(parents=True, exist_ok=True)
    writer = FFMpegWriter(fps=fps, bitrate=2000)
    anim.save(output, writer=writer, dpi=200)
    plt.close(fig)


def main() -> None:
    args = build_parser().parse_args()

    input_path = Path(args.input)
    path_file = Path(args.path)
    solution_file = Path(args.solution)

    model = load_model(input_path)
    path_data, disp_history = _load_history(path_file, solution_file, model.neq)

    _setup_style(use_latex=not args.no_latex)

    output_index = args.output_index
    if output_index < 1 or output_index >= path_data.shape[1]:
        raise ValueError("output-index is out of range for path.dat columns")

    x_label, y_label = _make_labels(model, output_index, not args.no_abs)

    _plot_path(
        path_data=path_data,
        output_index=output_index,
        use_abs=not args.no_abs,
        title=args.title,
        out_path=Path(args.path_plot),
        x_label=x_label,
        y_label=y_label,
    )

    _animate(
        model=model,
        path_data=path_data,
        disp_history=disp_history,
        output_index=output_index,
        use_abs=not args.no_abs,
        output=Path(args.output),
        title=args.title,
        scale=args.scale,
        fps=args.fps,
        frame_step=args.frame_step,
    )


if __name__ == "__main__":
    main()
