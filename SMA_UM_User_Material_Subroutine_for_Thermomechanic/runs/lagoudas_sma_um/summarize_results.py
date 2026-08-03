from __future__ import annotations

import csv
from pathlib import Path

import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parent
EXTRACTED_DIR = ROOT / "extracted"
PLOTS_DIR = ROOT / "plots"
SUMMARY_PATH = ROOT / "result_summary.md"

MODEL_ORDER = ["exp", "poly", "cos"]
MODEL_LABELS = {
    "exp": "Exponential",
    "poly": "Polynomial",
    "cos": "Cosine",
}


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open() as fh:
        return list(csv.DictReader(fh))


def as_float(rows: list[dict[str, str]], key: str) -> list[float]:
    return [float(row[key]) for row in rows]


def end_of_step(rows: list[dict[str, str]], step_index: int) -> dict[str, str]:
    step_rows = [row for row in rows if int(row["step_index"]) == step_index]
    return step_rows[-1]


def plot_test1() -> list[str]:
    fig, ax = plt.subplots(figsize=(7, 5))
    lines = ["## Test 1: Pseudoelasticity", ""]
    for model in MODEL_ORDER:
        rows = read_rows(EXTRACTED_DIR / f"test1_pseudoelasticity_{model}.csv")
        stress = [value / 1.0e6 for value in as_float(rows, "S33")]
        strain = as_float(rows, "E33")
        ax.plot(strain, stress, label=MODEL_LABELS[model])

        end_load = end_of_step(rows, 1)
        end_unload = end_of_step(rows, 2)
        lines.append(
            f"- {MODEL_LABELS[model]}: max stress {max(stress):.1f} MPa, "
            f"max strain {max(strain):.5f}, unload-end strain {float(end_unload['E33']):.6f}"
        )

    ax.set_title("Test 1: Pseudoelasticity")
    ax.set_xlabel("Axial strain E33")
    ax.set_ylabel("Axial stress S33 [MPa]")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "test1_pseudoelasticity.png", dpi=180)
    plt.close(fig)
    lines.append("")
    return lines


def plot_test2() -> list[str]:
    fig, ax = plt.subplots(figsize=(7, 5))
    lines = ["## Test 2: Shape Memory Effect", ""]
    for model in MODEL_ORDER:
        rows = read_rows(EXTRACTED_DIR / f"test2_sme_{model}.csv")
        stress = [value / 1.0e6 for value in as_float(rows, "S33")]
        strain = as_float(rows, "E33")
        ax.plot(strain, stress, label=MODEL_LABELS[model])

        end_load = end_of_step(rows, 1)
        end_unload = end_of_step(rows, 2)
        end_heat = end_of_step(rows, 3)
        lines.append(
            f"- {MODEL_LABELS[model]}: load-end strain {float(end_load['E33']):.5f}, "
            f"residual strain after unload {float(end_unload['E33']):.5f}, "
            f"strain after heating {float(end_heat['E33']):.6f}"
        )

    ax.set_title("Test 2: Shape Memory Effect")
    ax.set_xlabel("Axial strain E33")
    ax.set_ylabel("Axial stress S33 [MPa]")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "test2_sme.png", dpi=180)
    plt.close(fig)
    lines.append("")
    return lines


def plot_test3() -> list[str]:
    fig, ax = plt.subplots(figsize=(7, 5))
    lines = ["## Test 3: Thermal Transformation", ""]
    for model in MODEL_ORDER:
        rows = read_rows(EXTRACTED_DIR / f"test3_titr_{model}.csv")
        temp = as_float(rows, "TEMP")
        strain = as_float(rows, "E33")
        ax.plot(strain, temp, label=MODEL_LABELS[model])

        end_load = end_of_step(rows, 1)
        end_cool = end_of_step(rows, 2)
        end_heat = end_of_step(rows, 3)
        end_unload = end_of_step(rows, 4)
        lines.append(
            f"- {MODEL_LABELS[model]}: strain after load {float(end_load['E33']):.6f}, "
            f"peak cooled strain {float(end_cool['E33']):.5f}, "
            f"reheated strain {float(end_heat['E33']):.6f}, "
            f"final strain {float(end_unload['E33']):.6f}"
        )

    ax.set_title("Test 3: Thermal Transformation")
    ax.set_xlabel("Axial strain E33")
    ax.set_ylabel("Temperature [K]")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "test3_titr.png", dpi=180)
    plt.close(fig)
    lines.append("")
    return lines


def plot_test4() -> list[str]:
    rows = read_rows(EXTRACTED_DIR / "test4_multiload_poly.csv")
    total_time = as_float(rows, "total_time")
    axial = [value / 1.0e6 for value in as_float(rows, "axial_stress")]
    shear = [value / 1.0e6 for value in as_float(rows, "shear_stress")]

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(total_time, axial, label="Axial stress")
    ax.plot(total_time, shear, label="Shear stress")
    ax.set_title("Test 4: Torque Tube")
    ax.set_xlabel("Loading parameter / total time")
    ax.set_ylabel("Stress [MPa]")
    ax.grid(True, alpha=0.3)
    ax.legend()
    fig.tight_layout()
    fig.savefig(PLOTS_DIR / "test4_multiload.png", dpi=180)
    plt.close(fig)

    end_torsion = end_of_step(rows, 1)
    end_tension = end_of_step(rows, 2)
    return [
        "## Test 4: Torque Tube",
        "",
        "- Polynomial model only.",
        f"- End of torsion step: axial {float(end_torsion['axial_stress'])/1.0e6:.3f} MPa, "
        f"shear {float(end_torsion['shear_stress'])/1.0e6:.3f} MPa.",
        f"- End of axial loading step: axial {float(end_tension['axial_stress'])/1.0e6:.3f} MPa, "
        f"shear {float(end_tension['shear_stress'])/1.0e6:.3f} MPa.",
        "",
    ]


def main() -> None:
    PLOTS_DIR.mkdir(parents=True, exist_ok=True)

    lines = [
        "# Lagoudas SMA_UM Reproduction Summary",
        "",
        "Generated from the Abaqus 2024 runs in this directory.",
        "",
    ]
    lines.extend(plot_test1())
    lines.extend(plot_test2())
    lines.extend(plot_test3())
    lines.extend(plot_test4())

    SUMMARY_PATH.write_text("\n".join(lines), encoding="utf-8")
    print(SUMMARY_PATH)


if __name__ == "__main__":
    main()
