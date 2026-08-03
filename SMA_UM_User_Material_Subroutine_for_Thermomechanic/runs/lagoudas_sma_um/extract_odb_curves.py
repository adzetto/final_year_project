from __future__ import annotations

import csv
from pathlib import Path

from abaqusConstants import CENTROID
from odbAccess import openOdb


ROOT = Path(__file__).resolve().parent
JOBS_DIR = ROOT / "jobs"
OUTPUT_DIR = ROOT / "extracted"


def average_component(field_output, region, label):
    subset = field_output.getSubset(region=region, position=CENTROID)
    index = subset.componentLabels.index(label)
    values = [value.data[index] for value in subset.values]
    return sum(values) / float(len(values))


def average_scalar(field_output, region):
    subset = field_output.getSubset(region=region, position=CENTROID)
    values = [float(value.data) for value in subset.values]
    return sum(values) / float(len(values))


def extract_uniaxial(odb_path: Path, writer) -> None:
    odb = openOdb(str(odb_path))
    instance = list(odb.rootAssembly.instances.values())[0]
    elset = instance.elementSets["ELOUT"]

    total_time = 0.0
    for step_index, step_name in enumerate(sorted(odb.steps.keys()), start=1):
        step = odb.steps[step_name]
        for frame_index, frame in enumerate(step.frames):
            fields = frame.fieldOutputs
            if "S" not in fields or "E" not in fields or "TEMP" not in fields:
                continue

            writer.writerow(
                {
                    "step_index": step_index,
                    "step_name": step_name,
                    "frame_index": frame_index,
                    "step_time": frame.frameValue,
                    "total_time": total_time + frame.frameValue,
                    "S33": average_component(fields["S"], elset, "S33"),
                    "E33": average_component(fields["E"], elset, "E33"),
                    "TEMP": average_scalar(fields["TEMP"], elset),
                }
            )

        total_time += step.timePeriod

    odb.close()


def infer_torque_components(field_output):
    labels = list(field_output.componentLabels)
    axial = "S22" if "S22" in labels else labels[0]
    preferred = ["S23", "S12", "S13"]
    shear_candidates = [label for label in preferred if label in labels and label != axial]
    if not shear_candidates:
        shear_candidates = [label for label in labels if label.startswith("S") and label != axial]
    shear = shear_candidates[0]
    return axial, shear


def extract_multiload(odb_path: Path, writer) -> None:
    odb = openOdb(str(odb_path))
    instance = list(odb.rootAssembly.instances.values())[0]
    elset = instance.elementSets["ELOUT"]

    total_time = 0.0
    axial_label = None
    shear_label = None

    for step_index, step_name in enumerate(sorted(odb.steps.keys()), start=1):
        step = odb.steps[step_name]
        for frame_index, frame in enumerate(step.frames):
            fields = frame.fieldOutputs
            if "S" not in fields:
                continue

            if axial_label is None or shear_label is None:
                axial_label, shear_label = infer_torque_components(fields["S"])

            writer.writerow(
                {
                    "step_index": step_index,
                    "step_name": step_name,
                    "frame_index": frame_index,
                    "step_time": frame.frameValue,
                    "total_time": total_time + frame.frameValue,
                    "axial_label": axial_label,
                    "shear_label": shear_label,
                    "axial_stress": average_component(fields["S"], elset, axial_label),
                    "shear_stress": average_component(fields["S"], elset, shear_label),
                }
            )

        total_time += step.timePeriod

    odb.close()


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    for odb_path in sorted(JOBS_DIR.glob("*/*.odb")):
        out_path = OUTPUT_DIR / f"{odb_path.stem}.csv"
        if "multiload" in odb_path.stem:
            fieldnames = [
                "step_index",
                "step_name",
                "frame_index",
                "step_time",
                "total_time",
                "axial_label",
                "shear_label",
                "axial_stress",
                "shear_stress",
            ]
            with out_path.open("w", newline="") as fh:
                writer = csv.DictWriter(fh, fieldnames=fieldnames)
                writer.writeheader()
                extract_multiload(odb_path, writer)
        else:
            fieldnames = [
                "step_index",
                "step_name",
                "frame_index",
                "step_time",
                "total_time",
                "S33",
                "E33",
                "TEMP",
            ]
            with out_path.open("w", newline="") as fh:
                writer = csv.DictWriter(fh, fieldnames=fieldnames)
                writer.writeheader()
                extract_uniaxial(odb_path, writer)

        print(out_path)


if __name__ == "__main__":
    main()
