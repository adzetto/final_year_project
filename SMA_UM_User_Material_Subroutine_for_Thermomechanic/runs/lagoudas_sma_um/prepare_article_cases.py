from __future__ import annotations

import re
from pathlib import Path


ROOT = Path(__file__).resolve().parent
SOURCE_DIR = ROOT.parents[1] / "abaqus-sma" / "Lagoudas" / "SMA_UM"
OUTPUT_DIR = ROOT / "generated_cases"

MODEL_LABELS = {
    1: "exp",
    2: "poly",
    3: "cos",
}

CASE_MATRIX = [
    ("test1_pseudoelasticity", "SMA_pseudoelasticity.inp", [1, 2, 3]),
    ("test2_sme", "SMA_sme.inp", [1, 2, 3]),
    ("test3_titr", "SMA_TiTr.inp", [1, 2, 3]),
    ("test4_multiload", "Multi_load.inp", [2]),
]

MULTILOAD_NODE_BLOCK = """* NODE , NSET = NALL
1, 2.5E-3, 0.0
2, 3.17E-3, 0.0
3, 3.17E-3, 0.67E-3
4, 2.5E-3, 0.67E-3
5, 2.835E-3, 0.0
6, 3.17E-3, 0.335E-3
7, 2.835E-3, 0.67E-3
8, 2.5E-3, 0.335E-3"""


def normalize_input(text: str) -> str:
    text = text.replace("* USER MATERIAL , CONSTA =24", "* USER MATERIAL , CONSTANTS =24")
    text = text.replace("* USER MATERIAL , CONSTA=24", "* USER MATERIAL , CONSTANTS=24")

    if re.match(r"^\s*[^*].*", text):
        text = "* HEADING\n" + text

    if text.rstrip().endswith("* ELEMENT OUTP"):
        text = text[: text.rfind("* ELEMENT OUTP")] + (
            "* ELEMENT OUTPUT , ELSET = ELOUT , POSITION = CENTROIDAL\n"
            "TEMP , S , E , SDV\n"
            "* END STEP\n"
        )

    text = text.replace(
        "*Element Output, directions=YES\nS, SDV",
        "*Element Output, directions=YES\nS, E, TEMP, SDV",
    )
    text = text.replace(
        "TEMP , S , E",
        "TEMP , S , E , SDV",
    )
    text = text.replace("TEMP , S , E , SDV , SDV", "TEMP , S , E , SDV")
    text = re.sub(
        r"\* NODE\s*,\s*NSET\s*=\s*NALL[\s\S]*?\* ELEMENT\s*,\s*TYPE\s*=\s*CGAX8\s*,\s*ELSET\s*=\s*ELALL",
        MULTILOAD_NODE_BLOCK + "\n* ELEMENT , TYPE = CGAX8 , ELSET = ELALL",
        text,
        count=1,
    )

    return text


def set_model(text: str, model: int) -> str:
    updated, count = re.subn(
        r"(?m)^(\s*1\.0\s*,\s*)[123](?:\.0)?(\s*,)",
        rf"\g<1>{model}.0\2",
        text,
        count=1,
    )
    if count != 1:
        raise RuntimeError(f"Could not set model={model} in input file")
    return updated


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    for case_name, source_name, models in CASE_MATRIX:
        source_text = (SOURCE_DIR / source_name).read_text(encoding="utf-8", errors="ignore")
        normalized = normalize_input(source_text)

        for model in models:
            stem = f"{case_name}_{MODEL_LABELS[model]}"
            target = OUTPUT_DIR / f"{stem}.inp"
            target.write_text(set_model(normalized, model), encoding="utf-8")
            print(target)


if __name__ == "__main__":
    main()
