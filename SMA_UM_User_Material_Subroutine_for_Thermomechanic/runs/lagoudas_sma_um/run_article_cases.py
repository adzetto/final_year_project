from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parent
GENERATED_DIR = ROOT / "generated_cases"
JOBS_DIR = ROOT / "jobs"
UMAT = ROOT / "SMA_UM.f"
ABAQUS = Path(r"C:\SIMULIA\Commands\abq2024.bat")


def run_job(inp_path: Path) -> int:
    job_name = inp_path.stem
    job_dir = JOBS_DIR / job_name
    job_dir.mkdir(parents=True, exist_ok=True)

    shutil.copy2(inp_path, job_dir / inp_path.name)
    shutil.copy2(UMAT, job_dir / UMAT.name)

    cmd = [
        str(ABAQUS),
        f"job={job_name}",
        f"input={inp_path.name}",
        f"user={UMAT.name}",
        "ask_delete=OFF",
        "interactive",
    ]

    print(f"[run] {job_name}")
    completed = subprocess.run(cmd, cwd=job_dir)
    if completed.returncode != 0:
        return completed.returncode

    sta_path = job_dir / f"{job_name}.sta"
    odb_path = job_dir / f"{job_name}.odb"
    if not sta_path.exists() or not odb_path.exists():
        return 1

    return 0


def main(argv: list[str]) -> int:
    selected = set(argv[1:])
    jobs = sorted(GENERATED_DIR.glob("*.inp"))

    if selected:
        jobs = [job for job in jobs if job.stem in selected]

    if not jobs:
        print("No matching generated cases found.", file=sys.stderr)
        return 1

    failures = []
    for job in jobs:
        code = run_job(job)
        if code != 0:
            failures.append(job.stem)

    if failures:
        print("Failed jobs:", ", ".join(failures), file=sys.stderr)
        return 1

    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
