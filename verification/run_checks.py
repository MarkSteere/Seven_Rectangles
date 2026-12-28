"""Run all checks in this directory with a single standard Python 3.10+ command."""

import subprocess, sys
from pathlib import Path

root = Path(__file__).resolve().parent
for filename in (
    "check_points.py",
    "cuts.py",
    "five_crossings.py",
    "potential.py",
    "slabs.py",
    "sevenfold_steps.py",
    "local_117.py",
    "full_arrangement.py",
):
    print("---", filename, "---", flush=True)
    subprocess.run([sys.executable, "-B", filename], cwd=root, check=True)
