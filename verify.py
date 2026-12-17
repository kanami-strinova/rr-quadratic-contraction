"""Run the proofs' finite checks in isolated Python processes."""

import subprocess
import sys
from pathlib import Path


def main():
    if sys.version_info < (3, 10):
        raise SystemExit("Python 3.10 or later required.")
    folder = Path(__file__).resolve().parent
    scripts = (
        "checks/check_constants.py",
        "checks/check_deletion.py",
        "checks/check_noise.py",
        "checks/check_epochs.py",
        "notes/check_contraction.py",
        "notes/check_witness.py",
        "notes/check_tree.py",
    )
    for script in scripts:
        print(f"\nRunning {script}", flush=True)
        subprocess.run([sys.executable, "-I", "-S", "-B", str(folder / script)], check=True)
    print(f"\nAll {len(scripts)} checks passed.")


if __name__ == "__main__":
    main()
