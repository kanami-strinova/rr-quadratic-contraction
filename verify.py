"""Run the exact checks in isolated Python processes."""

import subprocess
import sys
from pathlib import Path


def main():
    if sys.version_info < (3, 10):
        raise SystemExit("Python 3.10 or later required.")
    folder = Path(__file__).resolve().parent / "checks"
    for script in ("check_constants.py", "check_deletion.py", "check_noise.py", "check_epochs.py"):
        print(f"\nRunning {script}", flush=True)
        subprocess.run([sys.executable, "-I", "-S", "-B", str(folder / script)], check=True)
    print("\nAll four checks passed.")


if __name__ == "__main__":
    main()
