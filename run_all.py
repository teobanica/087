"""Run each calculation in its own Python interpreter."""
from pathlib import Path
import subprocess
import sys


def main():
    root = Path(__file__).resolve().parent
    review = root / "review"
    scripts = [root / "check_jump.py", *sorted(review.glob("check_*.py")),
               review / "corner_probability.py"]
    if len(scripts) != 10:
        raise RuntimeError("The checks directory is incomplete.")
    for script in scripts:
        print("=====", script.relative_to(root), flush=True)
        subprocess.run([sys.executable, "-B", script.name], cwd=script.parent, check=True)
    print("All 10 checks passed.")


if __name__ == "__main__":
    main()
