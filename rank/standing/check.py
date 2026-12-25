"""Run all five standing-wave checks in isolated processes."""
import subprocess
import sys
from pathlib import Path


def main():
    root = Path(__file__).resolve().parent
    scripts = ("quadratic.py", "einstein.py", "cubic.py", "cubic_witness.py",
               "einstein_chiral.py")
    for name in scripts:
        print(f"\n== {name} ==", flush=True)
        subprocess.run([sys.executable, "-I", "-B", str(root / name)], cwd=root, check=True)
    print("\nAll five symbolic checks passed.")


if __name__ == "__main__":
    main()
