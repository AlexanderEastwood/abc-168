"""Run the algebra checks for the two-direction selection argument."""
import subprocess
import sys
from pathlib import Path


def main():
    here = Path(__file__).resolve().parent
    for name in ("onepattern.py", "cone.py", "limits.py"):
        print(f"== {name} ==", flush=True)
        subprocess.run([sys.executable, "-I", "-B", str(here / name)], cwd=here, check=True)
    print("All three algebra checks passed.")


if __name__ == "__main__":
    main()
