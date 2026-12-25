"""Run all six standalone calculations without importing local modules."""
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
CHECKS = ("gauge.py", "polar.py", "phase.py", "xy.py", "audit.py", "forms.py")

if __name__ == "__main__":
    for script in CHECKS:
        print(f"=== {script} ===", flush=True)
        subprocess.run([sys.executable, "-I", script], check=True, cwd=ROOT)
