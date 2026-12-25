"""Run with CPython 3.12, python-flint 0.9.0, sympy 1.14.0."""

from pathlib import Path
import sys, subprocess

root = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")
tests = [
    ("finite", "compare_series.py", "series.txt"),
    ("finite", "exterior.py", "exterior.txt"),
    ("finite", "axis_vector.py", "axis_vector.txt"),
    ("finite", "bound.py", "results.txt"),
    ("finite", "certificate.py", "certificate.txt"),
    (".", "special.py", "special.txt"),
    ("forms", "forms519.py", "results.txt"),
    ("forms", "minors.py", "minors.json"),
    (".", "crosscheck.py", "compare.txt"),
    ("auditfour", "check.py", "check.txt"),
]
for d, script, output in tests:
    sub = root / d
    run = subprocess.run(
        [sys.executable, "-B", script], cwd=sub, stdout=subprocess.PIPE, check=True
    )
    actual = run.stdout.decode().replace("\r\n", "\n")
    out = sub / output
    if not out.exists():
        raise RuntimeError(f"Missing expected output for {script}")
    assert actual == out.read_text(), script
    print("PASS", d, script, flush=True)
print("All ten checks reproduced.")
