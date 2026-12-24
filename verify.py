"""Reproduce all six sets of checks and verify the diagram offline."""
import difflib
from pathlib import Path
import subprocess
import sys
from probes.draw_cycles import draw

ROOT = Path(__file__).resolve().parent
CASES = (
    ('arithmetic/returns.py', 'results.txt'),
    ('probes/probe.py', 'checks.txt'),
    ('dynamics/check_dynamics.py', 'results.txt'),
    ('response/check_response.py', 'results.txt'),
    ('symmetry/check.py', 'results.txt'),
    ('surface/surface_check.py', 'surface_check.txt'),
)

def main():
    if not __debug__ or sys.version_info < (3, 10):
        raise SystemExit('Use Python 3.10+ without -O.')
    for name, output in CASES:
        script = ROOT / name
        expected = script.with_name(output).read_text(encoding='utf-8')
        got = subprocess.run([sys.executable, '-I', '-B', str(script)],
                             cwd=script.parent, text=True, stdout=subprocess.PIPE,
                             check=True).stdout
        if got.splitlines() != expected.splitlines():
            print(''.join(difflib.unified_diff(expected.splitlines(True),
                                               got.splitlines(True))))
            raise SystemExit('Unexpected output from '+name)
        print('PASS', name)
    assert draw()==(ROOT/'probes/cycles.svg').read_text(encoding='utf-8')
    print('PASS probes/cycles.svg')

if __name__ == '__main__':
    main()
