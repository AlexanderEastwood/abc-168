"""Replay every certificate and compare with the included output."""
import subprocess
import sys
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O so assertions are checked.")
here = Path(__file__).resolve().parent
scripts = sorted(p.name[:-12] for p in here.glob("*_results.txt"))
assert set(scripts) == set("generic principal transport isotropy rechart phases plane propagation axial transverse contact countertests crosscheck sharp multipliers spatial symbolic formal covariant fields smooth jets normal effective noncommuting four loss rayloss blockloss otherfive axialcondition axisprofile oblique offset cone directions lattices rotation extremes".split())
def replay(name):
    result = subprocess.run([sys.executable, "-B", name+".py"], cwd=here,
                            text=True, stdout=subprocess.PIPE, check=True)
    if result.stdout.strip() != (here/(name+"_results.txt")).read_text().strip():
        raise RuntimeError(name+" output mismatch\n"+result.stdout)
    return name

# Keep the output deterministic while running independent checks concurrently.
from concurrent.futures import ThreadPoolExecutor
with ThreadPoolExecutor(max_workers=3) as pool:
    for name in pool.map(replay, scripts):
        print("PASS", name, flush=True)
print("All",len(scripts),"certificates replayed.")
