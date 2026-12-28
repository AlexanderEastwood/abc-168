#!/bin/sh
# With a prepared Mathlib cache, run sh verify.sh from any directory.
set -eu
cd "$(dirname "$0")"
root="$PWD"
python3 -IB -S - <<'PY'
from pathlib import Path
import hashlib,subprocess,sys
for row in Path('SHA256SUMS').read_text().splitlines():
    h,f=row.split('  ',1)
    if hashlib.sha256(Path(f).read_bytes()).hexdigest()!=h:
        raise SystemExit('Checksum mismatch: '+f)
for name in ('SwarmAttack','GapAttack'):
    r=subprocess.check_output([sys.executable,'-IB','-S','checks/'+name+'.py'])
    if r!=Path('checks/'+name+'.txt').read_bytes():
        raise SystemExit('Independent check did not reproduce: '+name)
print('Checksums and rational replay passed.')
PY
cd "${MATHLIB_PROJECT:-$root/proof}"
export LEAN_PATH="$(lake env printenv LEAN_PATH)"
export LEAN_BIN="$(lake env which lean)"
python3 -IB -S "$root/proof/build.py"
