"""Verify source checksums and rational checks, then build all three packages from scratch."""
from pathlib import Path
import hashlib, os, re, shutil, subprocess, sys, tempfile

root = Path(__file__).resolve().parent
pairs = root.parent/'farey-pairs'
base = Path(os.environ['FAREY_BASE']).resolve()


def digest(file):
    return hashlib.sha256(file.read_bytes()).hexdigest()


def verify():
    for line in (root/'SHA256SUMS').read_text().splitlines():
        checksum, name = line.split('  ', 1)
        f = base / name[5:] if name.startswith('base/') else pairs / name[6:] if name.startswith('pairs/') else root / name
        if digest(f) != checksum:
            raise SystemExit('Checksum mismatch for ' + name)
    for script in ('GrowthAttack', 'BoundaryAttack'):
        stem = root / 'checks' / script
        actual = subprocess.check_output([sys.executable, '-IB', '-S', str(stem)+'.py'])
        if actual != stem.with_suffix('.txt').read_bytes():
            raise RuntimeError('Unexpected rational check output for ' + script)
    print('Source checksums and exact rational checks passed.', flush=True)


def combined_build(stage):
    # The earlier build script assembles the import closure and audits every
    # printed declaration. Feed it the union, with no precompiled local modules.
    order = []
    for src in (base/'proof', pairs/'proof', root/'proof'):
        names = (src/'order.txt').read_text().split()
        if set(names) != {p.stem for p in src.glob('*.lean')}:
            raise RuntimeError('Source list mismatch in ' + str(src))
        for name in names:
            if name in order:
                raise RuntimeError('Duplicate module ' + name)
            order.append(name)
            f = src/(name+'.lean')
            if re.search(r'\b(sorry|admit|native_decide|sorryAx)\b|^\s*axiom\s', f.read_text(), re.M):
                raise RuntimeError('Review source ' + str(f))
            shutil.copyfile(f, stage/f.name)
    (stage/'order.txt').write_text('\n'.join(order)+'\n')
    shutil.copyfile(base/'proof/build.py', stage/'build.py')
    p = subprocess.run([sys.executable, '-IB', '-S', str(stage/'build.py')],
                       text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    print(p.stdout)
    p.check_returncode()
    for name in ('no_nonvacuous', 'reverses_iff', 'allowed_iff_reverses',
                 'minimal_iff', 'superlinear', 'feasible_blocked', 'landing', 'target', 'sharp_base'):
        if "'FareyProfile.Growth." + name + "' depends on axioms:" not in p.stdout:
            raise RuntimeError('Missing axiom report for ' + name)
    for name in ('gap_disappears', 'all_positive_sizes', 'through_five',
                 'large_reverses', 'unbounded_minimum', 'changed_pair',
                 'positive_endpoint_reverses'):
        if "'FareyProfile.Vary." + name + "' depends on axioms:" not in p.stdout:
            raise RuntimeError('Missing axiom report for ' + name)


if __name__ == '__main__':
    verify()
    with tempfile.TemporaryDirectory() as tmp:
        combined_build(Path(tmp))
