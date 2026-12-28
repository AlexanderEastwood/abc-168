"""Compile the local import closure in an empty directory, auditing printed axioms."""
from pathlib import Path
import concurrent.futures as cf
import os, shutil, subprocess, re, tempfile
src = Path(__file__).resolve().parent
units = (src / 'order.txt').read_text().split()
def run(dst, jobs):
    paths = os.environ["LEAN_PATH"]
    env = dict(os.environ, LEAN_PATH=str(dst) + os.pathsep + paths)
    lean = os.environ.get("LEAN_BIN", "lean")
    version = subprocess.check_output([lean, '--version'], text=True).strip()
    print(version, flush=True)
    assert 'version 4.35.0,' in version
    fs = {}
    def build(m, deps):
        for d in deps:
            d.result()
        r = subprocess.run([lean, '-DwarningAsError=true', '-o', m+'.olean', m+'.lean'],
                           env=env, cwd=dst, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, text=True)
        (dst/(m+'.log')).write_text(r.stdout)
        if r.returncode or re.search(r'sorryAx|Lean.ofReduceBool|Lean.trustCompiler', r.stdout):
            print(r.stdout, flush=True)
            raise RuntimeError(m)
        print('PASS',m,flush=True)
        return r.stdout
    with cf.ThreadPoolExecutor(jobs) as ex:
        for m in units:
            f = src / (m + '.lean')
            shutil.copyfile(f, dst/f.name)
            deps = [fs[p] for line in f.read_text().splitlines() if line.startswith("import ")
                    for p in line[7:].split('--')[0].split() if not p.startswith("Mathlib")]
            fs[m] = ex.submit(build, m, deps)
        logs = '\n'.join(f.result() for f in fs.values())
    audit = re.findall(r"'([^']+)' depends on axioms:\s*\[([^\]]*)\]", logs)
    for name, ax in audit:
        if not set(re.split(r',\s*',ax)) <= {'propext','Classical.choice','Quot.sound'}:
            raise RuntimeError((name, ax))
    names = {k for k,_ in audit} | set(re.findall(r"'([^']+)' does not depend on any axioms", logs))
    requested = set()
    for unit in units:
        requested.update(re.findall(r'^#print axioms (\S+)', (src/(unit+'.lean')).read_text(), re.M))
    required = {"FareyProfile.Seed." + t for t in ("minimal_sizes", "strong_sizes", "sign_sizes", "walk_test", "five_test_fails_iff", "reversing_examples", "arbitrary_blocks")}
    if names != requested or not required.issubset(names):
        raise RuntimeError(('Incomplete axiom audit', requested - names, names - requested))
    print(len(fs),'Lean files,',len(names),'named declarations audited')
    print(logs)
if __name__ == '__main__':
    with tempfile.TemporaryDirectory() as dst:
        run(Path(dst),int(os.environ.get('JOBS','2')))
