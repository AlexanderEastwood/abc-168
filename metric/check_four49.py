"""Exact supplementary checks for four49.md."""
from math import isqrt
from pathlib import Path
import runpy

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

data = runpy.run_path(str(Path(__file__).with_name("check_orbit49.py")))
p, root, scale = (data[k] for k in ("P", "ROOT", "SCALE"))
assert all(p % d for d in range(2, isqrt(p)+1))
assert root**2 % p == 2
d = isqrt(2*scale*scale)
r = data["Box"](d, d+1)
for t, labels in [((6,1), [(3,-2), (17,12)]), ((1,8), [(3,2), (17,12)])]:
    a, b = (data["shear"](labels, [t], s*r)[t] for s in (1,-1))
    assert a.lo > b.hi
    print(t, "C+ exceeds C- by interval arithmetic")

coeff = []
for i in range(9):
    terms = [((3,2), 1+6*i), ((17,12), 8-i)]
    labels = [label for label,n in terms if n]
    t = tuple(n for label,n in terms if n)
    a,b = (data["reduced"](labels,t,s*root,p)[t] for s in (1,-1))
    coeff.append((a-b)*(-1)**(i//2) % p)
a,b = coeff[::2], coeff[1::2]
assert a[-1] and b[-1]
print("Even and odd parts modulo", p, a, b)
while b:
    while len(a) >= len(b):
        quotient = a[-1]*pow(b[-1],-1,p) % p
        for j,x in enumerate(b):
            k = j+len(a)-len(b)
            a[k] = (a[k]-quotient*x) % p
        while a and not a[-1]:
            a.pop()
    a,b = b,a
assert len(a)==1 and a[0]
print("No common polynomial factor modulo", p)
