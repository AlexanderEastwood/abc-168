"""Exact covariance of the unnormalized 18-column sector in transport.py."""
from sympy import diag, symbols, expand, cancel
from transport import X0, E0, k, h, r, U, t, cof, jac

# Spatial coordinates are rescaled by S, time by det S.
sx, sy, sz = scale = symbols("sx sy sz", positive=True)
m = sx*sy*sz
rename = {}
for s, x, e, z in zip(scale, X0, E0, k):
    rename[x], rename[e], rename[z] = x/s, e*s/m, z/s
T = diag(*[1/s for s in scale for _ in range(3)],
         *[s/m for s in scale for _ in range(3)])
C = diag(1/m,1/m,1/m,sx*sy/m**2,sx*sz/m**2,sy*sz/m**2,1/m**2)
R = diag(*[a*b/m**2 for i,a in enumerate(scale) for b in scale[i:]])

def check(M,N):
    assert all(expand(q)==0 for q in M.xreplace(rename)*T-N)

check(U,T*U/m)
for rows, factor in ((h,C),(r,R)):
    v = rows.subs(t,0)
    check(v, factor*v)
    v1 = rows.diff(t).subs(t,0)+v*U
    check(v1, factor*v1/m)

assert all(expand(p)==0 for p in cof(E0).xreplace(rename)-diag(*[1/s for s in scale])*cof(E0)/m)
dE = jac(X0)[::4,::4]*cof(-cof(X0))
assert all(expand(p)==0 for p in dE.xreplace(rename)-diag(*scale)*dE/m**2)
print("Fixed spatial and time changes preserve the background evolution.")
print("All sector rows, first derivatives and evolution transformations verified.")
