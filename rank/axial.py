"""Exact rank-26 certificates for a wave along a principal axis.
Run alongside ranks.py using Python 3 and SymPy, with assertions enabled.
"""
from sympy import symbols, cancel, expand
from ranks import sector, stack, diag

a,b,x = symbols('a b x')
d = (a,b,1/(a*b))
h,u = sector(d,(0,0,x),3)
g,v = sector(d,(0,0,-x),3)
M = stack(diag(h,g),*(U.row_join(-W) for U,W in zip(u,v)))
M = M.applyfunc(expand)

cols = [*range(12),13,14,17,*range(18,29)]
def minor(j):
    rows = [*range(22),23,j,27,33]
    return M[rows,cols].det(method='domain-ge')

U,V = a*a*b,a*b*b
R,S = U*V,U+V
P = 131072*x**10*(a-b)**2*((R-1)**2*x**2+4*(U-1)**2*(V-1)**2)/(3*a**14*b**11)
D = x*x+4+4*S-12*R
E = -R-9*S+3*x*x+19
F = -100*R**2+328*R*S+20*(S**2-2*R)-97*R*x**2-152*R-33*S*x**2-216*S+x**4+x**2-12
for j,t in [(25,D),(31,2*a*b*E),(37,-F/(6*a*b))]:
    assert cancel(minor(j)-P*t)==0
    print("26 by 26 determinant verified for row",j,flush=True)

assert expand(E-3*D-7*(5*R-3*S+1))==0
assert expand(F.subs(x**2,12*R-4*S-4)+56*(2*R-S)*(10*R+3*S-1))==0
r=symbols('r')
s=(5*r+1)/3
assert expand(-56*(2*r-s)*(10*r+3*s-1)+280*r*(r-1))==0
assert expand(12*r-4*s-4-16*(r-1)/3)==0
print("No common zero of the three reduced factors at real nonzero frequency.")

# Before derivative three: at least 11 independent null vectors.
from gauge import gauge
from sympy import eye
G = gauge(h,g)
assert not any((M*G).applyfunc(expand))
T = diag(*([1,-1,1,-1,1,-1,1,-1,1]*2))
Y = stack(eye(18),T)[:,[0,1,3,4,8,9,10,12,13,17]]
Z = (M[:32,:]*Y).applyfunc(expand)
assert [i for i in range(32) if any(Z[i,:])] == [2,3,6,9,10,13,15,21,27]
assert Z[9,:]==-Z[2,:] and Z[10,:]==-Z[3,:] and Z[13,:]==Z[6,:]
W = Y.row_join(G)
idx = [*range(11),12,13,17,19,20,23]
jdx = [*range(15),17,18]
assert cancel(W[idx,jdx].det(method='domain-ge')-x*x)==0
print("Through derivative two: rank at most 25 for every principal axis.")
