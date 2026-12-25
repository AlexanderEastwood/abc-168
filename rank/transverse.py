"""Axisymmetric backgrounds off the symmetry axis. Run beside ranks.py."""
from sympy import symbols, diag, expand, cancel
from ranks import sector, stack, rank

a,x,z = symbols('a x z')
r = a**3
d = (a,a,a**-2)
h,u = sector(d,(x,0,z),3)
g,v = sector(d,(-x,0,-z),3)
signs = [-1,1,-1]
J = diag(*([i*j for i in signs for j in signs]*2))
I = diag(-1,1,-1,-1,1,-1,1)
T = diag(1,-1,1,1,-1,1)
assert not any((g*J-I*h).expand())
for U,V in zip(u,v):
    assert not any((V*J-T*U).expand())
print("Half-turn splits both sectors, through derivative three.")

P,N = (stack(h,*(m[t,:] for m in u)) for t in ([0,2,3,5],[1,4]))

def minor(M,rows,cols,expected):
    assert cancel(M[rows,cols].det(method='domain-ge')-expected)==0

# Rows and columns refer to the block arrays, zero-based.
minor(P,[*range(13),14],[*range(12),13,17],
      1536*x**3*z**2*(r-1)**3/a**10)
minor(N,list(range(12)),list(range(12)),
      16*x**3*z**3*(r-1)**3*(r*x*x+r-1)/a**8)
minor(N,[*range(11),12],list(range(12)),
      16*x**4*z**2*(r-1)**3*(z*z+1-r)/a**8)
print("Oblique 14-minor and both 12-minors verified.")

P,N=P.subs(z,0),N.subs(z,0)
minor(P,[*range(12),15,14],[*range(10),11,13,14,17],
      -2048*x**5*(r-1)**3/a**5)
minor(N,[*range(9),10,12,14],[*range(11),13],
      -8*x**8*(r-1)**3/(3*a**4))
print("Transverse 14-minor and 12-minor verified.")
# Last N minor forces 10 and 11 preceding ranks. Upper bounds by elimination.
for stop,expected in ((11,10),(13,11)):
    M = N[:stop,:].applyfunc(lambda v:expand(a**24*v))
    assert rank(M)==expected
print("Perpendicular upper bounds 10 and 11 on the smaller block verified.")
minor(P,[*range(12),13,14],[*range(10),11,13,14,17],
      -512*x**5*(r-1)**2*(r*x*x+8*r-8)/a**4)
# The 14 independent P columns at derivative two span the whole matrix
# there, hence they also span the truncated rows at derivative one.
columns = [*range(10),11,13,14,17]
from itertools import combinations
baseline = -512*x**4*(r-1)**2*(r*x*x+8*r-8)/a**5
multipliers={12:a*x,8:-(r+3)*x,4:(r-1)*x,3:2,2:-2,1:x}
for rows in combinations(range(15),14):
    absent = next(i for i in range(15) if i not in rows)
    minor(P,list(rows),columns,baseline*multipliers.get(absent,0))
print("Perpendicular first derivative has exceptional factor a^3 x^2 + 8(a^3-1).")
