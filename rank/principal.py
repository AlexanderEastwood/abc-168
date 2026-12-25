"""Exact symbolic fixed-mode tests. Keep next to ranks.py and gauge.py."""
from ranks import sector, stack, diag
from gauge import gauge
from sympy import symbols, expand, cancel
from sympy.polys.matrices import DomainMatrix
a,x=symbols('a x')
r=a**3
d=(a,a,a**-2)
h,u=sector(d,(0,0,x),4)
g,v=sector(d,(0,0,-x),4)
V=gauge(h,g)
M=stack(diag(h,g),*(U.row_join(-W) for U,W in zip(u,v)))
def det(W):
    return W.det(method='domain-ge')
assert cancel(det(V[[0,1,2,5,6,7,8,19,20,23],:])+x**3/a)==0
assert all(expand(t)==0 for t in M*V)
print("Independent ten-column kernel verified through order four.",flush=True)
c14=[0,1,2,5,6,7,8,18,19,20,23,24,25,26]
c20=sorted(c14+[3,4,9,11,14,17])
c22=sorted(c20+[10,13])
c24=sorted(c22+[21,22])
c26=sorted(c24+[27,28])
r22=list(range(22))
r24=r22+[26,27]
r26=r24+[32,33]
F=(r+1)**2*x**4+(5-6*r-7*r**2)*x**2+4*(2*r-1)**2
checks=[
(list(range(14)),c14,-4*x**6/a**12),
(list(range(20)),c20,512*x**6*(r+1)*(x**2+1)/a**13),
(r22,c22,-1024*x**6*(r+1)*((r-1)**2*x**2+4)/a**15),
(r24,c24,-16384*x**8*(r-1)**2*(r+1)*F/a**17),
(r26,c26,-65536*x**10*(r-1)**4*(r+1)*((r+1)**2*x**2+4*(r-1)**2)**2/(9*a**23))]
for rows,cols,target in checks:
    assert cancel(det(M[rows,cols])-target)==0
    print(len(rows),"minor verified",flush=True)
assert expand((5-6*r-7*r**2)**2-16*(r+1)**2*(2*r-1)**2 + (r-1)**2*(15*r**2+10*r-9))==0
assert DomainMatrix.from_Matrix(M.subs(a,1)).rank()==22
print("Isotropic upper bound through order four verified.",flush=True)
for n,k in ((26,22),(32,24)):
    A=M[:n,:].applyfunc(lambda z:expand(a**24*z))
    R=DomainMatrix.from_Matrix(A)
    assert R.rank()==k
    print(n,"rows, exact rank",k,"over the function field.",flush=True)
