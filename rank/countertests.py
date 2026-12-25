"""Adversarial exact tests using the separate Cartesian-vector implementation."""
from independent import rows
from sympy import Rational as Q, sqrt, root, diag, expand, simplify
from sympy.polys.matrices import DomainMatrix

def check(tag,d,k,goal):
    a,b,c=d
    x,y,z=k
    assert simplify(a*b*c-1)==0
    f=lambda a,b:a*(a*b**2-1)*(a**3*b+a**2*b**2+2*a-4*b)
    if tag=="Plane even minor zero":
        assert simplify(f(a,b)*x*x+f(b,a)*y*y)==0
    if tag=="Plane odd minor zero":
        assert simplify(a*x*x+a-b)==0 and simplify(b*y*y+b-a)!=0
    if tag=="Perpendicular exceptional":
        assert simplify(a**3*x*x+8*(a**3-1))==0
    if tag=="Two axial minors zero":
        U,V=a*a*b,a*b*b
        R,S=U*V,U+V
        assert simplify(z*z+4+4*S-12*R)==0
        assert simplify(-R-9*S+3*z*z+19)==0
    A=rows(d,k,3)
    B=rows(d,[-x for x in k],3)
    M=diag(A[0],B[0])
    ranks=[]
    for j in range(5):
        if j:
            M=M.col_join(A[j].row_join(-B[j]))
        D=DomainMatrix.from_Matrix(M.applyfunc(expand),extension=True)
        assert D.domain.is_AlgebraicField
        ranks.append(D.rank())
    print(tag, ranks,flush=True)
    assert tuple(ranks)==goal

# Plane even minor zero. f(a,b)/f(b,a)=-6/7.
check("Plane even minor zero",(1,Q(1,2),2),(sqrt(42),6,0),(14,20,25,26,26))
# Plane odd first minor zero. a x² + a − b = 0.
check("Plane odd minor zero",(1,Q(3,2),Q(2,3)),(sqrt(2)/2,-1,0),(14,20,25,26,26))
# Perpendicular exceptional. r=8/27 makes 8(1-r)/r=19.
check("Perpendicular exceptional",(Q(2,3),Q(2,3),Q(9,4)),(sqrt(19),0,0),(14,20,23,25,26))
# Axis case with both D and E zero. U=3, V=2/3, R=2, S=11/3.
t=root(2,3)
check("Two axial minors zero",(3/t,t**2/3,1/t),(0,0,4*sqrt(3)/3),(14,20,23,25,26))
