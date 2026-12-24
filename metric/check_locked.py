"""Rational contact data and chart determinants with prescribed coupling."""
from fractions import Fraction as Q
from math import prod

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

L=Q(17,10)
b=Q(527,6440)

def jet(n,b,J,U):
    q=1-b
    poly=[q*(1-2*b),1-2*b+q,Q(1)]
    ratio=sum(a*(-1)**(n-i)/(1+L)**(n-i+1)
              for i,a in enumerate([q,1+2*q,2+q,Q(1)]) if i<=n)
    return ((poly[n] if n<3 else Q(0))+J*ratio+
            U*q*prod((Q(5,2)-i)/(q*i) for i in range(1,n+1)))

def derivative(n,b,J,U):
    # derivative in b with U held fixed
    q=1-b
    poly=[-3+4*b,Q(-3),Q(0)]
    ratio=sum(-a*(-1)**(n-i)/(1+L)**(n-i+1)
              for i,a in enumerate([Q(1),Q(2),Q(1)]) if i<=n)
    return ((poly[n] if n<3 else Q(0))+J*ratio+
            U*(n-1)*prod((Q(5,2)-i)/(q*i) for i in range(1,n+1)))

def determinant(rows):
    if len(rows)==1:
        return rows[0][0]
    return sum((-1)**j*u*determinant([r[:j]+r[j+1:] for r in rows[1:]])
               for j,u in enumerate(rows[0]))

def gap(n,J1=0,J2=0,U1=0,U2=0):
    return jet(n,Q(0),J1,U1)-jet(n,b,J2,U2)

def coefficient(n,j):
    return gap(n,*(int(i==j) for i in range(4)))-gap(n)

A=[[coefficient(n,j) for j in range(4)] for n in range(4)]
det=determinant(A)
assert det!=0
params=[]
for i in range(4):
    B=[row[:] for row in A]
    for n in range(4):
        B[n][i]=-gap(n)
    params.append(determinant(B)/det)
J1,J2,U1,U2=params
assert min(J1,J2,1+U1,1-2*b+U2)>0
assert [gap(n,*params) for n in range(5)]==[0]*5
assert gap(5,*params)!=0
print("PASS five coefficients and strict positivity")
print("J1 J2 U1 U2:",*(str(z) for z in params))

M=[[-derivative(n,b,J2,U2)]+[coefficient(n,j) for j in range(4)] for n in range(5)]
assert determinant(M)!=0
print("PASS contact determinant",determinant(M))
for c,J,U in ((Q(0),J1,U1),(b,J2,U2)):
    chart=[[derivative(n,c,J,U),jet(n,c,1,0)-jet(n,c,0,0),
            jet(n,c,0,1)-jet(n,c,0,0)] for n in range(3)]
    assert determinant(chart)!=0
    print("PASS local chart determinant",determinant(chart))
