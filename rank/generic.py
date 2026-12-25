"""Two complementary minor identities over integer polynomials.
Use fraction-free Bareiss elimination with exact checks on every division.
"""
from ratio import pair
import sympy as s
from flint import fmpz_mpoly_ctx
names='a b x y z'.split()
ctx=fmpz_mpoly_ctx.get(tuple(names))
a,b,x,y,z=variables=s.symbols(' '.join(names))
def convert(t):
    if t==0: return ctx.constant(0)
    return ctx.from_dict({exp:int(c) for exp,c in s.Poly(t.expand(),*variables,domain=s.ZZ).terms()})
def det(M):
    p=ctx.constant(1); sign=1
    while len(M)>1:
        n=len(M)
        _,i,j=min((len(q),i,j) for i,r in enumerate(M) for j,q in enumerate(r) if q)
        if i!=0: sign=-sign;M[i],M[0]=M[0],M[i]
        if j!=0:
            sign=-sign
            for row in M:row[0],row[j]=row[j],row[0]
        v=M[0]
        new=[]
        for r in M[1:]:
            row=[]
            for c in range(1,n):
                t=v[0]*r[c]-v[c]*r[0]
                if t and not p.is_one():
                    t,rem=divmod(t,p)
                    assert not rem
                row.append(t)
            new.append(row)
        M=new; p=v[0]
    return M[0][0]*sign
def check():
    M,V=pair((a,b,1/(a*b)),(x,y,z))
    skip=[10,14,15,28,32,33,9,13,17,0]
    G=V[skip,:]
    B=M[:,[j for j in range(36) if j not in skip]]
    g=det([[convert(t*a**2*b**2) for t in row] for row in G.tolist()])
    f=det([[convert(t*a**4*b**4) for t in row] for row in B.tolist()])
    assert M.shape==(26,36) and V.shape==(36,10)
    assert (M*V).applyfunc(s.expand).is_zero_matrix
    c=1/(a*b)
    d,k=(a,b,c),(x,y,z)
    ratio=quotient(d,k)
    # The cleared determinants acquire factors (ab)^(4*26) and (ab)^(2*10).
    assert g and f
    assert f==g*convert(ratio*(a*b)**84)
    print("The normalized 26 by 36 matrix kills all ten generator columns.")
    print("Both complementary minors are nonzero polynomials.")
    print("Coefficient identity for the complementary determinant ratio verified.")
    print("Cleared determinant terms:",len(f),len(g))


def quotient(d,k):
    a,b,c=d
    x,y,z=k
    P=0
    for i in range(3):
        j,l=(i+1)%3,(i+2)%3
        A,B,C=d[i],d[j],d[l]
        X,Y=k[i],k[j]
        P+=(B-C)**2*(A**4*X**4+4*A**2*(A*(A+B+C)-3*B*C)*X**2)
        P+=2*A*B*(A*B*(A-C)*(B-C)-4*C**2*(A-B)**2)*X**2*Y**2
    return -2**18*x*y*z*(a-b)*(a-c)*(b-c)*(a*x*x+b*y*y+c*z*z)*P


if __name__=="__main__":
    check()
