"""Verify a uniform estimate on all eigenvector waves. Uses python-flint and SymPy."""
from sympy import Matrix, symbols, eye, diag, cancel, factor
from ranks import sector, cross, stack
n, a = symbols('n a', positive=True)
b=symbols("b",positive=True)
d=(a,b,1/(a*b))
E=diag(*d)
k=Matrix([0,n,0])
x=symbols("x:18")
U,V=Matrix(3,3,x[:9]), Matrix(3,3,x[9:])
def rows(sign):
    P=diag(1,1,1) if sign==1 else diag(1,-1,-1)
    u,v=P*U*P,P*V*P
    z=stack(u.reshape(9,1),v.reshape(9,1))
    C,R=sector(d,sign*k,3)
    db=-sign*cross(k)*u-eye(3)*u.trace()+u.T
    ds=v-E*db.T
    ds=(ds+ds.T)/2
    dt=(E.inv()*(db+v*E.inv())).trace()
    dh=(ds-E*(E.inv()*ds).trace()/4)*k
    fr=Matrix([v[0,1]-v[1,0],v[0,2]-v[2,0],v[1,2]-v[2,1]])
    return [C*z,stack(*R)*z,stack(k*dt,dh),fr]

C,R,G,F=rows(1)
D,T,H,Q=rows(-1)

Bs={}
for p in [1,-1]:
 M=stack(C,p*D,R-p*T,G+p*H,F,p*Q).jacobian(x).applyfunc(cancel)
 for s in [1,-1]:
    cols=[j for j in range(18) if (1 if (j//3%3==1)==(j%3==1) else -1)==s]
    Bs[s,p]=M[:,cols]
from flint import fmpq_mpoly_ctx, fmpq
from sympy import Poly
ctx=fmpq_mpoly_ctx.get(['a','b','n'])
x,y,z=ctx.gens()
def fl(v):
    return ctx.from_dict({tuple(e):fmpq(int(c.p),int(c.q)) for e,c in Poly((a**8*b**8*v).expand(),a,b,n).terms()})
def det(m):
    t=[r[:] for r in m]
    prev=ctx.constant(1)
    sg=1
    N=len(t)
    for j in range(N-1):
        k=next((q for q in range(j,N) if t[q][j]),None)
        if k is None: return ctx.constant(0)
        if k!=j: sg=-sg;t[j],t[k]=t[k],t[j]
        pivot=t[j][j]
        for r in range(j+1,N):
            for c in range(j+1,N):
                w=t[r][c]*pivot-t[r][j]*t[j][c]
                t[r][c]=w/prev
        prev=pivot
    return sg*t[-1][-1]
spec={
 (1,-1):[1,4,6,14,17,19,20,26,32,45],
 (1,1):[1,4,6,16,22,28,34,39,42,45],
 (-1,1):[0,2,3,5,15,43,44,46],
 (-1,-1):[0,2,3,5,18,41,44,46]}
for key,ids in spec.items():
    B=Bs[key]
    m=[[fl(v) for v in row] for row in B[ids,:].tolist()]
    d=det(m)
    N=len(m)
    cc=[[det([row[:i]+row[i+1:] for j,row in enumerate(m) if j!=h]) for i in range(N)] for h in range(N)]
    C=(x*y)**(8*N)
    H=(x*y)**(8*(N-1))
    def coeff(v,w):
        return ctx.from_dict({(r,s,0):c for (r,s,t),c in v.terms() if t==w})
    def restrict(v):
        return sum(a**(r-2*s)*int(c.numerator)/int(c.denominator)
                   for (r,s,t),c in v.terms())
    degrees=[max(q.degrees()[2] for q in row) for row in cc]
    print(key,'determinant degree',d.degrees()[2],'cofactor row degrees',degrees,flush=True)
    delta=x*x*y-1
    if key in [(1,1),(1,-1)]:
        # Degrees in the columns of the inverse that remain after imposing
        # the canonical, gauge and order-zero reality constraints.
        for r,top in zip(([22,28,34] if key==(1,1) else [20,26,32]),
                         ([8,7,6] if key==(1,1) else [6,5,4])):
            for q in cc[ids.index(r)]:
                for j in range(top+1,q.degrees()[2]+1):
                    assert not coeff(q,j)%delta
    if key==(1,-1):
        assert set(e[2] for e,c in d.terms())=={3,5,7}
        assert x*coeff(d,7)==-16384*C*y*(x*x*y+1)*(x+y)*delta**2
        assert cancel(restrict(coeff(d,5))/restrict(C) +
            16384*(a-1)**2*(a+1)*(a*a-a+1)*(a*a+a+1)**2*(a**3+1)**2/(3*a**5))==0
        assert max(degrees)==9
        assert degrees[6:9]==[7,7,5]
        assert all(not coeff(q,7)%(delta**2) for q in cc[7])
        for row in cc:
            for q in row:
                assert not coeff(q,9)%(delta**2) and not coeff(q,8)%delta
        # Resolve the exact second-derivative rank when the transverse entries differ.
        from sympy import Rational, rem
        def minor_2(i):
            ids2 = ids[:6] + [20,23,i,45]
            mat = [[fl(v) for v in row] for row in B[ids2,:].tolist()]
            f = sum(a**(r-80)*b**(s-80)*n**(t-3)*Rational(int(v.numerator), int(v.denominator))
                    for (r,s,t),v in det(mat).terms())
            return cancel(f/(16384*(a*a*b+1)*(a*a*b-1)))
        u=b**3
        P=3*a*a*b*b-(u+5)*a+3*b
        assert cancel(minor_2(25)*a**4*b**2 - (a*a*b-1)*(4*a*a*b*b+a*u*(n*n+4)-12*a+4*b))==0
        assert cancel(minor_2(29)*a**3*b - 2*(a*a*b-1)*P)==0
        def reduce_2(i,w):
            y = cancel(w*minor_2(i).subs(n**2,16*(1-u)/(3*u)))
            assert y.is_polynomial(a)
            return cancel(rem(y,P,a))
        A=a*(u*u-12*u+20)-3*b*(u+4)
        J=a*(4*u**3-36*u*u-192*u+575)-b*(12*u*u-60*u+345)
        assert cancel(reduce_2(31,9*a**4*b**6/4)-(u-1)*A)==0
        assert cancel(reduce_2(26,81*a**3*b**7/4)-(u-1)*J)==0
        assert cancel((u*u-12*u+20)*J-(4*u**3-36*u*u-192*u+575)*A-9*b*u*(16*u*u-257*u+529))==0
        print('Rank 25 at order two for unequal transverse entries checked.')
        print('Transition determinant signs and cofactor divisibilities checked.')
    elif key==(1,1):
        F=x**4*y**4-x**3*y**2-x**2*y**3+x**2-x*y+y**2
        assert 3*x**5*y**6*d==512*C*z**5*(x*x*y+1)*F*(4*(x-y)**2*(x*y*y-1)**2+x*x*(y**3-1)**2*z*z)
        assert max(degrees)==10
        assert degrees[4:7]==[10,8,8]
        assert x*y*coeff(cc[6][2],8)==-256*H*(y**3-1)*delta
        for j,i,w,val in [(4,5,8,128/a**6),(5,6,7,-256/a**5),(6,5,6,768/a**4)]:
            f=(a-1)**3*(a+1)*(a*a-a+1)*(a*a+a+1)**3/3
            assert cancel(restrict(coeff(cc[j][i],w))/restrict(H)-val*f)==0
        print("Restricted-input lower witnesses checked.")
        for row in cc:
            for q in row:
                assert not coeff(q,10)%delta
        assert 3*x*x*y*coeff(cc[3][2],10)==512*H*(x-y)*(x*y*y-1)*delta
        assert 3*x*coeff(cc[4][2],10)==-128*H*(y**3-1)*delta
        assert not coeff(cc[3][2],9) and not coeff(cc[4][2],9)
        assert cc[3][6].degrees()[2]==9
        assert cancel(restrict(coeff(cc[3][6],9))/restrict(H) +
            128*(a-1)**3*(a+1)*(a*a-a+1)*(a*a+a+1)**3/(3*a**7))==0
        assert all(B[r,:].is_zero_matrix or r in ids or
                   any(B[r,:]==u*B[ids[j],:] for j in (0,1,2,9) for u in (1,-1))
                   for r in range(50))
        beta=y-1
        def at_one(v):
            return sum(a**r*int(c.numerator)/int(c.denominator)
                       for (r,s,t),c in v.terms())
        for j in range(10):
            for r in [9,10]:
                assert not coeff(cc[4][j],r)%(delta*beta)
            for r in [7,8]:
                assert not coeff(cc[6][j],r)%(delta*beta)
            if j!=2:
                assert not coeff(cc[6][j],6)%beta
                assert not coeff(cc[6][j],8)
        assert not coeff(cc[4][2],9)
        assert cc[4][5].degrees()[2]==8
        assert cc[5][6].degrees()[2]==7
        assert cc[6][5].degrees()[2]==6
        assert 3*x**2*y*coeff(cc[5][2],8)==-1024*H*delta*(x*x*y**4-2*x*x*y+2*x*y*y+y**3-2)
        assert not coeff(cc[5][2],7)
        assert not coeff(cc[6][2],7)
        assert cancel(at_one(coeff(cc[6][2],6))/at_one(H)+
                      256*(a-1)**3*(a+1)*(a*a-a+1)/a**3)==0
        assert x*x*y*y*coeff(cc[6][6],7)==-128*H*(y**3-1)*delta**2
        assert not coeff(cc[6][6],6)
        assert cancel(at_one(coeff(cc[6][6],5))/at_one(H)-
                      256*(a-1)**4/a**2)==0
        # Exact profile when b=1+s/n, and the narrower cancellation at b=1-c/n^2+lambda/n^3.
        # Work with the unscaled rational minors. The derivative below is of
        # the numerator only, used when the corresponding coefficient is zero at b=1.
        def at(v,den=H):
            return at_one(v)/at_one(den)
        def slope(v,den=H):
            assert not at_one(v)
            return at(v.derivative(1),den)
        h=2*(a-1)**2/(3*a)
        Q=128*(a*a-1)/a
        c=(a-1)**2*(a*a-a+1)/(3*a*a)
        D0=2048*(a-1)**6*(a*a+1)*(a*a+a+1)/(3*a**5)
        assert cancel(at(coeff(d,5),C)-D0)==0
        s7=coeff(d,7)
        assert not at_one(s7) and not at_one(s7.derivative(1))
        assert cancel(at(s7.derivative(1).derivative(1),C)/2-D0/h**2)==0
        for j in range(10):
            assert cancel(slope(coeff(cc[4][j],10))-(-Q if j==2 else 0))==0
            assert not at_one(coeff(cc[4][j],9))
            assert cancel(at(coeff(cc[5][j],8))-(4*h*Q if j==2 else 0))==0
            q=cc[6][j]
            assert cancel(slope(coeff(q,8))-(-6*Q if j==2 else 0))==0
            assert cancel(at(coeff(q,6))-c*slope(coeff(q,8)))==0
            L=3*a*D0/(16*(a-1)**2) if j in (6,8) else 0
            assert cancel(at(coeff(q,5))-c*slope(coeff(q,7))-L)==0
        print('Sharp constants at both reciprocal transition scales checked.')
        print("Uniform restricted estimates and cancellation certificates checked.")
        print('Three leading minor witnesses and omitted rows checked.')
    else:
        assert d*x==-key[1]*8*C*y*z**3*(x+y)*(x*y*y+1)
        assert max(degrees)==4
for key,B in Bs.items():
    for other,A in Bs.items():
        if key<other:
            for start,stop in ((0,14),(14,20),(20,26),(26,32),(32,38),(38,44),(44,50)):
                assert (B[start:stop,:].T*A[start:stop,:]).applyfunc(cancel).is_zero_matrix
print('Orthogonality checked in every row class.')
