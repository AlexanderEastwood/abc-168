"""Exact Gram polynomial interpolation and directional comparisons at E=(1/2,1,2)."""
from flint import fmpq, fmpq_mpoly_ctx
from sympy import Poly, symbols
from sympy import Matrix, eye, diag, Rational as R
from collections import defaultdict


def symbol():
    k=Matrix(symbols('X Y Z'))
    from ranks import sector,cross,stack
    d=(R(1,2),1,2)
    E=diag(*d)
    w=Matrix(symbols('w:18'))
    U,V=w[:9,:].reshape(3,3),w[9:,:].reshape(3,3)
    def check(sign):
        C,R0=sector(d,sign*k,3)
        db=-sign*cross(k)*U-eye(3)*U.trace()+U.T
        ds=V-E*db.T
        ds=(ds+ds.T)/2
        dt=(E.inv()*(db+V*E.inv())).trace()
        dh=(ds-E*(E.inv()*ds).trace()/4)*k
        frame=Matrix([V[0,1]-V[1,0],V[0,2]-V[2,0],V[1,2]-V[2,1]])
        return C,stack(*R0),stack(k*dt,dh).jacobian(w),frame.jacobian(w)
    C,P,G,F=check(1)
    D,Q,H,K=check(-1)
    checkM=stack(diag(C,D),P.row_join(-Q),G.row_join(H),diag(F,K))
    # Match the sign convention of noncommuting.py for the diffeomorphism and reality rows.
    M=checkM.copy()
    for j in range(50):
        sign=-1 if j in [3,4,5,10,11,12] or 14<=j<=37 else 1
        M[j,:]=sign*checkM[j,:]
    cols=[defaultdict(lambda:ctx.constant(0)) for _ in range(36)]
    for j,value in enumerate(M):
        if not value:
            continue
        for (a,b,c),q in Poly(value,*k).terms():
            assert b<=4
            cols[j%36][4-b,j//36]+=fmpq(int(q.p),int(q.q))*x**a*z**c
    return cols


ctx=fmpq_mpoly_ctx.get(('x','z'))
x,z=ctx.gens()
M=symbol()
from flint import fmpz_mat
from math import lcm

# The symbol from oblique.py, with all denominators cleared.
den = 1
for col in M:
    for y in col.values():
        for c in y.coeffs():
            den = lcm(den, int(c.denominator))
data = []
rowdeg = [0]*50
for j,col in enumerate(M):
    for (s,i),y in col.items():
        for (u,w),c in y.terms():
            h = u + w + 4 - s
            assert 0 <= h <= 4
            rowdeg[i] = max(rowdeg[i],h)
            data.append((i,j,u,w,h,int(c*den)))
bound = sum(sorted(rowdeg,reverse=True)[:36])
assert bound == 78



# A(r) = den * M(ar,r,br)
def both(pair):
    a,b=pair
    mats=[fmpz_mat(50,36) for _ in range(5)]
    for i,j,u,w,h,v in data:
        mats[h][i,j]+=v*a**u*b**w

    sums=[[0],[0]]
    for n in range(1,42):
        A=mats[4]
        for t in range(3,-1,-1): A=n*A+mats[t]
        p=(A.transpose()*A).charpoly()
        for q in range(2):sums[q].append((-1)**q*int(p[q]))
    res=[coeff(xx) for xx in sums]
    assert all(not w for w in res[0][40:])
    return a,b,*res
from flint import fmpz_mpoly_ctx, fmpq, fmpq_poly
def coeff(xs,raw=False):
    # Newton interpolation on 0, 1, 4, 9, ... .
    n=len(xs)
    rawd=[]
    d=[fmpq(z) for z in xs]
    P=fmpq_poly(0)
    term=fmpq_poly(1)
    for j in range(n):
        rawd.append(d[0])
        P+=term*d[0]
        term*=fmpq_poly([-j*j,1])
        d=[(d[i+1]-d[i])/((i+j+1)**2-i*i) for i in range(len(d)-1)]
    if raw:return rawd
    assert all(c.denominator==1 for c in P.coeffs())
    return [int(P[i]) for i in range(n)]
def recover(pts,K):
    # Invert the triangular interpolation grid in squared coordinates.
    data={}
    for j in range(K+1):
        if all((i,j) in pts for i in range(K-j+1)):
            for i,u in enumerate(coeff([pts[i,j] for i in range(K-j+1)],True)):data[i,j]=u
        else:
            raise AssertionError("Missing points")
    pol={}
    term=fmpq_poly(1)
    for i in range(K+1):
        for j,u in enumerate(coeff([data[i,j] for j in range(K-i+1)])):
            if u:
                for t in range(i+1): pol[t,K-t-j,j]=pol.get((t,K-t-j,j),0)+int(term[t])*u
        term*=fmpq_poly([-i*i,1])
    pol={k:y for k,y in pol.items() if y}

    return pol


def parity():
    # Signed permutations for the two transverse reflections.
    entries = {(i,j,u,w,h):a for i,j,u,w,h,a in data}
    assert len(data) == len(entries)
    def swap(i):
        if i < 14: return (i+7)%14
        if i >= 44: return 44+(i-44+3)%6
        return i

    for coord in (2,3):
        graph = [[] for _ in range(86)]
        for item in data:
            i,j,u,w,h,a = item
            b = entries[swap(i),(j+18)%36,u,w,h]
            assert abs(a)==abs(b)
            sign = (-1)**item[coord] * (a//b)
            graph[i].append((50+j,sign))
            graph[50+j].append((i,sign))
        signs = {}
        for start in range(86):
            if start in signs: continue
            signs[start] = 1
            todo = [start]
            while todo:
                i = todo.pop()
                for j,s in graph[i]:
                    v = signs[i]*s
                    if j in signs: assert signs[j] == v
                    else:
                        signs[j] = v
                        todo.append(j)
    # Simultaneous negation and rank at zero.
    zero=fmpz_mat(50,36)
    for i,j,u,w,h,v in data:
        assert (-1)**h*v == (-1 if 14<=i<44 else 1)*entries[swap(i),(j+18)%36,u,w,h]
        if h==0: zero[i,j]+=v
    assert zero.rank()==25
    print("Sign changes checked. Rank at zero is 25.")


def top(G,K):
    ctx=fmpz_mpoly_ctx.get(('x','y','z'))
    F=ctx.from_dict({e:v for e,v in G.items() if sum(e)==K})
    x,y,z=ctx.gens()
    cones=[(x+10*y+5*z,y,z),(10*x+5*y,x+z,y),(10*x,1125*x+y,2*x+z),
           (5*x+10*y,300*x+1125*y,x+2*y+z),(5*x+5*y,300*y,x+y+z)]
    for v,pure in zip(cones,[[],[],[0],[0,1],[1]]):
        R=F.compose(*v)
        assert all(t>0 for t in R.coeffs())
        assert sorted(p.index(K) for p in R.to_dict() if p.count(0)==2)==pure
        for i in range(3):
            assert any(p[i]==0 and p.count(0)==1 for p in R.to_dict())
    print("Degree",2*K,"positive away from three axes and two additional squared directions.")


def charts(G,K):
    C=fmpz_mpoly_ctx.get(('x','y','t'))
    x,y,t=C.gens()
    def chart(i,j):
        return C.from_dict({(e[i],e[j],K-sum(e)):v for e,v in G.items()})
    # Both off-axis exceptional directions in squared coordinates.
    support={(4,0,0),(2,1,0),(2,0,1),(0,2,0),(0,1,1),(0,0,2)}
    for j,offset in ((2,10),(1,5)):
        D=chart(0,j).compose(x+offset,y,t).to_dict()
        assert {p for p in D if p[0]+2*p[1]+2*p[2]<=4}==support
        assert all(D[p]>0 for p in support)
    print("Both exceptional charts have the same six positive lowest terms.")
    for axis,(i,j) in enumerate(((1,2),(0,2),(0,1)),1):
        D=chart(i,j).to_dict()
        powers=([9,5,3,1,0] if axis!=2 else [11,7,3,1,0]) if K==39 else [8,4,2,1,0]
        low={(a,b-a,c) for b,c in enumerate(powers) for a in range(b+1)}
        assert low <= set(D)
        assert all(c>=powers[min(a+b,4)] for a,b,c in D)
        assert all(D[p]>0 for p in low if axis!=3 or p[2]!=0)
        if axis==3:
            quartic=C.from_dict({p:D[p] for p in low if p[2]==0})
            model=(38475*x*x+30852*x*y+76*y*y)
            if K==39:
                model*=2025*x*x-36*x*y+4*y*y
                assert 36**2 < 4*2025*4
            else:
                model*=(225*x-2*y)**2
                quintic=C.from_dict({p:v for p,v in D.items() if p[2]==0 and sum(p)==5})
                assert quintic(2,225,0)>0
            key=(4,0,0)
            assert D[key]>0
            assert quartic*model.to_dict()[key]==model*D[key]
        print("Axis",axis,"minimum powers of t by transverse degree 0 through 4:",powers)


if __name__=="__main__":
    import multiprocessing as mp
    import os
    parity()
    grid=[(j,i-j) for i in range(42) for j in range(i+1)]
    assert len(grid)==903
    workers=min(6,os.cpu_count() or 1)
    if workers==1:
        samples=list(map(both,grid))
    else:
        with mp.get_context("spawn").Pool(workers) as pool:
            samples=pool.map(both,grid,chunksize=3)
    for q,K in enumerate((39,41)):
        G={}
        for h in range(K+1):
            G.update(recover({(v[0],v[1]):v[2+q][h] for v in samples},h))
        assert len(G)==(11092 if K==39 else 12946)
        print("G",K,"terms",len(G))
        top(G,K)
        charts(G,K)
