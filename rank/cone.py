"""Transverse frequencies near a reciprocal axis. All indices zero-based."""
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

# Verify that either transverse reflection, composed with a swap of
# sectors, agrees with fixed row and column sign changes. A bipartite
# graph determines the signs, including repetitions for monomials.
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
print('Row degree bound 78. Both transverse reflections checked.',flush=True)

def rank(a,b):
    # t^4 M(a/t,1/t,b/t), acting modulo t^6.
    coeff = {}
    for i,j,u,w,h,v in data:
        key = i,j,4-h
        coeff[key] = coeff.get(key,0)+v*a**u*b**w
    T = fmpz_mat(300,216)
    for (i,j,r),v in coeff.items():
        if v:
            for l in range(6-r):
                T[i+50*(l+r),j+36*l] = v
    return T.rank()

ranks = [rank(i,j-i) for j in range(bound//2+2) for i in range(j+1)]
assert max(ranks)==111 and len(ranks)==861
print('861 directions checked. Maximum six-term rank = 111.')
print('Degree bounds for 36- and 35-minors:',111-2*36,111-2*35)
