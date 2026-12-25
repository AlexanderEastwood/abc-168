"""Bounded transverse frequencies near a reciprocal axis. All indices zero-based."""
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
# Each group lists (column, pivot row) in order, for t^r pivots.
plan=[[(2,34),(0,37),(8,32)],
      [(18,28),(24,26),(20,31)],
      [(17,35),(1,43),(7,41),(6,39)],
      [(12,0),(30,7),(35,42),(11,29),(14,2),(32,9),(13,1),(31,8),(26,4),(19,5),(25,3)],
      [(10,10),(16,12),(28,15),(34,18),(15,11),(9,6),(29,45),(27,13)],
      [(5,44),(3,46),(4,48),(21,49),(23,47)]]
avail=set(range(36))
pivots=set()
bad={33,36}
for r,group in enumerate(plan):
    for k,j in group:
        v=M[k][r,j]
        assert v and v.total_degree()==0 and j not in pivots|bad
        assert all(not y or b not in pivots for (a,b),y in M[k].items())
        assert all(not y or a>=r or
                   (a==r-1 and b in bad and not y(0,0))
                   for (a,b),y in M[k].items())
        avail.remove(k)
        pivots.add(j)
        for p in avail:
            assert all(not y or a>=r for (a,b),y in M[p].items() if b==j)
            for s in range(r,10):
                d=M[p].get((s,j),0)
                if not d:
                    continue
                q=d/v
                for (a,b),y in M[k].items():
                    if y and a+s-r<=9:
                        M[p][a+s-r,b]-=q*y
assert avail=={22,33}
assert not pivots.intersection({16,22,27,30})
for (a,b),y in M[33].items():
    if a<9:
        M[22][a+1,b]+=fmpq(3,4)*y
print("34 pivots confirmed. Orders and counts", [len(group) for group in plan])
def coeff(k,a):
    return {j:y for (i,j),y in M[k].items() if i==a and y}
assert all(not coeff(33,a) for a in (0,1,2,4))
assert coeff(33,3)=={33:2*z/3,36:-4*x/3}
assert all(not y(0,0) for y in coeff(33,5).values())
assert {j:y(0,0) for j,y in coeff(33,6).items() if y(0,0)}=={22:16}
assert all(not coeff(22,a) for a in range(6))
assert coeff(22,6)=={30:35*x/6,36:985*x/72,27:-35*z/12,33:-2035*z/144}
for a in (7,8):
    assert all(not y(0,0) for y in coeff(22,a).values())
assert {j:y(0,0) for j,y in coeff(22,9).items() if y(0,0)}=={16:fmpq(-35,6),22:fmpq(-325,12)}
print("Residual columns 33 and 22 confirmed through order nine.")

def combo(d):
    out={}
    for j,p,scale in [(22,0,1),(9,2,-fmpq(35,66)),(27,2,-fmpq(35,264)),(33,3,fmpq(305,32))]:
        for (a,k),y in M[j].items():
            if a+p==d and y: out[k]=out.get(k,0)+scale*y
    return {k:y for k,y in out.items() if y}
assert all(not combo(i) for i in range(6))
assert combo(6)=={6:fmpq(35,22),13:fmpq(35,22),27:-35*z/11,33:-1225*z/132}
print('A uniform comparison over unbounded transverse offsets fails.')
