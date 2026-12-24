"""Five-level matrix identities for winding.md. Standard library only."""
from itertools import product, permutations
from pathlib import Path
import sys
if not __debug__:
    raise SystemExit("Checks require Python without -O.")
sys.path.insert(0,str(Path(__file__).resolve().parent))
from check_characteristics import H,settings,gram,eliminate
from check_beam import adj,bracket,diag,e,lin,mul,norm2,trace,ZERO,block

# All matrix entries used below are small exactly representable dyadics.
one = lin((1,e(1,1)),(1,e(2,2)))
i = diag([1j,-1j,0,0,0])
j = lin((1,e(1,2)),(-1,e(2,1)))
quats = [one,i,j,mul(i,j)]
D = diag([3,3,-2,-2,-2])


def low(x):
    return lin(*[(x[r][c]/2,e(3+r,1+c)) for r,c in product(range(2),repeat=2)])


def off(z):
    return lin((1,z),(-1,adj(z)))


def dot(a,b):
    return trace(mul(adj(a),b)).real


def curv(a,b):
    return lin((-1,block(bracket(a,b))))


def pair(x):
    c = [[v if r<2 and s<2 else 0 for s,v in enumerate(row)] for r,row in enumerate(x)]
    return c,lin((1,x),(-1,c))


T = [off(low(q)) for q in quats]
N = [off(lin((1j,low(q)))) for q in quats]
W = [off(lin((a,e(5,k)))) for a,k in product((.5,.5j),(1,2))]
F = [[pair(curv(a,b)) for b in T] for a in T]


def truncation():
    # Independent spanning test in the actual 36 horizontal directions.
    assert len(settings)==36 and len(H)==24
    assert eliminate(gram(H+[lin((2,t)) for t in T+N+W]))==36
    algebra = [F[0][k][b] for k,b in product((1,2,3),(0,1))]
    for x in T:
        for z in algebra:
            u = bracket(z,x)
            assert norm2(u)==sum(dot(u,t)**2 for t in T)
        for h in H+N+W:
            assert dot(h,x)==0
            assert all(dot(z,curv(h,x))==0 for z in algebra)
        out = [curv(h,x) for h in T+N+W]
        assert all(curv(h,x)==ZERO for h in H)
        assert sorted(norm2(t) for t in out[:8])==[0]*4+[1]*4
        assert all(norm2(out[k])==.125 for k in range(8,12))
        assert all(dot(out[k],out[l])==0 for k in range(12) for l in range(k))
    print('36 setting directions: normal cancellation and observer norm verified')


def hodge():
    count = 0
    for a,b,c,d in product(range(4),repeat=4):
        seq = [a,b,c,d]
        eps = 0 if len(set(seq))<4 else (-1)**sum(seq[k]>seq[l] for k in range(4)
                                                  for l in range(k+1,4))
        wedge = int(a==c and b==d)-int(a==d and b==c)
        for p in (0,1):
            assert dot(F[a][b][p],F[c][d][p]) == (wedge+(2*p-1)*eps)/2
            count += 1
    for p in (0,1):
        density = 2*sum(trace(mul(F[0][a][p],F[b][c][p]))
                        for a,b,c in [(1,2,3),(2,3,1),(3,1,2)])
        assert density==3*(1-2*p)
    print(count,'block Gram entries and trace-square densities +3 and -3 verified')


def initial():
    for p in permutations(range(4)):
        a,b,c,d=p
        triple = trace(mul(F[a][b][0],F[a][c][0],F[a][d][0]))
        parity = (-1)**sum(p[k]>p[l] for k in range(4) for l in range(k+1,4))
        assert triple==-parity/4
    print('Initial electric derivative recovers the volume form in 24 oriented frames')


def transverse():
    # Coefficient linear in h and its derivative k in the kinetic Hessian.
    for t,q in zip(T,quats):
        target = bracket(t,D)
        assert all(3*target[r][s]==15*low(q)[r][s] for r in range(2,5) for s in range(2))
        for k in H:
            cross = 2*dot(k,bracket(t,D))+dot(t,bracket(k,D))
            assert cross==3*dot(k,target)
        for b in range(2):
            for k in range(4):
                assert bracket(F[0][k][b],D)==ZERO
        for w in (-2,1):
            Z = lin((1,t),(w,D))
            dz = lin((1,bracket(adj(Z),Z)),(-3,Z))
            acc = lin((-1,adj(dz)),(-1,dz),(1,mul(adj(Z),adj(Z))),
                      (1,mul(Z,Z)),(2,mul(adj(Z),Z)))
            assert all(acc[r][s]==10*w*low(q)[r][s]
                       for r in range(2,5) for s in range(2))
    print('Hermitian derivative coefficient 15 verified on all four Hopf directions')
    print('Finite laboratory acceleration coefficient 10 verified for both drive signs')


if __name__=='__main__':
    truncation()
    hodge()
    initial()
    transverse()
    print('PASS')
