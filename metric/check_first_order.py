"""Checks for first_order.md. Python 3.9+, integer and rational arithmetic."""
from fractions import Fraction as Q
from itertools import combinations_with_replacement, product
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'geometry'))
from check_geometry import basis, BLOCK, MIXED, projected, rank
from check_reconstruction import R, pairs, light, eta, ricci_twice

if not __debug__:
    raise SystemExit('Use Python without -O.')


def polar_tests():
    # A fixed tensor that passes all null symbol tests must vanish.
    axes = light+[(1,-a,-b,-c) for _,a,b,c in light]
    tensors = [[[int(tuple(sorted((i,j)))==ij) for j in R] for i in R] for ij in pairs]
    cols = [[z for k in axes for z in ricci_twice(k,h)] for h in tensors]
    assert rank(cols)==10
    # Check the quadratic curvature coefficient for arbitrary Hessian
    # entries S=k k^T + l l^T on three different example metrics.
    for inverse in [eta,(1,1,1,1),(-1,2,3,4)]:
        k,l = light[:2]
        s = [[k[i]*k[j]+l[i]*l[j] for j in R] for i in R]
        assert sum(eta[i]*s[i][i] for i in R)==0
        def dot(a,b):
            return sum(inverse[i]*a[i]*b[i] for i in R)
        a,b,c = dot(k,k),dot(k,l),dot(l,l)
        z = [[a*l[i]*l[j]+c*k[i]*k[j]-b*(k[i]*l[j]+l[i]*k[j])
              for j in R] for i in R]
        check = [[sum(inverse[m]*(s[m][m]*s[i][j]-s[i][m]*s[m][j])
                      for m in R) for j in R] for i in R]
        assert z == check and 1 <= rank(z) <= 2
    print('Fixed symmetric variation: null Ricci constraints of rank 10')
    print('Hessian-square contraction checked in three signatures or frames')


def comm(a,b):
    return [[sum(a[i][k]*b[k][j]-b[i][k]*a[k][j] for k in range(5))
             for j in range(5)] for i in range(5)]


def actions():
    H,Y = basis()
    for step in H[:12]:
        d = [[1j*x for x in row] for row in step]
        # Multiplication by i turns the 12 block Hermitian generators
        # into the algebra of the determinant-one block rotations.
        result = []
        for i,q in enumerate(H+Y):
            h = comm(d,q)
            entries = [(h[a][b].real,h[a][b].imag) for a,b in BLOCK+MIXED]
            p = [h[a][a].real for a in range(4)]+[v for pair in entries for v in pair]
            assert all(int(x)==x for x in p)
            if i>=24:
                assert not any(p[:12])
            row = (p+[0]*12) if i<24 else ([0]*24+p[12:])
            result.append({a:int(x) for a,x in enumerate(row) if x})
        yield result


def invariant_test():
    slots = list(combinations_with_replacement(range(36),2))
    indices = {pair:i for i,pair in enumerate(slots)}
    def idx(i,j):
        return indices[min(i,j),max(i,j)]
    pivots = {}
    for cols in actions():
        for i,j in slots:
            # b(K e_i, e_j) + b(e_i, K e_j) = 0
            v = {}
            for a,t in cols[i].items():
                p = idx(a,j)
                v[p] = v.get(p,0)+Q(t)
            for a,t in cols[j].items():
                p = idx(i,a)
                v[p] = v.get(p,0)+Q(t)
            v = {i:x for i,x in v.items() if x}
            while v:
                key = min(v)
                factor = v[key]
                if key not in pivots:
                    pivots[key] = {a:t/factor for a,t in v.items()}
                    break
                for a,t in pivots[key].items():
                    v[a] = v.get(a,0)-factor*t
                    if not v[a]:
                        del v[a]
    assert len(slots)==666 and len(pivots)==659
    print('Invariant setting forms: 666 components, rank 659, 7 degrees of freedom')
    blocks = basis()[0][:12]
    spans = [projected(x,y) for x in blocks for y in blocks]
    assert all(u[0]+u[1]==0 for u in spans) and rank(spans)==11
    print('Traceless block curvature rank 11, four-coordinate maximum 6')


def regular_center():
    # Verify the reduced mass identity in variables r, Lambda, m.
    # f=1-m/r-Lambda*r^2/3 and Delta r=(1-f-Lambda*r^2)/r.
    for r,lam,m in product((Q(1,2),Q(7,3)),(-3,0,6),(0,5)):
        f = 1-m/r-lam*r*r/3
        delta = (1-f-lam*r*r)/r
        assert delta==m/r**2-2*lam*r/3
        assert 1-f-r*delta-lam*r*r==0
        if not m:
            assert (1-f)/r**2== -delta/(2*r)==lam+delta/r==Q(lam,3)
    print('Regular center: base, mixed and spherical sectional curvatures agree')


def pauli():
    for t,x,y,z in product(range(-2,3),repeat=4):
        d = (t+z)*(t-z)-(x-1j*y)*(x+1j*y)
        assert -d==-t*t+x*x+y*y+z*z
    for t in (Q(1,3),Q(1),Q(3,2)):
        for L in (Q(1,2),Q(3)):
            # omega = log(L/t) in the conformal metric exp(2 omega) eta.
            wt,wtt = -1/t,1/t**2
            for i,j in pairs:
                delta = eta[i] if i==j else 0
                ric = -2*int(i==j==0)*(wtt-wt*wt)+delta*(wtt+2*wt*wt)
                g = L*L*delta/(t*t)
                assert ric == 3*g/(L*L)
    print('Pauli determinant at 625 inputs, de Sitter Ricci at 6 scale and time pairs')


if __name__ == '__main__':
    polar_tests()
    invariant_test()
    pauli()
    regular_center()
    print('PASS')
