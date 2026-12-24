"""Independent rank and signature checks for reconstruction.md, Python 3.9+."""
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]/'geometry'))
from check_geometry import jacobian, rank, zero_jet, field
from check_current import responses, gradient_columns

if not __debug__:
    raise SystemExit('Use Python without -O.')

R = range(4)
pairs = list(combinations_with_replacement(R, 2))
eta = (-1,1,1,1)
light = [(1,1,0,0), (1,0,1,0), (1,0,0,1)]


def scalar(k, w):
    return sum(x*y for x,y in zip(k,w))


def length(k):
    return sum(x*x*z for x,z in zip(k,eta))


def check_restricted_rank():
    H,Y = zero_jet()
    assert field(H,Y) == [0]*72
    J = list(jacobian(H,Y))
    # delta X_mu = k_mu v for each of three independent null covectors.
    def leg(i,m):
        return J[24*i+m if m<24 else 96+12*i+m-24]

    w = (1,-1,-1,-1)
    assert length(w) == 2 and rank(light) == 3
    columns = []
    for k in light:
        assert length(k) == scalar(k,w) == 0
        for m in range(36):
            columns.append([sum(k[i]*leg(i,m)[a] for i in R) for a in range(72)])
    assert len(columns) == 108
    grad = list(gradient_columns(responses(H,Y)))
    for p in (101,1009):
        pivots = []
        r, s = rank(columns,p,pivots), rank(grad,p)
        assert (r,s) == (72,240)
        print('Restricted curvature rank and derivative rank mod', p, r, s)
        if p==101:
            print('Independent columns in the 108-column table, zero based', pivots)


def ricci_twice(k,h):
    # Overall symbol sign does not affect the kernel.
    kup = [eta[i]*k[i] for i in R]
    v = [scalar(row,kup) for row in h]
    t = sum(eta[i]*h[i][i] for i in R)
    return [length(k)*h[i][j]+k[i]*k[j]*t-k[i]*v[j]-k[j]*v[i] for i,j in pairs]


def check_null_symbol():
    axes = light + [(1,-a,-b,-c) for _,a,b,c in light]
    nulls = axes + [(5,3,4,0),(5,3,0,4),(5,0,3,4)]
    assert all(length(k)==0 for k in nulls)
    # Nine evaluations detect any quadratic form modulo eta.
    assert rank([[k[i]*k[j] for i,j in pairs] for k in nulls])==9
    # Test all L: R^4 -> Sym^2(R^4), with L(k) linear in k.
    basis = []
    for a,ij in product(R,pairs):
        col = []
        for k in nulls:
            h = [[k[a]*int(tuple(sorted((i,j)))==ij) for j in R] for i in R]
            col.extend(ricci_twice(k,h))
        basis.append(col)
    assert len(basis)==40 and rank(basis)==36
    pure = []
    for a in R:
        pure.append([int(i==l)*int(j==a)+int(j==l)*int(i==a)
                     for l in R for i,j in pairs])
        for k in nulls:
            h = [[k[i]*int(j==a)+k[j]*int(i==a) for j in R] for i in R]
            assert not any(ricci_twice(k,h))
    assert rank(pure)==4
    print('Linear symbol maps: 40 unknowns, rank 36, exactly 4 gauge directions')


def sign(p):
    return (-1)**sum(x>y for i,x in enumerate(p) for y in p[i+1:])


def form(i,j):
    a = [[0]*4 for _ in R]
    a[i][j],a[j][i] = 1,-1
    return a


def add(a,b,z):
    return [[x+z*y for x,y in zip(r,s)] for r,s in zip(a,b)]


def diag(d):
    return [[d[i]*int(i==j) for j in R] for i in R]


def wedge(x,y):
    total = sum(sign(p)*x[p[0]][p[1]]*y[p[2]][p[3]] for p in permutations(R))
    assert total%4==0
    return total//4


def cubic(forms):
    u = [[0]*4 for _ in R]
    for p in permutations(R):
        a,b,c,d = p
        for t in permutations(range(3)):
            i,j,k = t
            z = sign(p)*sign(t)*forms[j][b][c]
            for mu,nu in product(R,repeat=2):
                u[mu][nu] += z*forms[i][mu][a]*forms[k][d][nu]
    return u


def check_examples():
    for s in ((1,1,1),(1,1,-1)):
        forms = [add(form(0,i),form(1+i%3,1+(i+1)%3),s[i-1]) for i in (1,2,3)]
        assert [[wedge(x,y) for y in forms] for x in forms] == [
            [2*s[i]*int(i==j) for j in range(3)] for i in range(3)]
        u = cubic(forms)
        expect = [1,1,1,1] if s[2]>0 else [1,-1,-1,1]
        assert u == diag([12*t for t in expect])
        print('Signed triple',s,'cubic metric diagonal divided by 12',expect)
    fine = [(4-i,form(0,i)) for i in (1,2,3)]
    matrix = [[sum(w*w*scalar(a[i],a[j]) for w,a in fine) for j in R] for i in R]
    assert matrix == diag((14,9,4,1))
    eigen = [matrix[i][i] for i in R]
    assert eigen.index(max(eigen))==0 and eigen.index(min(eigen))==3
    # In these axes, the two reflections give distinct null cones.
    k = (1,1,0,0)
    assert length(k)==0 and sum(k[i]**2*(-1 if i==3 else 1) for i in R)==2
    print('Fine tensor eigenvalues',eigen,'time axis 0 or 3, distinct cones')


if __name__=='__main__':
    check_restricted_rank()
    check_null_symbol()
    check_examples()
    print('PASS')
