"""Exact local algebra for spinflux.md. Standard library, integer and rational inputs."""
from fractions import Fraction as Q
from itertools import product

A = range(4)
S = [
    [[int(i == j) for j in A] for i in A],
    [[0,0,1,0], [0,0,0,1], [1,0,0,0], [0,1,0,0]],
    [[0,0,0,1], [0,0,-1,0], [0,-1,0,0], [1,0,0,0]],
    [[1,0,0,0], [0,1,0,0], [0,0,-1,0], [0,0,0,-1]],
]
J = [[0,-1,0,0], [1,0,0,0], [0,0,0,-1], [0,0,1,0]]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def mv(m, x):
    return [dot(r, x) for r in m]


def mul(m, n):
    return [[dot(r, c) for c in zip(*n)] for r in m]


def add(*matrices):
    return [[sum(m[i][j] for m in matrices) for j in A] for i in A]


def scale(k, m):
    return [[k*x for x in r] for r in m]


def rank(rows):
    basis = {}
    for row in rows:
        z = list(map(Q, row))
        for p, q in basis.items():
            z = [x-z[p]*y for x,y in zip(z,q)]
        if any(z):
            p = next(k for k,x in enumerate(z) if x)
            basis[p] = [x/z[p] for x in z]
    return len(basis)


def pauli():
    for i,j in product(range(1,4), repeat=2):
        assert add(mul(S[i], S[j]),mul(S[j], S[i])) == scale(2*(i==j),S[0])
    assert mul(mul(S[1], S[2]), S[3]) == J
    assert all(mul(J,s)==mul(s,J) and s==list(map(list,zip(*s))) for s in S)
    # Ten-parameter real symmetric Hessian. Impose symmetry of each H S_i.
    basis = [[[int(sorted([i,j])==[a,b]) for j in A] for i in A]
             for a in A for b in range(a,4)]
    eq = []
    for s in S[1:]:
        prods = [mul(h,s) for h in basis]
        for i in A:
            for j in range(i):
                eq.append([m[i][j]-m[j][i] for m in prods])
    assert rank(eq) == 9 and len(basis) == 10
    print("Pauli identities and Hessian rank 9/10, leaving exactly scalar matrices")


def contraction():
    # Clifford convention {gamma^a,gamma^b}=-2 eta^ab.
    # Compute four times the chiral contraction of -[gamma_mu,gamma^nu]/4.
    eta = (-1,1,1,1)
    dual = [scale(-eta[a], S[a]) for a in A]
    for nu in A:
        terms = []
        for mu in A:
            comm = add(mul(dual[mu],S[nu]), scale(-1,mul(dual[nu], S[mu])))
            terms.append(scale(-eta[mu],mul(S[mu],comm)))
        assert add(*terms)==scale(6,S[nu])
    print("Four spin-connection contractions give +3/2 times the Pauli symbol")


def currents():
    # Use a g-normal frame. Independent spatial jets enter both sides.
    count = 0
    for y in product(range(-2,3),repeat=4):
        if not any(y):
            continue
        j = [dot(y,mv(s,y)) for s in S]
        assert j[0] > 0 and j[0]**2 == dot(j[1:], j[1:])
        for k in (-1, 0, 1):
            omega = [Q(y[i]+k,5) for i in A]
            real = [Q(k-i,7) for i in A]
            imag = [Q(i*y[i],3) for i in A]
            jets = [[(i+1)*y[(a+i)%4]+k for i in A] for a in A]
            spatial = [mv(S[a], jets[a]) for a in range(1,4)]
            potential = add(*(add(scale(3*omega[a]/2+real[a], S[a]),
                                  scale(imag[a],mul(J,S[a]))) for a in A))
            jets[0] = [-sum(v) for v in zip(*spatial, mv(potential,y))]
            div = 2*sum(dot(y,mv(S[a],jets[a])) for a in A)
            logc = [3*w+2*b for w,b in zip(omega,real)]
            assert div + dot(logc,j) == 0
            count += 1
    print(count, "nonzero spinor and jet cases: nullity, divergence and calibration")


def tetrahedron():
    # Write n = p/sqrt(3), w_space = sqrt(3)*q. Then r=w0+p.q.
    p = [(a,b,a*b) for a,b in product((-1,1), repeat=2)]
    L = [[1,*row] for row in p]
    assert mul(L, list(zip(*L)))==scale(4,S[0])
    assert mul(list(zip(*L)), L)==scale(4,S[0])
    gram = mul(list(zip(*L)),L)
    # Orthogonal columns. Divide each spatial column's squared norm by three.
    squared = [Q(gram[i][i],1 if i==0 else 3) for i in A]
    assert min(squared)==Q(4,3) and max(squared)==4
    for w in product(range(-2,3),repeat=4):
        r = mv(L,w)
        assert sum(r)==4*w[0]
        assert [dot(col,r) for col in zip(*p)]==[4*x for x in w[1:]]
    print("Regular tetrahedron: 625 exact reconstructions, squared minimum singular value 4/3")


if __name__ == '__main__':
    pauli()
    contraction()
    currents()
    tetrahedron()
