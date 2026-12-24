"""Exact finite-menu certificate for binary.md. Run without -O."""
from contextlib import redirect_stdout
from io import StringIO
from math import comb
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Use ordinary Python so all assertions run.")

# Reuse the exact tidal coefficients and rank routines in check_few.py.
with redirect_stdout(StringIO()):
    base = run_path(str(Path(__file__).resolve().with_name("check_few.py")))

P = base["prime"]
A, B, C = (base["mod"](base[k]) for k in ("A","B","C"))
E = base["E"]
rank, eliminate, minor, products = (base[k] for k in ("rank","eliminate","minor","products"))


def coefficients(t, name, offset):
    return [c*pow(t, 21+14*j-offset, P) % P for j, c in enumerate(base[name])]


def triple(t, neutral):
    samples = ([1, 2, 3] if neutral else [1, 2]) + [t]
    equations = [[A*r**6 % P, B*r**20 % P, C*r**34 % P]
                 + ([pow(r,99,P)] if neutral else [])
                 + coefficients(r, "real", 0) for r in samples]
    u, v, w = eliminate(equations, 3+neutral)[:3]
    imag = [[E*r**20 % P]+([pow(r,99,P)] if neutral else [])
            +coefficients(r, "imag", 0) for r in samples]
    reduced = eliminate(imag, 1+neutral)
    h, f, g = reduced[0], reduced[-2], reduced[-1]
    # p=(a,b), q=(c,d), exponents i,j indicate b^i d^j after homogenization.
    T = {(i, j):0 for i in range(9) for j in range(2)}
    for i in range(8):
        T[i+1,1] += u[i]
        T[i+1,0] -= v[i]+h[i]
        T[i,1] -= v[i]-h[i]
        T[i,0] += w[i]

    def constraint(form):
        out = {}
        for i, x in enumerate(form):
            for (j, k), y in T.items():
                for ij in ((j, i+k), (i+k, j)):
                    out[ij] = (out.get(ij, 0)+x*y) % P
        return out

    real = [0]*10
    for (i,j), z in T.items():
        real[i+j] = (real[i+j]+z) % P
    return real, [(6, minor(f,g,True)), (8, constraint(f)), (8, constraint(g))], f, g


def sylvester(f,g):
    X, Y = len(f)-1, len(g)-1
    rows = [[0]*i+f+[0]*(Y-i-1) for i in range(Y)]
    rows += [[0]*i+g+[0]*(X-i-1) for i in range(X)]
    return rank(rows, X+Y)


def substituents(degree):
    # (a,b) -> (k12*a-k11*b,k22*a-k12*b).
    answer = []
    for i in range(degree+1):
        row = [0]*(degree+1)
        for j in range(i+1):
            for k in range(degree-i+1):
                x = comb(i,j)*k22**(i-j)*(-k12)**j
                y = comb(degree-i,k)*k12**(degree-i-k)*(-k11)**k
                row[j+k] = (row[j+k]+x*y) % P
        answer.append(row)
    return answer


def substitute(form):
    rows = substituents(len(form)-1)
    return [sum(x*y for x,y in zip(form, column)) % P for column in zip(*rows)]


def substitute_pair(degree, form):
    sub = substituents(degree)
    out = {}
    for (i,j), c in form.items():
        for k, x in enumerate(sub[i]):
            for l, y in enumerate(sub[j]):
                out[k,l] = (out.get((k,l),0)+c*x*y) % P
    return degree,out


assert E and A and B and C
assert 4*base['A']*base['C']*93*65 > base['B']**2*79**2
print("Basic coefficients A,B,C,E mod", P, "=", A,B,C,E)
for neutral in (0, 1):
    print("Modes", 2+neutral)
    if not neutral:
        d = 2**14
        k11 = d*pow(A,-1,P) % P
        k12 = -(d+1)*pow(B,-1,P) % P
        k22 = pow(C,-1,P)
    else:
        K = eliminate([[A*r**6 % P, B*r**20 % P, C*r**34 % P, pow(r,99,P)]
                       for r in (1,2,3)],3)
        k11,k12,k22 = [u[0] for u in K]
        assert (2**65-1)**2*4*base['A']*base['C'] > 2**130*base['B']**2
    assert (k11*k22-k12*k12) % P
    r1, m1, f, g = triple(3+neutral, neutral)
    r2, m2, f2, h = triple(4+neutral, neutral)
    assert f == f2
    print("Symmetric kernel K entries mod", P, "=", k11,k12,k22)
    for name, form in ((3+neutral, g),(4+neutral, h)):
        assert sylvester(f,form) == 14
        print("No common imaginary zero at time", name, "rank 14/14")

    m3 = [substitute_pair(d,q) for d,q in m2]
    for name, form, polys in (("same", r2, m2), ("paired", substitute(r2), m3)):
        assert sylvester(r1,form) == 18
        assert rank(products(m1+polys,13),196) == 196
        print(name, "real directions rank 18/18, nonreal directions rank 196/196")
