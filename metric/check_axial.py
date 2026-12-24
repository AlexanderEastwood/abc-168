"""Four signed readouts and a rational Schur reconstruction on the paired beam."""
from fractions import Fraction as F
from itertools import combinations
from math import isqrt
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_probe import (C, D, h, v, wi, w, energy, l0, lh, inv, eye,
                         col, zero, mul, scale, add, transpose, gauge, dot, det)
from check_characteristics import eliminate
from check_beam import J, imag, diag, lin, bracket

probes = [imag(3,5), lin((1,imag(3,4)),(-1,imag(2,1))),
          lin((1,J(3,5)),(-1,imag(2,1))), diag([2j,-2j,2j,-1j,-1j])]
assert all(dot(q,g) == 0 for q in probes for g in [C,D])
assert all(bracket(t,probes[3]) == [[0]*5 for _ in range(5)] for t in h)


def coord(g):
    return [row[0] for row in mul(wi,col([dot(t,g) for t in gauge]))]


def sub(a,b):
    return add(a,scale(-1,b))


def take(a, indices):
    return [[row[i] for i in indices] for row in a]


def complete():
    # First 4 probes, 6 more independent transverse colors, then C and D.
    cs = transpose([coord(C),coord(D)])
    perp = sub(eye(12),mul(cs,inv(mul(transpose(cs),w,cs)),transpose(cs),w))
    b = list(map(coord,probes))
    for q in transpose(perp):
        if eliminate(b+[q]) > len(b):
            b.append(q)
    assert len(b) == 10 and zero(mul(b,w,cs))
    return transpose(b+transpose(cs))


basis = complete()
gram = mul(transpose(basis),w,basis)
gi = inv(gram)
bs = take(basis,range(10))
colors = transpose([coord(t) for t in [C,D]])
front = mul(transpose(bs),l0)
delta = [mul(transpose(bs),t) for t in lh]
back = mul(transpose(colors),l0)
shifts = [mul(transpose(colors),t) for t in lh]


def combine(base,changes,n):
    return add(base,*(scale(a,m) for a,m in zip(n,changes)))


def interpolation():
    # The common denominator is (1+r)(1+4r). The identity P^3=5P^2-4P
    # and L_H P=0 were checked on import by check_probe.
    nodes = [[F(0)]*3] + eye(3) + scale(-1,eye(3))
    nodes += [[a+b for a,b in zip(i,j)] for i,j in combinations(eye(3),2)]
    for r in [F(1),F(2),F(3)]:
        U = inv(add(v,scale(r,energy)))
        for n in nodes:
            a,b,d = n
            L = combine(front,delta,n)[:4]
            Zq = mul(L,U,transpose([L[3]]))
            assert Zq == col([8*a,(32*d-7*b)/4,-(32*b+7*d)/4,
                              F(26041,288)+118/(1+r)])
            cross = mul(L[:2],U,transpose(combine(back,shifts,n)))
            assert cross == [[-(32*a*r+8*a+52*r+25)/(3*(4*r+1)),0],
                             [(7*b-32*d)/12,(576*sum(t*t for t in n)-1327)/F(288)]]
    print("Four signed readouts and rank-two coupling: 3 ratios x 10 quadratic nodes")


def select_range(e):
    # Pick two independent columns, then a left inverse using two rows.
    indices = next(ij for ij in combinations(range(10),2) if eliminate(take(e,ij)) == 2)
    k = take(e,indices)
    rows = next(ij for ij in combinations(range(10),2) if det([k[i] for i in ij]))
    left = mul(inv([k[i] for i in rows]),[eye(10)[i] for i in rows])
    assert mul(left,k) == eye(2)
    return k,left


def reconstruction():
    n, rho, r = [F(2,3),F(-1,3),F(2,3)], F(2,3), F(7,5)
    u = inv(add(v,scale(rho,energy)))
    l = combine(l0,lh,n)
    Z = scale(rho,mul(gi,transpose(basis),l,u,transpose(l),basis))
    assert eliminate(Z) == 12
    z1,z2,z3 = map(F,(-1,-2,-4))
    # Simulate raw responses via the setting equation, not its Schur complement.
    def measure(z):
        symbol = sub(scale(z,inv(u)),scale(rho,mul(transpose(l),wi,l)))
        q = mul(transpose(bs),l)
        return scale(rho/r,mul(take(gi[:10],range(10)),q,inv(symbol),transpose(q)))
    R1,R2,R3 = map(measure,[z1,z2,z3])
    pencil = scale(1/(z2-z1),sub(scale(z1,inv(R2)),scale(z2,inv(R1))))
    # Certify the unique eigenvalue of multiplicity eight without root rounding.
    assert eliminate(sub(pencil,scale(r,eye(10)))) == 2
    def recover(z,R):
        return scale(z,sub(eye(10),inv(add(eye(10),scale(r,R)))))
    Q1,Q2,Q3 = map(recover,[z1,z2,z3],[R1,R2,R3])
    E = scale(1/(z2-z1),sub(Q1,Q2))
    G = scale(1/(z3-z1),sub(Q1,Q3))
    k,left = select_range(E)
    e2 = mul(left,E,k)
    ratio = mul(left,G,k,inv(e2))
    d = mul(inv(sub(ratio,eye(2))),sub(scale(z3,ratio),scale(z2,eye(2))))
    corr = mul(sub(scale(z2,eye(2)),d),left,E)
    A = sub(Q1,mul(k,corr))
    bottom = mul(sub(scale(z1,eye(2)),d),corr)
    recovered = [a+b for a,b in zip(A,k)]+[a+b for a,b in zip(bottom,d)]
    assert A == take(Z[:10],range(10))
    # Exact similarity, hence all 12 roots with their multiplicities.
    H = mul(left,take(Z[:10],(10,11)))
    change = [a+[0,0] for a in eye(10)]+[[0]*10+a for a in H]
    assert eliminate(change) == 12 and mul(recovered,change) == mul(change,Z)
    t1,t2,t3,t4 = transpose(mul(take(gram[:10],range(10)),A))[3][:4]
    square = (t1/8)**2 + 16*(t2*t2+t3*t3)/1073
    recovered_ratio = F(isqrt(square.numerator),isqrt(square.denominator))
    assert recovered_ratio**2 == square and recovered_ratio == rho
    assert t4 == rho*(F(26041,288)+118/(1+rho))
    assert [t1/(8*rho),-4*(7*t2+32*t3)/(1073*rho),
            4*(32*t2-7*t3)/(1073*rho)] == n
    print("Three compressed matrices at -1,-2,-4: gain ratio 7/5 has nullity eight")
    print("Recovered visible block and all 12 roots by exact similarity")
    print("Recovered signed direction (2,-1,2)/3 at coupling ratio 2/3")


if __name__ == '__main__':
    interpolation()
    reconstruction()
    print("PASS")
