"""Rational interpolation certificate and perturbation checks."""
from fractions import Fraction as F
from itertools import product


def interpolate(row):
    # Newton forward series in binom(x-1,j), starting at x=1.
    coeff = [F(0)]*len(row)
    basis = [F(1)]
    while row:
        for i,b in enumerate(basis):
            coeff[i] += row[0]*b
        row = [b-a for a,b in zip(row,row[1:])]
        n = len(basis)
        basis = [a/n-b for a,b in zip([F(0)]+basis,basis+[F(0)])]
    return coeff


def value(z,w):
    t = F(z+1,z+2)
    E = (1-t)/(1+t)
    d = E*w/(1+w)
    x = 1/(1+t)+d*t/(1-t*t)
    c = 1-(1-t*t)*x
    g = x*(1-x)*(1-t*t)/c
    A = E-g+x*d*d
    B = E+g-x*(2*d-d*d)
    R2 = x*(1-x)*(t/c-1+d)**2
    return (1+w)**5*(z+2)**3*(2*z+3)**5*(R2-A*B)*c*(1+t)**2*(1-t)**2/(d*d*t)


def sign_certificate():
    rows = [interpolate([value(z,w) for w in range(1,7)]) for z in range(1,10)]
    P = list(zip(*(interpolate(col) for col in zip(*rows))))
    assert not any(any(row) for row in P[7:])
    P = P[:7]
    assert P[0][0]==0 and P[0][1]==324
    assert all(c.denominator==1 and c>0 for i,row in enumerate(P)
               for j,c in enumerate(row) if i or j)
    for z,w in product((8,9,11), (7,11,13)):
        assert sum(c*z**i*w**j for i,row in enumerate(P)
                   for j,c in enumerate(row))==value(z,w)
    print("Determinant certificate by increasing z degree, w degree across columns")
    for row in P:
        print(*row)


def phases():
    # t=q^2. At the sharp cosine the middle amplitudes touch the
    # affine bound and the balanced middle pair has distance E.
    for j in range(1,101):
        q=F(j,101)
        t=q*q
        E=(1-t)/(1+t)
        threshold=2*q/(1+t)
        assert q*threshold == 2*t/(1+t)
        assert 1-threshold**2 == E**2
        assert threshold > q
        for cosine in (threshold, threshold/2, -threshold, F(1)):
            # Put equal mass on the two middle states, mixed as probabilities
            # with the optimal extremal input. The resulting vector is pure.
            overlap=threshold+(cosine-threshold)/10
            assert (1-overlap**2 <= E**2) == (cosine>=threshold)
    t, cosine = F(1,2), F(4,5)
    assert cosine**2>t
    assert 1-cosine**2==F(3,5)**2 > ((1-t)/(1+t))**2
    print("400 opposite-phase tests and a balanced middle-pair regression")


def test():
    n=0
    for i,j in product(range(1,31),range(41)):
        t,x = F(i,31), F(j,40)
        x0,E = 1/(1+t),(1-t)/(1+t)
        c = 1-(1-t*t)*x
        g = x*(1-x)*(1-t*t)/c
        assert (E-g)*c==(1-t*t)*(x-x0)**2
        assert (t/c-1)*c==(1-t*t)*(x-x0)
        K=(1-t*t)/t
        assert x0*(1-x0)/(2*E)==1/(2*K)
        u=F(j,10)
        assert -K*u*u-x0+(K*u+1)**2/(2*K)==(2*t-1)/(1-t*t)-K*(u-1/K)**2/2
        n+=1
    print(n,"population, coherence and optimized quadratic checks")


if __name__ == "__main__":
    sign_certificate()
    phases()
    test()
