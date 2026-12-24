"""Exact checks for the time-dependent damping and short-trip bounds."""
from fractions import Fraction as F
from math import factorial
from itertools import product


def interpolation():
    # Coefficients of each degree <= 2 in three nearby input coordinates.
    count = 0
    for a, b, c, d in product(range(-2, 3), repeat=4):
        for h in (F(1, 8), F(1, 32), F(1, 128)):
            pts = [i*h + (i*h)**2 for i in [1, 2, 3]]
            r = [F(0)]*3
            for j, w in enumerate(pts):
                u, v = pts[j-1], pts[j-2]
                value = c+d*w-w*(a+b*w)
                for k, term in enumerate([u*v, -u-v, F(1)]):
                    r[k] += term*value/((w-u)*(w-v))
            assert r == [c, d-a, -b]
            count += 1
    print(count, "quadratic Kraus determinant interpolations")


def mul(f, g):
    return [sum(f[j]*g[i-j] for j in range(i+1)) for i in range(6)]


def scale(c, f):
    return [c*x for x in f]


def add(*fs):
    return [sum(v) for v in zip(*fs)]


def rotate(a, omega, rate):
    # n=(sin(omega s),0,cos(omega s)). In co-rotating spinor axes
    # L = exp(s (a Z + i omega Y)/2). Its diagonal mean is c,
    # upper-right entry v. Input/output strong axes (±v,0,c)/hypot(v,c).
    a, w, rate = map(F, (a, omega, rate))
    z = (a*a-w*w)/4
    c = [z**(j//2)/factorial(j) if j%2 == 0 else F(0) for j in range(6)]
    v = [w*z**(j//2)/(2*factorial(j)) if j%2 else F(0) for j in range(6)]
    ident = [F(1)]+[F(0)]*5
    h = add(mul(c,c), mul(v,v), scale(-1,ident))
    inv = add(ident, scale(-F(1,2), h), scale(F(3,8), mul(h,h)))
    x, y = mul(v, inv), mul(c, inv)
    assert add(mul(x,x), mul(y,y)) == ident
    # Matrix exponential in Bloch coordinates with an affine last component.
    # Initial state is itself a power series in the full duration.
    dx, dy, dz = x, y, ident
    X, Y = x, y
    r = a*rate
    for k in range(1,6):
        dx, dy, dz = (add(scale(-r/2,dx),scale(-w,dy)),
                      add(scale(w,dx),scale(-r,dy),scale(r,dz)),
                      [F(0)]*6)
        def term(f):
            return [F(0)]*k + scale(F(1,factorial(k)),f[:6-k])
        X, Y = add(X,term(dx)), add(Y,term(dy))
    leak = scale(F(1,2),add(ident,mul(X,x),scale(-1,mul(Y,y))))
    det = scale(F(1,4),add(ident,scale(-1,mul(X,X)),scale(-1,mul(Y,Y))))
    assert leak == det == [0]*5+[r*w**4/1280]


def blocks():
    rate = F(2,5)
    assert rate-rate**2/4 > 0 and rate*(1-rate) > 0
    assert 3*rate-rate**2/4-1 == F(4,25)
    count = [0,0]
    for i,j in product(range(1,21),range(51)):
        # q=t^5, b=t for lambda=2/5.
        b = 1-F(i,1000)
        q = b**5
        g = 1-b*b
        u = F(j,50)
        c = 1-(1-q*q)*u
        A, B, H = 1/c-1, 1-q*q/c, b-q/c
        assert A*(1-u) == B*u <= (1-q)/(1+q)
        if B >= g:
            U, V = A+2*(1-q/c)**2/B,B
            assert U*(1-u)+V*u == 2*(1-q)/(1+q)
            assert U*V-A*(B-2*g)-2*H*H == 2*(1-b)*(1+b-2*q)/c > 0
            count[0] += 1
        else:
            U, V = A+2*g, 2*g-B
            assert U*(1-u)+V*u == 2*g
            assert U*V-A*(B-2*g)-2*H*H == 2*((A+g)*(2*g-B)-H*H) > 0
            count[1] += 1
        y = F((7*i+11*j)%47,46)
        gap2 = (A*(1-y)+(B-2*g)*y)**2+4*H**2*y*(1-y)
        slack = (A*(1-y)+B*y)**2-gap2
        assert slack == 4*y*(g*(B-g)*y+(g*A-H**2)*(1-y))
        assert max(gap2, (B*y-A*(1-y))**2) <= (U*(1-y)+V*y)**2
    assert min(count)>0
    print("Classical blocks in the two outer cases:", *count)


def solo():
    # Equivalent diagonal comparison parameterized by k. Check the cubic
    # coefficient of b_*^2 - exp(-2k eta) from rational power series.
    for i in range(1,51):
        k = F(i,51)
        # b_* = ((1-k)+(1+k)q)/((1+k)+(1-k)q).
        one = [F(1)]+[F(0)]*5
        def expo(t):
            return [t**j/factorial(j) for j in range(6)]
        q = expo(F(-1))
        num = add(scale(1-k,one),scale(1+k,q))
        den = add(scale(1+k,one),scale(1-k,q))
        diff = add(mul(num,num),scale(-1,mul(mul(den,den),expo(-2*k))))
        assert diff[:4] == [0,0,0,4*k*(1-k*k)/6]
    print("50 solo cubic coefficients, strictly positive")


if __name__ == "__main__":
    interpolation()
    count = 0
    for args in product([1,2,3,4],range(-4,5),[F(2,5),F(1,3),1]):
        rotate(*args)
        count += 1
    print(count, "turning-axis series through order five, leakage coefficient rate*a*omega^4/1280")
    blocks()
    solo()
