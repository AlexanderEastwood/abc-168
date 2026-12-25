"""Standing-wave weight audit from the scalar xy obstruction.
Requires SymPy. Run with python -I audit.py. Reads no external files.
"""
from math import comb
from collections import defaultdict
import sympy as sy
from sympy import QQ_I as C

ii = C(0, 1)


def inverse(v):
    return C.one / C(v)


class Jet:
    """Full Laurent series in exp(i z), with Taylor jets in p through degree two."""
    def __init__(self, v):
        self.d = v if isinstance(v, dict) else {(0, 0): C.convert(v)}

    def __add__(self, v):
        if not isinstance(v, Jet):
            v = Jet(v)
        d = dict(self.d)
        for j, x in v.d.items():
            d[j] = d.get(j, C.zero) + x
        return Jet({j: x for j, x in d.items() if x})

    __radd__ = __add__

    def __neg__(self):
        return Jet({j: -x for j, x in self.d.items()})

    def __sub__(self, v):
        return self + (-v)

    def __rsub__(self, v):
        return -self + v

    def __mul__(self, v):
        if not isinstance(v, Jet):
            v = Jet(v)
        d = defaultdict(lambda: C.zero)
        for (j, a), f in self.d.items():
            for (k, b), g in v.d.items():
                if j + k <= 2:
                    d[j+k, a+b] += f*g
        return Jet({j: x for j, x in d.items() if x})

    __rmul__ = __mul__

    def __pow__(self, n):
        assert n >= 0
        val = Jet(1)
        for _ in range(n):
            val *= self
        return val

    def eta(self):
        return Jet({(j-1, a): -j*f for (j, a), f in self.d.items() if j})

    def z(self):
        return Jet({(j, a): ii*a*f for (j, a), f in self.d.items() if a})

    def mode(self, a):
        return self.d.get((0, a), C.zero)


def calculate(W, g, p0, s0=0, c0=1, extra=False):
    """Independent full-mode computation from the raw Q,D coefficients of G."""
    e = Jet({(1, 0): C.one})
    p = p0 + e
    a = Jet(inverse(p0))-e*inverse(p0**2)+e**2*inverse(p0**3)
    s = (1-e**2*inverse(2))*s0 + e*c0
    c = (1-e**2*inverse(2))*c0 - e*s0
    cz = Jet({(0, 1): inverse(2), (0, -1): inverse(2)})
    sz = Jet({(0, 1): -ii/2, (0, -1): ii/2})
    q = 2*(s-p*c)
    u = q*cz
    # q_eta known explicitly, so its complete second-order jet is available.
    q_eta = -2*p*s
    x = 4*p**3*c*cz
    y = -4*p**3*s*sz
    j = 2*(x*x-y*y)
    # Allow complex unconstrained mean and time jets in the comparison lift.
    mean = Jet(C(3, 5)) + e*C(2, -3) + e**2*C(-7, 4)
    n = mean + p*q*q_eta*(2*cz**2-1)*inverse(4)
    sigma = 2*n + p**2*((q_eta*cz)**2-u.z()**2)
    rho = -2*sigma - j*inverse(12)
    if W == 2:
        rho += j*g[1]
    if extra:
        # Stronger than needed. Permit unrelated complex first harmonics
        # and two derivatives, as well as the arbitrary complex mean.
        rho += Jet({(0, 1): C(2,-3), (1,-1): C(-3,1), (2,1): C(1,5)})
    det = -j*rho*inverse(2)
    GQ, GD = Jet(0), Jet(0)
    for m, v in enumerate(g):
        h = W-2*m
        if h:
            GQ += j**(h-1)*det**m*(h*v)
        if m:
            GD += j**h*det**(m-1)*(m*v)
    b = -j*GD*inverse(4)
    ell = -3*GQ + (3*rho*inverse(2)-j*inverse(8))*GD
    F, H = ell*x, ell*y
    obstruction = (6*(b.z()*u.eta()-b.eta()*u.z()-2*a*b*u.z())
                   -H.eta().eta()-H.z().z()-2*F.z().eta()
                   -4*a*(F.z()+H.eta())-6*a**2*H)
    N = 2*W-1
    assert all(abs(k) <= N for _, k in obstruction.d)
    plus, minus = obstruction.mode(N), obstruction.mode(-N)
    real = (plus + C(minus.x, -minus.y))/2
    assert plus == real and not plus.x
    return real / ii


def diagonal(W, m):
    r = 2*W-2
    return 12*(3*r-3*m+1)*((r+1)*m-r*W)


def predicted(W, g, p, c):
    f = [sum(g[k]*comb(k,m)*inverse(24**(k-m)) for k in range(m,len(g)))
         for m in range(len(g))]
    if W == 2:
        f[0] -= g[1]**2*inverse(4)
    return c*p**2*(8*p**6)**(W-1)*sum(
        f[m]*diagonal(W,m)*inverse(8*p**2)**m for m in range(len(g)))


def symbolic():
    W, m, p = sy.symbols('W m p')
    r = 2*W - 2
    N = r+1
    B, Bp, L, Lp = sy.symbols('B Bp L Lp')
    # At s=0,c=1, the raw (2W-1)st coefficient of O/i.
    raw = (-6*p*(Bp-2*B/p)-2*(6*p**2*L+2*p**3*Lp)
           +4*N*(3*p**2*L+p**3*Lp)-4/p*(2*N*p**3*L-2*p**3*L))
    val = raw.subs({Bp: (3*r-3*m+3)*B/p, Lp: (3*r-3*m)*L/p})
    val = val.subs({B: -2*m*p**2, L: -3*(W-m)})
    assert sy.expand(val - p**2*diagonal(W,m)) == 0
    # Nonconstant axial source condition matters for averaging already at W=4.
    j, R, t, h = sy.symbols('j R t h')
    rho = R + h*t
    GD = -j*rho
    b = -j*GD/4
    ell = (3*rho/2 - j/8)*GD
    assert sy.expand(b).coeff(t) == j**2*h/4
    assert sy.expand(ell).coeff(t,2)/2 == -3*j*h**2/4
    print('Symbolic diagonal multiplier and nonlinear averaging control passed.')


def arbitrary_phase():
    # Compare the scalar formula at general phases against the full
    # Fourier computation. The total derivative keeps delta fixed.
    p, s, c, x = sy.symbols("p s c x")
    def dot(v):
        return v.diff(p)+c*v.diff(s)-s*v.diff(c)
    count = 0
    for W in (2, 3, 4, 5, 7, 8, 10, 12):
        g = [(-1)**m*(m+3) for m in range(W//2+1)]
        F = sum(v*(x+sy.Rational(1,24))**m for m,v in enumerate(g))
        if W == 2:
            F -= sy.Rational(g[1]**2,4)
        y = (p-s*c)/(8*p**3)
        j = (8*p**6)**(W-1)
        B = -j*F.diff(x).subs(x,y)/4
        L = -3*j*(W*F-x*F.diff(x)).subs(x,y)
        r = 2*W-2
        scalar = (6*((s-p*c)*(dot(B)-2*B/p)-r*B*p*s)
                  +2*p**3*(s*(r*r*L-dot(dot(L))-2*dot(L)/p)+2*r*c*(dot(L)+L/p)))
        for p0, a, b, d in [(1,3,4,5), (2,-12,5,13), (3,8,-15,17)]:
            v, w = sy.Rational(a,d), sy.Rational(b,d)
            val = scalar.subs({p:p0, s:v, c:w})
            assert v*v+w*w==1
            assert calculate(W,g,p0,C.convert(v),C.convert(w),extra=True)==C.convert(val)
            count += 1
    print(count, "mixed-polynomial checks at general phases passed with complex first harmonics.")


def main():
    arbitrary_phase()
    symbolic()
    cases = 0
    for W in range(2,13):
        M = W//2
        for m in range(M+1):
            assert diagonal(W,m) < 0
            v = [int(j==m) for j in range(M+1)]
            assert calculate(W,v,1) == predicted(W,v,1,1)
            cases += 1
        v = [(-1)**j*(j+2) for j in range(M+1)]
        assert calculate(W,v,2,0,-1) == predicted(W,v,2,-1)
        cases += 1
    print(cases, 'exact full-mode checks passed with complex free means for W=2,...,12.')
    g = [C(4)/21, C.one]
    assert calculate(2,g,1) == C.zero and calculate(2,g,2) == C(9216)
    assert calculate(4,[0,0,1],1,1,0) == C(52160)
    print('At s=0,c=1 and p=1, G=D+(4/21)J^2 fools a single sample.')
    print('D^2 at s=1,c=0 and p=1 gives 52160.')


if __name__ == '__main__':
    main()
