"""Exact truncated forward and inverse tests for subleading.md."""
from fractions import Fraction as Q
from math import factorial

if not __debug__:
    raise SystemExit("Checks require assertions.")


class C:
    """Gaussian rationals. Do not coerce to complex floats."""
    def __init__(self, r=0, i=0):
        self.r, self.i = Q(r), Q(i)

    def __bool__(self):
        return bool(self.r or self.i)

    def __eq__(self, x):
        return (self.r, self.i) == (cx(x).r, cx(x).i)

    def __add__(self, x):
        if isinstance(x, Jet):
            return NotImplemented
        x = cx(x)
        return C(self.r+x.r, self.i+x.i)

    __radd__ = __add__

    def __neg__(self):
        return C(-self.r, -self.i)

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return x + (-self)

    def __mul__(self, x):
        if isinstance(x, Jet):
            return NotImplemented
        x = cx(x)
        return C(self.r*x.r-self.i*x.i, self.r*x.i+self.i*x.r)

    __rmul__ = __mul__

    def conj(self):
        return C(self.r, -self.i)

    def inv(self):
        m = self.r**2+self.i**2
        return C(self.r/m,-self.i/m)

    def __truediv__(self, x):
        return self*cx(x).inv()

    def __rtruediv__(self, x):
        return self.inv()*x


def cx(x):
    return x if isinstance(x,C) else C(x)


order = 4
zero = (0,0)
osc = True
omega = 2
c0 = Q(11,10)
weights = [3,17,99,577,3363,19601,114243]


def exponent(k):
    i,j = k
    return C(Q(i+j,2),omega*(i-j)) if osc else C(2*i)


def jet(x):
    return x if isinstance(x, Jet) else Jet(x)


class Jet:
    """Monomials index Delta^(1/2 +/- i*omega), or powers of Delta^2."""
    def __init__(self, x=0):
        if isinstance(x,dict):
            self.d = {k:cx(v) for k,v in x.items() if v}
        else:
            self.d = {zero:cx(x)} if x else {}

    def __getitem__(self, k):
        return self.d.get(k,C())

    def __eq__(self, x):
        return self.d == jet(x).d

    def __add__(self, x):
        out = self.d.copy()
        for k,v in jet(x).d.items():
            out[k] = out.get(k,C())+v
        return Jet(out)

    __radd__ = __add__

    def __neg__(self):
        return Jet({k:-v for k,v in self.d.items()})

    def __sub__(self, x):
        return self+(-x)

    def __rsub__(self, x):
        return (-self)+x

    def __mul__(self, x):
        out = {}
        for (i,j),v in self.d.items():
            for (a,b),w in jet(x).d.items():
                if i+j+a+b > order:
                    continue
                k = (i+a,j+b)
                out[k] = out.get(k,C())+v*w
        return Jet(out)

    __rmul__ = __mul__

    def inverse(self):
        v = self[zero].inv()
        x = Jet(1)-self*v
        b = Jet(1)
        for _ in range(order):
            b = 1+b*x
        assert self*b*v == 1
        return b*v

    def D(self):
        return Jet({k:exponent(k)*v for k,v in self.d.items()})

    def primitive(self):
        assert not self[zero]
        return Jet({k:v/exponent(k) for k,v in self.d.items()})

    def exp0(self):
        assert not self[zero]
        v = Jet(1)
        for i in range(order,0,-1):
            v = 1+self*v*Q(1,i)
        return v


def keys():
    return [(i,n-i) for n in range(1,order+1)
            for i in (range(n+1) if osc else [n])]


def evaluate(M, y, l):
    out = Jet()
    for i in range(order,-1,-1):
        out = out*y+M[l+i]/factorial(i)
    return out


def spectrum(M):
    """Lagrange polynomials recover signed coefficients from moments."""
    a = []
    for q in weights:
        l = [Q(1)]
        for p in weights:
            if p == q:
                continue
            z = [Q(0)]*(len(l)+1)
            for i,x in enumerate(l):
                z[i] -= x*p/(q-p)
                z[i+1] += x/(q-p)
            l = z
        a.append(sum(x*m for x,m in zip(l,M)))
    assert all(sum(x*q**i for x,q in zip(a,weights)) == m for i,m in enumerate(M))
    return a


def forward(M):
    # Equations for y, W, B, with c=(1+D)B and B=e/Delta.
    a = spectrum(M)
    y = W = Jet()
    B = Jet(c0)
    for k in keys():
        v = exponent(k)
        c = B+B.D()
        J = evaluate(M,y,0)
        m = evaluate(M,y,1)
        r1 = (B*y.D()+W)[k]
        r2 = (B*W.D()-m+c*(1-J-W))[k]
        r3 = (c*c-Q(3,2)+J+(W*W+delta2*B*B)*Q(1,2))[k]
        divisor = M[2]+c0*M[1]+c0**2*v*(v-1)+(1-M[0])*M[1]/(2*c0)
        rhs = r2-c0*(v-1)*r1-(1-M[0])*r3/(2*c0)
        if osc and sum(k)==1:
            assert not divisor and not rhs
            yy = C(Q(1,5),Q(k[0]-k[1],7))
        else:
            yy = rhs/divisor
        y += Jet({k:yy})
        W += Jet({k:-r1-c0*v*yy})
        B += Jet({k:(-r3-M[1]*yy)/(2*c0*(1+v))})
    c = B+B.D()
    J,m,n = (sum(x*q**l*(q*y).exp0() for q,x in zip(weights,a)) for l in range(3))
    assert B*y.D()+W == 0
    assert B*W.D()-m+c*(1-J-W) == 0
    assert c*c-Q(3,2)+J+(W*W+delta2*B*B)*Q(1,2) == 0
    assert 2*B*c.D() == W*(1-J)-W*W-delta2*B*B
    if osc:
        for s in (y, W, B):
            assert all(s[(i,j)].conj()==s[(j,i)] for i,j in keys())
    else:
        stiffness = M[2]+c0*M[1]+(1-M[0])**2/2
        assert y[(1,0)] == -c0*(1-M[0])/(4*(2*c0**2+stiffness))
    F = (1-W)*B.inverse()
    H = (n+c*m+(J*J-2*J*(1-W))*Q(1,2))*(B*B).inverse()
    return F,H,y,W,B


def inverse(F,H):
    # Recover from observables only, then extract one moment at each order.
    B = Jet(1/F[zero])
    for k in keys():
        c = B+B.D()
        W = 1-B*F
        J = Q(3,2)-c*c-(W*W+delta2*B*B)*Q(1,2)
        v = exponent(k)
        residual = (2*B*c.D()-W*(1-J)+W*W+delta2*B*B)[k]
        divisor = 2*B[zero]*v*(1+v)+(1-J[zero])/B[zero]
        B += Jet({k:-residual/divisor})
    c = B+B.D()
    W = 1-B*F
    J = Q(3,2)-c*c-(W*W+delta2*B*B)*Q(1,2)
    y = (-W*B.inverse()).primitive()
    m = c*(1-J-W)+B*W.D()
    n = B*B*H-c*m-(J*J-2*J*(1-W))*Q(1,2)

    def extract(g):
        out = [g[zero]]
        term = Jet(1)
        remainder = g-out[0]
        for i in range(1,order+1):
            term = term*y*Q(1,i)
            value = remainder[(i,0)]/term[(i,0)]
            assert not value.i
            out.append(value)
            remainder -= value*term
        assert remainder == 0
        return out

    m1, m2 = extract(m), extract(n)
    assert m1[1:] == m2[:-1]
    return [J[zero]]+m1+[m2[-1]], y, W, B


for osc in (True,False):
    delta2 = Jet({(2,2) if osc else (1,0):1})
    M0 = Q(3,2)-c0**2
    M1 = c0*(1-M0)
    M2 = c0**2*(omega**2+Q(1,4))-c0*M1-(1-M0)**2/2
    M = [M0,M1,M2,Q(13),Q(15),Q(-31),Q(8)]
    F,H,y,W,B = forward(M)
    recovered = inverse(F,H)
    assert recovered == (M,y,W,B)
    assert F[(1,0)]
    # Two profiles with same leading state and linear oscillation
    # but third moments differing by 1.
    M[3] += 1
    f,h,Y,w,b = forward(M)
    assert inverse(f,h) == (M,Y,w,b)
    assert f[zero]==F[zero] and h[zero]==H[zero]
    assert f[(1,0)]==F[(1,0)] and f[(2,0)]!=F[(2,0)]
    assert (b*b*h-B*B*H)[(1,0)]==y[(1,0)]
    print("Oscillatory" if osc else "Even-power",
          "branch: recovered moments 0 to 6 and the third-moment change")


def test_offsets(m):
    """Collisions for a fixed frequency have a common rational direction."""
    from itertools import combinations
    from math import gcd

    # Sparse coordinates in the independent list h_i.
    offsets = [{}]+[{i:j} for i in range(m-7)
                    for j in range(1,4 if i < 3 else 2)]
    assert len(offsets) == m
    classes = {}
    for a,b in combinations(range(m),2):
        A,B = offsets[a],offsets[b]
        diff = [(i,A.get(i,0)-B.get(i,0)) for i in sorted(A.keys()|B.keys())]
        assert 1 <= len(diff) <= 2 and all(x for i,x in diff)
        g = gcd(*(abs(x) for i,x in diff))
        if diff[0][1] < 0:
            g = -g
        direction = tuple((i,x//g) for i,x in diff)
        classes.setdefault(direction,[]).append((a,b))

    losses = []
    for edges in classes.values():
        # Collapse every pair in this direction, a worst-case count.
        component = {}
        for a,b in edges:
            u,v = component.get(a,a), component.get(b,b)
            component[a],component[b] = u,v
            for i in component:
                if component[i] == v:
                    component[i] = u
        losses.append(len(component)-len(set(component.values())))
    assert max(losses) == 3


for count in range(10,65):
    test_offsets(count)
print("Logarithmic schedules: at most three nodes lost for sizes 10 to 64")


def compose(f, t):
    """Substitute argument times t, with t having constant coefficient 1."""
    assert t[zero] == 1
    out = Jet(f[zero])
    for k,v in f.d.items():
        if k == zero:
            continue
        power = exponent(k)
        term = Jet({k:v})
        out += term
        for n in range(1,order-sum(k)+1):
            term = term*(t-1)*((power+1-n)/n)
            out += term
    return out


def check_time_change(F,H):
    # Write X=x/c0 and T(X)=Delta/X. T(X)=c0*F(X*T(X)).
    t = Jet(1)
    for _ in range(order):
        t = c0*compose(F,t)
    assert t == c0*compose(F,t)
    # On the even branch the threshold dilation multiplier is rational.
    # In both branches check its strict modulus bound via the squared
    # magnitude of the scaled shift term.
    for k in [zero]+keys():
        power = 2*(1+exponent(k).r)
        assert power.denominator == 1 and Q(1,2)**power.numerator <= Q(1,4)
    if not osc:
        A = Jet({k:v*(1-Q(1,2)**(1+2*k[0]))/c0 for k,v in t.d.items()})
        assert Jet({k:v*c0/(1-Q(1,2)**(1+2*k[0])) for k,v in A.d.items()}) == t
    P = t*(1/c0)
    V = compose(H,t)*(P*P).inverse()
    # Revert with u(Delta)=X/Delta.
    u = Jet(1)
    for _ in range(order):
        u = compose(t,u).inverse()
    assert u*compose(t,u) == 1
    assert compose(P,u) == F
    assert compose(P*P*V,u) == H


for osc in (True,False):
    delta2 = Jet({(2,2) if osc else (1,0):1})
    check_time_change(*forward(M)[:2])
print("Trace thresholds: exact reversion in both branches through jet degree four")
