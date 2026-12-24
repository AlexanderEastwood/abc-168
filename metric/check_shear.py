"""Exact shear test for two Kantowski–Sachs Hopf branches. No dependencies."""
from math import comb

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

# Sparse integer polynomials in p, k, e, S, T. The final two variables
# stand for the signed velocities C_+, C_- until the square reduction.
ZERO = (0, 0, 0, 0, 0)


class Poly(dict):
    def __init__(self, data):
        if isinstance(data, int):
            data = {ZERO: data}
        super().__init__((m, a) for m, a in data.items() if a)

    def __add__(self, other):
        out = dict(self)
        for m, a in Poly(other).items():
            out[m] = out.get(m, 0) + a
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -a for m, a in self.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other, int):
            return Poly({m: other*a for m, a in self.items()})
        out = {}
        for (i, j, k, l, m), a in self.items():
            for (u, v, w, x, y), b in other.items():
                q = (i+u, j+v, k+w, l+x, m+y)
                out[q] = out.get(q, 0) + a*b
        return Poly(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        assert n >= 0
        if n == 0:
            return Poly(1)
        if n == 1:
            return self
        a = self**(n//2)
        return a*a if n % 2 == 0 else a*a*self

    def div(self, n):
        assert all(a % n == 0 for a in self.values())
        return Poly({m: a//n for m, a in self.items()})

    def diff(self, i):
        return Poly({m[:i] + (m[i]-1,) + m[i+1:]: m[i]*a
                     for m, a in self.items() if m[i]})

    def term(self, x, y):
        return Poly({m[:3] + (0, 0): a for m, a in self.items()
                     if m[3:] == (x, y)})

    def sub(self, i, num, den=1):
        # Substitute num/den in argument i and clear den^degree.
        deg = max(m[i] for m in self)
        blocks = [{} for _ in range(deg+1)]
        for m, a in self.items():
            blocks[m[i]][m[:i]+(0,)+m[i+1:]] = a
        return sum(Poly(b)*num**j*den**(deg-j) for j, b in enumerate(blocks))

    def normalize(self):
        # k=1/u, e=v/u. Multiply by u^n where n is the total k,e degree.
        n = max(m[1]+m[2] for m in self)
        return Poly({(i, n-j-l, l, x, y): a
                     for (i, j, l, x, y), a in self.items()})


p, k, e, S, T = (Poly({tuple(int(i == j) for i in range(5)): 1})
                  for j in range(5))
r, A, B = p+2, p*p+p-1, p*p+3*p+1
c, j = S+T, S-T


def data(q):
    # Twice a,b,d for each branch.
    return 1-k*A-p*q, k-1+q, k*B-1-r*q


def stress(q):
    a, b, d = data(q)
    return (r*b+d, 2*(a+2*b+d)+a*(2*b+d)+b*b+2*b*d,
            2*(a+b)*(2+b+d), 2*(a+d)*(2+2*b))


K, H, U, V = stress(e)  # 2r K, 8 rho, 8 U, 8 V in the note
assert stress(-e) == (K, H, U, V)

# Two linear conditions X*x+Z*z+f=0. First differentiate K/(2r).
# Then differentiate H/8 and use energy conservation.
X1 = 2*(K-(k-1)*K.diff(1))
Z1 = 2*(r*K.diff(0)-K)
f1 = K.diff(1)*c
X2 = -2*(k-1)*H.diff(1)-2*e*H.diff(2)+2*U+V
Z2 = 2*r*H.diff(0)-V
f2 = H.diff(1)*c+H.diff(2)*j
D = (X2*Z1-X1*Z2).div(8)
N = (Z2*f1-Z1*f2).div(4)
L = (X1*f2-X2*f1).div(4)
assert X1*N+Z1*L+2*D*f1 == 0*p
assert X2*N+Z2*L+2*D*f2 == 0*p


def delta(f):
    # 2D times the derivative, holding S and T fixed.
    return (2*r*L*f.diff(0)+(2*D*c-2*N*(k-1))*f.diff(1)
            +(2*D*j-2*N*e)*f.diff(2))


def velocity(q):
    # 2D C' = F C/E + D G/(r E). 2r C^2 = I.
    a, b, d = data(q)
    E = 2+2*b+d
    g = p*(2+a)+2*(r-1)*b-2*d
    F = -2*N*E-2*N*(2+d)-(N-L)*(2+2*b-d)
    G = b*d*g+a*d*E-r*a*b*E
    return E, F, G, a*b*d


E, F, G, I = velocity(e)
J, M, O, Y = velocity(-e)

# 2r E J D (2D)^2 times the forced Ricci difference, split as R0 + 2r R2.
R0 = (4*D**3*E*J*K
      + 2*D**2*(L.diff(3)*G*J+L.diff(4)*O*E))
R2 = (D*E*J*((3*N-L)*L+delta(L))
      - L*delta(D)*E*J
      + D*(L.diff(3)*F*S*J+L.diff(4)*M*T*E))
assert all(x+y == 2 for _, _, _, x, y in R2)
assert all(x+y == 0 for _, _, _, x, y in R0)
base = R0 + R2.term(2, 0)*I + R2.term(0, 2)*Y
amp = R2.term(1, 1)*(I+Y)


def positive(f, high):
    # 0<p<1, max(+A,-A)+pv < u < 1-v. For p below the root of A
    # use v_max=p, above it use (1-p)(p+2)/(1+p).
    u, v = k, e
    lo = (A if high else -A)+p*v
    g = f.normalize().sub(1, lo+(1-v-lo)*u)
    g = g.sub(2, v*(1-p)*r, 1+p) if high else g.sub(2, p*v)
    g = g.sub(1, u, 1+u).sub(2, v, 1+v)
    # beta = (sqrt(5)-1)/2. Pairs represent a+b beta, exactly.
    n = max(m[0] for m in g)
    powers = [(1, 0)]
    for _ in range(n):
        a, b = powers[-1]
        powers.append((b, a-b))
    # Replace p by beta*w/(1+w) or (beta+w)/(1+w).
    # Multiply by (1+w)^n. Cache expansions of each monomial.
    table = []
    for i in range(n+1):
        row = [[0, 0] for _ in range(n+1)]
        for j0 in (range(i+1) if high else [0]):
            a, b = powers[i-j0]
            for l in range(n-i+1):
                t = comb(n-i, l)*comb(i, j0)
                z = row[l+(j0 if high else i)]
                z[0] += a*t
                z[1] += b*t
        table.append(row)
    co = {}
    for (i, j0, l, x, y), value in g.items():
        assert x == y == 0
        for m, (a, b) in enumerate(table[i]):
            if a or b:
                z = co.setdefault((m, j0, l), [0, 0])
                z[0] += a*value
                z[1] += b*value
    count = 0
    for a, b in co.values():
        if a or b:
            t = 2*a-b
            # The sign of t+b sqrt(5), with strict positivity.
            assert ((b >= 0 and (t >= 0 or t*t < 5*b*b))
                    or (b < 0 and t > 0 and t*t > 5*b*b))
            count += 1
    # At the shared endpoint beta the upper chart has w=0.
    assert count and (not high or any(m == 0 and (a or b)
                                      for (m, _, _), (a, b) in co.items()))
    return count


for name, f in [('D', D), ('lower', 2*base-amp), ('upper', 2*base+amp)]:
    print(name, positive(f, False), positive(f, True))
print("PASS. Matching jets would force positive sphere-minus-circle Ricci.")
