"""Direct Ricci and Fourier checks of a polarized standing wave through order 3.

Use Python with SymPy 1.14 and assertions enabled. See einstein.md.
"""
import sympy as s

if not __debug__:
    raise RuntimeError("Use assertions.")

t = s.Symbol("eta", negative=True)
z, x, y = s.symbols("z x y", real=True)
a = -1 / t
k = s.Symbol("k", positive=True)
n, d, w = [s.Function(name)(t, z) for name in ("n", "d", "w")]
et = s.exp
coord = (t, z, x, y)
indices = range(4)
diagonal = [-a**2 * et(2*n), a**2 * et(2*n + 2*d),
            a**2 * et(2*w), a**2 * et(-2*w)]


def check(expr, label):
    result = expr.expand()
    if result != 0:
        result = s.simplify(result)
    if result != 0:
        raise AssertionError((label, result))


def metric(i, j):
    return diagonal[i] if i == j else s.S.Zero


def christoffel(h, i, j):
    return s.cancel((metric(h, j).diff(coord[i]) + metric(h, i).diff(coord[j])
                     - metric(i, j).diff(coord[h])) / (2 * diagonal[h]))


G = [[[christoffel(h, i, j) for j in indices] for i in indices] for h in indices]


def ricci(i, j):
    return sum(G[h][i][j].diff(coord[h]) - G[h][i][h].diff(coord[j])
               + sum(G[h][h][l] * G[l][i][j] - G[h][j][l] * G[l][i][h]
                     for l in indices) for h in indices)


# Multiply each row by a nowhere-zero factor to cancel exponential quotients.
factor = (1, et(-2*d), et(2*n - 2*w), et(2*n + 2*w))
E = {(i, j): (factor[i] * (ricci(i, j) - 3 * metric(i, j))).expand()
     for i in indices for j in indices if j >= i}

# Exact reduction, independent of the small-amplitude expansion.
D = 3 * a * (et(2*n) - 1)
N = (w.diff(t)**2 + et(-2*d) * w.diff(z)**2) / (2*a) - D/2
W = et(-2*d) * (w.diff(z, 2) - d.diff(z) * w.diff(z)) - (2*a + D) * w.diff(t)
F = a * n.diff(z) - w.diff(t) * w.diff(z)
check((E[2,2] + E[3,3]) / 2 - a*(d.diff(t) - D), "transverse sum")
check((E[2,2] - E[3,3]) / 2 - w.diff(t,2) + W
      - (d.diff(t) - D)*w.diff(t), "transverse difference")
check((E[0,0] + E[1,1]) / 2 - a*(2*n.diff(t) + d.diff(t) - 2*N - D), "base sum")
check(E[0,1] - 2*F, "momentum")
rules2 = {d.diff(t, 2): D.diff(t), n.diff(t, 2): N.diff(t),
          n.diff(t, z): N.diff(z), d.diff(t, z): D.diff(z)}
rules1 = {d.diff(t): D, n.diff(t): N, w.diff(t, 2): W}


def evolve(expr):
    return expr.xreplace(rules2).xreplace(rules1).expand()


check(evolve(F.diff(t)) - a*(1 - 3*et(2*n))*F, "constraint propagation")
L = et(-2*d) * (F.diff(z) - d.diff(z)*F) / a
constraint_rows = {(0, 0): L, (1, 1): -L, (0, 1): 2*F}
for ij, row in E.items():
    check(evolve(row) - constraint_rows.get(ij, 0), ("exact Ricci", ij))
print("Exact evolution and momentum propagation verified for all ten Ricci components.")

# The supplied *coframe* amplitude, and the two fundamental homogeneous waves.
angle = -k*t + s.Symbol("delta", real=True)
profile = 2 * (k*t*s.cos(angle) + s.sin(angle)) / k**3
check(profile.diff(t, 2) + 2*a*profile.diff(t) + k**2*profile, "seed")
p = s.Symbol("p", positive=True)
f = s.cos(p*t) + p*t*s.sin(p*t)
g = s.sin(p*t) - p*t*s.cos(p*t)
for h in (f, g):
    check(h.diff(t, 2) + 2*a*h.diff(t) + p**2*h, "Green basis")
check(f*g.diff(t) - g*f.diff(t) - p**3*t**2, "Wronskian")
print("The seed, homogeneous Green basis and nonzero Wronskian are verified.")

# Direct substitution back into the unreduced E. X = exp(i k z).
eps, X = s.symbols("eps X", nonzero=True)
q, v, n0, d0, d2 = s.symbols("q v n0 d0 d2", real=True)
r1, r3, v1, v3 = s.symbols("r1 r3 v1 v3", real=True)
n2 = q*v / (4*a)
S1 = 2*k**2*d0*q - 6*a*v*(n0 + n2/2)
S3 = 2*k**2*d2*q - 3*a*v*n2
rates = {
    q: v, v: -2*a*v - k**2*q,
    n0: (v**2 + k**2*q**2)/(4*a) - 3*a*n0,
    d0: 6*a*n0, d2: 6*a*n2,
    r1: v1, v1: S1 - 2*a*v1 - k**2*r1,
    r3: v3, v3: S3 - 2*a*v3 - 9*k**2*r3
}


def dt(expr):
    return expr.diff(t) + sum(expr.diff(variable)*rate for variable, rate in rates.items())


def dz(expr):
    return s.I*k*X*expr.diff(X)


def cos(j):
    return (X**j + X**(-j))/2


def jets(fields):
    replacements = {}
    for var, u in fields.items():
        replacements.update({var: u, var.diff(t): dt(u), var.diff(z): dz(u),
                             var.diff(t, 2): dt(dt(u)), var.diff(z, 2): dz(dz(u)),
                             var.diff(t, z): dz(dt(u))})
    # These are the only exponentials left in the normalized rows.
    assert all(row.atoms(s.exp) <= {et(2*n), et(-2*d)} for row in E.values())
    replacements.update({et(2*n): 1 + 2*fields[n], et(-2*d): 1 - 2*fields[d]})
    return replacements


fields = {n: eps**2*(n0 + n2*cos(2)), d: eps**2*(d0 + d2*cos(2)),
          w: eps*q*cos(1)}
quadratic = jets(fields)
for ij, row in E.items():
    value = row.xreplace(quadratic).expand()
    for order in range(3):
        check(value.coeff(eps, order), ("quadratic Ricci", ij, order))
    if ij == (2, 2):
        check(value.coeff(eps, 3) + S1*cos(1) + S3*cos(3), "uncompensated cubic")
print("Orders 0, 1 and 2 pass for all ten Ricci components, including the spatial mean.")

# Negative control. Force the homogeneous coefficients and their derivatives to zero.
dropped = jets({n: eps**2*n2*cos(2), d: eps**2*d2*cos(2), w: eps*q*cos(1)})
bad = (E[0, 0] + E[1, 1]).xreplace(dropped).expand().coeff(eps, 2).coeff(X, 0)
check(bad + v**2 + k**2*q**2, "omitted mean diagnostic")
print("Omitting the quadratic mean gives -(v**2 + k**2*q**2) in the summed base rows.")

fields[w] += eps**3 * (r1*cos(1) + r3*cos(3))
cubic = jets(fields)
for ij, row in E.items():
    value = row.xreplace(cubic).expand()
    for order in range(4):
        check(value.coeff(eps, order), ("cubic Ricci", ij, order))
print("Orders 0 through 3 pass for all ten Ricci components as Laurent identities.")
