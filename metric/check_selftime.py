"""Direct Taylor checks for the unparameterized two-component experiment."""
from fractions import Fraction as F
from math import isqrt

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

# Use the velocity equations in phase.md, independently of the
# angular-momentum recurrence in check_phase.py. Reduce rational Taylor
# coefficients modulo a prime larger than all orders in this check.
MOD = 1000003
assert all(MOD % i for i in range(2, isqrt(MOD)+1))


def div(a, b):
    return a * pow(b, -1, MOD) % MOD


def residue(a):
    return div(a.numerator, a.denominator)


def jets(modes, degree):
    def blank():
        return [0] * (degree+2)

    def mul(a, b, n):
        return sum(a[i]*b[n-i] for i in range(n+1)) % MOD

    w, v, px, py, ub, iw, iu, dlog = [blank() for _ in range(8)]
    c, ax, ay, axu, ayu, w2, f, ap, energy, wc = [blank() for _ in range(10)]
    gx, gy, co, si, rx, ry = [blank() for _ in range(6)]
    w[0] = ub[0] = iw[0] = iu[0] = co[0] = 1
    waves = {}
    for j, (p, r) in modes.items():
        # At nz order compute e^(qX) (u/t)^j times f(Y) and -f'(Y).
        z, a, factor = blank(), blank(), blank()
        z[0], a[0] = div(r, j+1), p % MOD
        waves[j] = (z, a, factor)
    for n in range(degree+1):
        for j, (z, a, _) in waves.items():
            if n >= j:
                c[n] += z[n-j]
                ax[n] += a[n-j]
                ay[n] += (j+1)*z[n-j]
            if n >= j-1:
                axu[n] += j*mul(a, iu, n-j+1)
                ayu[n] += j*(j+1)*mul(z, iu, n-j+1)
        rx[n] = (mul(co, px, n)-mul(si, py, n)) % MOD
        ry[n] = (mul(si, px, n)+mul(co, py, n)) % MOD
        w2[n] = mul(w, w, n)
        f[n] = div(mul(c, c, n)-mul(v, v, n), 2)
        wc[n] = mul(w, c, n)
        ap[n] = (mul(ax, px, n)+mul(ay, py, n)) % MOD
        energy[n] = (int(n == 0)+mul(px, px, n)+mul(py, py, n)
                     +mul(w2, f, n)+2*mul(w, ap, n)) % MOD
        # P'=w^2(-A_u - v A/2 - c J A/2) - wc J P
        gx[n] = (-axu[n]-div(mul(v, ax, n)-mul(c, ay, n), 2)) % MOD
        gy[n] = (-ayu[n]-div(mul(v, ay, n)+mul(c, ax, n), 2)) % MOD
        m = n+1
        px[m] = div(mul(w2, gx, n)+mul(wc, py, n), m)
        py[m] = div(mul(w2, gy, n)-mul(wc, px, n), m)
        w[m] = div(mul(v, w2, n), 2*m)
        v[m] = div(mul(iw, energy, n), 2*m)
        co[m] = div(-mul(wc, si, n), 2*m)
        si[m] = div(mul(wc, co, n), 2*m)
        ub[m] = div(w[m], m+1)
        iu[m] = -mul(ub, iu, m) % MOD
        iw[m] = -mul(w, iw, m) % MOD
        dlog[n] = (m*ub[m]-mul(ub, dlog, n)) % MOD
        for j, (z, a, factor) in waves.items():
            q = j+1
            factor[n] = (q*px[n]+j*dlog[n]) % MOD
            z[m] = div(mul(factor, z, n)-mul(py, a, n), m)
            a[m] = div(mul(factor, a, n)+(q*q-1)*mul(py, z, n), m)
    return rx, ry


for j, h in ((2, 16), (2, 98), (16, 98)):
    for p, r in [(0, 3), (5, -7), (-8, 1)]:
        q, Q = j+1, h+1
        N = p*p+r*r
        lam = F(r*r, N)
        D = F(j, 2*j+1)*(-1+(lam-F(1, 2))/q**2)
        E = ((F(j, Q)*(-q+lam/q)+F(h, q)*(-Q+lam/Q)+F(1, 2*q)+F(1, 2*Q))
             /(j+h+1) - F(1, 2*q*q) - F(1, 2*Q*Q))
        assert E < -2 < (2*j+1)*D/j < 0
        n = j+h+1
        x, y = jets({j: (p, r)}, n)
        X, Y = jets({j: (p, r), h: (p, r)}, n)
        assert x[j] == -p % MOD and y[j] == -r % MOD
        assert x[j+2] == div(-p*(j+3), 24) and y[j+2] == div(-r*(j+3), 24)
        transverse = [(p*b-r*a) % MOD for a, b in zip(x, y)]
        second = [(p*b-r*a) % MOD for a, b in zip(X, Y)]
        assert not any(transverse[:2*j+1])
        assert transverse[2*j+1] == residue(r*N*D)
        assert second[:n] == transverse[:n]
        assert (second[n]-transverse[n]) % MOD == residue(r*N*E)
print("PASS nine transverse bends and mixed timing obstructions")

for j, ell in [(2, 16), (2, 98), (16, 98)]:
    x, y = jets({j: (3, 0), ell: (-5, 7)}, ell+2)
    assert not any(y[:ell]) and y[ell] == -7 % MOD
    ratio = div(y[ell+2], y[ell]) - div(ell*x[j+2], j*x[j])
    assert ratio % MOD == div(j-ell, 8*j)
x, y = jets({2: (-4, 0), 16: (3, 0), 98: (9, 0)}, 148)
assert not any(y)
print("PASS delayed cosine shapes, constant-rate correction and straight sine ray")


# Two actual nonlinear velocity series differing at power 16. Solve for
# the clock by composition with the first series, term by term.
order = 39
base = jets({2: (-1, 0), 16: (-5, 0)}, order)[0]
target = jets({2: (-1, 0), 16: (-2, 0)}, order)[0]
clock = [0, 1]+[0]*(order-1)


def compose():
    f = [0]*(order+1)
    for k in range(order, -1, -1):
        f = [base[k]]+[sum(f[i]*clock[n-i] for i in range(n)) % MOD
                      for n in range(1, order+1)]
    return f


for n in range(3, order+1):
    clock[n-1] = div(target[n]-compose()[n], 2*base[2])
assert compose() == target[:order+1]
assert not any(clock[2:15]) and clock[15] != 0
print("PASS matched two different nonlinear records by a nontrivial clock through order 39")
print("Jet checks use rational coefficients reduced modulo", MOD)
