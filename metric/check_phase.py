"""Free-fall inverse tests. Run with python3 -I -B metric/check_phase.py."""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


# Check the transport and angular force directly from first derivatives of g
# at a regular cover point. Component order is u,v,X,Y.
def connection(u, v, modes):
    c, cu, a, b, au, bu, ax, ay, bx, by = [F(0)] * 10
    for j, p, r in modes:
        q = j+1
        # At X=Y=0 write p=-f'(0), r=q f(0).
        ci, ai, bi = u**j * r/q, u**j * p, u**j * r
        c, a, b = c+ci, a+ai, b+bi
        cu, au, bu = cu+j*ci/u, au+j*ai/u, bu+j*bi/u
        ax, ay = ax+q*ai, ay+(q*q-1)*ci
        bx, by = bx+q*bi, by-q*ai
    assert bx-ay == c
    D = range(4)
    Z = F(0)
    f = (c*c-v*v)/2
    g = [[f,-1,a,b],[-1,Z,Z,Z],[a,Z,1,Z],[b,Z,Z,1]]
    inv = [[Z,-1,Z,Z],[-1,a*a+b*b-f,a,b],[Z,a,1,Z],[Z,b,Z,1]]
    dg = [[[Z for i in D] for j in D] for k in D]
    for d, (df, da, db) in enumerate(((c*cu,au,bu),(-v,Z,Z),
                                       (c*b,ax,bx),(-c*a,ay,by))):
        dg[d][0][0] = df
        dg[d][0][2] = dg[d][2][0] = da
        dg[d][0][3] = dg[d][3][0] = db
    for i, j in product(D, repeat=2):
        assert sum(g[i][m]*inv[m][j] for m in D) == int(i == j)
    G = [[[sum(inv[i][m]*(dg[j][m][k]+dg[k][j][m]-dg[m][j][k])
               for m in D)/2 for k in D] for j in D] for i in D]

    def christ(x, y):
        return [sum(G[i][j][k]*x[j]*y[k] for j, k in product(D, repeat=2))
                for i in D]

    def dot(x, y):
        return sum(g[i][j]*x[i]*y[j] for i, j in product(D, repeat=2))

    K, E1, E2 = (0,1,0,0), (0,a,1,0), (0,b,0,1)
    for x, y in ((F(0),F(0)),(F(7,5),F(-4,7))):
        w = F(3,2)
        T = w, (1+x*x+y*y+f*w*w+2*w*(a*x+b*y))/(2*w), x, y
        assert dot(T,T) == -1
        assert christ(T,K) == [0,v*w/2,0,0]
        # The coefficient derivative of E1 is a multiple of K.
        assert dot(christ(T,E1),E2) == w*c/2
        acc = [-z for z in christ(T,T)]
        assert acc[0] == v*w*w/2
        assert acc[2] == -w*w*(au+v*a/2-c*b/2)+w*c*y
        assert acc[3] == -w*w*(bu+v*b/2+c*a/2)-w*c*x


for uv in ((F(3,5), F(-1,7)), (F(-2,3), F(2,5))):
    connection(*uv, [(2, 7, -3), (16, -5, 11), (98, 3, 4)])
print("PASS exact connection, angular force, recurrent null line and frame rotation")

# Independent unscaled proper-time series from the Euler equations for the
# canonical angular momenta L=P+wA. All coefficients are rational here.
# Test rational identities by reducing modulo one prime above the jet order.
MOD = 1000003
assert all(MOD % d for d in range(2, 1001))


def div(a, b):
    return (a*pow(b, -1, MOD)) % MOD


def jets(modes, order):
    # Append all Taylor coefficients online. Each pair in modes gives p,r.
    seq = lambda: [0]*(order+2)
    w, v, lx, ly, px, py, c, ax, ay, axx, axy, ayx, ayy = [seq() for _ in range(13)]
    ws, f, ap, l2, invw, wc, zc, zs, s, rx, ry, z = [seq() for _ in range(12)]
    ubar, dlog, zy, cx, cy = [seq() for _ in range(5)]
    sincos = {j: (seq(),seq()) for j in modes}
    w[0] = invw[0] = ubar[0] = zc[0] = 1
    for n in range(order+1):
        def mul(a, b):
            return sum(a[i]*b[n-i] for i in range(n+1)) % MOD

        # ubar=u/tau, dlog=d/dtau log(ubar). For ci=e^(qX) u^j f(Y),
        # ai=-e^(qX) u^j f'(Y), compute the derivatives of ci,ai after
        # removing the singular j/tau term. No powers of long series needed.
        for j, (p,r) in modes.items():
            q = j+1
            k2 = q*q-1
            ci, ai = sincos[j]
            if n == j:
                ci[n], ai[n] = div(r,q), p % MOD
            elif n > j:
                m = n-1
                dc, da = 0, 0
                for i in range(n-j):
                    factor = j*dlog[i]+q*px[i]
                    dc += factor*ci[m-i] - py[i]*ai[m-i]
                    da += factor*ai[m-i] + k2*py[i]*ci[m-i]
                ci[n], ai[n] = div(dc,n-j), div(da,n-j)
            c[n] += ci[n]
            ax[n] += ai[n]
            ay[n] += q*ci[n]
            axx[n] += q*ai[n]
            axy[n] += k2*ci[n]
            ayx[n] += q*q*ci[n]
            ayy[n] -= q*ai[n]
        assert (ayx[n]-axy[n]-c[n]) % MOD == 0
        px[n] = (lx[n]-mul(w,ax)) % MOD
        py[n] = (ly[n]-mul(w,ay)) % MOD
        s[n] = (mul(px,px)+mul(py,py)) % MOD
        ws[n] = mul(w,w)
        wc[n] = mul(w,c)
        f[n] = div(mul(c,c)-mul(v,v),2)
        ap[n] = (mul(ax,px)+mul(ay,py)) % MOD
        l2[n] = (s[n]+int(n==0)+mul(ws,f)+2*mul(w,ap)) % MOD
        v[n+1] = div(mul(invw,l2),2*(n+1))
        w[n+1] = div(mul(v,ws),2*(n+1))
        invw[n+1] = -sum(w[i]*invw[n+1-i] for i in range(1,n+2)) % MOD
        ubar[n+1] = div(w[n+1],n+2)
        dlog[n] = ((n+1)*ubar[n+1]-mul(ubar,dlog)) % MOD
        # Euler equations dL_i/dtau=w^2 F_i/2+w sum A_{j,i} P_j.
        z[n] = (mul(axx,px)+mul(ayx,py)) % MOD
        cy[n] = mul(c,ay)
        lx[n+1] = div(2*mul(w,z)+mul(ws,cy),2*(n+1))
        zy[n] = (mul(axy,px)+mul(ayy,py)) % MOD
        cx[n] = mul(c,ax)
        ly[n+1] = div(2*mul(w,zy)-mul(ws,cx),2*(n+1))
        zc[n+1] = div(-mul(wc,zs),2*(n+1))
        zs[n+1] = div(mul(wc,zc),2*(n+1))
        rx[n] = (mul(zc,px)-mul(zs,py)) % MOD
        ry[n] = (mul(zs,px)+mul(zc,py)) % MOD
        assert (mul(rx,rx)+mul(ry,ry)) % MOD == s[n]
    return s, rx, ry


def check_diagonal(j, p, r):
    q = j+1
    s, rx, ry = jets({j:(p,r)},3*j+1)
    norm = p*p+r*r
    assert not any(s[:2*j])
    assert s[2*j] == norm
    assert rx[j] == -p % MOD and ry[j] == -r % MOD
    # Before quadratic terms enter, R=-w_0 u_0^j U. Here
    # w_0=1+t^2/8+... and u_0=t+t^3/24+...
    assert rx[j+2] == div(-(j+3)*p,24)
    assert ry[j+2] == div(-(j+3)*r,24)
    val = div(-2*j*p*(q*q*norm-r*r),(2*j+1)*q*q)
    assert s[3*j+1] == val


def check_cross(j, h, p, r):
    assert r and h > 5*j
    q, Q = j+1, h+1
    norm = p*p+r*r
    n = 2*j+h+1
    a = jets({j:(p,r)},n)
    b = jets({j:(p,r), h:(-r,p)},n)
    for i, d in enumerate((r,-p), 1):
        assert b[i][:h] == a[i][:h] and (b[i][h]-a[i][h]) % MOD == d % MOD
    assert a[0][j+h] == b[0][j+h]
    ratio = ((F(h*Q,q)-F(j*q,Q)-F(1,2*q)-F((j+h)*p*p,q*Q*norm))/(j+h+1)
             +(-j+F(j*r*r,q*q*norm)+F(1,2*q))/(2*j+1))
    assert ratio > F(1,2)
    val = -2*r*norm*ratio
    assert (b[0][n]-a[0][n]) % MOD == div(val.numerator,val.denominator)


s1 = jets({2:(1,0)},7)[0]
s2 = jets({2:(0,1)},7)[0]
assert s1[:7] == s2[:7] and s1[4] == 1 and s1[7] == div(-4,5) and not s2[7]
for j in (2,16,98):
    check_diagonal(j,-5,7)
for j, h in ((2,16),(2,98),(16,98)):
    check_cross(j,h,3,-2)
    check_cross(j,h,0,5)

a = jets({2:(5,0), 16:(7,0), 98:(11,0)},196)
b = jets({2:(5,0), 16:(7,3), 98:(11,0)},196)
c = jets({2:(5,0), 16:(7,3), 98:(11,-2)},196)
d = jets({2:(5,0), 16:(7,-3), 98:(11,2)},196)
e = jets({2:(5,0), 16:(7,3), 98:(13,-2)},196)
for orig, other, n, delta in ((a,b,32,9),(b,c,114,-12),(c,e,100,20)):
    assert orig[0][:n] == other[0][:n]
    assert (other[0][n]-orig[0][n]) % MOD == delta % MOD
assert c[0] == d[0] and c[1] == d[1]
assert all((r+s) % MOD == 0 for r,s in zip(c[2],d[2]))
print("PASS independent momentum jets through order 295 modulo 1000003")
print("PASS two phase examples, scalar diagonal, six cubic cross tests, delayed cosine and reflection")

# The alternating-series bounds are rational. The tail after order 25
# has decreasing terms at all arguments used here.
def exp_minus(x, n):
    t = out = F(1)
    for k in range(1,n+1):
        t *= -x/k
        out += t
    return out


g = F(29,5)
a, b = F(99,300), F(101,300)
diag = F(94,100)*(exp_minus(b,25)-exp_minus(g*a,26))
assert F(94,100)**2 < F(8,9)
tail = exp_minus(g*(g-1)*a, 38)
assert 0 < tail < 1
others = 1-exp_minus(b,25)+b/(g-1)+exp_minus(g*a,26)/(1-tail)
assert diag > F(53,100) and others < F(51,100)
q, m = 3, 2
for _ in range(300):
    q2, m2 = 3*q+4*m, 2*q+3*m
    assert q*q-2*m*m == 1 and g*(q-1) < q2-1 <= 8*(q-1)
    q,m = q2,m2
print("PASS rational window bounds: main > 0.53, all others < 0.51")
