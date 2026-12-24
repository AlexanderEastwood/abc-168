"""Rational checks of the endpoint time change and sampling estimates."""
from fractions import Fraction as F
from itertools import product
from math import factorial

if not __debug__:
    raise SystemExit("Checks require assertions.")


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def rot(a):
    return -a[1], a[0]


def run_jet(u, e, v, V, A, B, D):
    # D is remaining time, A and B are the values and Y derivatives of the modes.
    q = (3, 17)
    Q = sum(A)
    M = (-sum(B), dot(A,q))
    Mx = (-dot(B,q), sum(a*r*r for r,a in zip(q,A)))
    c = u*v/2-1
    w = u/e
    rho = D/e
    P = tuple(x/e for x in V)
    curl = Q/u
    a = tuple(x/u for x in M)
    au = tuple((x-y)/u**2 for x,y in zip(Mx,M))
    Fuu = (curl**2-v*v)/2
    # Direct normalization and cover geodesic equations in proper time.
    dw = v*w*w/2
    dv = (1+dot(P,P)+Fuu*w*w+2*w*dot(a,P))/(2*w)
    dP = tuple(-w*w*z-v*w*w*x/2-w*w*curl*y/2-w*curl*j
               for z,x,y,j in zip(au,a,rot(a),rot(P)))
    de = 1-u*dw/w**2
    drho = -1/e-rho*de/e
    dc = (w*v+u*dv)/2
    dV = tuple(de*x+e*y for x,y in zip(P,dP))
    # Multiply the proper-time derivatives by D to use t = -log D.
    assert D*de == -rho*c*e
    assert D*drho == rho*(c*rho-1)
    assert 2*D*dc == rho*(1-c*c+Q*Q/4+(e*e+dot(V,V)+2*dot(V,M))/2)
    for k in (0,1):
        assert D*dV[k] == rho*(-c*(V[k]+M[k])-Mx[k]
                              -Q*(rot(V)[k]+rot(M)[k]/2))
    for k in (0,1):
        r = q[k]
        dA = r*(w/u+P[0])*A[k]+P[1]*B[k]
        dB = r*(w/u+P[0])*B[k]-P[1]*(r*r-1)*A[k]
        assert D*dA == rho*(r*(1+V[0])*A[k]+V[1]*B[k])
        assert D*dB == rho*(r*(1+V[0])*B[k]-V[1]*(r*r-1)*A[k])
    ric = (1+dot(P,P))/2
    assert D**2*ric == rho**2*(e**2+dot(V,V))/2
    assert D**3*dot(P,dP)-2*D**2*ric == D*(
        rho*drho*(e*e+dot(V,V))+rho**2*(e*de+dot(V,dV)))


def sample_test(m):
    # Invert the integer-node Taylor matrix by rational Lagrange interpolation.
    inv = []
    for k in range(m):
        v = [F(1)]
        for j in range(m):
            if j == k:
                continue
            s = [F(0)]*(len(v)+1)
            for i, coeff in enumerate(v):
                s[i] -= j*coeff/(k-j)
                s[i+1] += coeff/(k-j)
            v = s
        inv.append([factorial(j)*x for j,x in enumerate(v)])
    for i,j in product(range(m),repeat=2):
        assert sum(F(i**l,factorial(l))*inv[j][l] for l in range(m)) == int(i==j)
    C = max(sum(map(abs,row)) for row in zip(*inv))
    L = F(7,2)
    h = F(1,2**(4*m+4))
    assert L*m*h < 1
    # exp(L*m*h) <= 1/(1-L*m*h).
    assert C*h**(1-m)*(m*h)**m*L/(factorial(m)*(1-L*m*h)) < F(1,2)


values = (F(-2,3),F(1,4))
count = 0
for z in product(values,repeat=8):
    v,a,b,g,h,j,k,d = z
    run_jet(F(4,3), F(7,5), v, (a,b), (g,h), (j,k), abs(d))
    count += 1
print("Time change, angular equations, mode variables and output derivative:",count,"jets")
for m in range(1,13):
    sample_test(m)
print("Exact Taylor matrix inversion and residual control: dimensions 1 through 12")
