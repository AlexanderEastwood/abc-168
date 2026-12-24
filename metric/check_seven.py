"""Rational interval proof for the remaining four roots case."""
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def excludes(h, H, v, V, u, U):
    # Lower and upper endpoints h,H etc. Here v = d/h.
    r, R = 1-H*V, 1-h*v
    l, L = 1-H, 1-h
    a, A = Q(5, 4)*(1+1/R), Q(5, 4)*(1+1/r)
    s, Z = a+u, A+U
    c = a*a-Q(15, 4)/R-U*U
    C = A*A-Q(15, 4)/r-u*u
    if C < s*s/4 or c*(1+3*h) > Z:
        return True
    assert c > 0
    X = Z/c
    E = U*(Z/4)**4
    k = max(0, L*L-1+4*H*V*L*L+32*R*L*L*(1+U)*((4-s)/4)**3+16*R*L*L*H*E)/(4*(2-V))
    j = 3 + (24*h*h/(h+k*X*X) if h else 0)
    if c*(1+h*j) > Z:
        return True
    e = max(0, Q(9, 4)-Q(15, 8)/r+(a-3)*U+u*u)
    # a <= 45/16 < 3 because r >= 4/5.
    p = 8*r*(1+u)*(j/(1+H*j))**2*e/6
    upper = (3-4*v+2*V*H-l*l*p+V*(2-h)/(2-V)-4*v*v*l*l/(2-v)
             +8*R*L*L*E*max(0, 1-2*v/(2-v)))
    return upper <= 0


for order in ((0,1,2), (2,1,0)):
    stack = [(Q(0), Q(1, 5), Q(0), Q(1), Q(0), Q(3, 2), 0)]
    n = depth = 0
    volume = face = Q(0)
    while stack:
        *box, level = stack.pop()
        if excludes(*box):
            n += 1
            h,H,v,V,u,U = box
            volume += (H-h)*(V-v)*(U-u)
            if not v:
                face += (H-h)*(U-u)
            depth = max(depth, level)
            continue
        assert level < 40, box
        i = 2*order[level % 3]
        mid = (box[i]+box[i+1])/2
        for j in [i, i+1]:
            sub = box[:]
            sub[j] = mid
            stack.append((*sub, level+1))
    assert volume == face == Q(3,10)
    print("PASS rational cover", order, n, "boxes, maximum depth", depth)

# Independent exact value/first/second derivative checks of the two eliminations.
from itertools import product


def jet(t, b, J, mass_root):
    # mass_root is m sqrt(t-b) at the evaluation point.
    v = t-b
    A = t*t/(t+L)
    p = lam*(t*t+4*b*t-8*b*b)/3+t-2*b-K/2
    y = p+mass_root+J*A
    dy = lam*(2*t+4*b)/3+1+mass_root/(2*v)+J*(1-L*L/(t+L)**2)
    ddy = 2*lam/3-mass_root/(4*v*v)+2*J*L*L/(t+L)**3
    return v*y, y+v*dy, 2*dy+v*ddy


count = 0
for L, b1, x, lam, a, D in product((Q(1, 2), Q(1, 5)), (Q(0), Q(1, 3)),
                                   (Q(1, 10), Q(2)), (Q(-3), Q(0), Q(4)),
                                   (Q(-2), Q(3)), (Q(-1), Q(1))):
    K = Q(7, 8)
    r = b1+L
    h = b2 = 1-L
    d = b2-b1
    S, P = b1+b2, b1*b2
    t, w = x+b2, x+1
    first = jet(t, b1, D/L**2+a, Q(3, 7))
    second = jet(t, b2, D/L**2+r*a, Q(-2, 3))
    z, dz, ddz = ((i-j)/d for i, j in zip(first, second))
    Y = 2*(t-b2)*dz-3*z
    q = 4*(t-b1)*(t-b2)*ddz-2*(2*t-S)*dz+3*z
    assert Y == (t/w**2*(a*w*w*(w+3*L-4)-D/L**2*(w*w+(2-5*L)*w+2*L))
                 -3*jet(t, b1, Q(0), Q(3, 7))[0]/(t-b1))
    assert q == (-3*(lam*t*t+t+K/2)+a*(3*t*t-4*S*t+8*P)
                 +D/L**2*(-t+2*S-3*L)+D/w**3*(15*w*w-10*(1+r)*w+8*r))
    e1, e2 = 5*(1+r)/(4*r), 15/(8*r)
    e5 = -3*(a-lam)/(8*r*D)
    e4 = (-6*(a-lam)*L-3-4*S*a-D/L**2)/(8*r*D)
    e3 = -(3*(a-lam)*L**2+3*L-3*K/2+a*(4*S*L+8*P)+D/L**2*(2*S-2*L))/(8*r*D)
    coeff = [8*r*v for v in (1, -e1, e2, -e3, e4, -e5)]
    assert q*w**3/D == sum(c*w**j for j, c in enumerate(coeff))
    p1, dp1 = sum(coeff), sum(j*c for j, c in enumerate(coeff))
    T = 1+8*r*L**2*(e4-2*L*e5)
    W = 8*r*L**2*(e3-L*e4+L**2*e5)+2*S-3*L
    assert 4*S*a == -3-(D/L**2)*T and 3*K/2 == 8*P*a+(D/L**2)*W
    assert T == 1-L**2-4*d*L**2+L**2*(dp1-3*p1)+16*r*L**2*h*e5
    assert W == 3*h**2-4*d*h+2*d*h**2-L**2*p1+h*T-8*r*L**2*h**2*e5
    count += 1
print("PASS", count, "exact elimination and coefficient checks")
