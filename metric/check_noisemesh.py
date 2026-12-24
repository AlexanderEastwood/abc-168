"""Numerical and rational checks for noisy mesh comparison. Python 3.9+."""
from fractions import Fraction as Q
from math import ceil, floor, sqrt
from random import Random

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

rng = Random(353525)


def constants():
    R = 1/(2*sqrt(5))
    assert R < .25 and (60+4*sqrt(2))/(4*R) < 74
    assert (5/4)**2+2 < 4 and 4*sqrt(2) < 6
    assert 2*(5/4)**2+2+16 < 22
    assert (20+26/4)*sqrt(2) < 38
    assert max(74/4,38)+5/4 < 40
    assert max(74,3*sqrt(2))+5 <= 80
    assert 8610+10*(5/4)**4*5**5*4 <= 315000
    assert 40**2*20 == 32000
    assert 80/100+800/10000 < 1
    print("Cell, reference, crossing and tolerance constants checked.")


# A three-ray metric tree is a nonlinear CAT(0) example. Points use
# (ray, radius). No approximation is needed for geodesics or minimizers.
def dist(x,y):
    return abs(x[1]-y[1]) if x[0] == y[0] else x[1]+y[1]


def ray(x,y,t):
    a,b = x[0],y[0]
    if a == b:
        return a,(1-t)*x[1]+t*y[1]
    z = (1-t)*x[1]-t*y[1]
    return (a,z) if z > 0 else (b,-z)


def loss(p,w,c):
    return sum(t*dist(x,c)**2 for x,t in zip(p,w))


def quantities(p,w):
    # On ray j, the objective is constant plus M*r^2 - 2*score_j*r.
    M = sum(w)
    scores = [sum(t*h*(1 if i == j else -1) for (i,h),t in zip(p,w))
              for j in range(3)]
    c = scores.index(max(scores)), max(Q(0),max(scores)/M)
    V = loss(p,w,c)
    P = sum(s*t*dist(x,y)**2 for x,s in zip(p,w) for y,t in zip(p,w))/2
    G = P-M*V
    assert G >= 0
    return c,V,P,G


def tree():
    seen = set()
    for _ in range(120):
        p = [(i%3,Q(rng.randrange(1,15),7)) for i in range(6)]
        v = [rng.randrange(1,12) for x in p]
        u = [rng.randrange(1,12) for x in p]
        nu = [Q(k,sum(v)) for k in v]
        theta = Q(1,4)
        mu = [theta*t+(1-theta)*Q(k,sum(u)) for t,k in zip(nu,u)]
        c,V,P,G = quantities(p,mu)
        d,W,H,J = quantities(p,nu)
        seen.add((c[1] == 0,d[1] == 0))
        assert G >= theta**2*J
        L = loss(p,nu,c)-W
        assert L >= dist(c,d)**2
        for j in (1,5,9):
            t = Q(j,10)
            p2 = [ray(c,x,t) for x in p]
            e,V2,P2,G2 = quantities(p2,mu)
            f,W2,H2,J2 = quantities(p2,nu)
            assert dist(e,c) == 0 and V2 == t*t*V
            assert G2 >= theta**2*J2
            assert t*t*P-P2 >= theta**2*(t*t*H-H2) >= 0
            assert W2 >= t*t*(W-G/theta**2)
            assert dist(c,d)**2 >= t*L-t*t*G/(theta**2*(1-t))
        i,k,j,l = rng.sample(range(len(p)),4)
        mix = dist(p[i],p[l])**2+dist(p[k],p[j])**2
        mix -= dist(p[i],p[j])**2+dist(p[k],p[l])**2
        assert abs(mix) <= 2*dist(p[i],p[k])*dist(p[j],p[l])
    assert len(seen) >= 3
    print("Tripod: 360 exact contractions, 120 mixed distance inequalities.")


def length(v):
    return sqrt(sum(x*x for x in v))


def unit(v):
    s = length(v)
    return tuple(x/s for x in v)


def gap(x,y):
    return length([u-v for u,v in zip(x,y)])


def mean(points,prob):
    return tuple(sum(v*w for v,w in zip(row,prob)) for row in zip(*points))


def folded():
    # The first coordinate is tilted into the same half-space on both
    # sides of the equator. The map has a kink, is nonexpanding and
    # changes any chord length by at most 2*(1-cosine).
    axes = [tuple(float(i == j) for i in range(5)) for j in range(5)]
    for step in range(150):
        v = 10**(-2-step%4)
        cosine, sine = (1-v*v)/(1+v*v),2*v/(1+v*v)
        eps = 2*(1-cosine)
        a = 20*eps
        first = axes+[unit([rng.uniform(-1,1) for i in range(5)]) for j in range(5)]
        points = first+[tuple(-x for x in row) for row in first]
        images = [(cosine*x[0],sine*abs(x[0]))+x[1:] for x in points]
        assert all(abs(gap(x,y)-gap(u,w)) <= eps+1e-12
                   for x,u in zip(points,images) for y,w in zip(points,images))
        weights = [rng.random() for x in first]
        nu = [z/sum(weights) for z in weights]+[0]*10
        z = unit([rng.uniform(-1,1) for k in range(5)])
        alpha = [max(0,u)/sqrt(5) for u in z]+[0]*5
        alpha += [max(0,-u)/sqrt(5) for u in z]+[0]*5
        flat = [.1]*5+[0]*5
        flat *= 2
        rest = 1-sum(alpha)
        alpha = [v+rest*u for v,u in zip(alpha,flat)]
        rev = nu[10:]+nu[:10]
        mu = [x/2+(y+w)/4 for x,y,w in zip(alpha,nu,rev)]
        ref = [(x+y)/2 for x,y in zip(alpha,flat)]
        assert gap(mean(points,mu),mean(points,ref)) < 1e-12
        assert gap(mean(images,mu),mean(images,ref)) <= sqrt(2*a)
        l = gap(mean(points,mu),mean(points,nu))
        assert l < 1.25
        V0 = 1-length(mean(points,nu))**2
        V = sum(w*gap(x,mean(images,nu))**2 for x,w in zip(images,nu))
        assert -17.5*eps <= V-V0 <= 2.5*eps
        test = gap(mean(images,ref),mean(images,nu))**2
        assert l*l-28*sqrt(a) <= test <= l*l+2*a
    print("Folded sphere: 150 cell, variance and common reference tests.")


def grids():
    count = 0
    for m in (4,5,8,16,32,64):
        for _ in range(90):
            # Endpoints of an outer piece after subdivision.
            x = unit([rng.uniform(-1,1) for _ in range(5)])
            y = unit([rng.uniform(-1,1) for _ in range(5)])
            L = gap(x,y)
            N = ceil(10*m*L)
            t = rng.randrange(N)/N
            z = [(1-t)*u+t*v for u,v in zip(x,y)]
            w = [k+(v-u)/N for k,u,v in zip(z,x,y)]
            if min(length(z),length(w)) < 1/sqrt(5):
                continue
            proj = lambda v: [u/max(map(abs,v)) for u in v]
            for b,c in zip(proj(z),proj(w)):
                assert abs(b-c) <= 1/m+1e-12
                # All neighboring raw vertices using grid index 0,...,m.
                i,j = m*(b+1)/2,m*(c+1)/2
                assert ceil(max(i,j))-floor(min(i,j)) <= 2
            count += 1
            a = rng.random()
            total = N*sqrt((L/N)**2+2*a)
            assert total <= L+(sqrt(2*a) if N == 1 else 400*m*m*a*L)+1e-12
    print("Nearby grid pairs:", count, "projection and length estimates.")


constants()
tree()
folded()
grids()
