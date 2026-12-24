"""Offline checks of feedback.md using modular ranks and rational identities."""
from fractions import Fraction as F
from itertools import combinations, product

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

prime = 1009
iunit = next(k for k in range(prime) if k*k % prime == prime-1)


def rank(rows):
    pivots = {}
    for row in rows:
        row = [x % prime for x in row]
        for j in range(len(row)):
            x = row[j]
            if not x:
                continue
            if j not in pivots:
                inv = pow(x,-1,prime)
                pivots[j] = [a*inv % prime for a in row]
                break
            row = [(a-x*b) % prime for a,b in zip(row,pivots[j])]
    return len(pivots)


def directions():
    for u,v in product(range(-4,5),repeat=2):
        den = 1+u*u+v*v
        inv = pow(den,-1,prime)
        yield tuple(a*inv % prime for a in (2*u,2*v,1-u*u-v*v))


def helicity(d):
    # General complex trace-free symmetric tensor with entries polynomial
    # of degree <=d on S^2. Eliminate n_z^2 using n.n=1.
    mon = [(a,b,c) for a,b,c in product(range(d+1),range(d+1),range(2)) if a+b+c<=d]
    assert len(mon)==(d+1)**2
    tensors = []
    for a,b in [(0,0),(1,1),(0,1),(0,2),(1,2)]:
        z = [[0]*3 for _ in range(3)]
        z[a][b] = z[b][a] = 1
        z[2][2] = -int(a==b)
        tensors.append(z)
    def equations():
        for n in directions():
            x,y,z = n
            assert (x*x+y*y+z*z)%prime==1
            scalars = [pow(x,a,prime)*pow(y,b,prime)*pow(z,c,prime)%prime for a,b,c in mon]
            for i,j in product(range(3),repeat=2):
                u,v = (i+1)%3,(i+2)%3
                yield [(n[u]*t[v][j]-n[v]*t[u][j]+iunit*t[i][j])*s
                       for t in tensors for s in scalars]
    size = 5*len(mon)
    dim = size-rank(equations())
    assert dim == (5 if d==4 else 0), dim
    print("Degree %d: %d unknowns, modular nullity %d" % (d,size,dim))


def skew():
    # General skew bilinear form on trace-free symmetric second jets.
    # Test that the null-symbol curl condition forces zero leading curvature.
    mats = []
    for i in range(1,4):
        t = [[0]*4 for _ in range(4)]
        t[0][0] = t[i][i] = 1
        mats.append(t)
    for i,j in combinations(range(4),2):
        t = [[0]*4 for _ in range(4)]
        t[i][j] = t[j][i] = 1
        mats.append(t)
    pairs = list(combinations(range(9),2))
    curl,curve = [],[]
    for n in directions():
        k = (1,)+n
        v = (-1,)+n
        e = [sum(t[i][j]*v[i]*v[j] for i,j in product(range(4),repeat=2)) for t in mats]
        P = [[mats[a][i][j]*e[b]-mats[b][i][j]*e[a] for i,j in product(range(4),repeat=2)]
              for a,b in pairs]
        w = [[sum(t[4*i+j]*v[j] for j in range(4)) for i in range(4)] for t in P]
        for j in range(1,4):
            curl.append([row[j]-k[j]*row[0] for row in w])
        # On k_0=1, w_0=0 and P_{ij}=k_i P_{0j}+k_j P_{0i}-k_i k_j P_{00}.
        curve.append([row[0] for row in w])
        for i,j in product(range(1,4),repeat=2):
            curve.append([t[4*i+j]-k[i]*t[j]-k[j]*t[i]+k[i]*k[j]*t[0] for t in P])
    r = rank(curl)
    assert r==rank(curl+curve)
    print("36 skew parameters: sampled curl rank %d, no extra rank from curvature" % r)


def off_shell():
    # Arbitrary radial jets, no field equations. P is the double-null metric factor.
    for r,p,x,y,z,w,t in [(2,5,-1,3,4,-7,9),(7,4,2,-2,1,3,8),(9,7,-4,5,-2,-8,3)]:
        R,P,U,V,UV,VV,PV = map(F,(r,p,x,y,z,w,t))
        m = R/2+2*R*U*V/P
        mt = V/2+2*(U*V*V+R*UV*V+R*U*VV)/P-2*R*U*V*PV/P**2
        angular = 1+4*(U*V+R*UV)/P
        vv = -2*(VV-PV*V/P)/R
        assert UV==P*angular/(4*R)-P*m/(2*R**2)
        assert mt==V*angular/2-R**2*U*vv/P
        f,fu,fv,fuv = map(F,(2,-5,4,7))
        box = -4*(fuv+(U*fv+V*fu)/R)/P
        assert UV*f+U*fv+V*fu+R*fuv == UV*f-P*R*box/4
    print("Off-shell mass, angular Ricci and wave identities pass")


def integral():
    # U=-4, x=V-1 in [0,1], r=(5+x)/2, alpha=1.
    # f=(5+x)^2 x^4(1-x)^4 on the ray. Piecewise polynomial test.
    def mul(a,b):
        r = [F(0)]*(len(a)+len(b)-1)
        for i,u in enumerate(a):
            for j,v in enumerate(b):
                r[i+j] += u*v
        return r
    def anti(a):
        return [F(0)]+[F(u,i+1) for i,u in enumerate(a)]
    pulse = [0]*4+[1,-4,6,-4,1]
    h = mul([5,1],[5,1])
    f = mul(h,pulse)
    df = [i*v for i,v in enumerate(f)][1:]
    m = anti([F(v,8) for v in mul(h,mul(df,df))])
    obstruction = 2*sum(anti(mul(m,pulse)))
    assert obstruction>0
    print("Exact nonzero cubic integral:", obstruction)


if __name__ == '__main__':
    for d in range(5):
        helicity(d)
    skew()
    off_shell()
    integral()
    print('PASS')
