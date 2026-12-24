"""Small exact checks of the split-trip comparison. Standard library only."""
from fractions import Fraction as F
from itertools import combinations, product


def mul(a,b):
    """In Q[sqrt(2)]."""
    return (a[0]*b[0]+2*a[1]*b[1],a[0]*b[1]+a[1]*b[0])


def triple(a,b,c):
    return mul(mul(a,b),c)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def cross(a,b):
    return tuple(a[i-2]*b[i-1]-a[i-1]*b[i-2] for i in range(3))


def norm(x):
    return dot(x,x)


def check_split():
    for x,y in product([F(j,12) for j in range(1,13)],repeat=2):
        a = triple((1,x*y),(x,1),(y,1))
        b = triple((1,x),(1,y),(x*y,1))
        gap = (1-x)*(1-y)*(1-x*y)
        assert (a[0]-b[0],a[1]-b[1])==(2*gap,-gap)
        assert (gap>0)==(x<1 and y<1)
    print("144 damping composition identities over Q(sqrt(2))")

    vectors = list(product((F(-1,3),F(0),F(1,3)), repeat=3))
    for x,y in product(vectors,repeat=2):
        d,k=1+dot(x,y),cross(y,x)
        z=tuple(i+j for i,j in zip(x,y))
        assert d>0 and dot(z,k)==0
        # The product has scalar d and vector z+i*k.
        r2=d*d+norm(k)
        det=(1-norm(x))*(1-norm(y))
        assert r2-norm(z)==det>0
        # Left multiply by dI-i*k.sigma, giving scalar r2, real vector h.
        h=tuple(d*a+b for a,b in zip(z,cross(k,z)))
        assert r2*r2-norm(h)==r2*det
        assert (norm(k)==0)==(norm(x)*norm(y)==dot(x,y)**2)
    print("729 pairs of boosts: positivity, polar factor and composition criterion")


def rank(rows):
    a=[list(map(F,row)) for row in rows]
    n=0
    for i in range(len(a[0])):
        piv=next((j for j in range(n,len(a)) if a[j][i]),None)
        if piv is None:
            continue
        a[piv],a[n]=a[n],a[piv]
        p=a[n]
        for j in range(n+1,len(a)):
            if a[j][i]:
                scale=a[j][i]/p[i]
                a[j]=[x-scale*y for x,y in zip(a[j],p)]
        n+=1
    return n


def launch():
    signs=(-1,1,1,1)
    cubic=lambda t: (1,t,t*t,t**3)
    velocities=[cubic(F(i,10)) for i in (-5,-3,-1,1,3,5)]
    assert rank(velocities)==4
    assert all(sum(i*i*s for i,s in zip(v,signs))<0 for v in velocities)
    for t in [F(i,5) for i in range(-10,11)]+[None]:
        if t is None:
            w=(0,0,0,1)
            D=((0,1,0,0),(0,0,1,0),(0,0,0,1),(0,0,0,0))
        else:
            w=cubic(t)
            D=((0,0,0,0),(1,0,0,0),(t,1,0,0),(t*t,t,1,0))
        def skew(i,j):
            return signs[i]*D[i][j]-signs[j]*D[j][i]
        k=3 if t is None else 2
        assert -w[0]*skew(1,k)-w[1]*skew(0,k)+w[k]*skew(0,1)==(-1 if k==3 else 1)
    print("Finite and infinite exceptional directions, 22 exterior products")

    basis=list(combinations(range(4),2))+[(j,j) for j in range(4)]
    def row(u,w,idx):
        i,j,k=idx
        def entry(pair):
            def tu(a):
                return signs[a]*sum(u[l] for l in range(4) if tuple(sorted((a,l)))==pair)
            return sum((w[a]*u[b]-w[b]*u[a])*tu(c)
                       for a,b,c in [(i,j,k),(j,k,i),(k,i,j)])
        return [entry(pair) for pair in basis]
    directions=[*velocities,(0,0,0,1),(1,1,0,0),(0,1,0,1),(1,0,0,0),(2,-1,1,1)]
    for w in directions:
        assert rank([row(u,w,t) for u in velocities for t in combinations(range(4),3)])==8
    print("Six timelike launches at 11 gradients: symmetric Hessian kernel dimension two")


if __name__=="__main__":
    check_split()
    launch()
