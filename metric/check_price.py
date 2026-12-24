"""Exact checks for the selective pair-source bound and weighted price."""
from itertools import product
from random import Random
from math import isqrt

if not __debug__:
    raise RuntimeError("Run without optimization.")


def frobenius2(a):
    return sum(x*x for row in a for x in row)


def branch(dims, maps):
    """Check a product map after clearing all input and target normalizers."""
    m, n, r = dims
    a, b, c = maps
    Q = len(a)
    assert len(b) == len(c) == Q
    w = m*n*r
    diagonal = 0
    mass = 0
    for x,y,z in product(range(Q), repeat=3):
        amp = sum(a[x][i*n+j] * b[y][j*r+k] * c[z][k*m+i]
                  for i,j,k in product(range(m),range(n),range(r)))
        mass += amp**2
        if x == y == z:
            diagonal += amp
    comparison = frobenius2(a)*frobenius2(b)*frobenius2(c)
    # True mass = mass/w, product-input mass = comparison/w^2.
    # True unnormalized overlap = diagonal^2/(Q*w).
    assert diagonal**4 <= comparison*mass
    assert diagonal**2 <= min(m*n,n*r,r*m)*mass
    return mass, comparison, diagonal**2


def branches():
    rng = Random(3482)
    count = 0
    for m,n,r,Q in product(range(1,4),range(1,4),range(1,4),range(2,5)):
        for _ in range(4):
            maps = [[[rng.randint(-2,2) for _ in range(d)] for _ in range(Q)]
                    for d in (m*n,n*r,r*m)]
            branch((m,n,r),maps)
            count += 1
    print("Product maps: both overlap bounds checked on",count,"integer examples.")
    # EPR dimensions (q,q,1). A measures j-i, B subtracts the message, C keeps i.
    tested = 0
    for q in range(1,9):
        for t in range(q):
            a = [[int(x == i and (j-i)%q == t) for i,j in product(range(q), repeat=2)]
                 for x in range(q)]
            b = [[int((j-t)%q == x) for j in range(q)] for x in range(q)]
            c = [[int(i == x) for i in range(q)] for x in range(q)]
            assert branch((q,q,1),(a,b,c)) == (q,q**3,q**2)
            tested += 1
    print("Every correction branch saturates the product bound:",tested,"outcomes.")


def prices():
    # Independently minimize over the finite relaxation. Quantities in half bits.
    layouts = [(x,y,z) for x in range(6) for y in range(max(1,x),7)
               for z in range(y,x+y+1)]
    count = 0
    for b in (2,4,6,8):
        for s in range(b+1):
            feasible = [(a,c,d) for a,c,d in product(range(b+1), repeat=3)
                        if min(a+c,c+d,d+a)>=b and a+c+d>=2*b-s]
            v = min(s,b//2)
            target = (b-v,b-v,v)
            assert target in feasible
            for x,y,z in layouts:
                direct = min(x*a+y*c+z*d for a,c,d in feasible)
                assert direct == (x+y)*b-(x+y-z)*v
                assert direct == x*target[0]+y*target[1]+z*target[2]
                assert 2*direct >= (x+y+z)*b
                count += 1
    print("Weighted resource bounds:",count,"grid optima including lines and equal sides.")


def finite_slack():
    # For h filtered bits, the extraction uses d such that 2^(2d²-d) >= d*8^n.
    # Round b^(2/3) up and sigma*b down to whole bits. Only test large blocks.
    count = 0
    for m in (512,1024,2048,4096):
        b = m**3
        for sigma10 in range(11):
            s = b*sigma10//10
            h = max(0,min(b,2*s)-m*m)
            if h:
                n = (h+2)//3
                d = max(1,isqrt(3*n//2))
                while 2*d*d-d < 3*n+(d-1).bit_length():
                    d += 1
                # M^3 = 27 * 2^(3d^2+3d), and 16 < 27 < 32.
                assert s+h >= 3*(d*d+d)+5
            count += 1
    print("Exact success-threshold inequalities at",count,"large finite budgets.")


branches()
prices()
finite_slack()
