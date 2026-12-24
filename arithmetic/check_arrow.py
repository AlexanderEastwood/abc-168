"""Exact examples for arrow.md. Python 3.9+, standard library."""
from collections import Counter
from itertools import product

if not __debug__:
    raise SystemExit("Assertions must be enabled.")


def mm(a,b):
    return tuple(tuple(sum(x*y for x,y in zip(row,col)) for col in zip(*b))
                 for row in a)


def mod(a,n):
    return tuple(tuple(t%n for t in r) for r in a)


def add(*args):
    return tuple(tuple(map(sum,zip(*rows))) for rows in zip(*args))


def neg(a):
    return tuple(tuple(-x for x in r) for r in a)


def scalar(a,m):
    return tuple(tuple(x*m for x in r) for r in a)


def inv(a,n):
    (x,y),(z,w)=a
    return mod(scalar(((w,-y),(-z,x)),pow(x*w-y*z,-1,n)),n)


def first_digit():
    A=((1,-2,2),(2,-1,2),(2,-2,3))
    B=neg(((1,2,2),(2,1,2),(2,2,3)))
    T=add(A,B)
    assert T==((0,-4,0),(0,-2,0),(0,-4,0))
    assert add(A,A,B,B,mm(A,A),mm(B,A),mm(A,B),mm(B,B))==((0,0,0),)*3
    print("Eight positive word images sum to the zero matrix over the integers.")


def fixed_count(p,s,n,q):
    # g=(1+p^s X)(1-p^s X)^{-1}, X=[[0,q],[1,0]]. Enumerate lines directly.
    N=p**(s+n)
    a=p**s
    g=mod(mm(((1,q*a),(a,1)),inv(((1,-q*a),(-a,1)),N)),N)
    (w,x),(y,z)=g
    assert (w*z-x*y)%N==1 and y%a==0 and y%(a*p)
    def fixed(u,v):
        return ((w*u+x*v)*v-(y*u+z*v)*u)%N==0
    count=sum(fixed(1,t) for t in range(N))+sum(fixed(t,1) for t in range(0,N,p))
    roots=sum((h*h-q)%p**n==0 for h in range(p**n))
    v=n
    for e in range(n):
        if q%p**(e+1):
            v=e
            break
    if v==n:
        expected=p**(n//2)
    elif v%2 or pow(q//p**v,(p-1)//2,p)!=1:
        expected=0
    else:
        expected=2*p**(v//2)
    assert count==a*roots==a*expected
    return g,count


def check_tower(p):
    for s,n in product((1,2),range(1,5)):
        for q in (0,1,2,p,p**2,2*p**2,p**3,p**4):
            fixed_count(p,s,n,q)
        # Infinite lifts can have three different types at every common prefix.
        gs=[fixed_count(p,s,n,q)[0] for q in (0,p**(2*n),p**(2*n+1))]
        assert len(set(gs))==1
    print("p =",p,"fixed directions, s = 1, n = 1..5")
    for q in (0,p*p,p**3):
        print("  q =",q, [fixed_count(p,1,n,q)[1] for n in range(1,6)])


def shear(t):
    return ((1,t),(0,1))


def check_semigroup():
    N=3**4
    M=((1,0),(3,1))
    cells=Counter()
    # z=6+9t always has valuation one. In each cell left and right
    # shear parameters range independently over 27 values.
    for t in range(9):
        z=(6+9*t)%N
        middle=mm(mm(M,shear(t)),M)
        for l,r in product(range(27),repeat=2):
            g=mod(mm(mm(shear(l),middle),shear(r)),N)
            (a,b),(c,d)=g
            assert c==z and (a*d-b*c)%N==1
            cells[(c,a,d)]+=1
    assert len(cells)==9*27**2 and set(cells.values())=={1}
    print("Open-cell example mod 81, distinct triples of entries",len(cells))


def check_reversal(p):
    n=p*p
    H=((0,1),(-1,0))
    a,b=next((i,j) for i,j in product(range(n),repeat=2) if (i*i+j*j+1)%n==0)
    J=((a,b),(b,-a))
    gs=[((1,0),(0,1)),H,J,mm(H,J)]
    for X in (((1,0),(0,-1)),((0,1),(0,0)),((0,0),(1,0))):
        assert mod(add(*(mm(mm(g,X),inv(g,n)) for g in gs)),n)==((0,0),(0,0))
    total=0
    for a,b,c in product(range(p),repeat=3):
        if a==b==c==0:
            continue
        g=((1+p*a,p*b),(p*c,1-p*a))
        v=next(u for u in ((1,0),(0,1),(1,1))
               if (c*u[0]**2-2*a*u[0]*u[1]-b*u[1]**2)%p)
        w=(a*v[0]+b*v[1],c*v[0]-a*v[1])
        R=((v[0],w[0]),(v[1],w[1]))
        S=mm(mm(R,((1,0),(0,-1))),inv(R,n))
        assert mod(mm(mm(S,g),S),n)==inv(g,n)
        total+=1
    print("p =",p,"four conjugations cancel and inversions checked",total)


if __name__=='__main__':
    first_digit()
    check_semigroup()
    for p in (3,5,7):
        check_reversal(p)
        check_tower(p)
