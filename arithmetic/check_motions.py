"""Test four-conjugate lifting for every first nonzero digit. Python 3.9+."""
from itertools import product, combinations

if not __debug__:
    raise SystemExit("Enable assertions")

I = (1,0,0,1)
H = (0,1,-1,0)
E = [(1,0,0,-1), (0,1,0,0), (0,0,1,0)]

def mul(x,y,q):
    a,b,c,d = x
    e,f,g,h = y
    return ((a*e+b*g)%q, (a*f+b*h)%q, (c*e+d*g)%q, (c*f+d*h)%q)

def det(x):
    a,b,c,d = x
    return a*d-b*c

def adj(x):
    a,b,c,d = x
    return d,-b,-c,a

def lift(x,q,p):
    # Correct one entry of x to enforce determinant one.
    y = list(x)
    a,b,c,d = x
    for i,k in enumerate((d,-c,-b,a)):
        if k%p:
            y[i]=(y[i]+(1-det(y))*pow(k,-1,q))%q
            assert det(y)%q==1
            return tuple(y)
    raise AssertionError

def conj(g,x,q):
    return mul(mul(g,x,q),adj(g),q)

def negsub(x,y,p):
    return tuple((a-b)%p for a,b in zip(x,y))

def triple(u,v,w):
    a,b,c = u[:3]
    d,e,f = v[:3]
    g,h,i = w[:3]
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)

def packet(x,p,q):
    a,b = next((i,j) for i,j in product(range(p), repeat=2) if (1+i*i+j*j)%p==0)
    J = lift((a,b,b,-a),q,p)
    gs = [I,H,J,mul(H,J,q)]
    for _ in range(2):
        xs = [conj(g,x,p) for g in gs]
        assert all(sum(row)%p==0 for row in zip(*xs))
        terms = [(j,e,negsub(mul(e,t,p),mul(t,e,p),p)) for j,t in enumerate(xs) for e in E]
        for sample in combinations(terms,3):
            D = triple(*(t[2] for t in sample))%p
            if D:
                return gs,sample,pow(D,-1,p)
        opp = next(g for g,t in zip(gs,xs) if not any((i+j)%p for i,j in zip(t,x)))
        u = next(g for g in [(1,1,0,1),(1,0,1,1)] if conj(g,x,p)!=x)
        gs = [I,opp,u,mul(u,opp,q)]
    raise AssertionError

def test(p,s,n):
    q = p**(s+n)
    for a,b,c in product(range(p),repeat=3):
        if not (a or b or c):
            continue
        x = a,b,c,(-a)%p
        g = lift(tuple(i+p**s*t for i,t in zip(I,x)),q,p)
        gs,sample,inv = packet(x,p,q)
        for k in range(1,n+1):
            P = I
            for h in gs:
                P = mul(P,conj(h,g,q),q)
            step = p**(s+k)
            dif = negsub(I,P,q)
            assert all(t%step==0 for t in dif)
            if k==n:
                break
            rhs = tuple(t//step%p for t in dif)
            for i,(j,e,_) in enumerate(sample):
                rows = [t[2] for t in sample]
                rows[i] = rhs
                coeff = triple(*rows)*inv%p
                y = lift(tuple(u+p**k*coeff*v for u,v in zip(I,e)),q,p)
                gs[j] = mul(y,gs[j],q)
    print(f"p={p}, s={s}, {p**3-1} first digits, four conjugates multiply to I modulo {p}^{s+n}")

if __name__=='__main__':
    for p,s in product((3,5,7),(1,2)):
        test(p,s,6)
    p = 11
    assert all((i*i+1)%p and (i*i+i+1)%p for i in range(p))
    # Verify the trace obstruction against every traceless Y reducing
    # to a solution of tr(XY) = 0 mod 11 and a^2 + bc = 11 mod 121.
    count = 0
    for a,b,c in product(range(0,p*p,p),range(0,p*p,p),range(p*p)):
        if (a*a+b*c-p)%(p*p)==0:
            assert (b+p*c+p)%(p*p)
            count += 1
    assert count==p*p*(p-1)
    print(f"p=11, three-factor cancellation ruled out for all {count} candidates modulo 121")
