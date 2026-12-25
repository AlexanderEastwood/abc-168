"""Leading constants in the global lower and upper envelopes."""
from directions import data, den, bound, coeff, recover, parity
from flint import fmpz_mat
from fractions import Fraction as F
assert den==48
parity()
def rank(a,b):
    # t^4 M(a/t,1/t,b/t), acting modulo t^5.
    coeff = {}
    for i,j,u,w,h,v in data:
        key = i,j,4-h
        coeff[key] = coeff.get(key,0)+v*a**u*b**w
    T = fmpz_mat(250,180)
    for (i,j,r),v in coeff.items():
        if v:
            for l in range(5-r):
                T[i+50*(l+r),j+36*l] = v
    return T.rank()



nodes=[(i,j-i) for j in range(bound//2+2) for i in range(j+1)]
assert len(nodes)==861 and max(rank(*z) for z in nodes)==76
print('861 directions. Maximum five-term rank 76, total degree of 34-minors at most 42.',flush=True)
def sample(a,b,outer):
    degree = 8 if outer else 4
    mats=[fmpz_mat(50,36) for _ in range(degree+1)]
    for i,j,u,w,h,v in data:
        if outer: mats[h+w][i,j]+=v*a**u*b**(h-u-w)
        else: mats[h][i,j]+=v*a**u*b**w
    V=[[0],[0],[0]]
    for n in range(1,degree*42//4+1):
        T=mats[degree]
        for i in range(degree-1,-1,-1):T=n*T+mats[i]
        p=(T.transpose()*T).charpoly()
        for q in range(3):V[q].append((-1)**q*int(p[q]))
    return [coeff(row) for row in V]

def lower():
    samples={(a,b):sample(a,b,True) for a in range(6) for b in range(6-a)}
    def part(q,h):
        R=(39,41,42)[q]
        k=2*R-h
        assert 0<=k<=5
        P=recover({ij:v[q][h] for ij,v in samples.items()},k)
        return {(i,j):a for (i,_,j),a in P.items()}
    for h in range(81,85):assert not part(2,h)
    def onray(q,h):
        P=part(q,h)
        return [sum(2**i*225**j*a for (i,j),a in P.items() if i+j==d) for d in range(6)]
    assert not any(onray(2,80))
    assert all(not any(part(0,h).values()) for h in range(75,79))
    assert all(not any(part(1,h).values()) for h in range(79,83))
    d=onray(0,74)
    n=onray(1,77)
    assert d[4]>0 and not any(d[i] for i in range(6) if i!=4)
    assert all(n[i]==0 for i in [0,1,2,4])
    A=F(den**2*n[5],d[4])
    B=F(den**2*n[3],d[4])
    assert 4*A*B==F(1117316,2139291)
    assert (A,B)==(F(108,49),F(279329,4715172))
    print("Lower envelope fourth power",4*A*B,flush=True)

lower()
D,N,H=sample(0,0,False)
for p,j in zip((D,N,H),(28,33,35)):
    assert p[j]>0 and not any(p[j+1:])
assert F(den**2*N[33],D[28])==F(72,1225)
print("Upper envelope squared",F(den**2*N[33],D[28]))

# Near k=(0,n,0), recover x or z terms of the three Gram sums
# in the squared variables. For example [x y^41]H = [a^2 t^84]H(at,t,0).
for c in [0,1]:
    samples=[sample((1-c)*n,c*n,False) for n in range(43)]
    d=coeff([p[0][32] for p in samples])[1]
    g=coeff([p[1][37] for p in samples])[1]
    h=coeff([p[2][42] for p in samples])[1]
    alpha,beta=F(d,D[28]),F(g,N[33])
    assert h==0 and alpha>beta>0
    print('Normalized transverse coefficients in D,G,H',alpha,beta,0)

from math import comb, factorial, isqrt
from fractions import Fraction

def quadratic_sample(q,A,B,n):
    # Quadratic field represented over rationals. L represents transpose over that field.
    Y,Z=(n,B) if q==10 else (B,n)
    G,L=fmpz_mat(100,72),fmpz_mat(72,100)
    for i,j,u,w,h,v in data:
        r=v*q**(u//2)*(n+A)**u*Y**(h-u-w)*Z**w
        for t in (0,1):
            mult=r*(q if (u%2)*t else 1)
            G[i+50*((u+t)%2),j+36*t]+=mult
            L[j+36*((u+t)%2),i+50*t]+=mult
    # The characteristic polynomial over the quadratic field is
    # rational by reflection. Restriction of scalars squares it.
    p=(L*G).charpoly()
    a=isqrt(int(p[0]))
    assert a*a==p[0] and a>0
    b=-int(p[1])//(2*a)
    c=(int(p[2])-b*b)//(2*a)
    assert -p[1]==2*a*b and p[2]==2*a*c+b*b
    return [a,b,c]

def lead(q,A,B):
    values=[quadratic_sample(q,A,B,n) for n in range(1,86)]
    ans=[]
    for k,d in enumerate((78,82,84)):
        s=d-4
        # Check for degree at most s by vanishing of the (s+1)st
        # forward difference at four consecutive points.
        def difference(m,j):
            return sum((-1)**(m-h)*comb(m,h)*values[j+h][k] for h in range(m+1))
        assert all(difference(s+1,j)==0 for j in range(4))
        x=difference(s,0)
        assert x%factorial(s)==0
        ans.append(x//factorial(s))
    return ans

for q in (5,10):
    V={(i,j):lead(q,i,j) for i,j in [(0,0),(1,0),(0,1),(2,0),(0,2),(1,1)]}
    W=[]
    # In order U^4, U^2 V^2, V^4, U^2 T^2, V^2 T^2, T^4.
    for k in range(3):
        r,s,t,l,m,h=[v[k] for v in V.values()]
        p=(l-4*s+3*r)//12
        u=(m-4*t+3*r)//12
        w=h-s-t+r
        a=s-r-p
        b=t-r-u
        assert l==16*p+4*a+r and m==16*u+4*b+r
        W.append([p,w,u,a,b,r])

    assert all(min(z)>0 for z in W)
    ratios=[Fraction(b*den**2,a) for a,b in zip(W[0],W[1])]
    lo,hi={5:(Fraction(160,147),Fraction(610,147)),
           10:(Fraction(25168,19845),Fraction(163592,14175))}[q]
    assert ratios[2]==lo==min(ratios)
    assert ratios[0]==ratios[3]==ratios[5]==hi==max(ratios)
    print('Squared axis ratio',q,'positive quartics. Exact limits',lo,'to',hi)
