"""Rational checks of the homogeneous exact-solution test."""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from random import Random

if not __debug__:
    raise RuntimeError("Run without optimization.")


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def matvec(A,x):
    return [dot(a,x) for a in A]


def times(A,B):
    T=list(zip(*B))
    return [[dot(a,b) for b in T] for a in A]


def det(A):
    if len(A)==1:
        return A[0][0]
    return sum((-1)**j*t*det([r[:j]+r[j+1:] for r in A[1:]])
               for j,t in enumerate(A[0]))


def diagonal(u,a,L):
    R=2*sum(a)+sum(u)**2+dot(u,u)
    return [L-sum(u[i]*u[j] for i,j in combinations(range(3),2))]+[
        L+a[i]+sum(u)*u[i]-R/2 for i in range(3)]


def unit(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def sample():
    return Q(rng.randint(-10,10),rng.randint(1,5))


def vector(n=3):
    return [sample() for i in range(n)]


def shear():
    v=vector(2)
    return v+[-sum(v)]


rng=Random(268)
A=[[Q(int(i==j)-1) for j in range(3)] for i in range(3)]
assert det(A)==-2
Ai=[[Q(int(i==j))-Q(1,2) for j in range(3)] for i in range(3)]
assert times(A,Ai)==unit(3)
checked=0
for _ in range(256):
    y=vector(4)
    L=sample()
    u=[Q(1),Q(1),(L-y[0]-1)/2]
    base=diagonal(u,[0]*3,L)
    a=matvec(Ai,[v-w for v,w in zip(y[1:],base[1:])])
    assert diagonal(u,a,L)==y
    # H(Y) = tr(Y^3), spatial block = diag(6 y_i).
    M=times(A,[[6*y[i+1]*t for t in A[i]] for i in range(3)])
    assert det(M)==4*6**3*y[1]*y[2]*y[3]
    if det(M):
        assert any(matvec(M,u))
        checked+=1
    # Lapse variation integrated by parts, for independent jets of L.
    value=sample()
    Lu,La,DtLa=vector(),vector(),vector()
    lapse=value-dot(u,Lu)-2*dot(a,La)+(dot(a,La)+dot(u,DtLa))
    energy=dot(u,[v-w for v,w in zip(Lu,DtLa)])+dot(a,La)-value
    assert energy==-lapse
print("Homogeneous event data and lapse: 256 trials, regular cubic blocks:",checked)

J=[[Q(int(i!=j)) for j in range(4)] for i in range(4)]
M=[[Q(1,3)-int(i==j) for j in range(4)] for i in range(4)]
assert times(J,M)==unit(4)
for i in range(4):
    assert not det([r[:i]+r[i+1:] for j,r in enumerate(M) if i!=j])
tested=0
for b,c,d in product(range(-3,4),repeat=3):
    if not c and not d:
        continue
    x=next(Q(i) for i in range(2) if c+d*i)
    p=[0,0,x,-(b+c*x)/(c+d*x)]
    B=[[Q(0)]*4 for i in range(4)]
    for i,j in combinations(range(4),2):
        r,s=[p[k] for k in range(4) if k not in (i,j)]
        B[i][j]=B[j][i]=b+c*(r+s)+d*r*s
    assert B[0]==B[1]
    tested+=1
print("Multiaffine dual singularities:",tested,"and all exceptional principal blocks")


def direct(L,c,d,h,dh,s,v):
    u=[h+x for x in s]
    a=[dh+x for x in v]
    y=diagonal(u,a,L)
    R=2*sum(a)+sum(u)**2+dot(u,u)
    P=c*(R-2*L)+d*(dot(y,y)-sum(y)**2/3)
    B=6*c*h+4*d*((L+dot(s,s)/2)*h-h**3)
    dB=6*c*dh+4*d*((L+dot(s,s)/2-3*h*h)*dh+h*dot(s,v))
    return P-3*h*B-dB


zero=[Q(0)]*3
for _ in range(256):
    L,c,d,h=vector(4)
    s,v=shear(),shear()
    r=direct(L,c,d,h,sample(),s,v)
    assert r==direct(L,c,d,h,Q(0),s,v)
    base=direct(L,c,d,h,sample(),zero,zero)
    coeff=c+2*d*L/3
    assert base==-(6*h*h+2*L)*coeff
    for j in (0,1,-1):
        shifted=direct(L,c,d,h+j,sample(),zero,v)
        assert shifted==-(6*(h+j)**2+2*L)*coeff+d*dot(v,v)
    assert direct(L,-2*d*L/3,d,h,sample(),zero,zero)==0
print("Exceptional quadratic, total derivative and isotropic Hessian: 256 trials")

# Moving detector. Verify the Hessian by exact central differences.
from math import factorial


def second(fun):
    # Polynomial of degree at most ten. First interpolate its even
    # part at 0,1,4,9,16,25, then differentiate at zero and double.
    origin=fun(Q(0))
    return sum(Q(2*(-1)**(j+1)*factorial(5)**2,
                 j*j*factorial(5-j)*factorial(5+j))*
               (fun(Q(j))+fun(Q(-j))-2*origin)
               for j in range(1,6))


def predicted(y,v,x2,k,ki):
    T=x2-v*v
    f=1+T*T
    fv=-4*v*T
    fvv=-4*T+8*v*v
    g=sum(t*t+t**3 for t in y)+sum(y)**2
    gy=[2*t+3*t*t+2*sum(y) for t in y]
    J=[[f*(2+(2+6*y[i+1])*int(i==j))
        for j in range(3)] for i in range(3)]
    b=[fv*t+2*k*v*f for t in gy[1:]]
    last=(2*k+fvv*g+2*k*v*fv*gy[0]+k*k*v*v*f*(4+6*y[0])
          +k*f*gy[0]-f*dot(ki,gy[1:]))
    return [row+[t] for row,t in zip(J,b)]+[b+[last]]


changed=0
for _ in range(64):
    x=[abs(sample())+1 for i in range(3)]
    v=sample()
    x2=dot(x,x)
    k=Q(2)+3*x2
    ki=[k-6*t*t for t in x]
    y=vector(4)
    M4=predicted(y,v,x2,k,ki)
    direction=vector(4)
    t=direction[3]
    da=matvec(Ai,[a+b*v*t for a,b in zip(direction,ki)])

    def along(s):
        V=v+s*t
        u0=y[0]+k*(V*V-v*v)/2
        u=[u0]+[r+e*s-j*(V*V-v*v)/2
                for r,e,j in zip(y[1:],matvec(A,da),ki)]
        return V*V*k+(1+(x2-V*V)**2)*(sum(q*q+q**3 for q in u)+sum(u)**2)

    assert second(along)==dot(direction,matvec(M4,direction))
    J=[r[:3] for r in M4[:3]]
    other=predicted([y[0],y[2],y[1],y[3]],v,x2,k,ki)
    delta=det(M4)-det(other)
    assert delta==det(J)*(M4[-1][-1]-other[-1][-1])
    changed+=int(delta!=0)
    # Spin-two quadratic with a varying coefficient.
    d=1+(x2-v*v)**2
    dv=-4*v*(x2-v*v)
    b=[2*dv*(yi-sum(y)/3)-2*d*k*v/3 for yi in y[1:]]
    assert sum(b)==-2*(dv*y[0]+d*k*v)
    B=[[2*d*(int(i==j)-Q(1,3)) for j in range(3)]+[b[i]] for i in range(3)]
    assert det(B+[b+[sample()]])==-4*d*d*sum(b)**2/3
print("Hopf mixed Hessian and exceptional coupling: 64 trials, changed determinants:",changed)

# Mixed residual projections at the fixed equator.
for r in (1,2,3):
    for x in combinations(range(1,8),3):
        B=[[Q(t)**(2*j) for j in range(1,r+1)] for t in x]
        K=times(A,B)
        gram=times(list(zip(*B)),K)
        assert gram[0][0]==-2*sum((i*j)**2 for i,j in combinations(x,2))
        assert det(gram)<0
        reduced=[[2*t for t in a]+[-t for t in k] for a,k in zip(A,K)]
        reduced.extend([[-t for t in row]+[0]*r for row in zip(*K)])
        assert det(reduced)==2**3*det(A)*Q(-1,2)**r*det(gram)
        u=[1,1,1]
        assert all(dot(u,c)<0 for c in zip(*K))
print("Mixed velocity tests at the equator: 105 exact blocks across ranks 1, 2, 3")
