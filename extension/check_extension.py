"""Exact checks of two auxiliary-level models. Python 3.9+, standard library.
Integer complex entries used below are small enough for exact arithmetic.
The two concrete field pullbacks use Fraction throughout.
"""
from fractions import Fraction as Q
from itertools import combinations, product

if not __debug__:
    raise SystemExit('Checks require Python without -O.')


def adj(a):
    return [[v.conjugate() for v in col] for col in zip(*a)]


def scale(c, a):
    return [[c*x for x in row] for row in a]


def add(a,b):
    assert len(a)==len(b) and len(a[0])==len(b[0])
    return [[x+y for x,y in zip(r,s)] for r,s in zip(a,b)]


def sub(a,b):
    return add(a,scale(-1,b))


def mul(a,b):
    assert len(a[0])==len(b)
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*b)] for r in a]


def comm(a,b):
    return sub(mul(a,b),mul(b,a))


def eye(n):
    return [[int(i==j) for j in range(n)] for i in range(n)]


def zero(n,k=None):
    return [[0]*(n if k is None else k) for _ in range(n)]


def tr(a):
    return sum(row[i] for i,row in enumerate(a))


pairs=list(combinations(range(4),2))


def square(f):
    products=[tr(mul(f[i,j],f[k,l])) for i,j,k,l in
              [(0,1,2,3),(0,2,1,3),(0,3,1,2)]]
    return 2*(products[0]-products[1]+products[2])


def quat(a,b):
    return [[a,b],[-b.conjugate(),a.conjugate()]]


def quaternion_checks():
    basis=[quat(1,0),quat(1j,0),quat(0,1),quat(0,1j)]
    f={(i,j):sub(mul(adj(basis[i]),basis[j]),mul(adj(basis[j]),basis[i]))
       for i,j in pairs}
    assert f[0,1]==scale(-1,f[2,3])
    assert f[0,2]==f[1,3]
    assert f[0,3]==scale(-1,f[1,2])
    assert square(f)==48
    assert all(tr(t)==0 and adj(t)==scale(-1,t) for t in f.values())

    # The projector on S^4 is (I + sum n_j Gamma_j)/2.
    gammas=[]
    for u in basis:
        gammas.append([a+b for a,b in zip(zero(2)+u,adj(u)+zero(2))])
    gammas.append([[v*(1 if i<2 else -1) for v in row] for i,row in enumerate(eye(4))])
    for i,j in product(range(5),repeat=2):
        a,b=gammas[i],gammas[j]
        assert a==adj(a)
        assert add(mul(a,b),mul(b,a))==scale(2*int(i==j),eye(4))

    # Compare direct differentiated 4x4 projectors with the 2x2 formula.
    # U=[I;T], V=[-T*;I]. Denominators are cleared before multiplication.
    points=list(product((-1,0,1),repeat=4))+[(1,2,3,4)]
    for x in points:
        t=quat(x[0]+1j*x[1],x[2]+1j*x[3])
        h=1+sum(v*v for v in x)
        u=eye(2)+t
        v=scale(-1,adj(t))+eye(2)
        assert mul(adj(u),u)==mul(adj(v),v)==scale(h,eye(2))
        assert mul(adj(u),v)==zero(2)
        m=mul(u,adj(u))
        assert add(m,mul(v,adj(v)))==scale(h,eye(4))
        assert add(scale(h,eye(4)),add(scale(2-h,gammas[4]),
               [a+b for a,b in zip(zero(2)+scale(2,t),scale(2,adj(t))+zero(2))]))==scale(2,m)
        deriv=[]
        for k,b in enumerate(basis):
            du=zero(2)+b
            dm=add(mul(du,adj(u)),mul(u,adj(du)))
            deriv.append(sub(scale(h,dm),scale(2*x[k],m)))
        hidden={}
        for i,j in pairs:
            curv=comm(deriv[i],deriv[j])
            assert mul(adj(u),mul(curv,u))==scale(h**3,f[i,j])
            hidden[i,j]=mul(adj(v),mul(curv,v))
            assert tr(hidden[i,j])==0
        assert square(hidden)==-48*h**6
    print('Quaternionic projector checks:',len(points),'samples, Clifford relations pass')
    print('Anti-self-dual visible density numerator +48, hidden -48')
    # Integral of r^3/(1+r^2)^4 dr from 0 to infinity.
    integral=Q(1,2)*(Q(1,2)-Q(1,3))
    assert 48*2*integral/8==1
    print('Trace integral divided by 8 pi^2: +1')

    # Check conjugation invariance for scaled unitaries on a real basis.
    for g in [scale(2+1j,quat(1-2j,2+3j)),quat(0,1),quat(1j,0)]:
        h=mul(adj(g),g)[0][0]
        assert h!=0 and mul(adj(g),g)==scale(h,eye(2))
        det=g[0][0]*g[1][1]-g[0][1]*g[1][0]
        for b in basis:
            for left in (g,[[h,0],[0,det]]):
                y=mul(left,mul(b,adj(g)))
                assert y==quat(*y[0])
    print('Both hidden representations preserve quaternionic basis span')


def tangent(c,s,C,S):
    """Columns are polar tangent, azimuthal tangent and unit normal."""
    assert c*c+s*s==C*C+S*S==1
    rot=[[c*C,-S,s*C],[c*S,C,s*S],[-s,0,c]]
    dc=[[C,0,-c*C/s],[S,0,-c*S/s],[c/s,0,1]]
    da=[[-c*S,-C,-s*S],[c*C,-S,s*C],[0,0,0]]
    return rot,dc,da


def cols(a,inds):
    return [[row[i] for i in inds] for row in a]


def connection(frame,derivatives):
    a=[mul(adj(frame),df) for df in derivatives]
    assert all(add(u,adj(u))==zero(len(u)) for u in a)
    normal=[sub(df,mul(frame,u)) for df,u in zip(derivatives,a)]
    f={(i,j):sub(mul(adj(normal[i]),normal[j]),mul(adj(normal[j]),normal[i]))
       for i,j in pairs}
    return a,f


def pullback(hidden,p,t,c,s,C,S,L,M):
    """Construct frames directly in C^6 or C^7. Differentiate in x^1,...,x^4."""
    assert p*p+t*t==c*c+s*s==C*C+S*S==L*L+M*M==1
    if hidden==2:
        # The moving doublet is [t I; p R(x^2)]. Use a^2=p^2=x^1/x^3.
        a=p*p
        u=[[t,0],[0,t],[p*C,-p*S],[p*S,p*C]]
        da=scale(Q(1,2),[[-1/t,0],[0,-1/t],[C/p,-S/p],[S/p,C/p]])
        db=[[0,0],[0,0],[-p*S,-p*C],[p*C,-p*S]]
    else:
        # A single extra real-moving normal suffices in a fixed orientation.
        a=p
        u,da,db=[cols(b,[0,1]) for b in tangent(p,t,C,S)]
    x1=a*c
    n=5+hidden
    # Move the three-plane spanned by the doublet and one fixed spectator.
    e=[row+[0] for row in u]+[[0,0,1],[0,0,0],[0,0,0]]
    def pad(m):
        return [row+[0] for row in m]+zero(3)
    de=[pad(scale(1/c,da)),pad(db),pad(scale(-a/c,da)),zero(n,3)]
    w,dw1,dw2=tangent(c,s,L,M)
    dw=[zero(3),zero(3),dw1,dw2]
    moving=mul(e,w)
    dmov=[add(mul(x,w),mul(e,y)) for x,y in zip(de,dw)]
    frame=[row+[int(i==n-2),int(i==n-1)] for i,row in enumerate(moving)]
    derivative=[ [row+[0,0] for row in m] for m in dmov ]
    assert mul(adj(frame),frame)==eye(5)
    def block(idx):
        return connection(cols(frame,idx),[cols(m,idx) for m in derivative])
    ac,fc=block([2,4])
    af,ff=block([0,1,3])
    j=[[0,-1,0],[1,0,0],[0,0,0]]
    assert ac==[zero(2)]*4 and all(m==zero(2) for m in fc.values())
    assert af==[zero(3),scale(x1,j),zero(3),scale(c,j)]
    for ij,f in ff.items():
        assert f==(j if ij in [(0,1),(2,3)] else zero(3))
    assert square(ff)+square(fc)==-4
    # Each outcome is tagged by a separate orthogonal flag.
    pc=mul(cols(frame,[2,4]),adj(cols(frame,[2,4])))
    pf=mul(cols(frame,[0,1,3]),adj(cols(frame,[0,1,3])))
    ph=sub(eye(n),add(pc,pf))
    ps=[pc,pf,ph]
    for i,k in product(range(3),repeat=2):
        assert mul(ps[i],ps[k])==(ps[i] if i==k else zero(n))
    assert [tr(proj) for proj in ps]==[2,3,hidden]
    # The pointer coupling is a cyclic matrix of these projectors.
    for delta in range(3):
        gram=zero(n)
        for i in range(3):
            gram=add(gram,mul(ps[i],ps[(i+delta)%3]))
        assert gram==(eye(n) if delta==0 else zero(n))



def rank_mod(rows,p):
    pivots={}
    for row in rows:
        v=[v%p for v in row]
        for i in sorted(pivots):
            if v[i]:
                v=[(x-v[i]*y)%p for x,y in zip(v,pivots[i])]
        idx=next((i for i,x in enumerate(v) if x),None)
        if idx is not None:
            pivots[idx]=[v0*pow(v[idx],-1,p)%p for v0 in v]
    return len(pivots)


def visible(s,t,b):
    # s is 65 times an isometry. Multiply all curvatures by 65^2.
    out=[]
    for i,j in pairs:
        q=sub(mul(adj(t[i]),t[j]),mul(adj(t[j]),t[i]))
        f=mul(s,mul(q,adj(s)))
        c=sub(mul(adj(b[i]),b[j]),mul(adj(b[j]),b[i]))
        g=sub(mul(b[i],adj(b[j])),mul(b[j],adj(b[i])))
        for origin,m in ((0,c),(2,g)):
            for x,row in enumerate(m):
                for y,v in enumerate(row):
                    f[x+origin][y+origin]+=65**2*v
        # The off-manifold evaluations need only agree to first order.
        vals=[f[k][k].imag for k in range(4)]
        for k,l in ((0,1),(2,3),(2,4),(3,4)):
            vals.extend([f[k][l].real,f[k][l].imag])
        assert all(v==int(v) and abs(v)<2**45 for v in vals)
        out.extend(map(int,vals))
    return out


def rank_check(sheared):
    def tangent(a,b):
        if sheared:
            a2=a.real+a.imag-1j*(a.real+2*a.imag)
            return [[a,b],[-b.conjugate(),a2]]
        return quat(a,b)
    # Reproducible integer sample. No random library or floating point fit.
    counter=53
    def number():
        nonlocal counter
        counter=(counter*16807)%2147483647
        return counter%11-5
    def z():
        return complex(number(),number())
    s=[[39,0],[0,25],[52,0],[0,60],[0,0]]
    assert mul(adj(s),s)==scale(65**2,eye(2))
    t=[tangent(z(),z()) for _ in range(4)]
    b=[[[z(),z()] for _ in range(3)] for _ in range(4)]
    rows=[]
    def test(plus,minus):
        # Exact twice-derivative because each separate dependence is quadratic.
        rows.append([x-y for x,y in zip(plus,minus)])
    # All anti-Hermitian generators give a spanning set of Stiefel tangents.
    for i in range(5):
        for j in range(i,5):
            for alpha in ((1,1j) if i!=j else (1j,)):
                h=zero(5)
                h[i][j]=alpha
                h[j][i]=-alpha.conjugate()
                delta=mul(h,s)
                test(visible(add(s,delta),t,b),visible(sub(s,delta),t,b))
    for i in range(4):
        for m in [tangent(1,0),tangent(1j,0),tangent(0,1),tangent(0,1j)]:
            a,d=t.copy(),t.copy()
            a[i]=add(t[i],m)
            d[i]=sub(t[i],m)
            test(visible(s,a,b),visible(s,d,b))
    for i,j,k,x in product(range(4),range(3),range(2),(1,1j)):
        m=zero(3,2)
        m[j][k]=x
        a,d=b.copy(),b.copy()
        a[i]=add(b[i],m)
        d[i]=sub(b[i],m)
        test(visible(s,t,a),visible(s,t,d))
    assert len(rows)==89 and len(rows[0])==72
    rank=rank_mod(rows,1009)
    assert rank==71+int(sheared)
    mode='Sheared' if sheared else 'Quaternionic'
    print(mode,'curvature Jacobian rank mod 1009:',rank,'of 72')


def first_derivatives():
    # One Lie component, coordinates (derivative index, skew pair).
    axes = range(4)
    slots = [(mu, i, j) for mu in axes for i, j in combinations(axes, 2)]
    def entry(mu, i, j, target):
        return int(target == (mu, i, j)) - int(target == (mu, j, i))
    cyclic = [[entry(i,j,k,t)+entry(j,k,i,t)+entry(k,i,j,t) for t in slots]
              for i,j,k in combinations(axes, 3)]
    divergence = [[sum((-1 if mu == 0 else 1)*entry(mu,mu,i,t) for mu in axes)
                   for t in slots] for i in axes]
    assert len(slots) == 24
    assert rank_mod(cyclic, 101) == 4
    assert rank_mod(cyclic+divergence, 101) == 8
    # Initial spatial Bianchi and Gauss leave 16 free derivatives.
    # Evolution determines the six time derivatives uniquely.
    assert rank_mod([row[:6] for row in cyclic+divergence], 101) == 6
    free = 12*(6+24-4)
    ym = 12*(6+24-8)
    bound = 16*15+12
    assert (free, ym, bound) == (312, 264, 252)
    print('F and first covariant derivative: general', free, 'Yang-Mills', ym,
          'detector upper bound', bound)


def main():
    first_derivatives()
    quaternion_checks()
    rank_check(False)
    rank_check(True)
    pts=[(Q(a,c),Q(b,c)) for a,b,c in [(3,4,5),(5,12,13),(8,15,17)]]
    for h in [1,2]:
        for u,v,w,z in product(pts,repeat=4):
            pullback(h,*u,*v,*w,*z)
        print('Hidden dimension',h,'- 81 exact points: F2=0, trace-square sum -4, flag unitary')
    print('PASS')


if __name__=='__main__':
    main()
