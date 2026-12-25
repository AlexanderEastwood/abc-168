"""Exact degree-four certificate for three active eigenspaces.
Run beside generic.py with assertions enabled. No precomputed determinants.
"""
from generic import a,b,x,y,z,ctx,convert,det,quotient
from ratio import pair
from flint import fmpz_mpoly_ctx
from functools import reduce

# Each key (i,j) drops first-order row i, zero-based, and adds second-order
# row j, one-based. The special key (0,0) denotes the original determinant.
# Values are the multipliers in X=x^2, Y=y^2, Z=z^2, encoded by letters.
use={(0,0):('','Z','ZZ','Y','YZ','YY','X','XZ','XY'),
     (0,4):('',),(0,6):('',),
     (1,1):('','Y'),(1,4):('','Y'),(1,5):('',),(1,6):('','Z','Y'),
     (2,1):('','Y'),(2,4):('',),(2,5):('',),
     (4,4):('Y',),(4,6):('Z',),(5,6):('',)}

def bordered(M):
    """Bareiss for a 25-row prefix and several possible final rows."""
    p=ctx.constant(1)
    sign=1
    while len(M[0])>1:
        n=len(M[0])
        _,i,j=min((len(q),i,j) for i,r in enumerate(M[:n-1]) for j,q in enumerate(r) if q)
        if i:
            sign=-sign
            M[i],M[0]=M[0],M[i]
        if j:
            sign=-sign
            for row in M:
                row[0],row[j]=row[j],row[0]
        v=M[0]
        new=[]
        for r in M[1:]:
            row=[]
            for c in range(1,n):
                t=v[0]*r[c]-v[c]*r[0]
                if t and not p.is_one():
                    t,rem=divmod(t,p)
                    assert not rem
                row.append(t)
            new.append(row)
        M=new
        p=v[0]
    return [r[0]*sign for r in M]

cc=fmpz_mpoly_ctx.get(('A','B'))
A,B=cc.gens()

def equations():
    d=(a,b,1/(a*b))
    k=(x,y,z)
    M,V=pair(d,k,2)
    assert M.shape==(32,36) and (M*V).applyfunc(lambda x:x.expand()).is_zero_matrix
    skip=[10,14,15,28,32,33,9,13,17,0]
    C=M[:,[j for j in range(36) if j not in skip]]
    g=det([[convert(t*(a*b)**2) for t in row] for row in V[skip,:].tolist()])
    mat=[[convert(t*2*(a*b)**6) for t in row] for row in C.tolist()]
    # Multiply all determinant ratios by (ab)^24 for Laurent denominators.
    scale=g*convert(2**26*(a*b)**(156-20-24))
    original=convert(quotient(d,k)*(a*b)**24)
    aa,bb,xx,yy,zz=ctx.gens()
    units=[aa,bb,xx,yy,zz,aa-bb,aa**2*bb-1,aa*bb**2-1,
           aa**2*bb*xx**2+aa*bb**2*yy**2+zz**2]
    out={}
    for i in sorted(set(i for i,j in use)):
        last=[j for ii,j in use if ii==i and j]
        m=[r[:] for h,r in enumerate(mat[:26]) if h!=20+i]
        m+=[mat[20+i][:]]+[mat[25+j][:] for j in last]
        D=bordered(m)
        assert D[0]==(-1)**(5-i)*scale*original
        for j,e in zip([0]+last,D):
            if (i,j) not in use:continue
            f,rem=divmod(e,scale)
            assert f and not rem
            c,factors=f.factor()
            assert c
            rest=[]
            for h,p in factors:
                if h not in units and -h not in units:
                    rest.append(h**p)
                c*=h**p
            assert c==f and len(rest)==1
            out[i,j]=normalize(rest[0])
    return out

def normalize(f):
    """Divide by a monomial in a,b, then express in A=a/c, B=b/c."""
    terms=f.to_dict()
    p,q,*_=next(iter(terms))
    data=[]
    for (r,t,i,j,k),w in terms.items():
        m=2*(r-p)-(t-q)
        n=2*(t-q)-(r-p)
        assert m%3==n%3==i%2==j%2==k%2==0
        data.append((m//3,n//3,(i//2,j//2,k//2),w))
    l=min(m for m,n,h,w in data)
    v=min(n for m,n,h,w in data)
    result={}
    for m,n,h,w in data:
        result[h]=result.get(h,cc.constant(0))+cc.from_dict({(m-l,n-v):w})
    return result

def matrix(forms):
    rows=[]
    for key,multipliers in use.items():
        for word in multipliers:
            shift=tuple(word.count(q) for q in 'XYZ')
            rows.append({tuple(i+j for i,j in zip(m,shift)):t for m,t in forms[key].items()})
    mon=sorted(set.union(*map(set,rows)),key=lambda h:(-sum(h),h))
    assert len(rows)==26 and max(map(sum,mon))==4
    assert mon[-3:]==[(0,0,1),(0,1,0),(1,0,0)]
    return [[r.get(m,cc.constant(0)) for m in mon] for r in rows]

def trim(v):
    q=sorted([h for h in v if h],key=len)
    assert q
    g=reduce(lambda u,w:u.gcd(w),q)
    if g.is_one():return v
    return [t//g for t in v]

def verify(orig):
    """Elimination finds multipliers. Only the checked final identity is used."""
    n=len(orig)
    width=len(orig[0])
    M=[r+[cc.constant(int(i==j)) for j in range(n)] for i,r in enumerate(orig)]
    for i in range(width-3):
        opts=[j for j,r in enumerate(M) if r[i]]
        if not opts:continue
        j=min(opts,key=lambda j:len(M[j][i]))
        v=M.pop(j)
        M=[trim([v[i]*t-w[i]*f for t,f in zip(w,v)]) if w[i] else w for w in M]
    assert len(M)==1
    coeff=M[0][width:]
    assert len(coeff)==n
    r=[sum(c*p for c,p in zip(coeff,v)) for v in zip(*orig)]
    H=r[-3]
    assert not any(r[:-3]) and H and r[-2]==H*B and r[-1]==H*A
    shifted=H.compose(1+A,1+A+B)
    values=list(shifted.to_dict().values())
    assert values and (all(t>0 for t in values) or all(t<0 for t in values))
    print('Checked the 26-row polynomial combination H(A,B) times Z+B Y+A X.')
    print('All nonzero coefficients of H(1+u,1+u+v) have the same sign.')
    print('Order two suffices for every triaxial full-support frequency.')

if __name__=='__main__':
    verify(matrix(equations()))
