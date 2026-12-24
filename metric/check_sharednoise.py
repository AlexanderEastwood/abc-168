"""Exact examples of corrected Schur channels and binary rotation records."""
from fractions import Fraction as F
from itertools import combinations, product
from math import ceil


def unit(t):
    return (1-t*t)/(1+t*t), 2*t/(1+t*t)


def dot(x,y):
    return sum(i*j for i,j in zip(x,y))


def gram(rows):
    return [[dot(x,y) for y in rows] for x in rows]


def psd(m):
    """Positive semidefiniteness by exact Schur complements."""
    assert all(m[i][j]==m[j][i] for i in range(len(m)) for j in range(i))
    while m:
        a=m[0][0]
        if a<0:
            return False
        if a==0:
            if any(m[0]):
                return False
            m=[row[1:] for row in m[1:]]
        else:
            m=[[v-row[0]*w/a for v,w in zip(row[1:],m[0][1:])] for row in m[1:]]
    return True


def tensor(a,b):
    return [[x*y for x in row for y in col] for row in a for col in b]


def schur():
    examples=[]
    for i in range(1,10):
        x,y=unit(F(i,24))
        assert x>y>0
        env=[(x,y),(x,-y),unit(F(i,48)),unit(F(-i,72)),(F(1),F(0))]
        n=len(env)
        target=x*x
        # The first and second environment columns average to diag(x^2,y^2).
        avg=[[sum(v[j]*v[k] for v in env[:2])/2 for k in range(2)] for j in range(2)]
        assert avg==[[target,0],[0,y*y]]
        assert all(v[0]*v[0]>=target for v in env)
        # Shared projection x onto |0,0>, fresh orthogonal tag per basis label.
        factors=[x/v[0] for v in env]
        rec=[[F(1) if j==k else factors[j]*factors[k] for k in range(n)] for j in range(n)]
        assert psd(rec)
        g=gram(env)
        corrected=[[g[j][k]*rec[j][k] for k in range(n)] for j in range(n)]
        residual=[[v-target for v in row] for row in corrected]
        assert psd(residual)
        assert all(r[0]+r[1]==0 for r in residual)
        examples.append((corrected,target))
    # A mixed center I/2 with the two orthogonal poles as the dual witness.
    env=[(F(1),F(0)),(F(0),F(1)),unit(F(1,3)),unit(F(2,3))]
    corrected=[[x*x for x in row] for row in gram(env)]
    residual=[[v-F(1,2) for v in row] for row in corrected]
    assert psd(residual) and all(r[0]+r[1]==0 for r in residual)
    examples.append((corrected,F(1,2)))
    for (a,u),(b,v) in zip(examples,examples[1:]):
        ab=tensor(a,b)
        assert psd([[r-u*v for r in row] for row in ab])
        cols=(0,1,len(b),len(b)+1)
        assert all(sum(row[j] for j in cols)==4*u*v for row in ab)
    print("10 exact Schur certificates, 9 independent tensor certificates")


# Gaussian rationals represented by real and imaginary components.
def mul(a,b):
    return a[0]*b[0]-a[1]*b[1], a[0]*b[1]+a[1]*b[0]


def norm(a):
    return dot(a,a)


def cross(a,b):
    return a[0]*b[1]-a[1]*b[0]


def phases():
    count=0
    # Angles in units of pi, counting circular gaps after saturation.
    for denominator in range(2,35):
        for k in range(1,denominator//2+1):
            theta=F(k,denominator)
            m=ceil(1/(2*theta))
            for n in (1,max(1,m-1),m,m+1,m+7):
                points=sorted(set(((n-2*j)*theta)%2 for j in range(n+1)))
                gaps=[b-a for a,b in zip(points,points[1:]+[points[0]+2])]
                assert (max(gaps)<=1)==(2*n*theta>=1)
                if n<m:
                    assert max(gaps)==2-2*n*theta
                count+=1
    # Shared vs independent two-slot errors, p=1/2.
    for c,ind in [(F(3,5),F(9,25)),(F(0),F(3,4))]:
        assert 2*c*c<=1 and 1-((1+c)/2)**2==ind
    print(count,"rational angle thresholds, both two-spin orderings")


def records():
    count=0
    # Real pure side records |0> and c|0>+s|1> with rational phase z.
    for i,j,k in product(range(1,8), range(1,9), range(1,9)):
        p=F(i,8)
        q=1-p
        c,s=unit(F(j,8))
        a,h=unit(F(k,8))
        z=mul((a,h),(a,h))
        assert norm(z)==1
        # Coordinates of C = P + z Q.
        v00=(p+q*c*c*z[0],q*c*c*z[1])
        v01=(q*c*s*z[0],q*c*s*z[1])
        v11=(q*s*s*z[0],q*s*s*z[1])
        det=tuple(x-y for x,y in zip(mul(v00,v11),mul(v01,v01)))
        assert det==(p*q*s*s*z[0],p*q*s*s*z[1])
        sq=norm(v00)+2*norm(v01)+norm(v11)+2*p*q*s*s
        assert sq==1-4*p*q*c*c*h*h
        # Numerator of D is diagonal in the eigenbasis of H=P-Q.
        # Its two eigenvalues have identical squared modulus sq.
        # Use H^2 = (p-q)H + p q s^2 I.
        m0=(q+p*z[0],-p*z[1])
        m1=(1-z[0],z[1])
        assert norm(m0)+norm(m1)*p*q*s*s==sq
        assert 2*dot(m0,m1)+norm(m1)*(p-q)==0
        count+=1
    # Mixed example at z=i. P-Q has one positive and one negative eigenvalue.
    a,b,c=F(1,2),F(1,4),F(1,8)
    assert (a-b)*(-b)-c*c<0 and a*c!=0
    determinant=(-(b*b-c*c),a*b)
    assert determinant==(F(-3,64),F(1,8))
    assert cross(determinant,(0,1))!=0
    print(count,"pure-record polar certificates and one mixed measurement obstruction")


def tetrahedron():
    vertices=[u for u in product((-1,1),repeat=3) if u[0]*u[1]*u[2]==1]
    axes=[]
    for u,v in combinations(vertices,2):
        axis=[(x-y)//2 for x,y in zip(u,v)]
        assert norm(axis)==2
        i,j=[k for k,x in enumerate(axis) if x]
        axes.append((i,j,axis[i]*axis[j]))
    assert len(set(axes))==6

    def decode(m):
        total=sum(m.values())/F(4)
        g=[[F(0)]*3 for _ in range(3)]
        for i,j in combinations(range(3),2):
            plus,minus=m[i,j,1],m[i,j,-1]
            k=3-i-j
            g[k][k]=plus+minus-total
            g[i][j]=g[j][i]=(minus-plus)/2
        return g

    for a in product(range(-3,4),repeat=3):
        m={(i,j,k):norm(a)-F((a[i]+k*a[j])**2,2) for i,j,k in axes}
        assert decode(m)==[[x*y for x in a] for y in a]
    for missing in axes:
        g=decode({key:int(key==missing) for key in axes})
        (a,b,c),(d,e,f),(i,j,k)=g
        det=a*(e*k-f*j)-b*(d*k-f*i)+c*(d*j-e*i)
        assert det==F(-9,64)
    print("343 spatial gradients and all six invertible omission kernels")


if __name__=="__main__":
    schur()
    phases()
    records()
    tetrahedron()
