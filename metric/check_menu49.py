"""Exact resultant checks for a two-option final menu at 49 stations."""
from pathlib import Path
import runpy

if not __debug__:
    raise RuntimeError('Checks require assertions.')

m=runpy.run_path(str(Path(__file__).with_name('check_adapt49.py')))
P,response,coprime=(m[k] for k in ("P","response","coprime"))
XU,YV,A,Bp,chainX,chainY=(m[k] for k in ("XU","YV","A","Bp","chainX","chainY"))


def interp(values):
    """Newton interpolation at successive integers starting at zero."""
    f=[0]*len(values)
    b=[1]
    for i in range(len(values)):
        for j,c in enumerate(b):
            f[j]=(f[j]+c*values[0])%P
        b=[(u-i*v)*pow(i+1,-1,P)%P for u,v in zip([0]+b,b+[0])]
        values=[(v-u)%P for u,v in zip(values,values[1:])]
    return f



def det(M):
    r=1
    for i in range(len(M)):
        j=next((j for j in range(i,len(M)) if M[j][i]%P),None)
        if j is None: return 0
        if j!=i:
            M[i],M[j]=M[j],M[i]
            r=-r
        a=M[i][i]; r=r*a%P
        c=pow(a,-1,P)
        for j in range(i+1,len(M)):
            d=M[j][i]*c%P
            if d: M[j]=[(u-d*v)%P for u,v in zip(M[j],M[i])]
    return r



def resultant(A,B):
    """Sylvester determinant, ascending coefficient order."""
    a,b=len(A)-1,len(B)-1
    return det([[0]*i+A+[0]*(b-1-i) for i in range(b)]+[[0]*i+B+[0]*(a-1-i) for i in range(a)])



def pair(chain,N,O,L):
    n=len(chain)-1
    _,_,s=response(*N)
    ro,_,v=response(*O)
    l,e,h=response(*L)
    def row(t):
        Q=ro*(pow(t,v,P)-pow(t,s,P))*pow(2,-1,P)%P
        J=l*(pow(t,h,P)-pow(t,s,P))%P
        F,G=[],[]
        for mon in chain:
            a,b,w=response(*mon)
            F.append(a*(pow(t,w,P)-pow(t,s,P))%P)
            G.append(b*(pow(t,w,P)-pow(t,h,P))%P)
        return Q,J,F,G
    Q,L2,F2,H2=row(2)
    G1=[response(*mon)[1] for mon in chain]
    def poly(t):
        q,Lt,Ft,Ht=row(t)
        A=[(Q*c-q*d)%P for c,d in zip(Ft,F2)]
        B=[(L2*c-Lt*d)%P for c,d in zip(Ft,F2)]
        C=[((L2*q-Lt*Q)*pow(e,-1,P)*c)%P for c in G1]
        def point(x):
            def val(p): return sum(c*pow(x,j,P) for j,c in enumerate(p))%P
            E=[(val(H2)*c-val(Ht)*d)%P for c,d in zip(Ht,H2)]
            a,b,c=val(A),val(B),val(C)
            # J(x,y)=(x+y)A(x)+B(x)+(x-y)C(x).
            D=[0]*(n+2)
            for j in range(n+1):
                D[j]+=(x*a+b+x*c)*Ht[j]+(x*A[j]+B[j]-x*C[j])*val(Ht)
                D[j+1]+=(a-c)*Ht[j]+(A[j]+C[j])*val(Ht)
            return resultant(E,[u%P for u in D])
        return interp([point(x) for x in range(2*n*(n+1)+1)])
    f=poly(3);g=poly(4)
    assert 2*n*(n+1)+1<P
    assert f[-1]==g[-1]==0
    f.pop()
    g.pop()
    assert f[-1]*g[-1]
    print("Axis weight",s,"resultant degrees",len(f)-1,len(g)-1,"leading mod",P,f[-1],g[-1])
    coprime(f,g)
    shift=-L2*pow(Q,-1,P)%P
    h=interp([sum(c*pow(shift-x,j,P) for j,c in enumerate(g))%P for x in range(len(g))])
    coprime(f,h)
    print("Direct and reflected gcd both 1")


pair(chainX,XU,YV,A)
pair(chainY,YV,XU,Bp)
