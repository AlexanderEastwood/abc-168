"""Exact prefix and branch checks for adapt49.md."""
import runpy
from pathlib import Path
from functools import lru_cache

if not __debug__:
    raise RuntimeError("Please run without -O.")

data=runpy.run_path(str(Path(__file__).with_name("check_orbit49.py")))
P,root=data['P'],data['ROOT']
assert all(P % d for d in range(2,69)) and root**2 % P==2


@lru_cache(None)
def response(ix,iu,iy,iv):
    # Positive harmonics x=iX, y=iY; negative harmonics xbar=-iU, ybar=-iV.
    terms=[(q,m,k) for (q,m),k in zip(((3,2),(3,-2),(17,12),(17,-12)),(ix,iu,iy,iv)) if k]
    labels=[(q,m) for q,m,k in terms]
    powers=tuple(k for q,m,k in terms)
    W=sum(k*q for q,m,k in terms)
    assert (ix-iu+6*(iy-iv))%49==0
    a,b=[(-1)**(iu+iv)*data["reduced"](labels,powers,r,P)[powers] for r in (root,-root)]
    b*=(-1)**sum(powers)
    return (a+b)%P,(a-b)%P,W


def coeff(mono,t,channel):
    a,b,W=response(*mono)
    return (a,b)[channel]*pow(t,W,P)%P


def trim(h):
    while h and not h[-1]:
        h.pop()
    return h


def coprime(f,g):
    f,g=f[:],g[:]
    while g:
        while len(f)>=len(g):
            a=f[-1]*pow(g[-1],-1,P)%P
            for i,b in enumerate(g):
                j=len(f)-len(g)+i
                f[j]=(f[j]-a*b)%P
            trim(f)
        f,g=g,f
    assert len(f)==1


XU,YV=(1,1,0,0),(0,0,1,1)
uv=[XU,YV]
A,Ap,B,Bp=(0,6,1,0),(6,0,0,1),(1,0,8,0),(0,1,0,8)
chainX=[(49-6*i,0,i,0) for i in range(9)]
chainY=[(0,i,49-8*i,0) for i in range(7)]


def check_chart(chain,L,N,O,t):
    # Imaginary equations: I_s + r E_s=0 for s=1,t.
    # Real equations: R_s + r A_s + m N_s + z*r O_s=0.
    def row(j):
        return [coeff(mon,j,0) for mon in chain],[coeff(mon,j,1) for mon in chain]
    R,I=row(1)
    R2,I2=row(t)
    e=coeff(L,1,1)
    n=coeff(N,1,0)
    assert e*n%P
    f=[(e*j-coeff(L,t,1)*i)%P for i,j in zip(I,I2)]
    # r=-I/e. Remove m by subtracting N_t/N_1 times row one.
    change=coeff(N,t,0)
    a=(n*coeff(L,t,0)-change*coeff(L,1,0))%P
    b=(n*coeff(O,t,0)-change*coeff(O,1,0))%P
    g=[(e*(n*y-change*x)-a*i)%P for x,y,i in zip(R,R2,I)]+[0]
    for i,v in enumerate(I):
        g[i+1]=(g[i+1]-b*v)%P
    assert f[-1] and g[-1]
    coprime(f,g)
    print("degrees",len(f)-1,len(g)-1,"coprime at",t,"mod",P,"leading",f[-1],g[-1])


def chart_inventory():
    mons=set(uv+chainX+chainY)
    def swap(mon):
        x,u,y,v=mon
        return u,x,v,y
    mons.update([swap(m) for m in mons])
    assert len(mons)==34
    for mon in mons:
        a,b,w=response(*mon)
        assert response(*swap(mon))==(a,-b%P,w)
    for weights,L,N,O,chain in [((1,48,6,43),Ap,XU,YV,chainX),
                                ((41,8,1,48),B,YV,XU,chainY)]:
        costs={m:sum(a*b for a,b in zip(m,weights)) for m in mons}
        assert min(costs.values())==49
        assert {m for m,w in costs.items() if w==49}==set([L,N,O]+chain)
    print("All 34 generators: partner signs and chart costs agree")


if __name__=='__main__':
    chart_inventory()
    print("U V coefficients",response(*XU),response(*YV))
    for mon in [A,Ap,B,Bp]:
        assert coeff(mon,1,1)
    check_chart(chainX,Ap,XU,YV,2)
    check_chart(chainY,B,YV,XU,2)
