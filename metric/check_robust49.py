"""Exact exceptional-direction checks for a three-reading robust rule."""
from math import comb
from pathlib import Path
import runpy

if not __debug__:
    raise RuntimeError("Checks require assertions.")
base=runpy.run_path(str(Path(__file__).with_name("check_adapt49.py")))
P,resp,coprime=(base[k] for k in ("P","response","coprime"))
XU,YV,A,Ap,B,Bp,chainX,chainY=(base[k] for k in
                               ("XU","YV","A","Ap","B","Bp","chainX","chainY"))


def verify(chain,N,O,L):
    # Radius, other radius, low complex response and high powers.
    Rn,_,s=resp(*N)
    Ro,_,v=resp(*O)
    H,E,a=resp(*L)
    assert Rn*Ro*H*E % P
    F,G=[],[]
    for m in chain:
        x,y,w=resp(*m)
        assert x*y%P
        F.append(x*(pow(2,w,P)-pow(2,s,P))%P)
        G.append(y*(pow(2,w,P)-pow(2,a,P))%P)
    fold=-H*(pow(2,a,P)-pow(2,s,P))*pow(Ro*(pow(2,v,P)-pow(2,s,P)),-1,P)%P
    assert G[-1]
    # No root of G with real part fold.
    n=len(G)-1
    reflected=[sum(c*comb(j,k)*(2*fold)**(j-k)*(-1)**k
                   for j,c in enumerate(G) if j>=k)%P for k in range(n+1)]
    coprime(G,reflected)
    real=sum(c*fold**j for j,c in enumerate(F))%P
    assert real
    print("Leading weight",s,"fold",fold,"reflected gcd 1, real residual",real,"mod",P)


verify(chainX,XU,YV,A)
verify(chainY,YV,XU,Bp)
