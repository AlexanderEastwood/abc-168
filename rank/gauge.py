from ranks import *
from sympy import symbols
def gauge(h,g):
    J=zeros(18)
    J[:9,9:]=eye(9); J[9:,:9]=-eye(9)
    V=diag(J*g.T,J*h.T)
    return Matrix.hstack(V[:,:3],V[:,7:10],V[:,3:6]-V[:,10:13],V[:,6]+V[:,13])
if __name__=='__main__':
    u,v = symbols('u v',nonzero=True)
    d=(u,v,1/u/v)
    k=symbols('x y z')
    h,r=sector(d,k,1); g,s=sector(d,[-x for x in k],1)
    V=gauge(h,g)
    for M in (diag(h,g),r[0].row_join(-s[0]),r[1].row_join(-s[1])):
        assert all(a.expand()==0 for a in M*V)
        print('OK',M.shape,flush=True)
