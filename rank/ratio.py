from gauge import gauge
from ranks import diag, sector, stack
def pair(d,k,n=1):
    h,r=sector(d,k,n); g,s=sector(d,[-x for x in k],n)
    V=gauge(h,g)
    M=stack(diag(h,g),*(x.row_join(-y) for x,y in zip(r,s)))
    return M,V
