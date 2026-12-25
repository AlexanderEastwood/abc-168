"""Ungauged axis ranks through order two using the separate three-vector recurrence."""
from independent import rows
from sympy import Matrix, diag, symbols, cancel, rem
from itertools import combinations

a,b,n=symbols('a b n',positive=True)
d=(a,b,1/(a*b))
delta=a*a*b-1
u=b**3
D=4*a*a*b*b+a*u*(n*n+4)-12*a+4*b
P=3*a*a*b*b-(u+5)*a+3*b

def split():
    pos=rows(d,[0,n,0],2)
    neg=rows(d,[0,-n,0],2)
    M=diag(pos[0],neg[0])
    for i in (1,2,3):
        M=M.col_join(pos[i].row_join(-neg[i]))
    T=diag(*[(-1)**((j%3==0)+(j//3%3==0)) for j in range(18)])
    blocks={}
    for s,t in [(1,1),(1,-1),(-1,1),(-1,-1)]:
        cols=[j for j in range(18) if (1 if (j%3==1)==(j//3%3==1) else -1)==s]
        blocks[s,t]=(M[:,:18]+t*M[:,18:]*T)[:,cols].applyfunc(cancel)
    return blocks

B=split()
for X,Y in combinations(B.values(),2):
    for lo,hi in [(0,14),(14,20),(20,26),(26,32)]:
        assert (X[lo:hi,:].T*Y[lo:hi,:]).applyfunc(cancel).is_zero_matrix
survive={(1,1):[1,4,6,16,22,28],(1,-1):[1,4,6,14,17,19,20,23,25,26,29,31],
         (-1,1):[0,2,3,5,15,21,27],(-1,-1):[0,2,3,5,18,24,30]}
for key,X in B.items():
    for i in range(32):
        if i in survive[key] or X[i,:].is_zero_matrix:
            continue
        assert 7<=i<14 and any(X[i,:]==t*X[i-7,:] for t in (1,-1))

def minor(k,rr,cc):
    return cancel(B[k][rr,cc].det(method='domain-ge'))
def check(k,length,value,cols=None):
    if cols is None:
        cols=list(range(length))
    assert cancel(minor(k,survive[k][:length],cols)-value)==0

for t in (1,-1):
    check((1,t),3,2*a*a*n)
    check((-1,t),4,-b**4*n*n)
check((-1,1),5,4*b**4*n*n)
check((-1,-1),5,4*b*b*n*n/a,[0,1,2,3,6])
for k in ((-1,1),(-1,-1)):
    for rr in combinations(survive[k],6):
        for cc in combinations(range(8),6):
            assert minor(k,rr,cc)==0

check((1,1),4,8*a*n/b)
check((1,1),5,-16*n*n/b,[0,1,2,3,5])
check((1,1),6,-32*n**3*((a*a*b*b-a)**2+(a-b)**2)/(a**3*b**4))
check((1,-1),6,-128*n*n*delta*(a*a*b+1)/(a**3*b*b))
check((1,-1),8,-2048*b*n**3*delta**2/a**2,[0,1,2,3,4,5,6,9])
common=16384*n**3*delta
for i,mult in enumerate([0,a*b,-a*b*n,-a*b,0,0,-a*a*b,0,1,0]):
    check((1,-1),9,common*delta*D*mult/(a**4*b*b),[j for j in range(10) if j!=i])
print('Unequal transverse entries. Ranks 14, 20, then 23 when D vanishes and 24 otherwise.')

def ratio(i):
    rr=survive[(1,-1)][:8]+[i]
    return cancel(minor((1,-1),rr,[0,1,2,3,4,5,6,7,9])/common)

assert cancel(ratio(29)*a**3*b-2*delta*P)==0
assert cancel(3*D-4*P-a*(3*u*n*n+16*(u-1)))==0
def reduce(i,scale):
    p=cancel(scale*ratio(i).subs(n**2,16*(1-u)/(3*u)))
    assert p.is_polynomial(a)
    return cancel(rem(p,P,a))
A=a*(u*u-12*u+20)-3*b*(u+4)
J=a*(4*u**3-36*u*u-192*u+575)-b*(12*u*u-60*u+345)
assert cancel(reduce(31,9*a**4*b**6/4)-(u-1)*A)==0
assert cancel(reduce(26,81*a**3*b**7/4)-(u-1)*J)==0
assert cancel((u*u-12*u+20)*J-(4*u**3-36*u*u-192*u+575)*A-9*b*u*(16*u*u-257*u+529))==0
print('Unequal transverse entries. Rank 25 at the second derivative without gauge rows.')
from sympy import sqrt, Rational
N=12/b**3-4-4*(a+1/(a*b))/b
assert cancel(D-a*u*(n*n-N))==0
A0=(7+sqrt(17))/4
C0=(7-sqrt(17))/4
assert (A0*C0).expand()==2
assert (N.subs({a:A0,b:Rational(1,2)})-64).simplify()==0
