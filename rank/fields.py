"""Exact sample checks supporting fields.md and residual.md. Run beside ratio.py."""
from sympy import expand, Matrix, Rational, eye, symbols, sqrt, Poly
from ranks import rank
from ratio import pair
from generic import quotient

a,b,x,y,z=symbols("a b x y z")
c=1/(a*b)
outside=-2**18*x*y*z*(a-b)*(a-c)*(b-c)*(a*x**2+b*y**2+c*z**2)
P=Poly((quotient((a,b,c),(x,y,z))/outside).cancel(),x,y,z)
assert expand(P.coeff_monomial(x**4)-a**4*(b-c)**2)==0
print("The quartic coefficient is nonzero for every triaxial diagonal.")

triaxial=(Rational(1,2),1,2)
biaxial=(Rational(1,2),Rational(1,2),4)
for d,k,j in [(triaxial,(1,2,3),1),(biaxial,(1,0,1),2),
              (triaxial,(1,1,0),2),(biaxial,(0,0,1),3)]:
    M,G=pair(d,k,j)
    assert rank(M)==26 and rank(G)==10
    assert rank(M[:-6,:])<26 and (M*G).is_zero_matrix
    assert rank(M[:-6,:].col_join(G.T))<36
print("Sharp orders at the four sample frequencies verified.")
L=Matrix([[1,sqrt(2),sqrt(3)],[1,sqrt(3),sqrt(5)],[0,1,0]])
assert L.det()==sqrt(3)-sqrt(5)
assert tuple(L[:,0])==(1,1,0)

# Euclidean projections in generator coordinates. The basis may change with k.
def projector(G):
    return eye(36)-G*(G.T*G).inv()*G.T

def square(u):
    return u.dot(u)

# A limiting axis kernel vector orthogonal to generators at the center.
M,G=pair(triaxial,(1,0,0),2)
w=M.col_join(G.T).nullspace()[0]
assert square(w)>0 and (M*w).is_zero_matrix
# Along the positive first axis the three difference columns in this gauge
# basis need not vanish at zero. Take the limit of the whole projection.
h=symbols("h",positive=True)
T,V=pair(triaxial,(h,0,0),3)
Q=projector(V).applyfunc(lambda t:t.cancel())
Q0=Q.subs(h,0)
assert Q0==Q0.T and Q0*Q0==Q0 and rank(Q0)==26
N=T.subs(h,0)
assert rank(N)==19
u=N.col_join(eye(36)-Q0).nullspace()[0]
assert Q0*u==u and (N*u).is_zero_matrix
print("A nonzero homogeneous kernel vector survives the limiting complement.")
for j in (1,2,3,4,5):
    h0=Rational(1,2**j)
    for v,k,order in [(w,(1,h0,h0),2),(u,(h0,0,0),3)]:
        M,G=pair(triaxial,k,order)
        p=projector(G)*v
        assert square(p)>0 and (G.T*p).is_zero_matrix
        assert M*p==M*v and square(M*p)>0
        assert square(M*p)<10**7*h0**2*square(p)
print("Ten exact rational residual examples passed, including frequencies tending to zero.")
