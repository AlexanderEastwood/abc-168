"""Exact algebra checks for the sharp torus loss and the source of the exponent 1/2."""
from sympy import Matrix, symbols, eye, rem, expand

a,p,q,r=symbols("a p q r")
B=Matrix([[1,1,1],[a,a+1,a],[a*a,a*a,a*a+1]])
assert B.det()==1
for i in range(3):
    T=eye(3)
    T[1,0]=-int(i==1)
    T[2,0]=-int(i==2)
    assert T.det()==1 and T*B[:,i]==Matrix([1,a,a*a])
    v=T*B*Matrix([p,q,r])
    # Both errors vanish on the physical axis.
    assert all(expand(v[j]-a**j*v[0]).coeff([p,q,r][i])==0 for j in (1,2))
print("Three integral slope shifts with determinant one verified.")

# Matrix of multiplication by 2q + r a + p a^2 in the basis 1,a,a^2.
x=2*q+r*a+p*a*a
cols=[rem(x*a**j,a**3-2,a).expand() for j in range(3)]
M=Matrix(3,3,lambda i,j:cols[j].coeff(a,i))
assert M.det().expand()==8*q**3+4*p**3+2*r**3-12*q*p*r
assert not any(j**3==2 for j in (-2,-1,1,2))
print("The integral cubic norm and irreducible polynomial verified.")
