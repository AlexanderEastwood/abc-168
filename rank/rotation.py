"""Check an orientation of the cubic frequency lattice with optimal loss 5/2."""
from sympy import Matrix, symbols, eye, rem, expand

a = symbols("a")
d = 1 + 2*a + a**2
M = Matrix([[1-2*a+a**2,4,2*a**2],
            [4,1+2*a-a**2,-2*a],
            [-2*a**2,2*a,1-2*a-a**2]])
def reduce_cubic(expr):
    return rem(expand(expr),a**3-2,a)

assert (M.T*M - d**2*eye(3)).applyfunc(reduce_cubic).is_zero_matrix
assert reduce_cubic(M.det()-d**3) == 0
print("Proper orthogonal after division by 1+2a+a^2.")
for i in range(3):
    C = Matrix(3,3,lambda j,k: M[j,i].coeff(a,k))
    assert C*Matrix([1,a,a**2]) == M[:,i]
    assert C.det() != 0 and C.adjugate()*C == C.det()*eye(3)
    print("Column",i+1,"has integer coefficient matrix of determinant",C.det())
