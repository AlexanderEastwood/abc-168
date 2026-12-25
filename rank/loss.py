"""A high-frequency test of the slice estimate on a cubic torus.
The leading two sector entries are nonzero constants. Every remaining output
is zero or a fixed multiple of n**-3. This uses the cofactor implementation.
"""
from sympy import Matrix, eye, diag, Rational, symbols, zeros, cancel, oo
from ranks import sector, cross, stack

n = symbols('n',positive=True)
d = [Rational(1,2),1,2]
E = diag(*d)
wave = Matrix([n,0,0])

def one(sign):
    a = sign/n
    U = Matrix([[-16-891*a*a,0,0],
                [0,66*a*a,16*a+924*a**3],
                [0,-16*a-1050*a**3,-9*a*a]])
    V = Matrix([[48*a*a,0,0],
                [0,33*a*a,-50*a],
                [0,-50*a,354*a*a]])
    k = sign*wave
    v = stack(U.reshape(9,1),V.reshape(9,1))
    assert V == V.T
    assert v[0].limit(n, oo) == -16
    C, rows = sector(d,k,3)
    # Independent differentiation of B, q, psi at X=I, B=-I.
    db = -cross(k)*U - eye(3)*U.trace() + U.T
    ds = V-E*db.T
    ds = (ds+ds.T)/2
    dh = (ds-E*(E.inv()*ds).trace()/4)*wave
    dt = (E.inv()*(db+V*E.inv())).trace()
    return C*v, stack(*rows)*v, stack(wave*dt,dh)

p,r,g = one(1)
q,s,h = one(-1)
assert (g+h).applyfunc(cancel) == zeros(6,1)
out = stack(p,q,r-s).applyfunc(lambda x:cancel(n**3*x))
assert out.free_symbols==set() and any(out)
assert {i:x for i,x in enumerate(out) if x} == {0:-3024, 5:3024, 7:3024, 12:-3024, 18:-2352, 24:-5712, 30:-16548, 36:-65520}
print("All clock, harmonic and frame rows vanish.")
print("Nonzero rows after multiplication by n^3 (zero-based)")
print([(i,x) for i,x in enumerate(out) if x])
