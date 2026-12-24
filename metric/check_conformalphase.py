"""Exact local checks for conformalphase.md. No numerical field evolution."""
from fractions import Fraction as Q
from itertools import product
from math import comb, factorial

I = range(4)
sign = (-1, 1, 1, 1)


def g(a, b):
    return sign[a] if a == b else 0


def wedge(K, d, c, a, b):
    return (g(d, a)*K[c][b]-g(d, b)*K[c][a]
            -g(c, a)*K[d][b]+g(c, b)*K[d][a])


def conformal():
    count = 0
    for grad in product(range(-1, 2), repeat=4):
        norm = sum(sign[i]*v*v for i, v in enumerate(grad))
        cos = Q(4, 5)
        K = [[cos*g(i,j)/2 + Q(grad[i]*grad[j],4) - Q(norm*g(i,j),8)
              for j in I] for i in I]
        for a,b,c in product(I,repeat=3):
            term = sum(wedge(K,d,c,a,b)*sign[d]*grad[d] for d in I)
            assert term == cos*(grad[a]*g(b,c)-grad[b]*g(a,c))
            count += 1
    print(count, "conformal gradient and cosine cancellations")


def profiles():
    # h(u) = u^(m+1) (1-u/u_q)^6 / (4 (m+1)!), with phase suppressed.
    def jet(poly, j, x):
        return sum(c*factorial(l)/factorial(l-j) * x**(l-j)
                   for l,c in poly.items() if l >= j)

    for end in (Q(1,11), Q(2,17), Q(-3,13)):
        for m in range(1,4):
            poly = {m+1+j: Q(comb(6,j)*(-1)**j, 4*factorial(m+1))/end**j
                    for j in range(7)}
            assert all(jet(poly,j,0)==0 for j in range(m+1))
            assert 4*jet(poly,m+1,0)==1
            assert all(jet(poly,j,end)==0 for j in range(6))
            assert jet(poly,6,end)!=0
    print("Nine polynomial profiles: leading derivative and second event verified")


def transport():
    # In a parallel frame along a unit timelike geodesic, b0'=chi and chi'=b0.
    # x is exp(proper time), giving a rational time-transport matrix.
    def step(v, x):
        c, s = (x+1/x)/2, (x-1/x)/2
        b, chi = v[0], v[4]
        return (c*b+s*chi, *v[1:4], s*b+c*chi)

    for j in range(5):
        v = tuple(Q(int(j==k)) for k in range(5))
        for i in range(1,11):
            x,y = Q(i+1,i), Q(2*i+1,2*i)
            assert step(step(v,x),1/x)==v
            assert step(step(v,x),y)==step(v,x*y)
    print("All five phase transport data: 50 inverse and composition tests")


def principal():
    k, l = (1,0,0,-1), (1,0,0,1)
    for i,j,m in product(I,repeat=3):
        cube = k[i]*k[j]*k[m]+l[i]*l[j]*l[m]
        for a,b in ((k,l),(l,k)):
            cube += a[i]*a[j]*b[m]+a[i]*b[j]*a[m]+b[i]*a[j]*a[m]
        assert cube==8*int(i==j==m==0)
    # Small Gaussian integers and halves are exactly representable here.
    for a,b in ((1,1),(2,2),(1,2),(1,3),(2,3)):
        for phase in (1,1j):
            M = [[phase*(int((i,j) in ((a,b),(b,a)))-int(i==j==3 and a==b))
                  for j in range(1,4)] for i in range(1,4)]
            assert sum(M[i][i] for i in range(3))==0
            L = [[-1j*z for z in row] for row in M]
            assert all(1j*(-L[i][j])==-M[i][j] for i,j in product(range(3),repeat=2))
            # Subtract dt wedge L from the chiral connection curvature.
            opp = [[1j*z/2 for z in row] for row in L]
            assert all(opp[i][j]==M[i][j]/2 for i,j in product(range(3),repeat=2))
            assert any((z.imag if phase==1j else z.real) for row in opp for z in row)
    print("64 cubic null combinations and both phases of five traceless inputs")


def six():
    axis = (-1,1,-1)
    for v in ((1,1j,0),(1,-1j,0),(0,1,1j)):
        for i,j in product(range(3),repeat=2):
            t = v[i]*v[j]
            assert axis[i]*axis[j]*t==t.conjugate()
    # lambda=(3+4i)/5. Its fourth power to any positive exponent cannot equal 1.
    # Use exact integers, complemented by reduction mod 5 in the proof.
    a,b=1,0
    for n in range(1,257):
        a,b=3*a-4*b,4*a+3*b
        assert a*a+b*b==25**n and a*b!=0
        assert (a+2*b)%5!=0 and (a-2*b)%5==0
    print("Conjugating rotation for all three rays and phase check through degree 256")


if __name__ == "__main__":
    conformal()
    profiles()
    transport()
    principal()
    six()
