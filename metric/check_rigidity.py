"""Rational tests for one-band rigidity, including singular pullbacks."""
from fractions import Fraction as F
from itertools import product, permutations

if not __debug__:
    raise SystemExit('Checks require Python without -O.')


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def determinant(M):
    n = len(M)
    def term(p):
        s = (-1)**sum(p[i]>p[j] for i in range(n) for j in range(i+1,n))
        for i,j in enumerate(p):
            s *= M[i][j]
        return s
    return sum(term(p) for p in permutations(range(n)))


def cof(M):
    def minor(i,j):
        return [[x for b,x in enumerate(row) if b!=j] for a,row in enumerate(M) if a!=i]
    return [[(-1)**(i+j)*determinant(minor(i,j)) for j in range(3)] for i in range(3)]


def gram(a,b,c,d,eps):
    # Twice the one-band Gram pairing.
    return dot(a,c)*dot(b,d)-dot(a,d)*dot(b,c)+eps*determinant([a,b,c,d])


E = [tuple(F(i==j) for j in range(4)) for i in range(4)]
cyclic = [(0,1,2),(1,2,0),(2,0,1)]


def check(eps):
    for tilt in (F(1,3),F(3,5),F(-1)):
        v = [[1,tilt,0,0],[0,2,tilt,0],[1,0,1,0]]
        C = [[gram(v[i],v[j],v[k],v[l],eps) for _,k,l in cyclic] for _,i,j in cyclic]
        Q = [[dot(a,b) for b in v] for a in v]
        assert C==cof(Q)
        assert determinant(C)==determinant(Q)**2
        assert [[a/determinant(Q) for a in row] for row in cof(C)]==Q
        for level in (F(0),F(-1),F(2)):
            u = (tilt,3,1,level)
            H = [(2*level,1,0,tilt),(4,tilt,1,level),(0,2,3,1)]
            for i,j,k in cyclic:
                assert gram(u,E[j],E[i],E[j],eps)==u[i]
                assert gram(u,E[j],u,E[j],eps)+u[j]**2==dot(u,u)
                assert gram(E[i],E[j],E[k],u,eps)==eps*level
                d = (gram(H[i],E[j],E[i],E[k],eps)
                     +gram(E[i],H[j],E[i],E[k],eps))
                assert eps*(d-H[j][k])==H[i][3]
    for a in (F(1),F(3,4),F(8,3)):
        x,y = (a,0,0,0),(0,1/a,0,0)
        assert gram(x,y,x,y,eps)==1


if __name__=='__main__':
    for eps in (-1,1):
        check(eps)
    print('PASS cyclic cofactor inverse, fourth direction and orientation in both bands')
    print('PASS normal derivative and rank-two area examples')
