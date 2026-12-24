"""Exact arithmetic for the two conditional-error minimax bounds."""
from fractions import Fraction as Q
from itertools import product
from math import prod


class Quad:
    """a+b sqrt(2) over Q."""
    def __init__(self, a, b=0):
        if isinstance(a, Quad):
            self.a, self.b = a.a, a.b
        else:
            self.a, self.b = Q(a), Q(b)

    def __eq__(self, other):
        y = Quad(other)
        return (self.a, self.b) == (y.a, y.b)

    def __neg__(self):
        return Quad(-self.a, -self.b)

    def __add__(self, other):
        y = Quad(other)
        return Quad(self.a+y.a, self.b+y.b)

    __radd__ = __add__

    def __sub__(self, other):
        return self+(-Quad(other))

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        y = Quad(other)
        return Quad(self.a*y.a+2*self.b*y.b, self.a*y.b+self.b*y.a)

    __rmul__ = __mul__

    def __truediv__(self, other):
        y = Quad(other)
        den = y.a*y.a-2*y.b*y.b
        return self*Quad(y.a/den,-y.b/den)

    def __rtruediv__(self, other):
        return Quad(other)/self

    def __pow__(self, k):
        assert isinstance(k, int) and k >= 0
        return prod([self]*k, start=Quad(1))

    def positive(self):
        if self.b == 0:
            return self.a > 0
        if self.a == 0 or self.a*self.b > 0:
            return self.b > 0
        return self.a*(self.a**2-2*self.b**2)>0


def check_qubit():
    s = Quad(0,1)
    cases = 0
    for j in range(1,14):
        r = Q(j,14)
        b = (1+s*r)/(s+r)
        gamma = 1-b**2
        assert gamma == (1-r**2)/(s+r)**2
        ref = (1-r)/(1+r)
        assert gamma.positive() and (ref-gamma).positive()
        ys, yr = 1/(1+s*r), 1/(1+r)
        for y in [Q(i,10) for i in range(11)]+[ys,yr]:
            d = 1-(1-r*r)*y
            target = r*r*y/d
            delta = (b*b*y-target)**2+y*(1-y)*(b-r/d)**2
            slack = gamma**2*(1-y)*(1-(1+s*r)*y)**2/d
            assert gamma**2-delta == slack
            assert (slack == 0) == (y==ys or y==1)
            assert slack == 0 or Quad(slack).positive()
            if y==ys:
                assert (y-target)/(1+y)==gamma and b==r/d
            if y==yr:
                assert y-target==ref and target==1-y
            for root_p in [Q(1),Q(2,3),Q(1,5)]:
                p, q = root_p**2, root_p*r
                x = y/(p+(1-p)*y)
                assert target == q**2*x/(1-x+q**2*x)
            cases += 1
    print(cases,"exact qubit slack cases in Q(sqrt(2)), both witnesses, three floors")


def check_four():
    for i,j in product(range(1,21),repeat=2):
        p,r = Q(i,20),Q(j,20)
        y = p/(2+p)
        d = 1-(1-r*r)*y
        f = r*r*y/d
        e = (y-f)/(1+y)
        assert (1-e)*y-f==e
        assert (1-e)*d**2-r*r == (1-r*r)*((1-y)**2-2*r*r*y**2)/(1+y) >= 0
        if p==1:
            assert e==(1-r*r)/(2*(2+r*r))
    print("400 aligned tetrahedra: coherence feasibility and matched errors")


def check_classical():
    s = Quad(0,1)
    counts = [0, 0]
    for j in range(1,14):
        r = Q(j,14)
        b = (1+s*r)/(s+r)
        gamma = 1-b*b
        assert (b-r)**2==gamma*(1-r*r)
        E = (1-r)/(1+r)
        for i in range(101):
            u = Q(i,100)
            c = 1-(1-r*r)*u
            A,B = 1/c-1,1-r*r/c
            assert A*(1-u)==B*u
            if (gamma-B).positive():
                U,V = A+2*gamma, 2*gamma-B
                assert U*(1-u)+V*u==2*gamma
                assert (A+gamma)*(2*gamma-B)-(b-r/c)**2==2*gamma*(r*r/c-b*b)
                counts[1]+=1
            else:
                U,V = A+2*(1-r/c)**2/B,B
                assert U*(1-u)+V*u==2*E
                counts[0]+=1
            slack = U*V-A*(B-2*gamma)-2*(b-r/c)**2
            assert slack==0 or slack.positive()
    assert all(counts)
    print("Classical record block bounds in two cases:", *counts)


def check_clipping():
    count = 0
    for a,b,c,d in product(range(1,6),repeat=4):
        s,t = (Q(a,5),Q(1)), (Q(b,5),Q(1))
        floors = max(s[0], Q(c,5)), max(t[0], Q(d,5))
        # A product of individually clipped filters vs clipping the joint filter.
        aa = [max(x,floors[0]) for x in s]
        bb = [max(x,floors[1]) for x in t]
        values = [x*y for x,y in product(s,t)]
        local = [x*y for x,y in product(aa,bb)]
        joint = [max(z,prod(floors)) for z in values]
        for clip in (local,joint):
            assert min(clip)==prod(floors)
            residual = [x/y for x,y in zip(values,clip)]
            assert max(residual)==1 and min(residual)==s[0]*t[0]/prod(floors)
        count+=1
    print(count,"joint and product filter comparisons, including degenerate spectra")


def check_singlets():
    e = ((0,1),(-1,0))
    words = list(product(range(2),repeat=4))
    v = [e[a][b]*e[c][d] for a,b,c,d in words]
    w = [e[a][c]*e[b][d] for a,b,c,d in words]
    assert any(a==0 and b!=0 for a,b in zip(v,w)) and any(v)
    for M in [((1,2),(3,1)), ((3,0),(0,2)), ((1j,2),(1,-1j))]:
        det = M[0][0]*M[1][1]-M[0][1]*M[1][0]
        assert det
        for state in (v,w):
            out = [sum(z*prod(M[i][j] for i,j in zip(row,col))
                       for z,col in zip(state,words)) for row in words]
            assert out==[det**2*z for z in state]
    print("Two independent singlet pairings, three collective filters")


if __name__ == "__main__":
    check_qubit()
    check_four()
    check_classical()
    check_clipping()
    check_singlets()
