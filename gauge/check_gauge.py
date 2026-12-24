"""Exact integer and rational checks. Run with Python 3.9+ without -O."""
from fractions import Fraction as Q
from itertools import product


def abc_check():
    """Check all 504 mixed-record moves and the nonzero angular frequencies."""
    gset = ((1, 0, 2, 1), (0, 1, 1, 2), (0, 1, -1, 2))
    # Each pair of columns has determinant 1. The last chart is vertical.
    frames = [((1, i), (0, 1)) for i in range(7)] + [((0, 1), (-1, 0))]

    def chart(x):
        u, v = x
        i = (v * pow(u, -1, 7)) % 7 if u % 7 else 7
        a, b = (u, v - i*u) if i < 7 else (v, -u)
        assert b % 7 == 0
        return i, (b//7)*pow(a, -1, 7) % 7, a*a % 7

    def apply(g, x):
        a, b, c, d = g
        u, v = x
        return a*u+b*v, c*u+d*v

    def channel(t):
        return min(t % 7, -t % 7)

    counter = 0
    for g in gset:
        a,b,c,d = g
        sign = a*d-b*c
        labels = set()
        qblocks = set()
        for line, (v,w) in enumerate(frames):
            out, beta, h = chart(apply(g,v))
            for t, scale_root in product(range(7), (1,2,3)):
                x = tuple(scale_root*(i+7*t*j) for i,j in zip(v,w))
                scale = scale_root**2 % 7
                assert chart(x) == (line, t, scale)
                actual = chart(apply(g,x))
                assert actual == (out, (beta+sign*pow(h,-1,7)*t)%7, h*scale%7)
                labels.add(actual)
                counter += 1
                for q in range(1,7):
                    new_q = sign*h*q % 7
                    assert (q*t-new_q*(actual[1]-beta)) % 7 == 0
                    j = channel(q*pow(scale,-1,7))
                    assert j == channel(new_q*pow(actual[2],-1,7))
                    qblocks.add((out,new_q,j))
        assert len(labels)==168 and len(qblocks)==144
    print("ABC transitions:", counter, "nonzero-frequency modes:",len(qblocks))


# All explicit transport examples are real, so transpose equals adjoint.
def transpose(m):
    return tuple(zip(*m))


def dot(x,y):
    return sum(a*b for a,b in zip(x,y))


def mul(a,b):
    return tuple(tuple(dot(r,c) for c in transpose(b)) for r in a)


def eye(n):
    return tuple(tuple(int(i==j) for j in range(n)) for i in range(n))


def turn(u,v):
    """Positive quarter rotation taking u to v, identity on the complement."""
    assert dot(u,u)==dot(v,v)==1 and dot(u,v)==0
    return tuple(tuple(int(i==j) - u[i]*u[j] - v[i]*v[j]
                       + v[i]*u[j] - u[i]*v[j] for j in range(len(u)))
                 for i in range(len(u)))


def holonomy(u,v):
    pole = eye(4)[3]
    out = eye(4)
    for x,y in ((pole,u),(u,v),(v,pole)):
        rotation = turn(x,y)
        assert mul(transpose(rotation),rotation)==eye(4)
        assert tuple(dot(row,x) for row in rotation)==y
        out = mul(rotation,out)
    assert out[3]==pole and transpose(out)[3]==pole
    return tuple(row[:3] for row in out[:3])


def error(m):
    return Q(sum(x*x for i,row in enumerate(m) for j,x in enumerate(row) if i!=j),3)


def comm_sq(a,b):
    return sum((x-y)**2 for r,s in zip(mul(a,b),mul(b,a)) for x,y in zip(r,s))


def check():
    abc_check()
    a,b,c,_=eye(4)
    u,v=holonomy(a,b),holonomy(b,c)
    assert u==turn(a[:3],b[:3]) and v==turn(b[:3],c[:3])
    frames=(eye(3),u,v,mul(v,u))
    loop=eye(3)
    for i in range(4):
        link=mul(frames[(i+1)%4],transpose(frames[i]))
        loop=mul(link,loop)
    assert loop==eye(3)
    phases=((-1,0,0),(0,-1,0),(0,0,1))
    assert error(phases)==0 and phases!=eye(3)
    psi=(1,0,1)  # divide by sqrt(2) for unit length
    assert dot(psi,tuple(dot(row,psi) for row in phases))==0
    print("Full-frame loop: identity. Diagonal loop: zero readout error, zero path visibility for (1,0,1)/sqrt(2).")
    assert comm_sq(u,v)==6 and error(u)==error(v)==Q(2,3)
    print("Quarter-loop commutator squared:",comm_sq(u,v),
          "universal error lower bound:",Q(comm_sq(u,v),48))
    w=holonomy(a,(0,Q(3,5),Q(4,5),0))
    probs=tuple(x*x for x in transpose(w)[0])
    assert probs==(0,Q(9,25),Q(16,25))
    print("Tilted loop, first-label output probabilities:",", ".join(map(str,probs)))
    # A separate memory keeps its input label after any system-only loop.
    for m in (u,v,w):
        for j in range(3):
            joint={(k,j):m[k][j] for k in range(3)}
            assert sum(x*x for (_,label),x in joint.items() if label==j)==1
    print("PASS")


if __name__=="__main__":
    check()
