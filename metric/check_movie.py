"""Exact leading proper-time coefficients for a six-pulse example."""
from fractions import Fraction as F
from itertools import combinations
from math import comb
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent))
from check_angles import train, dot

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def mul(a,b):
    c = [F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                c[i+j] += x*y
    return c


def sub(a,b):
    return [(a[i] if i<len(a) else 0)-(b[i] if i<len(b) else 0)
            for i in range(max(len(a),len(b)))]


def diff(p):
    return [a*i for i,a in enumerate(p)][1:]


def primitive(p):
    # Integral from 1 to the argument.
    q = [F(a,i+1) for i,a in enumerate(p)]
    return [-sum(q)]+q


def integral(p,shift=0):
    assert not any(p[:shift])
    return sum(F(a*(2**(k+1-shift)-1), k+1-shift)
               for k,a in enumerate(p) if k>=shift)


def moments():
    # psi=x^17(x-1)^18(2-x)^18, zero outside [1,2].
    psi = [0]*17+[1]
    for _ in range(18):
        psi = mul(psi,[-2,3,-1])
    d = diff(psi)
    energy = primitive(mul(d,d))
    total = integral(mul(d,d))
    psi3 = mul(mul(psi,psi),psi)
    direct = mul(psi,energy)
    weight = sub(direct,mul(mul(psi,psi),d))
    assert total>0 and integral(weight,3)>0
    C,L = [],[]
    for k in range(15):
        c = comb(k+2,2)*integral(weight,k+3)
        # Check the integration by parts in the kernel formula.
        assert c==comb(k+2,2)*integral(direct,k+3)-comb(k+3,3)*integral(psi3,k+4)
        C.append(c)
        L.append(total*comb(k+2,2)*integral(psi,k+3))
    return C,L


def rank_mod(a,p):
    rows = [[(v.numerator % p)*pow(v.denominator,-1,p) % p for v in row] for row in a]
    r = 0
    for j in range(len(a[0])):
        pivot = next((l for l in range(r,len(rows)) if rows[l][j]),None)
        if pivot is None:
            continue
        rows[pivot],rows[r] = rows[r],rows[pivot]
        inv = pow(rows[r][j],-1,p)
        for i in range(r+1,len(rows)):
            x = rows[i][j]*inv % p
            rows[i] = [(u-x*v)%p for u,v in zip(rows[i],rows[r])]
        r += 1
    return r


def check():
    C,L = moments()
    q = 4
    # Coefficients of K_i(z) in z=U/2. A dilation scales psi and E by q^i.
    K = [[(c+l*F(1-F(1,q**i),q-1))/q**(i*k)
          for k,(c,l) in enumerate(zip(C,L))] for i in range(6)]
    pairs = list(combinations(range(6),2))
    A = list(zip(*[mul(K[i],K[j])[:15] for i,j in pairs]))
    for p in [1009,10007]:
        assert rank_mod(A,p)==15
    print('All 15 integrated coefficients agree before and after integration by parts')
    print('Orders 0 to 14 give rank 15 modulo 1009 and 10007')
    a,b = train(F(1,q),[1]),train(F(1,q),[-1])
    W = [[dot(a[i],a[j])-dot(b[i],b[j]) for j in range(6)] for i in range(6)]
    coeff = [2*sum(v*W[i][j] for v,(i,j) in zip(row,pairs)) for row in A]
    assert coeff[0]==0 and coeff[1]!=0
    mixed = sum(W[i][j]*F(1,q**(2*j)) for i in range(6) for j in range(6))
    assert coeff[1]==-2*(C[0]+L[0]/(q-1))*L[1]*mixed/(q-1)
    print('The two six-pulse lists coincide at order zero and separate at order one')
    print('Mixed polynomial value at (1,1/16):',mixed)


if __name__=='__main__':
    check()
    print('PASS')
