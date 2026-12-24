"""Exact identities for the sensitivity calculation and the sharp compact box."""
from fractions import Fraction as Q
from itertools import product

if not __debug__:
    raise SystemExit("Checks require Python without -O.")

count=0
for b,L,r in product((Q(0),Q(1,10),Q(1),Q(5,2)),
                     (Q(0),Q(1,10),Q(7,5),Q(4)), (Q(1,5),Q(1),Q(2))):
    t=b+r*r
    derivative=2/t-1/(t+L)-1/(2*(t-b))
    poly=t*t+(3*L-2*b)*t-4*L*b
    assert derivative*2*t*(t+L)*(t-b)==poly
    assert b*b+(3*L-2*b)*b-4*L*b==-b*(b+L)
    assert (3*L-2*b)**2+16*L*b >= 0
    count+=1
print("PASS",count,"sensitivity identities including zero squared parameters")

K=Q(625,464)
assert Q(4,3)<K<Q(11,8)
for b,J,U in [(Q(0),Q(52497,1856),Q(0)),
              (Q(1,10),Q(25881,928),Q(3969,2320))]:
    assert 0<=b<Q(1,8)
    assert 27<J<30
    assert U>=0 and U*U<4*(1-b)
    assert 1-2*b-K/2+U>Q(1,32)

# sqrt(1-b) in (0,1] so m sqrt(1-b) >= min(0,m).
worst=min(1-2*b-k/2+min(Q(0),m)
          for b,k,m in product((Q(0),Q(1,8)),(Q(4,3),Q(11,8)),(Q(-1,32),Q(2))))
assert worst==Q(1,32)
print("PASS contact parameters and compact-box regularity margin",worst)
