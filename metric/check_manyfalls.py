"""Check margins for manyfalls.md."""
from fractions import Fraction as F

if not __debug__:
    raise RuntimeError("Use Python without -O.")

R,b,L=F(10,3),F(7,3),F("5.82")
assert F("1.76")*b/(1-R/L)<10
assert F(3,2)+F(10,99)+F(100,32*99**2)<2
q,m = 99,70
for _ in range(100):
    assert q*q-2*m*m == 1
    assert F(3,2)<(10+F(10,q))**2
    q1,m1 = 3*q+4*m,2*q+3*m
    assert q1>L*q and m1>m
    q,m=q1,m1
print("Dominance sum below 10 and rate squared below 2")
print("Ladder beginning at 99 and 70 verified through 100 steps")
