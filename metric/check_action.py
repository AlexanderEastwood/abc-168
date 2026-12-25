"""Exact checks on the binary minimum-motion detector. Uses only the standard library."""
from fractions import Fraction as F

# Normalize every angle by pi. Add both putative optima to a coarse rational grid.
cases = 0
for p in (F(1,17), F(3,8), F(1,2), F(7,9), F(15,16)):
    q = 1-p
    for j in range(16):
        delta = F(j,64)
        gap = F(1,2)-2*delta
        for theta in sorted({F(i,128) for i in range(65)} | {delta+p*gap}):
            h0 = max(0, theta-delta)
            h1 = max(0, F(1,2)-theta-delta)
            avg = q*h0**2+p*h1**2
            op = max(h0**2, h1**2)
            assert avg == p*q*(h0+h1)**2+(q*h0-p*h1)**2
            e = avg-p*q*gap**2
            assert e >= 0 and op >= gap**2/4
            assert (e == 0) == (theta == delta+p*gap)
            assert (op == gap**2/4) == (theta == F(1,4))
            if e < min(p,q)**2*gap**2:
                assert min(h0,h1)>0
                assert max((h0-p*gap)**2,(h1-q*gap)**2) <= e
            cases += 1
print('Angle samples including both exact optima:', cases)

# Use the actual spin pair. The two pointer components K_i act by linear
# combinations of the identity and swap. Check every matrix unit as input.
def outer(x,y):
    return [u*v for u in x for v in y]

def add(x,y):
    return [u+v for u,v in zip(x,y)]

basis = [[F(i==j) for j in range(16)] for i in range(16)]
P0,P1 = [],[]
for i in range(16):
    x,y = basis[i],basis[4*(i%4)+i//4]
    P0.append([(u+v)/2 for u,v in zip(x,y)])
    P1.append([(u-v)/2 for u,v in zip(x,y)])
assert sum(P1[i][i] for i in range(16)) == 6
for a,b,c in ((1,0,1),(4,3,5),(12,5,13)):
    good, bad = F(a,c), F(b,c)
    assert good**2+bad**2 == 1 and good>bad>=0
    K0,K1 = [],[]
    for x,y in zip(P0,P1):
        K0.append([good*u+bad*v for u,v in zip(x,y)])
        K1.append([bad*u+good*v for u,v in zip(x,y)])
    for i in range(16):
        for j in range(16):
            for K,P,Q in [(K0,P0,P1),(K1,P1,P0)]:
                assert sum(u*v for u,v in zip(K[i],K[j])) == good**2*P[i][j]+bad**2*Q[i][j]
            # Tracing the two readouts only damps the two off-diagonal blocks.
            lhs = add(outer(K0[i],K0[j]),outer(K1[i],K1[j]))
            diag = add(outer(P0[i],P0[j]),outer(P1[i],P1[j]))
            off = add(outer(P0[i],P1[j]),outer(P1[i],P0[j]))
            assert lhs == [u+2*good*bad*v for u,v in zip(diag,off)]
    print('All 256 spin matrix units. Error',bad**2,'coherence factor',2*good*bad)
