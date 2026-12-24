"""Rational checks for angles.md, no dependencies. Run without -O."""
from fractions import Fraction as F
from itertools import combinations, product

if not __debug__:
    raise SystemExit("Checks require Python without -O.")


def rank(rows):
    pivots = {}
    for row in rows:
        a = list(map(F,row))
        for i in range(len(a)):
            v = a[i]
            if not v:
                continue
            if i not in pivots:
                pivots[i] = [x/v for x in a]
                break
            a = [x-v*y for x,y in zip(a,pivots[i])]
    return len(pivots)


def kernel():
    for n in range(2,17):
        pairs = list(combinations(range(n),2))
        rows = [[i+j==k for i,j in pairs] for k in range(1,2*n-2)]
        assert rank(rows) == 2*n-3
        rows.extend([[k in pair for pair in pairs] for k in range(n)])
        assert rank(rows) == (len(pairs) if n<=5 else 3*n-5)
    print('Exact linear kernel dimensions for 2 through 16 pulses verified')


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def turn(u,s):
    return -s*u[1],s*u[0]


def train(z,signs):
    # Real and imaginary parts of B(t) times the binary factors in section 4.
    b = [(-z/2,-(z**2)/2),(F(1,2),0),(0,F(1,2))]
    for s in signs:
        b += [turn(u,s) for u in b]
    return b


def test_train():
    for z in (F(1,4),F(2,3),F(9,10)):
        for k in range(1,5):
            n = 3*2**k
            pairs = list(combinations(range(n),2))
            ids = set()
            base = train(z,[1]*k)
            for signs in product((-1,1),repeat=k):
                vec = train(z,signs)
                # Same nonnegative axial completion is possible for each index.
                assert all(dot(v,v)==dot(w,w)<1 for v,w in zip(base,vec))
                assert all(sum(z**i*v[j] for i,v in enumerate(vec))==0 for j in (0,1))
                delta = [dot(vec[i],vec[j])-dot(base[i],base[j]) for i,j in pairs]
                sums = [F(0)]*(2*n-1)
                for (i,j),v in zip(pairs,delta):
                    sums[i+j]+=v
                assert not any(sums)
                ids.add(tuple(delta))
                if k==1 and signs==(-1,) and z==F(1,4):
                    assert abs(delta[pairs.index((1,5))]) == F(1,2)
            assert len(ids) == 2**k
    print('Equal exterior responses, distinct Gram matrices: 2, 4, 8, 16 lists at three ratios')


def separation():
    # Endpoint energy schedule h_i=(i+1)+tiny*(i+1)^2.
    for n in (3,6,19,57):
        h = [F(i)+F(i*i,4*n*n) for i in range(1,n+1)]
        sums = {a+b for a,b in combinations(h,2)}
        assert len(sums)==n*(n-1)//2
    print('All pair sums distinct in four perturbed energy schedules')


if __name__=='__main__':
    kernel()
    test_train()
    separation()
    print('PASS')
