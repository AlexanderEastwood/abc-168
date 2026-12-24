"""Localized shear action and binary differences used in the overlap proof."""
from itertools import product, combinations

if not __debug__:
    raise RuntimeError("Run without optimization.")

def mm(x,y):
    a,b,c,d=x
    e,f,g,h=y
    return tuple(z%49 for z in (a*e+b*g,a*f+b*h,c*e+d*g,c*f+d*h))

def upper(a):
    return 1,a,0,1

def lower(a):
    return 1,0,a,1

diag=(2,0,0,25)
inv=(25,0,0,2)
for shear,x,y in [(upper,diag,inv),(lower,inv,diag)]:
    images={mm(mm(mm(x,shear(a)),y),shear(-a)) for a in range(49)}
    assert images=={shear(a) for a in range(49)}
assert mm(mm(upper(1),lower(-1)),upper(1))==(0,1,48,0)
print("All 49 upper and 49 lower shear parameters recovered by commutators")

# Check cancellation of exponents on the supports of localized words.
for m in range(1,8):
    for t in range(1,1<<m):
        extras=[i for i in range(m) if not (1<<i)&t]
        actions=[(t+sum(1<<j for j in sub),(-1)**size)
                 for size in range(len(extras)+1) for sub in combinations(extras,size)]
        for u in range(1<<m):
            assert sum(sign for mask,sign in actions if mask&u==mask)==int(u==t)
print("Inclusion-exclusion verified on all types through seven controls")

# Exhaust all possible vector-valued functions on the 3-cube for two
# controls. Distinct nonzero types 01, 10, 11 correspond to the three bits.
types=(1,2,3)
passed=0
for f in product(range(4),repeat=8):
    if not all((f[z]^f[z^(1<<t)]) in (0,v)
               for z in range(8) for t,v in enumerate(types)):
        continue
    passed+=1
    active=[i for i in range(3) if f[1<<i]!=f[0]]
    for z in range(8):
        value=f[0]
        for i in active:
            if (1<<i)&z:
                value^=types[i]
        assert value==f[z]
assert passed==4*2**3
print("All 65536 functions tested on the two-control cube, exactly 32 admissible")

def check_overlap_examples():
    """Check exact intersection counts, exhaustive small minima and large bases."""
    from collections import Counter
    from itertools import combinations

    def standard(m):
        units = [1 << i for i in range(m)]
        return units + [a | b for a, b in combinations(units, 2)]

    def matrix(v, m):
        # Binary outer product packed into m rows of m bits.
        return sum(v << (m*i) for i in range(m) if v & (1 << i))

    def total(counts, m):
        result = 0
        for v, count in counts.items():
            if count % 2:
                result ^= matrix(v, m)
        return result

    def intersections(counts, m):
        # Integer entries, including row sizes on the diagonal.
        rows = [[0]*m for _ in range(m)]
        for v, count in counts.items():
            assert 0 < v < (1 << m) and count > 0
            chosen = [i for i in range(m) if v & (1 << i)]
            for i in chosen:
                for j in chosen:
                    rows[i][j] += count
        return rows

    def exhaustive(counts, m):
        best = {0: 0}
        for v in counts:
            p = matrix(v, m)
            for x, k in list(best.items()):
                best[x ^ p] = min(best.get(x ^ p, len(counts)+1), k+1)
        return best[total(counts, m)]

    def full_basis(counts, m):
        pivots = {}
        for v, count in counts.items():
            assert count % 2 == 1
            x = matrix(v, m)
            while x and x.bit_length() in pivots:
                x ^= pivots[x.bit_length()]
            assert x
            pivots[x.bit_length()] = x
        assert len(pivots) == m*(m+1)//2

    def dots(v, masks):
        return sum((bin(v & a).count("1") % 2) << i
                   for i, a in enumerate(masks))

    first = Counter(dots(v, [3, 5, 9, 14, 18]) for v in standard(5))
    second = Counter(dots(v, [1, 2, 3, 4, 5])
                     for v in range(1, 8) for _ in range(2))
    second[8] += 1
    assert sum(first.values()) == sum(second.values()) == 15
    expected = [[4 if i != j else 8+int(i == 3) for j in range(5)]
                for i in range(5)]
    assert intersections(first, 5) == intersections(second, 5) == expected
    assert total(first, 5) == total(second, 5) == matrix(8, 5)
    assert (exhaustive(first, 5), exhaustive(second, 5)) == (15, 1)
    print("Five controls, 15 slots, identical counts: exact minima k = 15 and 1")

    for m in range(5, 42, 4):
        r, a = m-2, (m-3)//2
        tails = [1 << i for i in range(2, m)]
        shared = (1 << m)-2
        first = Counter({1: r*a, 2: 1+r*(a-1), 3: 1})
        second = Counter({3: 1+r*a, shared: 1})
        for i in tails:
            first.update({i: 1, 1 | i: 1, 3 | i: a})
            second.update({i: 1+a, 1 | i: 1+a})
            if a > 1:
                second[2 | i] = a-1
        first.update(i | j for i, j in combinations(tails, 2))
        assert sum(first.values()) == sum(second.values()) == 4*r*a+r+2
        rows = intersections(first, m)
        assert rows == intersections(second, m)
        assert [row[i] for i, row in enumerate(rows)] == [
            2*r*a+r+1, 2*r*a-r+2] + [r+a+1]*r
        assert rows[0][1:] == [1+r*a]+[1+a]*r
        assert rows[1][2:] == [a]*r
        assert all(rows[i][j] == 1 for i, j in combinations(range(2, m), 2))
        full_basis(first, m)
        assert total(first, m) == total(second, m) == matrix(shared, m)
        assert shared in second
    print("Matched schedules, m = 5, 9, ..., 41: basis versus one column")

    for m in range(3, 42, 2):
        counts = Counter(standard(m))
        full_basis(counts, m)
        common = (1 << m)-1
        assert common not in counts and total(counts, m) == matrix(common, m)
        counts[common] = 1
        assert total(counts, m) == 0
    print("Odd m = 3, 5, ..., 41: adding one shared record cancels every sign")

check_overlap_examples()

# Exhaust nonempty supports of distinct nonzero types on four controls.
from itertools import combinations
outer={v:sum(v << (4*i) for i in range(4) if v & (1<<i)) for v in range(1,16)}
found=0
for s in range(1,8):
    for subset in combinations(outer,s):
        value=0
        for v in subset:
            value^=outer[v]
        if value==0:
            assert s==7
            space=set(subset)|{0}
            assert all(x^y in space for x in space for y in space)
            found+=1
assert found==15
print("Four controls: all 15 shortest distinct cancellations are binary 3-spaces without zero")
