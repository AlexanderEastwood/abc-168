"""Test the limiting half-bit allocation by independent discrete optimization."""
from functools import lru_cache
from itertools import combinations_with_replacement

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

INF = 10**6


@lru_cache(None)
def allocate(n, x, y, z, messages):
    """Return twice the optimal total exponent for n half-bits of target.

    Every elementary block supplies half a target bit (one full bit for
    the filtered triangle). Scale these allocations up before using the
    asymptotic filters. This tests the rate optimization, not a finite map.
    """
    if n == 0:
        return 0
    answer = INF
    # One full target bit, cost half a bit on each edge, exponent 1/2.
    if n >= 2 and x > 0:
        answer = min(answer, 1+allocate(n-2, x-1, y-1, z-1, messages))
    for omitted in range(3):
        rest = sorted(a-(i != omitted) for i,a in enumerate((x,y,z)))
        if rest[0] < 0:
            continue
        # Silent half-bit star has exponent 1/2, communicating one has zero.
        answer = min(answer, 1+allocate(n-1, *rest, messages))
        if messages:
            answer = min(answer, allocate(n-1, *rest, messages-1))
    return answer


def compare():
    checked = impossible = 0
    for b in range(1,10):
        for x,y,z in combinations_with_replacement(range(b+1),3):
            for c in range(b+1):
                value = allocate(2*b,2*x,2*y,2*z,2*c)
                if x+y < b:
                    assert value == INF
                    impossible += 1
                else:
                    expected = max(0,b-c,4*b-2*(x+y+z),2*(b-c-x))
                    assert value == expected, (b,x,y,z,c,value,expected)
                    assert (value == 0) == (x+y+z >= 2*b and c >= b)
                    checked += 1
    print("Half-bit block allocations:", checked, "feasible rate budgets,", impossible, "impossible by cuts.")
    assert allocate(12, 6, 6, 12, 0) == 6
    assert allocate(12, 0, 12, 12, 0) == 12
    print("Six target bits, equal total capacity, no messages: limiting exponents 3 and 6.")


def integer_stars():
    checked = 0
    for b in range(17):
        allocations = [(b-i,b-j,i+j) for i in range(b+1) for j in range(b-i+1)]
        for x,y,z in combinations_with_replacement(range(b+1),3):
            actual = any(a <= x and c <= y and d <= z for a,c,d in allocations)
            assert actual == (x+y >= b and x+y+z >= 2*b)
            checked += 1
    print("Exact deterministic star test:", checked, "sorted integer budgets through 16 common bits.")


compare()
integer_stars()
