"""Check the spin witness and the independent arithmetic operations exactly."""
from fractions import Fraction
from itertools import product


def swap(state, i, j):
    x = list(state)
    x[i], x[j] = x[j], x[i]
    return tuple(x)


def exchange(vector, i, j):
    return {swap(k, i, j): v for k, v in vector.items()}


# Unnormalized input. Array indices start at zero.
psi = {(1, 2, 1, 3): 1, (2, 1, 1, 3): -1}
for state, expected in [(psi, Fraction(1, 2)), (exchange(psi, 2, 3), 0)]:
    assert exchange(state, 0, 1) == {k: -v for k, v in state.items()}
    image = exchange(state, 0, 2)
    mean = Fraction(sum(v * image.get(k, 0) for k, v in state.items()),
                    sum(v * v for v in state.values()))
    assert mean == expected
    print("Spin exchange expectation after click", mean)


def reading(u, v):
    pair = min((u % 7, v % 7), (-u % 7, -v % 7))
    scale = pow(u if u % 7 else v, -1, 49)
    line = u * scale % 49, v * scale % 49
    return pair, line


def action(fn):
    perm = {}
    for u, v in product(range(49), repeat=2):
        if u % 7 or v % 7:
            source, target = reading(u, v), reading(*fn(u, v))
            assert perm.setdefault(source, target) == target
    assert len(perm) == 168 and set(perm) == set(perm.values())
    return perm


L = action(lambda u, v: (2*u, 2*v))
for x in L:
    assert L[x] != x and L[L[L[x]]] == x and L[x][1] == x[1]
for request in [lambda u, v: (u, 2*u+v), lambda u, v: (v, u), lambda u, v: (-u, v)]:
    R = action(request)
    assert all(L[R[x]] == R[L[x]] for x in L)
print("56 cycles of length three preserving lines and commuting with A, S, D")
