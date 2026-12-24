"""Exact ray-memory checks. Standard library, Python 3.9+. No group package."""
from collections import deque
from math import gcd


def move(letter, p, m):
    u, v = p
    a, b = {"A": (u, 2*u+v), "B": (v, u+2*v), "C": (v, 2*v-u)}[letter]
    return a % m, b % m


def line3(p):
    u, v = p
    return v*u % 3 if u else 3


def line_action():
    points = [(1, 0), (1, 1), (1, 2), (0, 1)]
    perms = {}
    for letter in "ABC":
        P = tuple(line3(move(letter, p, 3)) for p in points)
        assert sorted(P) == list(range(4))
        odd = sum(a > b for i, a in enumerate(P) for b in P[i+1:]) % 2
        assert odd == (letter == "B")
        perms[letter] = P
    group = {(0, 1, 2, 3)}
    todo = list(group)
    while todo:
        element = todo.pop()
        for P in perms.values():
            image = tuple(P[i] for i in element)
            if image not in group:
                group.add(image)
                todo.append(image)
    assert len(group) == 24
    return perms


def code49(p):
    index = 0 if p[0] % 7 else 1
    unit = p[index]
    return (index, (p[1-index]*pow(unit, -1, 49)) % 49,
            min(unit % 7, (-unit) % 7))


def updates49():
    # Check the update on all primitive representatives of each record.
    action = {letter: {} for letter in "ABC"}
    count = {}
    for u in range(49):
        for v in range(49):
            if gcd(u, v, 49) != 1:
                continue
            x = code49((u, v))
            count[x] = count.get(x, 0) + 1
            for letter in action:
                y = code49(move(letter, (u, v), 49))
                assert action[letter].setdefault(x, y) == y
    assert len(count) == 168 and set(count.values()) == {14}
    for perm in action.values():
        assert set(perm.values()) == set(count)
    return action


def binary_size(columns):
    # Enumerate the image of the control parities.
    return len({tuple(bin(a & c).count("1") % 2 for c in columns)
                for a in range(1 << max(columns, default=0).bit_length())})


def explore(columns, store49, line, action):
    # Keep repeated slots in the actual automaton, irrespective of type.
    # A mask of zero is inactive. Never include it in the yes/no query.
    root = (0, 0, code49((1, 3)) if store49 else None)
    initial = (root,)*len(columns)
    requests = [(1 << j, letter) for j in range(max(columns, default=0).bit_length())
                for letter in "ABC"]
    names = {initial: 0}
    todo = deque([initial])
    output, moves = [], []
    while todo:
        x = todo.popleft()
        assert len(output) == names[x]
        output.append(int(any(c and y == root for c, y in zip(columns, x))))
        row = []
        for mask, letter in requests:
            y = tuple((line[letter][u], b ^ int(letter == "B"),
                       action[letter][p] if store49 else None)
                      if mask & c else (u, b, p)
                      for c, (u, b, p) in zip(columns, x))
            if y not in names:
                names[y] = len(names)
                todo.append(y)
            row.append(names[y])
        moves.append(row)
    r = len(set(columns) - {0})
    expected = (672 if store49 else 4)**r * binary_size(columns)
    assert len(names) == expected
    # Moore refinement. At depth d, equivalence means identical yes/no
    # responses for all future request words of length at most d.
    colors = output
    depth = 0
    while len(set(colors)) != len(names):
        ids = {}
        new = []
        for i, row in enumerate(moves):
            key = (colors[i], tuple(colors[j] for j in row))
            new.append(ids.setdefault(key, len(ids)))
        assert len(ids) > len(set(colors))
        colors = new
        depth += 1
    return expected, depth


def padding():
    basis = ((1, 0), (0, 1))
    for word in ("A"*147, "ABBB"*16):
        p = basis
        for i, d in enumerate(word, 1):
            p = tuple(move(d, x, 147) for x in p)
            if len(word) == 64 and i == 32:
                assert p == ((97, 0), (0, 97))
        assert p == basis and word.count("B") % 2 == 0
    assert gcd(64,147) == 1
    print("Two identity paddings: coprime lengths 64 and 147")


def main():
    padding()
    line, action = line_action(), updates49()
    print("ABC on four lines generates 24 permutations. All 168 record updates verified.")
    for cols in [(), (0,), (1,), (1, 1, 1), (1, 2, 4), (1, 2, 3),
                 (1, 2, 3, 3, 0), (1, 2, 4, 7), (3, 5, 6)]:
        size, depth = explore(cols, False, line, action)
        print("Ray masks", cols, "reachable =", size, "one-bit distinction depth =", depth)
    for cols in [(1,), (1, 1, 1)]:
        size, depth = explore(cols, True, line, action)
        assert size == 1344
        print("Combined masks", cols, "reachable =", size, "one-bit distinction depth =", depth)
    assert binary_size((1, 2, 3))*672**3 == 1213857792
    print("Three types, two independent parities: formula gives 1213857792 combined states")


if __name__ == "__main__":
    main()
