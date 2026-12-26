"""Reconstruct all normalized cyclic projection energies using integer sums.

Run with python3 -IB -S decoder.py. No external files or packages are needed.
The encoder stores a fixed subset of the input array, in row-major order.

For a nonzero lift L, write d = p^(k-1) <= L < p*d and T = L mod d.
The change in slope from T to L is divisible by p^(r+k). A lag class
(b, j mod d) lists every lift of a lag residue modulo p^(r+k) once.
In the sum of its energies, the correlation terms sum pixel products
for pairs separated by that residue modulo p^(r+k). These sums
are identical at L and T. Only the q/d copies of twice the sum
of squared bins change, independently of the class. Thus the change of
the reference sum repairs any class with one missing score. The earlier
row T is already complete, even if it too required reconstruction.

At level k, (p-1)*p^(k-1) rows each drop m*p^(k-1)-1 scores, where
m=(p-1)//2. Subtracting those drops from m*q*q per base gives the target
by summation by parts. This only establishes sufficiency for this subset.
Minimality uses the separate rank result.
"""


def stride(p, lift):
    """Return zero for the first row, otherwise the largest p power <= lift."""
    d = 0
    while lift:
        d = 1 if not d else p*d
        lift //= p
    return d


def encode(p, s, rows):
    q = p**(s-1)
    packet = []
    for lift, row in enumerate(rows):
        d = stride(p, lift)
        for i, score in enumerate(row):
            # Column i = (b-1)*q + j. Keep the entire reference class.
            if i == 0 or i % q >= d:
                packet.append(score)
    return packet


def decode(p, s, packet, *, wrong_parent=False):
    """Inputs are p, s and one packet. No slopes, source pixels or scores."""
    q = p**(s-1)
    width = ((p-1)//2)*q
    source = iter(packet)
    rows = []
    for lift in range(q):
        d = stride(p, lift)
        row = [0]*width
        for i in range(width):
            if i == 0 or i % q >= d:
                row[i] = next(source)
        if d:
            parent = rows[0 if wrong_parent else lift % d]
            delta = sum(row[:q:d]) - sum(parent[:q:d])
            for start in range(0, width, q):
                for i in range(start, start+d):
                    if i != 0:
                        end = start+q
                        row[i] = sum(parent[i:end:d]) + delta - sum(row[i+d:end:d])
        rows.append(row)
    assert next(source, None) is None
    return rows


def image(n, unit, binary):
    """Deterministic sparse pixels including a boundary and two sloping pairs."""
    points = [(0, 0), (unit, 1), (1, unit), (n-1, 0), (0, n-1)]
    points += [((19*i*i+7*i+11) % n, (23*i**3+3*i+7) % n)
               for i in range(19)]
    unique = dict.fromkeys(points)
    return [(x, y, 1 if binary else 1+(17*i+9*i*i) % 251)
            for i, (x, y) in enumerate(unique)]


def energies(n, pixels, a, b, shifts, verify):
    bins = [0]*n
    for x, y, weight in pixels:
        bins[(a*x+b*y) % n] += weight
    active = [(i, v) for i, v in enumerate(bins) if v]
    square = sum(v*v for _, v in active)
    scores = [2*(square - sum(v*bins[(i+h) % n] for i, v in active))
              for h in shifts]
    if verify:
        direct = [sum((bins[(i+h) % n]-v)**2 for i, v in enumerate(bins))
                  for h in shifts]
        assert scores == direct
    return scores


def target(p, r, s):
    """Independently evaluate the dimension formula for odd prime p."""
    h = 1
    result = (p+1)*p**(r+s-1)
    for k in range(1, s+1):
        prev, h = h, (p-1)*p**(k-1)//2
        result += (p+1)*p**(r+k-1)*(h-prev)
    return result


def exercise(p, r, s, binary):
    n = p**(r+s)
    unit = p**r
    q = p**(s-1)
    shifts = [unit*(b+p*j) for b in range(1, (p+1)//2) for j in range(q)]
    pixels = image(n, unit, binary)
    bases = [(False, a) for a in range(p*unit)]
    bases += [(True, p*a) for a in range(unit)]
    emitted = 0
    total = 0
    for swap, base in bases:
        original = []
        for lift in range(q):
            slope = base + p*unit*lift
            a, b = (slope, 1) if swap else (1, slope)
            original.append(energies(n, pixels, a, b, shifts, verify=(base == 0 and lift == 0)))
        packet = encode(p, s, original)
        assert len(packet)*len(bases) == target(p, r, s)
        assert decode(p, s, packet) == original
        total += sum(map(len, original))
        emitted += len(packet)
    assert total == (p+1)*unit*q*len(shifts)
    assert emitted == target(p, r, s)
    return total, emitted


def negative():
    """A fixed zero parent fails when a third digit must be resolved."""
    pixels = [(0, 0, 1), (3, 1, 1)]
    shifts = [3*(1+3*j) for j in range(9)]
    scores = [energies(81, pixels, 1, 9*lift, shifts, True) for lift in range(9)]
    packet = encode(3, 3, scores)
    assert decode(3, 3, packet) == scores
    error = decode(3, 3, packet, wrong_parent=True)
    assert error[4][1] != scores[4][1]
    print("Wrong parent at N=81, lift=4, shift=12, two binary pixels:",
          "expected", scores[4][1], "got", error[4][1])


def main():
    if not __debug__:
        raise SystemExit("Please enable Python assertions.")
    print("Full scores, stored scores and reconstructed scores per image.")
    print("Each case checks both charts on binary and weighted images.")
    cases = [(3, 0, 1), (5, 2, 1), (3, 0, 2), (7, 1, 2),
             (3, 1, 3), (5, 0, 3), (5, 1, 3), (3, 1, 4), (5, 0, 4), (3, 0, 5)]
    for p, r, s in cases:
        total, kept = exercise(p, r, s, True)
        assert exercise(p, r, s, False) == (total, kept)
        print(f"p={p} r={r} s={s} N={p**(r+s)} full={total} stored={kept} restored={total-kept}")
    negative()
    print("PASS")


if __name__ == "__main__":
    main()
