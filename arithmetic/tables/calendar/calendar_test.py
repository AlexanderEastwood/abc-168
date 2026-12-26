"""Replay the USGS timestamp and finite-state checks, Python 3.9+ with no dependencies."""
import calendar
import datetime as dt
import hashlib
import itertools
import math
from pathlib import Path
import sys

DIGEST = 'f636964a8b9d5b1b36ce70cb2846232827d31f90c9d4ef5f7725265f95873232'
DATA = Path(__file__).with_name("usgs-time.txt")


def build(m):
    return tuple(tuple((10*r + d) % m for d in range(10)) for r in range(m))


def decode(a, b, m):
    # a is the residue mod 16. b is mod 25 or 100.
    if m == 25:
        return b + 25*((9*(a-b)) % 16)
    if m == 100:
        assert (a-b) % 4 == 0
        return b + 100*(((a-b) % 16)//4)
    raise ValueError(m)


def test_tables():
    # All positive divisors dividing 400, including the trivial one.
    divs = [p for p in range(1, 401) if 400 % p == 0]
    for base, expected in ((1, (41, 16, 25)), (4, (116, 16, 100))):
        opts = []
        for a, b in itertools.combinations_with_replacement(divs, 2):
            pairs = {(r % a, r % b) for r in range(400)}
            assert len(pairs) == math.lcm(a, b)
            if len(pairs) == 400 and a % base == 0 and b % base == 0:
                opts.append((a+b, a, b))
        assert min(opts) == expected
        assert sum(o[0] == expected[0] for o in opts) == 1
        print("PASS unique unordered minimum in divisor class, shared modulus %d: %d + %d = %d rows"
              % (base, expected[1], expected[2], expected[0]))
    tables = {m: build(m) for m in [400, 16, 25, 100]}
    for m, t in tables.items():
        period = m//math.gcd(m, 10)
        assert len(set(t)) == period
        assert all(t[r] == t[r % period] for r in range(m))
    for r in range(400):
        for m in (25, 100):
            assert decode(r % 16, r % m, m) == r
            for d in range(10):
                a, b = tables[16][r % 16][d], tables[m][r % m][d]
                assert decode(a, b, m) == tables[400][r][d]
    print("PASS 4,000 digit transitions for each split, for every initial year residue")
    for mods in ((400,), (16, 25), (16, 100)):
        full = sum(m * 10 * (1 if m <= 256 else 2) for m in mods)
        folded = sum(len(set(tables[m])) * 10 * (1 if m <= 256 else 2) for m in mods)
        print("moduli", mods, "dense bytes", full, "distinct-row bytes", folded)
    return tables


def read_year(year, tables):
    state = {}
    for m, t in tables.items():
        r = 0
        for letter in year:
            r = t[r][ord(letter)-48]
        state[m] = r
    y = int(year)
    assert decode(state[16], state[25], 25) == decode(state[16], state[100], 100) == state[400] == y%400
    return state[400]


def year_parts(r):
    leap = r % 4 == 0 and (r % 100 != 0 or r == 0)
    # Gregorian January 1 of year 1 was Monday in the proleptic convention.
    prior = (r-1) % 400
    jan1 = (prior + prior//4 - prior//100) % 7
    return leap, jan1, (31, 28+int(leap), 31, 30, 31, 30, 31, 31, 30, 31, 30, 31)


def date_fields(r, m, d):
    leap, jan1, days = year_parts(r)
    if 1 <= m <= 12 and 1 <= d <= days[m-1]:
        ordinal = d + sum(days[:m-1])
        return int(leap), ordinal, (jan1+ordinal-1) % 7
    return None


def test_calendar(tables):
    # Match Python datetime's year domain. The digit state by itself also admits 0000.
    valid = invalid = 0
    for y in range(10000):
        r = read_year('%04d' % y, tables)
        if y == 0:
            continue
        assert year_parts(r)[0] == calendar.isleap(y)
        for m in range(1, 13):
            for d in range(1, 32):
                result = date_fields(r, m, d)
                try:
                    date = dt.date(y, m, d)
                except ValueError:
                    assert result is None
                    invalid += 1
                else:
                    assert result == (calendar.isleap(y), date.toordinal()-dt.date(y, 1, 1).toordinal()+1, date.weekday())
                    valid += 1
    print("PASS all 10,000 year strings including 0000 for residue only")
    print("PASS Python Gregorian oracle years 0001-9999:", valid, "valid dates,", invalid, "invalid day candidates")


def test_data(tables, destination):
    raw = DATA.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == DIGEST
    records = raw.decode('ascii').splitlines()
    results = []
    years = set()
    leap_days = []
    for record in records:
        date = dt.datetime.fromisoformat(record[:-1]+'+00:00').date()
        assert 1900 <= date.year <= 2024
        years.add(date.year)
        if (date.month, date.day) == (2, 29):
            leap_days.append(date.isoformat())
        r = read_year(record[:4], tables)
        fields = date_fields(r, int(record[5:7]), int(record[8:10]))
        oracle = int(calendar.isleap(date.year)), date.timetuple().tm_yday, date.weekday()
        assert fields == oracle
        results.append('%s %d %d %d\n' % (record, *oracle))
    assert len(records) == 1591 and len(years) == 125 and len(leap_days) == 2
    print("PASS", len(records), "USGS timestamps,", len(years), "years, leap days", *leap_days)
    if destination:
        with Path(destination).open('x', encoding='ascii') as f:
            f.writelines(results)


if __name__ == '__main__':
    if not __debug__ or len(sys.argv) > 2:
        raise SystemExit("Run python3 -IB -S calendar_test.py [new-oracle-filename] with assertions enabled.")
    tables = test_tables()
    test_calendar(tables)
    test_data(tables, sys.argv[1] if len(sys.argv)==2 else None)
