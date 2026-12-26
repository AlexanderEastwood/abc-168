# Gregorian dates from 1,591 USGS earthquake records

**Two independent residue tables cut the dense year-update storage from 8,000 to 1,160 bytes while retaining divisibility by four in both channels. Direct arithmetic used zero transition bytes and ran faster than the split.** The dense 400-state table had the fastest median in the recorded run. On this workload the most useful engineering result is knowing when to skip the tables.

## What was tested

Given the date prefix of a UTC timestamp, derive its leap-year flag, ordinal day within the year and weekday. A 400-year cycle contains 97 leap years and 146,097 days, an exact multiple of seven. The year remainder modulo 400 therefore suffices for these fields. The calendar follows the [US Naval Observatory leap-year rule](https://aa.usno.navy.mil/faq/leap_years) and the four-digit date convention of [RFC 3339, §5.6 and Appendix C](https://www.rfc-editor.org/rfc/rfc3339.html#section-5.6). Dates use the proleptic Gregorian convention even for records from jurisdictions that historically used other calendars.

The application consumes only YYYY-MM-DD. The supplied timestamp format is checked before timing. Time of day, leap seconds, timezone conversion, parsing malformed envelopes and CSV I/O are outside this test. A four-digit year of 0000 has a well-defined residue. The calendar validation domain is 0001–9999, matching Python's date class.

**Real input.** The [USGS query](https://earthquake.usgs.gov/fdsnws/event/1/query.csv?starttime=1900-01-01&endtime=2025-01-01&minmagnitude=7.0&orderby=time-asc) returned 1,591 records with magnitudes at least 7 from 1900 through 2024. The [time column](usgs-time.txt) contains at least one sample in each of those 125 years, including 1944-02-29 and 1972-02-29. This is a test of date handling. It says nothing about earthquake prediction or a deployed USGS system. [USGS catalog documentation](https://earthquake.usgs.gov/fdsnws/event/1/)

**Cross-checks.** [Python](calendar_test.py) verifies each split on every one of the 4,000 residue/digit transitions, all 10,000 year strings, every date candidate with a four-digit positive year, month 1–12 and day 1–31, and the actual timestamps. It checked 3,652,059 valid dates and 67,569 invalid candidates against Python's standard date class. [C++](date_bench.cpp) separately validated all seven implementations on each of the 1,591 actual dates against the Python oracle. [Finite checks](calendar_test.txt) · [CPU run](bench.txt)

## What transfers from the triangle calculation?

Each channel has its own state. Both receive each input digit. They can update independently and retain a shared coarse reading. This application uses classical remainder arithmetic. The specific triangle theorem does not directly imply a bound for calendars.

A residue modulo m updates by r ↦ (10r + digit) mod m. For the overlapping split, let a be the residue modulo 16 and b the residue modulo 100. Both determine the remainder modulo 4. All reachable pairs satisfy a ≡ b mod 4. Recover the year modulo 400 as b + 100 × (((a − b) mod 16) / 4). For example, 1900 gives (12,0), while 2000 gives (0,0). The first year is ordinary and the second is a leap year.

Without the shared-output requirement use a modulo 16 and b modulo 25. Recover the year as b + 25 × ((9 × (a − b)) mod 16). The factor 9 is the inverse of 25 modulo 16.

**Narrow optimality.** [Calendar.lean](Calendar.lean) proves the decimal update rule, joint recovery and both minimum state counts below. Run `sh arithmetic/tables/verify.sh` from the repository root. The date parsing and timings are checked separately. Consider two ordinary residue channels whose moduli divide 400, recovering the year remainder modulo 400 exactly. Their least common multiple must equal 400 = 16 × 25. One modulus must contain the full factor 16 and one must contain 25. If the same modulus supplies both it already costs 400 states. Otherwise, 16 and 25 are the unique cheapest unordered pair. Requiring each channel to recover the remainder modulo 4 increases 25 to at least 100, giving 16 and 100. The Python replay enumerates all unordered divisor pairs. These state counts need not minimize stored table rows when rows can be reused, and the model does not cover arbitrary finite automata.

## Storage and timing

One archived run used an Apple M5 Max, arm64, Apple Clang 21.0.0 and C++17 with -O3. Each trial replayed the 1,591 real date prefixes 1,024 times from memory. There were 14 rounds with rotating implementation order. The measured path included loading digits, updating and combining the residues, computing all three calendar fields, an indirect function call and summing packed results. Minima and maxima are in [the transcript](bench.txt). Small differences in this warm-data microbenchmark are sensitive to hardware and runtime conditions.

| Update method | Transition bytes | Median ns/date |
|---|---:|---:|
| Direct arithmetic | 0 | 3.26 |
| Dense 400 | 8,000 | 3.10 |
| Dense 16 + 100 | 1,160 | 3.56 |
| Dense 16 + 25 | 410 | 3.93 |
| Folded 400 | 800 | 4.31 |
| Folded 16 + 100 | 180 | 5.25 |
| Folded 16 + 25 | 130 | 5.19 |

The dense table uses ten columns per row. The joint table needs 16-bit entries and each split table uses 8-bit entries. The overlapping split saves 85.5% of these dense bytes. With equal-width entries the saving is 71% by row count. The byte figures exclude live state, compiled instructions, input, outputs, and shared month data. The split decoder uses arithmetic and no extra tables.

**A countercheck on the baseline.** Decimal appending makes many rows identical. A modulus m needs only m/gcd(m,10) distinct rows. Reducing the incoming index accordingly makes a single folded table smaller than the overlapping dense pair. Folding both sides gives a 77.5% byte saving for the overlapping pair against the folded joint table. For a general-purpose date reader with multiplication and remainder instructions, the zero-table baseline remains a strong alternative.

## Replay

Run `sh replay.sh` here with Python 3.9+ and a C++17 compiler. Set CXX to choose the compiler. No network access or external packages are needed. The script checks deterministic Python results against the saved output and then runs the C++ verification and benchmark. Timing is measured afresh.

The query result is a snapshot. USGS catalog revisions may affect a fresh download. To compare, save the linked CSV and run `python3 -IB -S extract.py FILE.csv > candidate.txt` followed by `diff -u usgs-time.txt candidate.txt`. The raw CSV SHA-256 was `b2c6e4be8589de68e661afc9d7be2cda455fddb8ae2710147212e6f089510572`. The script archives just the timestamp fields. The replay also verifies the digest of the included text.
