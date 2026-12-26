# Direct check of rank 828 at side 81, lag 3

Run `python3 -IB whole.py` using Python 3.9 or later. Compare standard output with [whole.txt](whole.txt). Timing goes to standard error. No external packages or data are required.

The script forms the integer matrix with row for each primitive $(x,y)$ modulo simultaneous sign and column for **every** displacement $(a,b)$, including zero and nonprimitive displacements. Sign reversal is exact because the entry is 2 when $xa+yb=0$ modulo 81, −1 at ±3, and 0 otherwise. It uses no direction chart, lag families, symmetry blocks or expected rank.

* The lower bound comes from 828 distinct pivots on the entire matrix reduced modulo seven. A nonzero minor modulo seven is nonzero over the reals.
* For the upper bound, row operations on the augmented identity supply 2,088 candidate relations. Each contains the current row with coefficient one and only earlier independent rows besides it. This guarantees independence. The script lifts coefficients into the integers from −3 to 3 and verifies every resulting relation exactly, failing on a bad lift. For efficiency it encodes each original row as the sum of its signed entries times successive powers of 65,536. Every column sum in a lifted relation has absolute value at most $2916\cdot3\cdot2=17496<65536$. A zero packed result therefore proves columnwise vanishing by reduction modulo the radix and induction.
* Three bit planes store residues modulo seven. A tiny exhaustive test checks both arithmetic operations on all field scalars. Python integers have unbounded precision.

The upper and lower bounds agree. There are 972 distinct rows and 144 dependencies beyond simple duplicates. Restricting to parity alone was inconclusive in a pilot, giving only a rank-732 lower bound modulo two. The odd auxiliary prime and integer verification avoid that loss.
