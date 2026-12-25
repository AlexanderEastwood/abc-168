# Can the free corrections cancel the cubic obstruction?

This AI-assisted note tests one potential failure of the [single-wave proof](../README.md) with exact rational arithmetic. It has not been peer reviewed.

**Outcome.** No cancellation survived in this truncation. The two residual equations read $`\mu-\lambda^2/4=0`$ and $`\lambda=0`$. They force $`\mu=\lambda=0`$. The Einstein source passes the retained compatibility equations. Both runs are finite tests at one phase. Their scope is limited to the retained modes and time derivatives.

## Reproduce

Run the [standalone script](cubic.py) with Python 3.12 in an isolated environment and compare with [the recorded output](transcript.txt).

```sh
python -m pip install python-flint==0.9.0
python -I -B cubic.py > observed.txt
diff -u transcript.txt observed.txt
```

The script reads no other proof files and computes the rows before comparing them with the expected values.

## Scope

Use the [published hypotheses](../README.md#1-statement-and-conventions) for the normalized symmetric-matrix action with first changed weight two. Write $`J=\mathrm{tr}\,U^2`$, $`D=\det U`$ and $`f-f_E=(\mathrm{tr}\,X)(\lambda D+\mu J^2)`$. Both parameters are real. An independent label for $`\lambda^2`$ is retained during linear elimination. Use phase $`\delta=-1`$, $`p=1+h`$ and the prescribed first curvature variation. The initial value is $`p=1`$. This choice is useful because the [one-time scalar](../sampling.md#2-evaluation-when-the-sine-vanishes) vanishes there for the nonzero mixture with $`\lambda=1`$ and $`\mu=4/21`$.

The calculation imposes only necessary rows of the field equations. First-order harmonics have $`k_x=-1,0,1`$, $`k_y=0`$, and $`-3\le k_z\le3`$. The cubic test retains the $`(0,0,3)`$ sector. Its first run allows second-order longitudinal modes through 3. Its second run adds the free mode at 4 coupled to the negative fundamental. This tests additional corrections without independently proving the unrestricted theorem or the order-seven example.

## Construction

In synchronous gauge write the real spatial coframe as $`aH`$ with $`H=I+L`$ symmetric. Use the matched branch $`N=-I+C`$ with $`C`$ symmetric and traceless, and keep the conformal phase $`\psi=i\varphi`$. The two signs $`\sigma=\pm1`$ give the chiral and conjugate equations with common metric coefficients and opposite phase signs. Allow complex Fourier amplitudes at a fixed frequency and independent connection and curvature variables for the two signs. This relaxes the conjugacy between opposite frequencies. In each sign take spatial connection $`i\sigma a q`$ and temporal connection $`a v`$, with spatial rows for $`q`$. All coefficients can then be handled by rational matrices. At each nonzero frequency the initial trace and three longitudinal components of $`L`$ are set to zero. These consume the four residual synchronous gauge choices. The spatial shift fixes the three longitudinal components and the time shift fixes the transverse trace. There is no such condition at zero frequency.

The script uses the magnetic and electric curvature equations $`F=N\Sigma`$ and the twelve closure equations of $`d_A[(I-f_X/2)F]=0`$ per sign. The latter follow from stationarity by Bianchi. On this branch $`X`$ is proportional to $`N^2`$. The exact Einstein gradient eliminates its own factor from closure, leaving the response $`I+(f_X-(f_E)_X)N/2`$ acting on $`\Sigma`$. The code evaluates the derivative of the polynomial modification directly. It does not use the reduced scalar test, the Schouten formula or the claimed homogeneous solution space.

Retain time degrees 8, 6, 4 in amplitudes one through three, respectively. Match equations to one time order less to allow for differentiation. Free directions supported only in the last two time orders cannot feed the next retained system. Each linear operator is generated from the same curvature and closure routines by using their affine dependence on $`p`$ and their $`p\partial_p`$ terms.

## Elimination

1. The 20 nonzero first-order sectors have no residual freedom in the retained time orders after fixing the wave and gauge. The zero sector leaves six constant symmetric strains and one phase direction. The degree-two fundamental sector eliminates only the phase direction.
2. At degree two the longitudinal modes 2, 3 and 4 each leave four free directions at the orders that can feed the test. No transverse second-order correction can feed the degree-three longitudinal sector once the first-order transverse modes vanish. Second-order modes 0 and 1 would need first-order modes 3 and 2 respectively, which vanish. The possible frequency sums in the chosen band are $`1+1+1`$, $`1+2`$ and $`0+3`$ in the first run. The second run includes $`-1+4`$ as well.
3. All eight columns from the four second-harmonic directions and their products with $`\lambda`$, and all 24 products of six strains with four third-harmonic directions, are treated as independent. The second run adds four free fourth-harmonic directions and their four products with $`\lambda`$. Relaxing these products makes cancellation easier. A signed substitution with both parameters and all free directions checks the assembled source. The cubic matrix has 244 rows including four gauge choices, 205 columns and rank 185. Eliminating it and the 32 or 40 extra columns gives the following rows in order $`(1,\mu,\lambda,\lambda^2)`$.

```math
 \begin{pmatrix}0&1&0&-1/4\\0&0&1&0\end{pmatrix}.
```

## Checks

- The curvature of a test connection satisfies the Bianchi identity in both sectors without imposing stationarity.
- Euler's identity and 36 directional derivative checks using full determinants test the gradient of the modification.
- The Einstein column has index 32 or 40, starting at zero, **before** removing the extra columns. Its coefficient must vanish in every compatibility row with the products set to zero. An Einstein cubic correction is also solved for and substituted back into the retained equations. Its residual must be zero.

This is a compatibility test of the entire retained harmonic. It does not identify the individual scalar projection as the only obstruction. A single implementation can have common errors. This result supplies no claim of priority, empirical selection of gravity or derivation from arithmetic.
