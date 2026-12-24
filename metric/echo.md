# A gravitational reading of relative signs on a light cone

Imagine sending in several separated spherical pulses. Flip some of them upside down. On an outgoing cone their intensities, enclosed masses and intrinsic geometry are exactly unchanged. **One observer beyond all the pulses can nevertheless read all their relative signs from a single directional curvature measurement**, for a specified family of preparations. The resolution needed gets exponentially finer.

The field value vanishes at the observer on the cone. Its transverse derivative generally does not. The signal comes from the wave scattered by its own gravitational field. This is a local characteristic initial value experiment, distinct from the [spacelike interior construction](interior.md). The common data here include the mass and geometry along the cone, not the full spacetime curvature there.

## 1. What physics enters

In the [coupled model](beam.md#1-the-coupled-model) restrict the setting to a fixed unit-speed diagonal target geodesic with signed distance $`\phi`$. Then $`F_{\mu\nu}=0`$ by rank one, the setting equation reduces to the scalar wave equation and

```math
\mathrm{Ric}=\alpha\,d\phi\otimes d\phi,\qquad \Box_g\phi=0,\qquad \alpha=\kappa\sigma>0 .
```

All the following also holds for an ordinary real massless scalar with this coupling. The result is independent of the 168-state count. It assumes Einstein dynamics, spherical symmetry and exact classical readout. The relative signs belong to a real field. They are not arbitrary quantum phases.

Use double null coordinates $`g=-P\,dU\,dV+R^2d\omega^2`$, so $`g_{UV}=-P/2`$, with $R$ the area radius. The equations and local characteristic setup are those of [Luk, Oh and Yang, pp. 1–2](https://arxiv.org/pdf/1605.03893#page=2) and [Luk and Oh, equations 2.5–2.8](https://arxiv.org/pdf/1402.2984#page=6), with their scalar equal to $`\sqrt{\alpha/2}\,\phi`$. For related third-order scattering at late times see [Bizoń, Chmaj and Rostworowski](https://arxiv.org/abs/0812.4333). Here the calculation is on one finite cone and uses no late-time approximation. We make no priority claim.

## 2. Exact transfer on one cone

Take the outgoing cone $U=0$ from a regular center. Set $R=V/2=r$ there and normalize $`R_U=-1/2`$ at the vertex. Write a prime for differentiation along the cone in $r$. Prescribe $`\phi=\epsilon p(r)`$ there with $`\epsilon>0`$ and $p$ smooth and supported away from the vertex in a bounded interval. Write

```math
A=-2R_U,\qquad D=1-\frac{2m}{r}=-4R_U R_V/P=A/P,\qquad S=-\partial_U(R\phi)
```

with $m$ the Hawking mass. The radial Einstein and wave equations give

```math
m'=\frac{\alpha}{4}r^2 D\,\phi'^2,\qquad
R_{UV}=-\frac{Pm}{2r^2},\qquad
(R\phi)_{UV}=R_{UV}\phi .
```

Consequently $A'=2Pm/r^2$ and $`S'=Pm\phi/r^2`$. Differentiating $D=A/P$ gives $`P'/P=\alpha r\phi'^2/2`$. With $`\lambda=\alpha\epsilon^2/2`$ and $`H(r)=\int_0^r s p'(s)^2ds`$ this integrates exactly to

```math
P=e^{\lambda H},\qquad A=\frac1r\int_0^r P(s)ds,\qquad
P(r)m(r)=\tfrac12\int_0^r sP'(s)ds,\qquad
S(r)=\epsilon\int_0^r \frac{P(s)m(s)}{s^2}p(s)ds .
```

The center is empty and $P(0)=A(0)=1$. Thus $D>0$ on this cone for every finite amplitude. This says nothing about later trapped surfaces. The smooth characteristic problem supplies a local development, which suffices here. In the larger setting system one can dilate all radii together to reduce orthonormal derivatives for each finite experiment. This preserves the dimensionless cone factors.

Beyond the support, $`\phi_V=0`$ and $`\phi_U=-S/r`$. The future radial unit observer instantaneously at fixed area radius has $`T=(\partial_U+A\partial_V)/\sqrt{PA}`$. The measured quantity is

```math
\boxed{\quad\mathrm{Ric}(T,T)=\frac{\alpha S^2}{r^2 P A}.\quad}
```

This is a directional Ricci component measurable in principle from the trace of tidal acceleration in that observer's frame. The Ricci **scalar** is zero there. This is matter radiation in spherical symmetry. No propagating tensor mode is needed. For one nonzero nonnegative bump, $S>0$ outside, with a strictly positive cubic leading term in $`\epsilon`$. The curvature signal begins at sixth order. A flat scalar wave on the same cone would have $S'=0$.

## 3. A single reading with a decoder

The observer knows the shapes, coupling, amplitude and measurement radius. Only the signs are unknown.

Take a smooth nonnegative nonzero bump $`p_*`$ supported in $[a,b]$, $`0\lt a\lt b`$. Choose $q>b/a$ and prepare

```math
p(r)=\sum_{i=0}^{N-1}\delta_i p_*(r/q^i),\qquad \delta_i\in\{-1,1\}.
```

The pulses have disjoint supports. All the cone factors $P,A,D,m$ are independent of the signs because $p'^2$ is. So is the outgoing intensity $`\phi_V^2`$. Each bump multiplies $P$ by the same factor

```math
t=\exp\left(\lambda\int_a^b s p_*'(s)^2ds\right).
```

Choose $t=2$. The same decoder works whenever $`t\ge2`$. For the single positive bump at scale one write $`M_*(r)=P_*(r)m_*(r)`$, and set

```math
C_0=\int_a^b M_*(s)p_*(s)\frac{ds}{s^2},\qquad
L=M_*(b)\int_a^b p_*(s)\frac{ds}{s^2}.
```

Both are positive. The increment of $Pm$ in pulse $k$ scales by $q^k t^k$, by the formula for $Pm$. Each earlier increment contributes throughout every later pulse. Substitution gives the exterior value

```math
\frac{S}{\epsilon}=\sum_i\delta_i C_i,\qquad
C_i=t^i C_0+L\sum_{k\lt i}t^k q^{k-i}
=t^i C_0+L\frac{t^i-q^{-i}}{qt-1}.
```

Since $`C_{i+1}=tC_i+Lq^{-i-1}`$, each coefficient exceeds the sum of all preceding ones. The curvature determines $`|S|/\epsilon`$. Adopt the convention that the outermost sign is positive. Starting with this magnitude, record the sign of the residual, subtract that sign times the largest remaining coefficient and repeat inward. Each decision is forced by the strict inequality. Simultaneous reversal of all signs leaves gravity invariant, as required by the scalar symmetry.

**How close to trapping?** The derivative of $`\log P`$ in $`\log r`$ consists of identical nonnegative pulses separated by $`\log q`$. Its integral on any interval of length $`\log q`$ is at most $`\log t`$, by comparison with the periodically extended train. Integrating $P(s)/P(r)$ over the intervals $[r/q^{j+1},r/q^j]$ yields

```math
D(r)\ge(1-1/q)\sum_{j\ge0}q^{-j}t^{-j-1}=\frac{q-1}{qt-1}.
```

**How precise?** For $t=2$, $`g_i=C_i-\sum_{k\lt i}C_k=C_0+L(1-q^{-i})/(q-1)`$. With the last sign positive, the smallest signed sum is $`g_{N-1}`$ and the smallest spacing is $`2C_0`$. Flipping only the innermost sign in that smallest sum attains this spacing. For $`N\ge2`$ the smallest curvature separation is therefore

```math
\frac{4\alpha\epsilon^2 C_0(g_{N-1}+C_0)}{r^2 P A}.
```

At $r=bq^{N-1}$ we have $P=2^N$ and $A/P$ bounded below independently of $N$. Thus the smallest absolute spacing scales as $(4q^2)^{-N}$ and the spacing relative to the maximum reading as $4^{-N}$. The apparatus size also grows. A single real number measured at finite precision has a limited use here.

## 4. Arbitrary disjoint pulse shapes

In fact for **any** fixed list of $`N\ge2`$ ordered disjoint smooth nonzero nonnegative bumps $`p_i`$ away from zero, *any* $N-1$ distinct positive strengths suffice to recover all relative signs. A single strength works outside a finite exceptional set. The guarantee for arbitrary choices of strengths is sharp in the worst case.

The supports are ordered with $`\sup\mathrm{supp} p_i<\inf\mathrm{supp}p_{i+1}`$. Keep the shapes and signs fixed while varying $`\epsilon`$. Put $`p=\sum_i\delta_i p_i`$. The exterior response has the form

```math
\frac{4 S}{\alpha\epsilon^3}=\sum_i\delta_i B_i(\lambda),\qquad
B_i(\lambda)=\int_0^\infty e^{\lambda H(s)}Q_i(s)\,s^2p'(s)^2ds,\qquad
Q_i(s)=\int_s^\infty p_i(r)\frac{dr}{r^2}.
```

This follows by exchanging the two integrations in section 2. We need the following determinant fact.

**Every square minor of the matrix $`B_i(\lambda_j)`$ is positive** for increasing strengths and increasing pulse indices. Expand a minor of size $k$ and symmetrize the $k$ integrals. On $`s_1<\cdots\lt s_k`$ its integrand against the product of the positive measures $s^2p'^2ds$ is

```math
\det[e^{\lambda_j H(s_l)}]_{j,l}\ \det[Q_i(s_l)]_{l,i}
```

with the selected rows and columns. The first determinant is positive for strictly increasing $`H(s_l)`$ and zero for a tie. Indeed a nonzero combination of $k$ exponentials with distinct real exponents has at most $k-1$ distinct zeros, by dividing out the first exponential, differentiating and applying Rolle's theorem inductively. Its evaluation determinant consequently has constant sign on ordered points, positive by coalescing them and using the positive Vandermonde determinant of the exponents.

The second determinant is nonnegative. Integrate its columns over the ordered pulse supports. The resulting step matrix has entries $`\mathbf 1_{s_l\le r_i}`$, so a column is an initial string of ones followed by zeros. Its determinant is either zero or one. For strict positivity choose each $`s_l`$ inside its corresponding selected pulse where its slope is nonzero and some positive part remains. The second matrix is then upper triangular with positive diagonal and the $`H(s_l)`$ increase strictly on such a product of open intervals.

For two sign lists inequivalent under global reversal, let $I$ be the nonempty set of matching signs and $J$ the nonempty set of opposite signs. The difference of the squared normalized responses factors as

```math
4\left(\sum_{i\in I}\delta_i B_i\right)\left(\sum_{i\in J}\delta_i B_i\right).
```

Each factor can vanish at most its number of terms minus one times on the positive axis, since any larger number of zeros would contradict a positive square minor. Thus there are at most $N-2$ collisions for that pair. There are finitely many pairs. This proves both recovery statements.

For a numerical margin, let $d$ be the smallest singular value minimized over all nonempty square submatrices at the $N-1$ strengths. On at most $`|I|-1`$ rows can the first factor inside parentheses have magnitude below $d$, by the singular value bound applied to any $`|I|`$ such rows. Likewise for $J$. At least one row gives a difference of at least $4d^2$ in the **squared normalized** response. This margin can be very small.

**Worst case, even for strengths chosen in advance.** Fix any $N-2$ positive distinct strengths with $`N\ge3`$. On the first $N-1$ annuli choose templates $`f_i`$ and vary the signed heights $`x_i`$ on a sphere $S^{N-2}$ of any positive radius. Evaluate the signed normalized signal for $`\sum_i x_i f_i`$ at the chosen strengths. This map to $`\mathbb R^{N-2}`$ is continuous and odd. By [Borsuk–Ulam, in the form of Taylor's Corollary 1.3](https://mtaylor.web.unc.edu/wp-content/uploads/sites/16915/2021/11/borsuk.pdf#page=1), it has a zero. All heights at this zero are nonzero. Otherwise there are at most $N-2$ active columns, contradicting invertibility on those columns using the active shapes $`|x_i| f_i`$. Append any last bump. It leaves the earlier coefficients unchanged because their integrals end at their respective supports. Flipping only the last sign gives identical squared readings at every prescribed strength. Thus the heights that defeat a given design may depend on the design. For known fixed shapes one can pick a strength avoiding the finite exceptional set.

**Weak signals.** The same determinant proof works for the first $k$ derivative rows of $k$ columns at $`\lambda=0`$, starting with order zero. The exponential determinant is replaced by the Vandermonde determinant of the $`H(s_l)`$. A combination of $k$ columns can therefore vanish to order at most $k-1$ at zero. The difference of two squared normalized responses vanishes to order at most $N-2$. In the actual Ricci measurement these are coefficients of $`\epsilon^6,\epsilon^8,\ldots,\epsilon^{2N+2}`$, with known nonvanishing geometric factor at zero. Applying the same odd-map argument to the first $N-2$ signed derivative rows gives examples that require the last of these coefficients.

Here the order of a zero is the index of the first nonzero derivative. Multiplication by the common factor $1/(PA)$ preserves the order of the first difference because its value at zero is one. For $`N\ge3`$ the last appended bump has $`B_N(0)>0`$, so cancellation of the first $N-2$ rows gives order exactly $N-2$ in the squared normalized difference.

For the converse question of keeping the wave unchanged while assigning it a metric, see the [feedback obstruction](feedback.md).

## 5. Reproduction

For pulses with an internal direction, the [angle experiment](angles.md) shows how a six-pulse ambiguity can survive measurements at every strength.

Run `python3 -I -B metric/check_echo.py`. The [script](check_echo.py) integrates the mass, radius and wave equations independently of the formula for the coefficients. It compares a seven-pulse example with quadrature, decodes all 128 choices, checks the smallest gap, tests the weak-field powers and samples all minors of one four-pulse matrix. It also checks the coefficient identities with rational arithmetic. See the [recorded results](echo_results.txt). Numerical integration supports the examples. The analytic derivations give the general statements.
