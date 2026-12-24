# Two launch points that rule out the straight-ray ambiguity

In the [untimed free-fall experiment](selftime.md), a wave made entirely of sines relative to the launch point gives only a straight ray. Every other nonzero profile can reveal its own clock. Can we choose where to drop two observers, before seeing the wave, so that at least one will succeed?

**Yes.** Put them about **10.36% of the way around the angular circle apart** in $Y$. For every nonzero wave, one of the two records then has a cosine component at the very first occupied power of at least 60% of that mode's amplitude. The same guarantee applies separately to each later mode, though the better observer can vary. This is the sharp uniform choice. Every rational fraction of a turn fails for some mode.

## 1. The criterion

Use the [fixed square and frequency labels](ladder.md). The $Y$ period is $`\sqrt2\pi`$. Let $`\Delta`$ be the separation as a fraction of that period. Launch both observers normally in the same normalization. A mode of frequency label $`m_n`$ and amplitude $A>0$ has cosine coefficients relative to the two launch points of the form
```math
 A\cos\theta,\qquad A\cos(\theta+2\pi m_n\Delta).
```
For this mode maximize the guaranteed larger absolute coefficient divided by $A$, allowing the phase $`\theta`$ to be adversarial. Cosine zeros in the phase coordinate are separated by $`\pi`$. The shortest distance between the two phases on that circle is $`\pi\|2m_n\Delta\|`$, where $`\|x\|`$ denotes distance to the nearest integer. At least one phase is half that distance or more from a cosine zero, and centering the shorter arc at a zero achieves equality. Hence the worst-case fraction over every mode is
```math
 G(\Delta)=\sin\!\left(\frac\pi2\inf_{n\ge1}\|2m_n\Delta\|\right).
```
A profile with just one mode is enough to test this criterion. It guarantees a component of the underlying wave. It gives no uniform lower bound on the early-time detector signal, which can be very small for a high power.

## 2. Exact optimization

Put $`h_n=m_n/2`$, so $`h_0=0,\ h_1=1,\ h_{n+1}=6h_n-h_{n-1}`$, and set $`x=4\Delta`$. With $`\lambda=3+2\sqrt2`$ we claim
```math
 \max_x\inf_{n\ge1}\|h_n x\|=\sqrt2-1,
 \qquad x\equiv\pm(\sqrt2-1)\pmod1
```
where the congruences list every maximizer.

In fact, if $`\inf_{n\ge1}\|h_n x\|>3/8`$, write $`h_n x`$ as a half-integer plus $`e_n`$ with $`|e_n|<1/8`$. For $`n\ge2`$, the number
```math
 e_{n+1}-6e_n+e_{n-1}
```
is an integer of absolute value strictly below one. It vanishes. Boundedness now forces $`e_n=e_1\lambda^{1-n}`$, since the roots of the recurrence are $`\lambda`$ and $`\lambda^{-1}`$. As $`h_2=6h_1`$, the quantity $`e_2-6e_1=-\lambda e_1`$ is a half-integer. Its absolute value is below $`\lambda/8<1`$. Therefore $`|e_1|=1/(2\lambda)`$, giving exactly the claimed residues for $x$. Conversely for either choice $`x=1/2\pm1/(2\lambda)`$ one has
```math
 h_n x\equiv 1/2\pm1/(2\lambda^n)\pmod1.
```
Check the initial values at zero and one and use the recurrence. The smallest distance to an integer occurs at $n=1$. This proves the optimum, and also a gap. Every other design has infimum at most $3/8$.

Thus the maximal guarantee is $`\sin(\pi(\sqrt2-1)/2)`$. The smallest positive optimal separation is $`(\sqrt2-1)/4`$ turns. The exceptional untimed ambiguity is ruled out even if only the first occupied power is considered.

## 3. Why a seventh of a turn is optimal for two modes

For just the first $N$ modes the exact distance optimum is
```math
 \max_x\min_{1\le i\le N}\|h_i x\|=\frac12-r_N,\qquad
 r_N=\frac{h_{N-1}}{2(h_N+1)}.
```
At $N=2$ this is $3/7$, and $x=4/7$ gives the physical separation $`\Delta=1/7`$. At $N=3$ the distance becomes $5/12$, and a separation of $1/7$ fails completely on that third mode because $`m_3=70`$. The two-mode criterion matters.

For $N=1$ take $x=1/2$. Otherwise the infinite optimum is above $3/8$, so we need only consider the same small residuals as in section 2. The recurrence holds through the last available index. Define $`e_0=6e_1-e_2`$. It is a half-integer of absolute value less than $7/8$, hence $`\pm1/2`$. Since $`e_N=h_Ne_1-h_{N-1}e_0`$, the largest absolute residual among the observed indices is at least $`r_N`$.

Conversely put $`e_0=1/2`$, $`e_N=-r_N`$, and set
```math
 e_i=(h_{N-i}e_0+h_i e_N)/h_N.
```
Then $`e_1=r_N`$. Between indices one and $N$ the largest absolute value occurs at an endpoint, since $`6e_i=e_{i-1}+e_{i+1}`$ excludes any positive interior maximum of the absolute values. These give the required residues by the recurrence with $`x=1/2+r_N`$. This proves the claim.

## 4. Limits of a physical placement

If $`\Delta`$ is rational, let $b$ be the reduced denominator of $`4\Delta`$. The pair $`(h_{n-1},h_n)`$ moves by an invertible matrix modulo $b$, so it returns to its initial position. Some positive $`h_n`$ is divisible by $b$. Then a pure sine at that mode relative to the first launch point is a pure sine at both. The same reasoning with a common denominator defeats any finite collection of launches whose pairwise separations are rational fractions of a turn.

An uncertainty interval about the ideal separation therefore admits complete failure for a sufficiently high mode. For a finite cutoff $`n\le N`$ and placement error at most $`\sigma`$ turns, the guaranteed argument inside the sine is at least
```math
 \frac{\pi}{2}\max(0,\sqrt2-1-2m_N\sigma)
```
by the distance inequality. The guarantee is conditional on geometry, placement and the exact inverse experiment. There is no inference that a real detector possesses unlimited precision.

Run `python3 -I -B metric/check_pair.py` for [checks](check_pair.py) and [results](pair_results.txt).
