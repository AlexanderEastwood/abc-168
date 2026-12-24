# A surface energy that can pick 168 or 60

**Conditional calculation.** A local energy on an added internal surface selects the 168-state record throughout an open range of couplings. The same energy selects 60 when the surface retains the integral branches’ parity condition. Both descriptions give exactly the same finite odd branch dynamics for each candidate. This ambiguity rules out reading the first result as a law of nature.

## The physical assumptions

Use the lifts $A(u,v)=(u,2u+v)$, $B(u,v)=(v,u+2v)$, $C(u,v)=(v,2v-u)$. Record the line $[u:v]$ modulo odd $m$ and the triple $F=(uv,(v^2-u^2)/2,(v^2+u^2)/2)$ modulo $d$ dividing $m$. The triple determines the line modulo $d$ because it gives $u^2,uv,v^2$. Thus a pair of arbitrary odd moduli can first be put in this form by taking their least common multiple for the direction. Write $S(n)$ for the unit squares modulo $n$. Require partial scale information, i.e.

```math
1<|S(d)|<|S(m)|.
```

This excludes observing just a direction and keeping all the scale information. It is a modeling assumption.

Let $H$ stabilize the label of $(1,0)$ under $`SL_2(\mathbb Z)`$. Take the compact Riemann surface obtained from the quotient of the upper half-plane by $H$, filling in all cusps. The conformal class comes from this construction. The physical metric varies smoothly on the **closed** surface. In particular the complete metric with punctures is discarded.

Use dimensionless units, write $K$ for Gaussian curvature and $`d\mu=dA/(4\pi)`$. Postulate a nonnegative conserved density $`\rho`$ of total amount $`\int\rho\,d\mu=1`$. Compare the minima of the static energy

```math
E=\int [\tau+(K+1)^2+\rho^2]d\mu,\qquad \tau>0.
```

The three terms charge for area, departures from preferred negative curvature, and concentration of material. This is a proposed toy model. Its surface, density, normalization, coefficients and comparison across topologies are independent inputs. No particle symmetry or representation size enters the functional.

For genus $g$ put $h=g-1$ and $`V=\int d\mu`$. Gauss–Bonnet gives $`\int K\,d\mu=-h`$. Cauchy–Schwarz bounds the energy below by $`(1+\tau)V+(h^2+1)/V-2h`$. Uniformization, a metric rescaling and constant density realize equality for every $V>0$. Minimizing over $V$ gives

```math
E_{\min}(h)=2\sqrt{(1+\tau)(1+h^2)}-2h.
```

For $`1/4<\tau<(1+\sqrt{5})/2`$ this is increasing for $`h\ge2`$ and $`E_{\min}(2)\lt E_{\min}(0)\lt E_{\min}(-1)`$. The classification below gives only $h=-1,0,2$ or $`h\ge4`$ in the stipulated family. The unique minimizing record is therefore $(7,49)$. At $`\tau=1`$ the gap to the runner-up is $`2\sqrt2-2\sqrt{10}+4\approx0.504`$ in model units.

## Why these are the possible genera

For the first column $(a,c)$, the stabilizer conditions are $c=0$ modulo $m$ and $a^2=1$ modulo $d$. The finite action is transitive because even shears generate all elementary shears at odd moduli. The index $N$ equals the number of labels. The group contains $-I$ and has no elliptic elements in the projective action. Indeed some prime power $`p^s\mid d`$ is at least 5 and the trace must be $`\pm2`$ modulo that power, excluding traces $`0,\pm1`$.

If $b$ counts the cusps, the compact genus and index are

```math
g=1+N/12-b/2,\qquad N=|S(d)|\prod_{p^r\parallel m}p^{r-1}(p+1).
```

For example the genus follows from Gauss–Bonnet on the punctured quotient of area $`N\pi/3`$. Each cusp of the direction-only subgroup $`\Gamma_0(m)`$ splits into at most $`|S(d)|`$ cusps. The [standard cusp count, §2](https://arxiv.org/pdf/math/0006096#page=2) therefore gives $`b/N\le\prod R(p,r)`$ where the ratios for exponents $r=1,2,3,4$ are respectively

```math
(R(p,1),R(p,2),R(p,3),R(p,4))=\left(\frac{2}{p+1},\frac{1}{p},\frac{2}{p(p+1)},\frac{1}{p^2}\right).
```

Increasing the exponent by two divides the ratio by $p$. Equivalently, count the cycles of $T(u,v)=(u+v,v)$ directly. If $i$ is the valuation of $v$ capped at $r$, the local cycle length is $`p^{\max(0,r-2i,s-i)}`$ for $`s=v_p(d)`$. These are the conditions for preserving the line and the vector up to sign locally. The negative sign cannot shorten a cycle since this shear has odd order. The local widths at distinct primes are coprime.

- For a single $`p\ge7`$, partial scale requires $`r\ge2`$. Then $`N\ge168`$ and $`b/N\le1/7`$ give $`g\ge3`$, with equality only at $(7,49)$. Any other case has $`N\ge660`$ and $`g\ge 1+N/84>4`$.
- For $p=5$ the case $(5,25)$ has $N=60,b=12,g=0$. Higher levels give $`N\ge300,b/N\le1/15,g\ge16`$.
- For $p=3$ the case $(9,27)$ has $N=108,b=18,g=1$. Higher levels give $`N\ge324,b/N\le1/9,g\ge10`$.
- For two distinct primes at least 5, $`N\ge96`$ and $`b/N\le1/12`$, so $`g\ge5`$. With only 3 and $`p\ge7`$, the same bounds hold when $`9\mid m`$. If 3 occurs once, it has no scale and the other factor must itself be mixed, giving $`N\ge672,b/N\le1/14`$.
- With just 3 and 5, the level 15 has only two scales so is excluded. If $`9\mid m`$, then $`N\ge144,b/N\le1/9`$. Otherwise $`25\mid m`$ and $`N\ge240,b/N\le1/10`$. Both imply $`g\ge5`$.

## The parity test

The determinant-one part of the integral group generated by the three lifts is the [theta subgroup](https://link.springer.com/article/10.1007/s00365-022-09599-w), the matrices reducing to the identity or swap mod 2. Each lift respects this condition. The products $A^{-1}B$ and $B^{-1}C$ give a swap and a sign flip, so the group contains the signed swap and upper shear of step two, which generate that subgroup projectively.

Use the actual determinant-one branch group as ambient group instead. The stabilizer becomes $`H\cap\Gamma_\theta`$. Its index in the full modular group is $3N$. The extra mod-2 line has two cycles under $T$, one of length one and one of length two. Every old cycle has odd length and thus splits into two cycles on the product by the Chinese remainder theorem. Consequently

```math
g_\theta=1+N/4-b=2g-1+N/12.
```

The smallest possible $`g_\theta`$ is 4 at $(5,25)$. All the other mixed records have larger genus by the bounds above. The same functional over the same coupling interval therefore selects **60** in this construction. Here the extra parity condition changes the ambient covering geometry while leaving all the finite branch readings unchanged.

| Triple, direction | Labels | $g$ | $`g_\theta`$ | Energy at $`\tau=1`$ | Parity energy |
|---|---:|---:|---:|---:|---:|
| 5, 25 | 60 | 0 | 4 | 6.000 | 2.944 |
| 9, 27 | 108 | 1 | 10 | 2.828 | 7.612 |
| 7, 49 | 168 | 3 | 19 | 2.325 | 14.990 |
| 5, 35 | 96 | 5 | 17 | 3.662 | 13.343 |
| 13, 13 (full control) | 84 | 2 | 10 | 2.000 | 7.612 |

Allowing full triples modulo 13 produces a lower energy than 168 at equal coefficients. Also, the term $`2\int K\,d\mu`$ is purely topological. Replacing $(K+1)^2$ by $K^2+1$ removes that constant while preserving all fixed-topology local equations. Now the minimum is $`2\sqrt{(1+\tau)(1+h^2)}`$. The unique torus at $(9,27)$ wins with **108** readings. The functional alone supplies no process for transitions between topologies. Its value depends only on genus after minimization. It cannot distinguish different markings, coverings or branch permutations on the same unmarked surface.

## Relation to previous work

- [Zywina, Example 1.5](https://pi.math.cornell.edu/~zywina/papers/AtkinLehner/AtkinLehner.pdf#page=5) treats the intersection of level 49 and level 7 conditions. Conjugating $H$ by $`\mathrm{diag}(7,1)`$ gives $`\pm\Gamma(7)`$ at this pair, hence the compact surface is the Klein quartic. Its 168 orientation-preserving automorphisms and the 168 finite readings describe different actions.
- [Fortier Bourque and Petri](https://dms.umontreal.ca/~fortierboum/papers/multiplicity.pdf) prove maximal multiplicity eight for the first positive Laplace eigenvalue at the Klein quartic among closed hyperbolic genus-three surfaces. This result already fixes genus and concerns a continuum spectrum.
- [Kaloper et al.](https://arxiv.org/abs/hep-ph/0002001) investigate compact hyperbolic extra dimensions in a physical model. [Arithmetic tensor geometry](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/README.md) and [Huang’s finite observation model](https://huang-wanhong.com/2026/12/14/arithmetic-tensor-fields-and-quantum-spacetime-physical-realizability-and-reconstruction-under-refinement/) provide context for arithmetic information costs. The choices of surface and energy here are separate hypotheses.

Run `python3 surface_check.py` for direct permutation counts on the displayed examples and an independent formula check of all 841 mixed odd modulus descriptions up to level 1001. The bounds above extend beyond this finite check. This argument was devised with the candidate already known and carries no priority or experimental claim.
