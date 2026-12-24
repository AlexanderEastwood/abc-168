# Ten directions for exact curvature, thirteen for linear accuracy

The [sixteen-direction bound](skyrecord.md) is for a fixed list of launch directions. If the detector can use the first readings to aim the remaining beams, **ten directions are necessary and sufficient with ideal data**. With unknown bounded errors of size $`\eta`$, **thirteen are necessary and sufficient for error at most a constant times $`\eta`$** away from zero curvature. No adaptive rule with twelve directions can even guarantee error $`o(\sqrt\eta)`$ there.

The counts concern the leading area coefficients at one event. One coefficient may take many measurements. The detector can reuse the same field and frame for the entire scan. There is no cost assigned to feedback, numerical computation or beam steering. A time-varying field sampled at different events need not satisfy this model.

## 1. The experiment

A unit spinor $`u=(a,b)\in\mathbb C^2`$ labels a point of the sky. A homogeneous complex polynomial $P(a,b)$ of degree $m$ produces one real number
```math
 I_u(P)=|P(a,b)|^2 .
```
The irrelevant choice of unit representative for the same projective point does not affect this intensity. For vacuum gravity $m=4$ and $`I_u=6\lim_{L\downarrow0}d(L)/L^4`$, with $d$ the log area deficit of an initially parallel infinitesimal beam at affine length $L$. This is the [Weyl spinor formula](nullsky.md#2-the-sky-as-a-spinor). Every complex quartic occurs [in a local Ricci-flat metric](skyrecord.md#5-why-all-the-input-polynomials-are-physically-admissible-locally). No spacetime model is needed for the polynomial statements.

We allow deterministic adaptive choices, even discontinuous ones. Repeating a direction counts as a further query. For every integer $`m\ge1`$ the sharp worst-case query counts are
```math
 \begin{array}{l|c|c}
 \text{Goal} & \text{Degree }m & \text{Vacuum curvature}\\ \hline
 \text{Exact recovery from exact intensities} & 2m+2 & 10\\
 \text{Uniform linear accuracy on a fixed annulus} & 3m+1 &13
 \end{array}
```
Here and throughout, recovery is **up to a common phase**. For coefficient vectors $c,c'$ in the monomial basis, the error is $`\min_{|\alpha|=1}\|c-\alpha c'\|_2`$. The noisy problem allows every input with $`0\lt r\le\|c\|_2\le R`$, for fixed $`r\lt R`$. Each error has absolute value at most $`\eta`$ and can depend on the previous readings. Linear accuracy means a single constant times $`\eta`$ uniformly for sufficiently small $`\eta`$. The exact problem allows all inputs, including zero. The norm itself is never given as an extra datum.

### Two lines of sight

Use $p(z)=P(1,z)$. For a finite direction $z$ the intensity is $`|p(z)|^2/(1+|z|^2)^m`$. Our first $2m+1$ readings use distinct finite real $z$. Write $F$ for this vector of normalized intensities. Later choices come from the second meridian $`z=\zeta t`$ with positive real $t$ and $`\zeta=(5+12i)/13`$. The reflection test works for any unit complex number with $`\zeta^2`$ of order greater than $m$. For other rotations take independence over $`\mathbb Q(\mathrm{Re}\,\zeta,\mathrm{Im}\,\zeta)`$ in section 4. On the real line, interpolation after rescaling recovers $`|p(t)|^2`$ as a polynomial of degree at most $2m$ in $t$.

Each fiber of $F$ contains at most $2^m$ phase classes. For nonzero data assign the nonreal conjugate root pairs of the intensity polynomial to $p$ and its conjugate reflection in every possible multiplicity. A pair of multiplicity $k$ on each side gives $`k+1\le 2^k`$ choices. The sum of these $k$ is at most $m$. Halve each real multiplicity and fix the leading coefficient positive. The all-zero data have just the zero input.

The two full meridians distinguish all phase classes. For candidates $p,q$ with identical intensities, $p/q$ has unit modulus on both lines where defined. The two rational reflection identities imply that $p/q$ is invariant under $`z\mapsto\zeta^2 z`$. A nonconstant rational function of degree at most $m$ cannot take the same value on an orbit of more than $m$ distinct points. The ratio is therefore a constant phase. This uses the [two-line method](skyrecord.md#2-exactly-when-two-sets-of-eight-work) related to [Bodmann and Hammen, Theorem 2.3](https://arxiv.org/pdf/1302.5487#page=3).

## 2. Exact recovery

For two different phase classes in a fiber of $F$, the difference of the unnormalized intensities at $`\zeta t`$ is a nonzero polynomial. Its constant and degree-$`2m`$ terms vanish because the two real-line polynomials agree. It can have at most $2m-2$ positive roots. Thus among **any**
```math
 (2m-2)\binom{2^m}{2}+1
```
distinct positive slopes at least one distinguishes every pair of candidates. Select such a slope using the first readings, then measure it once. This gives the claimed $2m+2$ upper bound. The menu size of 721 for quartics is only a simple sufficient bound. [Nine carefully chosen slopes are optimal](skymenu.md) in this two-stage experiment.

### Why one fewer cannot always finish

Consider the nonzero coefficient vectors modulo common phase, a smooth real manifold of dimension $2m+1$. Each fixed intensity is a smooth function on this manifold. After any fixed transcript the next measurement function is fixed, regardless of the regularity of the rule choosing it. We can choose replies for the first $2m$ rounds keeping a connected closed smooth submanifold of consistent inputs of dimension at least one and without boundary.

For the first reading choose a positive value. It is regular by scaling and excludes the zero input. Retain a connected component. At each later step if the next function is constant there, use that value. Otherwise its image contains an interval by connectedness. Choose a regular value in the interval by [Sard's theorem](https://doi.org/10.1090/S0002-9904-1942-07811-6) and retain a nonempty connected component of the level set. Each step loses at most one dimension. Connected components of closed level sets remain closed, and the first positive reading excludes convergence to the omitted origin.

If at least $m+1$ distinct directions have occurred, the complex evaluations at any $m+1$ of them determine the polynomial by homogeneous interpolation. Fixing their moduli bounds all coefficients, so the retained component is compact. No continuous real function can be injective on such a positive-dimensional manifold without boundary. It contains a circle, by the classification of compact connected one-manifolds in dimension one and by a coordinate chart in higher dimensions. A continuous injection of a circle into the real line is impossible. The last fixed intensity therefore fails to separate two consistent inputs.

Otherwise even after the last measurement there are at most $m+1$ distinct directions. With fewer than $m+1$, a nonzero kernel perturbation preserves all complex values. With exactly $m+1$, choose nonzero complex value at the new direction and vary its argument, holding all previous complex values fixed. Interpolation realizes each alternative. The first nonzero reading prevents a common phase from identifying them. A protocol stopping sooner could always be padded by repetitions. This proves the lower bound.

## 3. Linear accuracy requires extra directions

Allow even a rule depending on the noise bound. Answer zero on the first $m$ queries. There is a nonzero homogeneous polynomial vanishing at every queried point. Take one such $P$ of norm $(r+R)/2$. Answer all subsequent queries by its exact intensities.

At an intensity zero, every first derivative vanishes. With at most $3m$ queries there are at most $2m$ other real derivatives. In coefficient space of real dimension $2m+2$ there is a unit vector $v$ annihilated by all of them and real-orthogonal to $iP$. Along the actual transcript, for positive $`\delta`$,
```math
 I_u(P+\delta v)-I_u(P)=\delta^2 |v(u)|^2 .
```
The evaluation norms are at most one on unit spinors, since the sum of squares of the monomials is bounded by $`(|a|^2+|b|^2)^m`$. Set $`\delta=\sqrt\eta`$. The same transcript is allowed for $`P+\delta v`$, also inside the annulus for small $`\eta`$. Orthogonality makes the Hermitian inner product of $P$ and $`P+\delta v`$ real and positive for small $`\delta`$, so the phase distance is exactly $`\delta`$. The common estimate must err by at least $`\sqrt\eta/2`$ on one of these two inputs.

This is a uniform obstruction. It does not use an assumption that the detector actually chose $m$ different zeros or that its later queries depend continuously on the data.

## 4. A stable two-stage protocol

Choose $2m+1$ positive slopes on the rotated meridian algebraically independent over $`\mathbb Q`$. Almost every list has this property. In degree four we can use the [same nine-entry menu as for exact feedback](skymenu.md#one-explicit-menu). A generic exact menu suffices as a pool of directions for noisy recovery. The proof also gives rational menus for each fixed annulus by a small perturbation after establishing a uniform margin. For quartics we reduce this pool to seven below.

**Step one. A rank calculation.** View $F$ as a smooth function on the phase classes of nonzero polynomials. It has a finite fiber at each value. At one member factor
```math
 P=h g,\qquad h=\gcd(P,\overline P),\qquad \ell=\deg h ,
```
with the bar acting on coefficients. Use homogeneous polynomials, so a root at infinity is included. The common divisor can be taken real since conjugation preserves the multiset of common factors. Then $`g,\bar g`$ are coprime.

The derivative of $F$ annihilates a variation $V$ precisely when
```math
 P\overline V+\overline P V=0 .
```
Indeed the left side has degree $2m$ and vanishes at $2m+1$ real directions. Dividing out $h$ shows $g$ divides $V$. Substitution gives $V=i g q$ with $q$ real homogeneous of degree $`\ell`$. The phase direction corresponds to $q=h$. Thus the kernel on phase classes has real dimension $`\ell`$. This is a local use of the intensity Jacobian, related to the [fixed-frame criterion of Bandeira, Cahill, Mixon and Nelson, Theorem 4](https://arxiv.org/pdf/1302.4618#page=3).

The derivatives of the full second meridian separate this kernel. If a variation also annihilates all those derivatives then $V/P$ is purely imaginary along both lines away from zeros. The reflection argument from section 1, here with a minus sign for each reflection, again forces a constant, necessarily imaginary. This is just the phase direction. It follows that $`\ell`$ suitably chosen second-line directions suffice at this point. At least one $`\ell`$ by $`\ell`$ minor on the kernel is a nonzero polynomial in those slopes after clearing normalization denominators.

**Step two. One selection works for the whole fiber.** Write $`\ell_*`$ for the largest such kernel dimension among the candidates. Let $K$ be the field generated over $`\mathbb Q`$ by the real and imaginary parts of all finite roots of the real-line intensity polynomial. Then
```math
 \mathrm{trdeg}_{\mathbb Q} K\le 2m-\ell_* .
```
To see this, take a candidate with $`\ell=\ell_*`$. Normalize the factors $h,g$ by their leading nonzero coefficients. The real factor uses at most $`\ell_*`$ real parameters and the other at most $`2(m-\ell_*)`$. Every root and its conjugate is algebraic over the field generated by these parameters and $i$. Taking real and imaginary parts gives the bound. All candidates can be normalized using the same leading modulus and with their leading phases fixed. After removal of this common scale their coefficients belong to $K+iK$. In particular all pairwise intensity differences, and derivative minors in a basis constructed by real linear elimination over $K$, have coefficients in $K$ up to irrelevant nonzero factors. The rational real and imaginary parts of $`\zeta`$ are used here.

The $2m+1$ independent slopes therefore contain at least $`\ell_*+1`$ that are algebraically independent over $K$. Indeed adjoining all the slopes increases the transcendence degree by at least that much. Take $`\max(1,\ell_*)`$ of these and pad to $m$ different choices from the menu. The first separates every pair of candidates, since it avoids every nonzero difference polynomial. For each candidate the first $`\ell`$ choices avoid the corresponding nonzero determinant polynomial. Consequently the combined $3m+1$ intensities separate the whole fiber and have injective differential modulo phase at every member.

This is an existence argument about a finite list of subsets. A controller need not test algebraic independence of unknown inputs. In the next step it selects a subset for a neighborhood of readings.

**Step three. Uniform error even when the feedback data are noisy.** Work on the compact annulus modulo phase, denoted by $X$, with phase distance $`\rho`$. At each exact first-stage reading vector $`y\in F(X)`$ the selected full list defines a smooth map $`T_y`$ on nonzero phase classes. There is an open ball $`B(y,\delta_y)`$ and a finite constant $`C_y`$ such that
```math
 \rho(P,Q)\le C_y\|T_y(P)-T_y(Q)\|_\infty
 \quad\text{whenever } P,Q\in X,\ F(P),F(Q)\in B(y,\delta_y).
```
Otherwise take two sequences with first readings tending to $y$ and ratio of output discrepancy to phase distance tending to zero. By compactness pass to limits. Distinct limits in the fiber contradict separation. At equal limits, choose a smooth local phase convention by making one nonzero coefficient positive real. A square nonsingular derivative minor and the inverse function theorem give a locally Lipschitz inverse, also bounding phase distance. This is the other contradiction.

Take a finite subcover of $F(X)$ from the balls $`B(y,\delta_y/3)`$, using the maximum norm. On receiving a noisy first vector choose any center whose ball of **two thirds** the radius contains it. For errors smaller than one third of the least retained radius such a choice always exists. Perform the corresponding $m$ further measurements. Return any member of $X$ fitting every measured intensity to within $`\eta`$, for example a minimum maximum-residual estimate. The true polynomial is feasible. Both the estimate and the truth have first vectors in the full ball and differ in measured predictions by at most $`2\eta`$. Taking twice the largest retained constant proves uniform linear accuracy.

For the rational-menu assertion keep the first meridian fixed. On a bounded coefficient set the perturbation of each second-stage intensity by a slope change of size $`\epsilon`$ is a quadratic form with matrix norm $`O(\epsilon)`$. Its value difference between two inputs is $`O(\epsilon)\rho(P,Q)`$ by aligning the phases. Thus the finitely many inverse inequalities persist with doubled constants after a sufficiently small rational perturbation. This gives no assurance that the radius or constants are convenient experimentally.

### In degree four a pool of seven suffices for the four follow-ups

With nine fixed first-stage measurements, the smallest pool allowing a choice of four more for linear accuracy is **seven**. A pool of six would give at most fifteen fixed evaluations in total. Two inequivalent inputs agreeing on all of them exist by [the fixed-list lower bound](skyrecord.md#why-fifteen-are-insufficient). To see why this prevents linear accuracy even in a narrow annulus, align their phases as convenient and take their half-sum $x$ and half-difference $v$. Every intensity derivative at $x$ kills $v$. If the first nine readings agree then either both inputs vanish or they are linearly independent over $`\mathbb C`$. Thus $`x\pm t v`$ remain inequivalent and agree on all readings for every sufficiently small $t>0$. Rescale both into the annulus.

For sufficiency use seven positive slopes algebraically independent over $`\mathbb Q`$ at the specified rational rotation. All seven together separate each fiber and every tangent kernel by the six-positive-root argument, also valid for the derivative polynomials. We show how to retain at most four per fiber, so step three applies again.

Write $`l=\ell_*`$. All candidates with maximal deficiency $l$ have the **same** monic real factor $h$ up to normalization. Each nonreal pair of multiplicity $k$ in the real intensity polynomial contributes $`\lfloor k/2\rfloor`$ copies of each root to this maximal common factor. Every real root including infinity contributes its entire multiplicity in $P$. The remaining factor $g$ chooses one orientation from each odd pair. Nonmaximal deficiencies are at most $l-2$.

* If $`l\ge2`$, choose $l-1$ slopes independent over $K$, possible by the same count as in step two. They distinguish the fiber, complete the nonmaximal kernels and leave just one dimension on each maximal kernel. For the last assertion, take a nonzero minor of size $l-1$ as before. On the maximal kernels the remaining direction in real $q$ coordinates modulo $h$ is common to all candidates. Indeed each derivative is proportional to $`|g|^2\mathrm{Re}(i\bar h q)`$ at that slope, and $g$ cannot vanish at the independent choices. For a representative of this remaining direction, the second factor has at most $2l-2$ positive zeros by the same degree and reflection argument. Among all maximal candidates the zeros of $g$ exclude at most $4-l$ additional slopes, since the second meridian with $t>0$ meets at most one member of each conjugate pair. At most six slopes in total are excluded, so one further slope completes all ranks.
* If $`l\le1`$, the fiber consists of independent flips of $4-l$ distinct nonreal pairs and a fixed real factor. If one slope separates all candidates, keep it and, if necessary, a slope where no candidate vanishes. Otherwise every slope is algebraic over $K$, so $K$ has transcendence degree at least seven. A slope where a candidate vanishes requires one upper root to lie on the prescribed meridian. Each such slope costs one real parameter among the $8-l$ available, leaving at most $1-l$ such slopes. At the remaining slopes the logarithm of intensity is affine in the orientation bits since the factors multiply. Keep a row basis of the linear parts, using at most $4-l$ readings. If its rank is four, it separates all assignments already. Otherwise retain the possible vanishing slope too, still using at most four. This preserves every distinction made by the full list. When $l=1$, any nonvanishing slope sees the one-dimensional derivative kernel by the zero count at degree one. Include one if needed.

Pad to four and apply the compactness argument. This result concerns the **pool** of follow-up directions. Choosing just one direction to resolve every exact ambiguity requires a [larger menu in the same geometry](skymenu.md).

## 5. Interpretation and limits

The thirteen-direction count concerns proportional error on an amplitude range separated from zero. Near the zero polynomial any bounded-error intensity experiment has a square-root obstruction by scaling, regardless of the number of measurements. Conversely on any fixed bounded coefficient ball, the adaptive protocol can recover with uniform $`O(\sqrt\eta)`$ error. The first-stage maximum intensity $M$ is between $`c\|P\|^2`$ and $`\|P\|^2`$ for a fixed $c>0$ by interpolation and compactness. If its noisy estimate $`\widehat M`$ is at most a sufficiently large fixed multiple of $`\eta`$, output zero. Otherwise divide all measured intensities by $`\widehat M`$ and apply the annular protocol to $`P/\sqrt{\widehat M}`$. This normalized input belongs to a fixed annulus and the error bound is $`\eta/\widehat M`$. Scaling back costs $`O(\eta/\sqrt{\widehat M})`$, as claimed.

The [raw-area experiment](rawarea.md) quantifies the cost of estimating each coefficient from finite distances. With [twelve adaptive queries](secant.md) the sharp intensity error rate is square-root. Ten and eleven remain open. The protocol assumes distinguishable directions, a calibrated common frame and feedback at one event. Physical collimation, diffraction, finite distances, drift, the price of feedback and the cost of learning the first coefficients are separate questions. Neither the feedback rule nor a law of gravity follows from the arithmetic alone. No priority is claimed.

Run **python3 -I -B metric/check_skyfeedback.py** for [the checks](check_skyfeedback.py) and [output](skyfeedback_results.txt). The finite examples test the algebra and the adversarial mechanism. Existence of a uniform controller follows from the proof.
