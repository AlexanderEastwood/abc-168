# Which backgrounds should we test before we know the competing law?

The [Hopf result](blocks.md) finds an extra linearized solution on **some** original background if the analytic Ricci action has a genuine quadratic correction and respects every target rotation. Could the distinguishing background depend so sensitively on the alternative that one needs to know the law first?

**One prescribed sequence works for every law in this class.** Each nonzero analytic quadratic correction admits a new local linearized solution on **every sufficiently late member**. The starting index can depend on the law. If the residual Hessian has polynomial entries of known degree on diagonal gradients, we also give a finite count. We still compare whole local spaces of perturbations. This does not give a laboratory measurement or a lower bound on an observable signal.

## 1. One family of original backgrounds

Use the [expanding three-spheres](blocks.md#1-test-one-shift-and-one-shear) with $`\chi=\pi/2`$ at launch. For $`0\lt t<1`$ set the four orthonormal setting gradient entries to
```math
 (x_0,x_1,x_2,x_3)=(t,t^{\sqrt 2},t^{\sqrt 3},t^{\sqrt 6}).
```
This $t$ labels separate experiments. It is not the time coordinate. Take the three initial scale factors $`a_i=1/x_i`$ and set the first two expansion rates to one, determining the third by the constraint as in the linked proof. These choices give actual local original analytic solutions. One sequence uses $t=2^{-n}$ for $`n=1,2,\dots`$. All sufficiently late members satisfy the [regularity bound](winding.md#2-which-part-of-the-curvature-does-gravity-see) $`\gamma t^2<\sigma`$ for the original model.

**Observation.** A nonzero real analytic function on all diagonal inputs is nonzero for every sufficiently small positive $t$ on this family. Its Taylor series at zero is nonzero. The monomial exponents after substitution are distinct, since $`1,\sqrt2,\sqrt3,\sqrt6`$ are linearly independent over the rationals. Indeed $`\sqrt3`$ cannot equal $`a+b\sqrt2`$ for rational $a,b$, by squaring. Only finitely many exponents lie below any given bound, so a unique term has smallest exponent. Divide by its power of $t$ and let $t$ go to zero. Absolute convergence at a fixed sufficiently small positive value dominates the tail, proving the observation. This is also why taking the four entries equal would be inadequate for this proof.

## 2. Finding a nonvanishing test function

Use the [diagonal and paired blocks](riccihopf.md#2-symmetry-blocks-and-the-role-of-analyticity) of the residual Hessian $B$. Let $b$ denote the maximal rank of the $(01,23)$ block $C$ in the [shift and shear calculation](blocks.md). This is the same maximum for each pair.

* If $b=0$, only the diagonal image remains. Let its maximal dimension be $d>0$. Take a $d$ by $d$ minor of the symbol pairing on the four image generators obtained by applying $B$ to the diagonal basis. Choose a minor not identically zero. Such a minor exists by [the diagonal argument](riccihopf.md#3-generic-invertibility-for-the-time-covector) at the time covector for $`d\le3`$. For $d=4$ take $(4,1,1,1)$, whose restriction to the full diagonal space is invertible by the [exact calculation](check_riccihopf.py). Where the minor is nonzero, the analytic perturbation argument applies.
* If $b=1$, take the shear coefficient $`C_{22}`$. This analytic function is not identically zero by the permutation argument and symmetry of the rank-one block. Its nonvanishing suffices for the one-variable perturbation in [section 3](blocks.md#3-the-two-ranks).
* If $b=2$, take the following three functions, writing $`K=2\kappa(\sigma+\gamma(x_2^2+x_3^2))`$.
```math
 A=\det C,\qquad F=C_{22}+x_1^2 K A,\qquad
 G=x_2^2x_3^2 F+4x_1^2(x_2^2-x_3^2)^2 A.
```
Here $A$ is nonzero somewhere by the rank assumption. Neither $F$ nor $G$ vanishes identically. For either purported identity exchange axes zero and one as in [the rank-two proof](blocks.md#3-the-two-ranks). The two quantities $`C_{22}`$ and $A$ are unchanged, but $`x_1^2`$ becomes $`-x_0^2`$. Subtracting forces $`(x_1^2+x_0^2)A`$ times either $K$ or
```math
 x_2^2x_3^2 K+4(x_2^2-x_3^2)^2
```
to vanish identically, impossible on the positive orthant. Thus all three functions are nonzero for sufficiently small $t$. With $`\chi=\pi/2`$, the two factors in the elimination test are
```math
 N=F/A,\qquad \eta^2+N=G/(x_2^2x_3^2 A).
```
Both are nonzero, proving the assertion **at the prescribed latitude**. This step avoids varying the latitude after learning the law.

## 3. A finite count for polynomial dependence

Suppose the entries of $B$ on diagonal inputs are polynomials of total degree at most $D$. A polynomial invariant under changing any two signs has only monomials with all four exponents even or all four odd. For degree at most $j$ their number is
```math
 P(j)=\binom{\lfloor j/2\rfloor+4}{4}
     +\binom{\lfloor j/2\rfloor+2}{4}
```
where impossible choices count as zero. These sign symmetries follow from target rotations at fixed spacetime frame, so they hold for the blocks and all the test polynomials.

A nonzero polynomial of this kind has at most $P(j)-1$ distinct positive zeros after substitution. Indeed divide the sum by its lowest power, differentiate and apply Rolle's theorem inductively on the number of terms. A diagonal minor has degree at most $`2dD\le8D`$. For $b=1$ the test has degree at most $D$. For $b=2$ the three degrees are at most $2D,2D+4,2D+8$. Thus among **any** number of distinct parameter choices in $(0,1)$ equal to
```math
 \max\{P(8D),\,P(2D)+P(2D+4)+P(2D+8)-2\}
```
at least one reveals a new perturbation whenever $B$ is nonzero. This is a sufficient count, with no optimality claim. One can restrict every parameter to the regular range.

The assumptions matter. The family concerns the quadratic coefficient of normalized actions already known to preserve the original solutions. A [cubic change](riemannlaw.md#8-requiring-only-a-test-on-small-disturbances) can evade all of these experiments. Requiring only [a finite rotation group](finitehopf.md) also allows counterexamples.

Run **python3 -I -B metric/check_family.py** for [checks](check_family.py) and [output](family_results.txt).
