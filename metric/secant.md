# Twelve directions attain the square-root error rate

The [feedback theorem](skyfeedback.md) left a gap between ten exact measurements and thirteen measurements with linear accuracy. Here we close one point in that gap. **With twelve adaptive directions, the optimal worst-case error in vacuum curvature up to phase is of order $`\sqrt\eta`$.** The error in each intensity coefficient can be as large as $`\eta`$. The upper bound uses nine fixed readings followed by a single decision choosing three more directions, all from a finite list.

Use the [same coefficient model](skyfeedback.md#1-the-experiment) with degree four and a fixed band $`0\lt r\le\|P\|\le R`$, $`r\lt R`$. Measurements have the same meaning as before, including affine calibration and access to leading area coefficients at a single event. Nothing here converts the number of coefficients into a number of finite-distance readings. The controller can use the noise bound. No efficiency claim is made for the finite search below.

The lower bound $`\sqrt\eta/2`$ was [proved for all twelve-query rules](skyfeedback.md#3-linear-accuracy-requires-extra-directions). We prove the upper bound. One complication is a direction where the intensity is zero. Its first derivative in the unknown polynomial vanishes, but the reading still bounds the complex amplitude to square-root accuracy. We call this a dark direction. The analysis below handles approaches to four dark directions at unrelated speeds.

## 1. Nine initial readings

Use $p(z)=P(1,z)$ and the nine complex positions $z=x+iy$ with
```math
 (x,y)=(0,2),(1,7),(2,1),(3,-4),(4,6),(5,-5),(6,4),(7,12),(8,-2).
```
Let $F$ be the nine intensities. We may use unnormalized values $`|p(z)|^2`$ in the proof, since multiplying an error by $`(1+|z|^2)^4`$ at a finite list changes only constants. We take directional derivatives over the reals. Write $`\rho`$ for Euclidean coefficient distance minimized over common phase. The nonzero polynomials modulo phase form a nine-dimensional real manifold. We can use a local coordinate system by requiring one nonzero evaluation to be positive real.

### Finite fibers

Every exact fiber of these nine readings consists of at most **70 phase classes**. We give a polynomial proof valid for any nine distinct complex positions. Use independent variables for the coefficients and their conjugates before evaluating on actual inputs.

More generally use two blocks of $a,b$ variables. Take $n=a+b-1$ pairs of linear forms $`U_i,V_i`$, each on its own block, such that any $a$ first forms and any $b$ second forms are independent in their respective blocks. Write $H(a,b;d,e)$ for the dimension in bidegree $(d,e)$ modulo the homogeneous products $`U_iV_i`$, for these forms. We claim that for $`0\le d\lt b`$ and $`0\le e\lt a`$,
```math
 H(a,b;d,e)\le\binom{a-1+d-e}{d}\binom{b-1+e-d}{e}.
```
For positive $d,e$ outside that rectangle the dimension is zero. Indeed products of $b$ distinct $`U_i`$ span degree $b$ in the first block. Their count equals its dimension and they are independent. For each product evaluate at a nonzero vector annihilating precisely the complementary $a-1$ forms. Only that product survives. For each such product the corresponding $b$ forms $`V_i`$ span the second block, proving vanishing for $`d\ge b,e>0`$. Interchange blocks at the other boundary.

Inside the rectangle a zero degree is immediate by counting monomials. For positive degrees, reduce first modulo $`U_n`$. The resulting quotient uses the remaining $n-1$ pairs on blocks of dimensions $a-1,b$. The kernel consists of multiples of $`U_n`$ and is an image by multiplication of the quotient with $`V_n=0`$ for the remaining pairs in degree $(d-1,e)$, since $`U_nV_n=0`$. Independence persists under both restrictions. Thus, for the indicated restricted forms,
```math
 H(a,b;d,e)\le H(a-1,b;d,e)+H(a,b-1;d-1,e).
```
Pascal's identity proves the bound by induction, with a zero first term when $e=a-1$.

Take $a=b=5$, the evaluations $`U_i=p(z_i)`$ and their conjugate forms for $`V_i`$. Independence follows from interpolation. On the fiber the products $`U_iV_i`$ are prescribed constants. In bidegree $(d,d)$ retain representatives of a basis of the homogeneous quotient and use the constants to reduce the rest to smaller equal bidegrees. Thus all polynomials in the entries of the Hermitian coefficient matrix $`cc^*`$ restrict to a space of dimension at most
```math
 \sum_{d=0}^4\binom4d^2=1+16+36+16+1=70 .
```
Distinct phase classes give distinct matrices. On any finite list of distinct matrices these polynomials interpolate arbitrary values by a product of linear separators for each target point. This proves the claim.

### Rank away from four dark directions

If at least six positions have nonzero readings, $DF$ has real rank at least six. We give the finite checks supporting this statement. Write $a(z)=(1,z,z^2,z^3,z^4)$. The rank is the real dimension spanned by the rows $`\overline{p(z)}a(z)`$, since a derivative is twice the real part of the corresponding complex linear functional. Any five active rows are independent even over $`\mathbb C`$.

With at least seven active rows, rank five would express two extra rows as real combinations of the same five basis rows. The coefficient for the basis node $w$ in an extra row at $z$ is
```math
 \frac{\overline{p(z)}}{\overline{p(w)}}\prod_{v\ {\rm in\ basis},\ v\ne w}\frac{z-v}{w-v}.
```
Taking a two-by-two cross ratio of coefficients, using two different basis nodes and the two extra nodes, would make their four-point cross ratio real. None of the 126 quadruples has this property by direct integer evaluation.

For exactly six active nodes let $D$ be the other three, $A$ the active set. Put $`p(z)=\left(\prod_{d\in D}(z-d)\right)(s+t z)`$, with the linear factor occurring once outside the product. The complex relation among the six unweighted rows $a(z)$ is unique up to scale with coefficients $`1/\prod_{w\in A\setminus\{z\}}(z-w)`$, by polynomial interpolation. If the six weighted rows had a real dependence, rotating $p$ by a constant phase would make all six numbers
```math
 p(z)\overline{\prod_{w\in A\setminus\{z\}}(z-w)}
```
real. Vanishing of their imaginary parts is a real linear system in the four real components of $s,t$. For each of the 84 choices it has rank four by the [exact certificate](check_secant.py), a contradiction. The rank on the phase quotient is unchanged since the phase direction is annihilated.

## 2. The singular case

Exactly four dark readings determine the polynomial up to phase from the four roots and one positive intensity. Fix this polynomial $`p_0`$, the dark set $D$ and the five active nodes $A$. Use a phase chart with $p(b)>0$ for one fixed $`b\in A`$. The common kernel $L$ of the five active derivatives in this chart has real dimension four. Its members satisfy
```math
 v(b)=0,\qquad v(w)=i\theta_w p_0(w),\qquad
 w\in A\setminus\{b\},\quad \theta_w\in\mathbb R .
```
These equations specify $v$ by interpolation. On $L$ write $`l_d(\theta)=v(d)`$, a complex linear form in the four real coordinates. Two facts of finite linear algebra hold for our nine positions.

1. Each $`l_d`$ maps onto $`\mathbb C`$ as a real map.
2. Choosing either $`l_d`$ or its coefficient conjugate for each of the four $d$ always gives four complex-linearly independent forms on the complexified coordinate space.

The checker takes $b$ first in the listed order among the active nodes. It uses the monic polynomial with roots $D$ in place of $`p_0`$, changing all rows by a common nonzero complex factor before individual conjugations. This preserves both tests. It checks 504 real ranks and 2016 nonzero determinants, with denominators cleared by positive column factors.

### A finite quadratic problem

In any affine translate of $L$, prescribing the four real numbers $`|v(d)|^2`$ leaves at most 70 possible $v$. Indeed the equations on the coordinates have highest terms $`l_d\bar l_d`$. Every homogeneous monomial of degree five reduces to degree at most four modulo these equations. To see this, expand the first linear factor in a basis of the four $`l_d`$. In each resulting term, expand the next linear factor using $`\bar l_d`$ at the indices already used and $`l_d`$ at unused indices. If a used index appears, the pair $`l_d\bar l_d`$ reduces to terms of degree at most one by the affine equation. Otherwise one more index is used. Continue until a reduction occurs, necessarily by factor five. Higher degrees now reduce by iteration. The space of polynomials through degree four in four variables has dimension 70, proving the claim by the same interpolation argument.

If one prescribed magnitude is nonzero then the derivative of that squared magnitude at every solution is a nonzero functional on $L$ by fact 1. Its kernel in $L$ has dimension three. Both finiteness and this drop in dimension will matter.

## 3. Choosing the last three positions

A finite list of requirements of the following forms can always be met by a single triple of extra sky positions.

* Separate two given phase classes by the first extra intensity.
* At a nonzero class, act injectively by the three extra intensity derivatives on a given real tangent subspace of dimension at most three.

We can use a list of **42,001 triples**. Let $h=1/42004$ and take the three positions $z(t),z(t+h),z(t+2h)$ on the parabola $z(t)=t+it^2$, starting at $t=jh$ for $`1\le j\le42001`$.

First the parabola separates phase classes and detects every nonzero tangent vector. For equal intensities consider $R(t)=p(z(t))/q(z(t))$ with $`q\ne0`$. For an invisible variation consider $R(t)=v(z(t))/p(z(t))$. With the bar denoting coefficient conjugation of rational functions of $t$, we have respectively $`R\bar R=1`$ or $`R+\bar R=0`$, first on the real line away from poles and hence identically. Now $R$ is invariant under $`t\mapsto i-t`$ and $`\bar R`$ under $`t\mapsto-i-t`$. Either identity implies both invariances for $R$. Thus $R$ has period $2i$ and is constant, since a nonconstant rational function cannot have a nonzero period. The only possibilities are common phase or an infinitesimal phase change, as claimed.

After clearing the common intensity denominator the differences and derivatives are real polynomials of degree at most 16 in $t$. For a $k$-dimensional tangent subspace with $`1\le k\le3`$, the derivative polynomials for a basis are independent. The determinant evaluating them at $`t,t+h,\ldots,t+(k-1)h`$ is a nonzero polynomial. Indeed take linear combinations to make the degrees distinct and replace successive rows by forward differences of orders $`0,\ldots,k-1`$. At the highest possible degree, the determinant coefficient is the product of the leading coefficients times $h^{k(k-1)/2}$ times the determinant of the falling factorials of the degrees. This last determinant is a nonzero Vandermonde. Thus each pair or line excludes at most 16 starting values and each tangent space excludes at most 48. In either case of section 4 the total excluded is at most
```math
 16\binom{70}{2}+48\cdot70=42000 .
```
The three positions are distinct and avoid the first nine.

### Decision rule

After receiving first readings $y$, retain all phase classes in the prescribed annulus consistent with $y$ up to $`\eta`$ in maximum norm. For each possible triple in the list, take the largest phase distance between two retained inputs whose three extra predicted intensities differ by at most $`2\eta`$ in maximum norm. Choose a triple minimizing this largest distance. These maxima exist by compactness. Query the chosen triple, then output any input consistent with all replies. Under the error assumptions the true input is always feasible. We show the minimized distance is $`O(\sqrt\eta)`$ uniformly. The selection rule can use a fixed order to break ties.

## 4. Why the rule works at every scale

Otherwise take a sequence $`\eta_j\downarrow0`$ and feasible first replies $`y_j`$ with minimized distance divided by $`\sqrt{\eta_j}`$ tending to infinity. Pass to a subsequence with $`y_j\to y_0`$ by boundedness. We will choose a single triple for which such divergence is impossible along a subsequence. For that triple there would have to be pairs $`p_j,q_j`$ fitting $`y_j`$ and its extra tests as in section 3, with
```math
 \rho_j=\rho(p_j,q_j),\qquad \rho_j/\sqrt{\eta_j}\longrightarrow\infty .
```
When both approach the same phase class, take a common local phase chart. The ordinary distance in this chart is at least $`\rho_j`$ and at most a fixed multiple of it locally, since fixing phase by a nonvanishing coordinate is smooth with bounded derivative nearby. The normalized difference $`(p_j-q_j)/\rho_j`$ then has a subsequence converging to a nonzero tangent vector. Every measurement whose difference is $`O(\eta_j)`$ has derivative zero on that vector by differentiability along the segments between the two inputs.

**At most three dark positions in $`y_0`$.** Separate every pair in the limiting fiber and impose injectivity on the kernel of $DF$ at every member. This requires at most $`\binom{70}{2}+70`$ conditions. Each kernel has dimension at most three by section 1. Take a convergent subsequence of the alleged pairs. Distinct limits contradict separation, and equal limits give the forbidden nonzero tangent vector just described.

**Four dark positions in $`y_0`$.** The limiting fiber is the singleton $`p_0`$ of section 2. Denote the dark set by $D$. Use the phase chart and active node $b$ there. Put
```math
 s_j^2=\max\left(\eta_j,\max_{d\in D}|(y_j)_d|\right),\qquad
 p_{0,j}=\sqrt{(y_j)_b/(y_0)_b}\,p_0 .
```
For all sufficiently large $j$ the ratio is positive. Every retained $p$ satisfies $`\|p-p_{0,j}\|=O(s_j)`$. Indeed the four dark evaluations are $`O(s_j)`$ and the positive real value at $b$ differs from its scaled prediction by $`O(\eta_j)`$. Apply interpolation at those five points. Thus divergence requires $`s_j/\sqrt{\eta_j}\to\infty`$.

For each retained $p$ write $`p=p_{0,j}+s_j v`$. All such $v$ are bounded. Pass to a subsequence where the following quantities converge.
```math
 \frac{(y_j)_w-I_w(p_{0,j})}{s_j}\quad(w\in A),
 \qquad \frac{(y_j)_d}{s_j^2}\quad(d\in D).
```
They are bounded by feasibility and the preceding estimates. At least one limiting dark ratio is one, since the negative part of any feasible intensity reading is at most $`\eta_j`$. Therefore all limit points of the scaled deviations solve a **single finite problem**. The five active derivatives at $`p_0`$ take the specified limiting linear values, by Taylor expansion. On the dark positions the intensities of $v$ take the limiting dark values exactly, since $`\eta_j/s_j^2\to0`$. The active constraints place these $v$ in one translate of $L$ and the dark equations give at most 70 possibilities by section 2.

Choose the triple to detect by its derivatives at $`p_0`$ every nonzero difference between two of these possibilities. Also demand derivative injectivity at $`p_0`$ on each of the at most 70 three-dimensional kernels in $L$ obtained by differentiating a fixed positive limiting dark intensity at these possibilities. These are valid section 3 requirements on lines and three-spaces in the phase chart.

Pass to a subsequence of the alleged pairs for this triple, with both scaled deviations converging. If they have different limits, dividing the extra reading differences by $`s_j`$ contradicts detection of that difference. If they have a common limit $`v_*`$, take the nonzero limiting tangent vector $V$ from the normalized differences. It belongs to $L$ and is killed by the three extra derivatives. For a dark node $d$ with positive limiting ratio, write the scaled deviations as $`v_j,w_j`$. Then
```math
 |I_d(v_j)-I_d(w_j)|\le 2\eta_j/s_j^2,\qquad
 \frac{v_j-w_j}{\rho_j/s_j}\longrightarrow V .
```
Dividing the first bound by $`\rho_j/s_j`$ gives $`2\eta_j/(s_j\rho_j)\to0`$. Hence the derivative of $`I_d`$ at $`v_*`$ kills $V$, placing it in one of the three-spaces on which injectivity was required. This is again impossible.

Five dark positions would force the zero input, excluded from the band. This completes the uniform proof.

The exact ten-direction protocol and the thirteen-direction linear protocol use a different first-stage design. We do not claim that the twelve-direction minimax rate is attained by taking nine readings on a single meridian. Ten and eleven noisy adaptive queries deserve separate analysis.

Run **python3 -I -B metric/check_secant.py** for [the finite certificate](check_secant.py) and [results](secant_results.txt). No priority or experimental claim is made.
