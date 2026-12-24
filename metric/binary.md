# One timing decision saves a reading, even with noise

Suppose seven equally spaced, freely falling observers share just their mean stretch and shear. The wave can be any mixture of the first two allowed modes. Measure twice, at a quarter and at half of the available duration. **One bit of feedback now suffices.** Choose between reading at the three-quarter mark and reading at the end.

With the rule below, these three samples achieve the same worst-case error order as a continuous record. Any three fixed times can miss distinct signals completely. Even allowing every intermediate time can fail if the last choice must vary continuously with the second reading.

## 1. Results

Use the [seven-station mean experiment](mean_noise.md#1-experiment-and-result) with the first two modes, $`|z_1|,|z_2|\le M`$, $M>0$. Use exact known clocks. Each complex sample has unknown additive error of modulus at most $`\varepsilon`$. The errors may be correlated. The loss is the maximum coefficient error minimized over a common cyclic shift. We consider deterministic procedures on sufficiently short intervals $[0,T]$.

* **A binary choice.** The optimal worst-case error with three adaptive samples satisfies
```math
 E_3\asymp\min\left\{M,(\varepsilon/T^{117})^{1/7}\right\}.
```
The constants and short-time threshold may depend on $M$. Only the choice between $3T/4$ and $T$ depends on data. Almost every ordered menu of four positive fractions also works with its own rule and constants.
* **Continuity costs information.** Suppose that at each fixed first reading, the third time is a continuous function of the second reading, at least on the real intervals used below. Allow the second time to depend arbitrarily on the first reading. Every such policy has exact collisions. Even allowing policies to change with the noise bound, their worst-case error at fixed sufficiently small $T>0$ is at least $`c\varepsilon^{7/55}`$ for all sufficiently small positive $`\varepsilon`$, with $c>0$ independent of the policy. In particular they cannot attain the seventh-root law.

The first result improves the [exact-data adaptive argument](few.md#7-what-if-the-next-sample-time-depends-on-the-data). Its two-reading lower bound still applies and its [fixed-time obstruction](few.md#5-why-three-times-cannot-suffice-for-two-charged-modes) shows that a menu with just one possible final time fails. [Adding a third unknown mode](#6-a-fourth-reading-handles-a-third-unknown-mode) raises the adaptive minimum to four, again saving a reading over fixed sampling. These are worst-case and short-duration statements. Our constants need not be small.

## 2. The rule and the stability proof

Use $`\lambda=T/4`$, writing physical time as $`\lambda t`$. Multiply the mean at that time by $`\lambda^2 t^2`$ to give a scaled reading $`Y_t`$. Use the charged vector
```math
 x=-i(\lambda^3 z_1,\lambda^{17}\bar z_2),\qquad P=xx^*,\qquad H=x^{\otimes7}.
```
A shift multiplies $x$ by a seventh root of unity. By the [analytic expansion](mean_noise.md#2-an-explicit-sufficient-number-of-samples), $`Y_t`$ is real analytic in $`\lambda^2,P,H`$ near zero, with the entries of the two arrays temporarily independent. The same argument works on the fixed interval $[0,4]$. At $`\lambda=0`$ denote the derivative in the last two arguments at zero by $`L_t(Q)+D_t(G)`$, where $Q$ is Hermitian. The [quadratic and seventh-degree coefficients](few.md#6-certifying-equally-spaced-samples) give
```math
 \begin{aligned}
 L_t(Q)&=A t^6 Q_{11}+B t^{20}\Re Q_{12}+C t^{34}Q_{22}
                   +i E t^{20}\Im Q_{12},\\
 D_t(\gamma p^{\otimes7})&=\Re(\gamma R_t(p))+i\Im(\gamma I_t(p)).
 \end{aligned}
```
Here $A=-634/3$, $B=-610760/51$, $C=-5340976/17$. The number $E$ is the difference of the [quadratic multipliers](ring.md#3-quadratic-terms-reveal-complex-products) at $`(2\sqrt2,12\sqrt2)`$ and its negative. Both $B$ and $E$ are nonzero. With the signed coefficients $`c_j`$ of [the seventh-order calculation](few.md#the-coefficient-calculation), and $`\sigma`$ reversing $`\sqrt2`$, put
```math
 (R_t,I_t)(a,b)=\sum_{j=0}^7 (c_j-\sigma c_j,c_j+\sigma c_j)\,
 t^{21+14j}a^{7-j}b^j .
```

For a unit vector $p=(a,b)$ define its two-reading signature
```math
 h(p)=\frac{(L_1(pp^*),L_2(pp^*))}{-\Re L_1(pp^*)}.
```
The denominator is uniformly positive by $`A<0`$ and $4AC>B^2$. Write $`N_p(Q)=(-\bar b,\bar a)^* Q(-\bar b,\bar a)`$ with the pair inside interpreted as a column.

For $s=3,4$, call a direction $p$ **bad for $s$** if there are a Hermitian $Q$ and a complex $`\gamma`$, not both zero, such that
```math
 N_p(Q)=0,\qquad L_t(Q)+D_t(\gamma p^{\otimes7})=0\quad (t=1,2,s).
```
This property depends only on the complex line of $p$. Define $`B_s`$ as the set of signatures $h(p)$ for those directions. Both sets are compact by normalizing $`\|Q\|^2+|\gamma|^2=1`$. Section 3 proves the key separation
```math
 B_3\cap B_4=\varnothing .
```

**Decision rule.** Compute the noisy scaled pair and divide it by minus the real part of its first entry. Choose the final time whose bad set is **farther** from this normalized pair, using Euclidean distance. Break ties arbitrarily. Choose either time if the divisor is nonpositive. If a bad set is empty always choose that time. The distances involve only fixed finite-dimensional polynomial constraints and the observed pair. In particular no wave parameters or noise level are needed for choosing the time. When both sets are nonempty, any sufficiently fine fixed finite nets of the two sets work as well, since their distance apart is positive.

After the last observation use any fit consistent with all three readings to the specified tolerance. Define the invariant discrepancy of two such fits by
```math
 d=\max(\|P-P'\|,\|H-H'\|).
```
We claim $`d\le C_0\lambda^2\varepsilon`$ uniformly for sufficiently small $T$. Otherwise there is a sequence $`T\to0`$ with $d>0$ and $`\lambda^2\varepsilon=o(d)`$. Pass to a subsequence fixing the final choice $s$ and taking limits of the two differences divided by $d$. Their limits $Q,G$ have maximum norm one, and the derivative above vanishes on them at $1,2,s$.

If $G=0$, the three real columns at powers $6,20,34$ are independent by the Vandermonde matrix in $t^{14}$, and the imaginary part also gives $`\Im Q_{12}=0`$. This contradicts normalization. If $`G\ne0`$, the [tangent restriction](few.md#2-which-differences-can-actually-occur) gives $`G=\gamma p^{\otimes7}`$ and $`N_p(Q)=0`$, where $`x/r\to p`$ for the larger fit of norm $`r=\max(\|x\|,\|x'\|)`$. Thus $`h(p)\in B_s`$.

Yet $d=O(r^2)$, so the errors in the first two scaled readings are $o(r^2)$. After division by $r^2$ these readings tend to $`(L_1(pp^*),L_2(pp^*))`$ by analyticity and $`\|H\|=r^7`$. The decision therefore used normalized data tending to $h(p)$. It cannot have chosen the set containing this limit, since the other compact set is separated from it. This contradiction proves the claim, including at zero error.

The [tensor inequality](mean_noise.md#4-passing-back-to-amplitudes) now gives an orbit error $O(d^{1/7})$ on $x$, and undoing the scaling costs at most $`\lambda^{-17}`$. Using zero when the bound saturates gives the upper estimate. The [full-history lower bound](mean_noise.md#4-passing-back-to-amplitudes) applies to adaptive readings by feeding the same ambiguous history to both candidates.

## 3. Why the two bad sets are disjoint

The [checker](check_binary.py) certifies this finite calculation. We give the exact algebra to make clear what is tested.

### Two candidates for one signature

Let $`d_0=2^{14}`$. The kernel of $`(L_1,L_2)`$ on Hermitian matrices is the real line through
```math
 K=\begin{pmatrix}d_0/A&-(1+d_0)/B\\-(1+d_0)/B&1/C\end{pmatrix}.
```
Indeed the real quadratic in $t^{14}$ vanishes at $`1,d_0`$ and the imaginary entry vanishes. This matrix is invertible. If $p,p'$ give the same signature, then $`p'p'^*=\beta pp^*+\eta K`$ for some $`\beta>0`$, $`\eta`$ real. If $`\eta=0`$ they give the same line. Otherwise apply this identity to $`(-\bar b,\bar a)`$ to see that the line of $p'$ is the line of
```math
 S\bar p,\qquad S=K\begin{pmatrix}0&-1\\1&0\end{pmatrix}.
```
Thus it suffices to rule out a direction bad for $3$ whose own line or paired line is bad for $4$.

### Necessary equations for a bad direction

Fix the schedule $1,2,s$. Let $`U_1,U_2,U_3`$ be degree-seven forms obtained by solving
```math
 A t^6 U_1+B t^{20} U_2+C t^{34} U_3=R_t\qquad(t=1,2,s).
```
Put $`V=I_1/E`$, $`F=I_2/2^{20}-I_1`$, $`G=I_s/s^{20}-I_1`$. A bad direction must have $`\gamma\ne0`$ by the Vandermonde argument, with
```math
 \begin{aligned}
 (Q_{11},\Re Q_{12},Q_{22})&=-\Re\big(\gamma(U_1,U_2,U_3)(p)\big),\\
 \Im Q_{12}&=-\Im(\gamma V(p)),\\
 \Im(\gamma F(p))&=\Im(\gamma G(p))=0.
 \end{aligned}
```
Write $q=(c,d)$ temporarily independent of $p=(a,b)$. Define the form
```math
 W(p,q)=bd U_1(p)-(bc+ad)U_2(p)+ac U_3(p)-(bc-ad)V(p).
```
The tangent equation becomes $`\Re(\gamma W(p,\bar p))=0`$ by substitution.

**Real lines.** If $p$ is real up to phase, choose a real representative. The checker shows that $F,G$ never have a common nonzero zero. Thus $`\gamma`$ must be real and $W(p,p)=0$. Write this degree-nine form as $`W_s(p,p)`$. Neither $`W_4(p,p)`$ nor $`W_4(Sp,Sp)`$ has a common projective zero with $`W_3(p,p)`$. This excludes both possibilities for the shared signature.

**Nonreal lines.** Put $`q=\bar p`$. Since $`bc-ad\ne0`$, the following three forms must vanish.
```math
 \frac{F(p)G(q)-G(p)F(q)}{bc-ad},\qquad
 F(p)W(q,p)+W(p,q)F(q),\qquad
 G(p)W(q,p)+W(p,q)G(q).
```
The first is a polynomial by factoring differences of powers. These equations follow because $`\gamma F,\gamma G`$ at $p$ are real and $`\gamma W`$ is imaginary. The forms are symmetric in $p,q$, of degrees $(6,6),(8,8),(8,8)$ in the two pairs. Since $S$ is real and invertible, the paired line is again nonreal. Test the three forms for time $3$ along with the three for time $4$, first unchanged and then with $(p,q)$ replaced by $(Sp,Sq)$ in the latter. Symmetry handles the interchange of $p$ and $`\bar p`$.

### Exact ranks

Multiply each form by all monomials bringing it to the indicated degree. The rank of the matrix of coefficients in each test equals the number of all monomials at that degree.

| Forms | Final degree | Rank |
|---|---:|---:|
| $F,G$ for each schedule | 13 | 14 |
| Both real constraints, same or paired lines | 17 | 18 |
| Six nonreal constraints, same or paired lines | $(13,13)$ | 196 |

Full rank rules out any common zero with both coordinate pairs nonzero, since at least one monomial is then nonzero. The checker uses the exact [tidal series](check_few.py) and reduces modulo the prime 3137 with $`\sqrt2\mapsto842`$. All divisions and invertibility tests are checked. Maximal minors nonzero after reduction are nonzero in characteristic zero. This proves the separation.

The same proof works for almost every ordered positive quadruple. Scale the first time to one, replace $2,3,4$ by the corresponding three ratios, and replace $`d_0`$ by the second ratio to power 14. The required pivots and successful minors are rational functions of the ratios, nonzero at this example. Their exceptional sets have measure zero. The estimates hold for each such fixed schedule with its own constants.

## 4. Why a continuous last time fails

The obstruction uses the [real sine slice](few.md#5-why-three-times-cannot-suffice-for-two-charged-modes). Write $`z_1=i u`$, $`\bar z_2=i v`$ with $w=(u,v)$ real, this time in the original physical coefficients. Each mean $y(t,w)$ is real by reflection symmetry. Modulo the seven shifts, distances between points on this slice are comparable to their ordinary Euclidean distances. Indeed every nonidentity multiplier is a nonreal seventh root of unity, so $`w-\zeta w'`$ has norm bounded below by a positive constant times $`\|w\|+\|w'\|`$ for each such multiplier, by compactness.

### Making very early readings comparable

For $t>0$ divide $y(t,w)$ by $t^4$. The resulting analytic function near zero has the form
```math
 U(t,u^2)+B(t)t^{14}uv+C(t)t^{28}v^2+
 t^{20} O(\|w\|^4)+t^{15}O(\|w\|^7).
```
Here $U$ contains all terms in even powers of $u$ alone, $U(t,0)=0$, $`U_x(0,0)=A`$ with $x$ the second argument, and $B(0)=B$, $C(0)=C$. The two remainders are analytic after the displayed time factors are removed, with the indicated minimum degrees in $w$. Indeed, by the [grading rule](ring.md#2-the-grading-of-the-nonlinear-signal), a surviving even term of degree at least four using $v$ has weight at least $`3\cdot3+17=26`$. Every surviving odd term uses at least seven factors, of weight at least 21. The power of $t$ after division is weight minus six.

Apply the local analytic inverse of $`U(t,\cdot)`$ to the divided reading. This is possible uniformly since $`A\ne0`$. Denote the result by $Y$ and write
```math
 Y=u^2+\eta(t)uv+g(\eta(t))v^2+H(\eta(t),w),
 \qquad
 \eta(t)=t^{14}B(t)/U_x(t,0),\qquad
 g(\eta(t))=t^{28}C(t)/U_x(t,0).
```
The remainder $H$ retains the same two orders. Indeed the nonlinear part of $U(t,x)$ starts at $t^6 x^2$ by grading, so replacing the derivative of its inverse at $U(t,u^2)$ by the derivative at zero costs $O(t^6 u^2)$ in that factor. Higher Taylor terms in the correction carry at least $t^{28}$ and degree four.

For small positive times $`\eta(t)`$ is increasing from zero. The function $g$ of $`\eta`$ extends twice continuously differentiably with $g''(0)=2AC/B^2>0$, by expansion in powers of $`\eta^{1/14}`$. The quadratic form $`u^2+\eta uv+g(\eta)v^2`$ is positive definite for small positive times by $4AC>B^2$.

### A collision for continuous choices

Assume first the first time $`t_1>0`$. Fix a small positive number $r$ and impose the first transformed reading $`Y(t_1,w)=r^2`$. The solutions used here form a closed curve
```math
 w(\theta)=r L(\cos\theta,\sin\theta)^\top (1+O(r^2)),
```
where the invertible real matrix $L$ turns the first quadratic form into the Euclidean squared norm. This follows by solving for the radial factor near one after division by $r^2$. The original first mean is fixed too, so the second time $`t_2`$ is fixed. The third time $`t_3`$ varies continuously along the curve by hypothesis.

Interpolate the three transformed readings at $`\eta_i=\eta(t_i)`$ by
```math
 U_1+\eta U_2+g(\eta)U_3.
```
At a tie use the continuous limit, matching derivatives in $`\eta`$ for repeated nodes. At zero use $Y(0,w)=u^2$ as the limiting value. These extra quantities serve only to construct a collision. Equality of the interpolated triples still implies equality of all actual readings, including a zero-time reading, which is always zero. Indeed the first two times are fixed, so the first two means coincide, and the chosen third time then coincides as well.

The triple depends continuously on $`\theta`$ and differs from $(u^2,uv,v^2)$ by $`O_{t_1}(r^4)`$. To verify this, $`U_3-v^2`$ is the second divided difference of $H$ divided by the second divided difference of $g$, whose denominator is bounded below by a positive constant by $g''>0$. The first derivative of $H$ in $`\eta`$ is continuous and $O(r^4)$ even at zero by its displayed time powers. If the smallest node is below $`\eta_1/2`$, the span of the nodes is at least $`\eta_1/2`$, so the second divided difference is bounded using two first differences. Otherwise use the second derivative on the compact interval away from zero. The lower divided differences now give the same estimates for $`U_2-uv`$ and $`U_1-u^2`$. These formulas include ties by limits. No triple tie can occur at zero.

The symmetric matrix with entries $`(U_1,U_2,U_3)`$ on its upper triangle lies in a fixed affine plane given by the first interpolation equation. Conjugate it by $L^{-1}$ on the left and $`L^{-\top}`$ on the right, then divide by $r^2$. The result has trace one. Its diagonal difference plus $i$ times twice its off-diagonal entry is a continuous loop $`Z(\theta)`$ uniformly close to $`e^{2i\theta}`$. Thus $Z$ determines the entire interpolated triple.

Here is an elementary reason for a separated self-intersection. Consider
```math
 F(\theta,d)=e^{-2i\theta}
 \left[ Z(\theta-d/2)-Z(\theta+\pi+d/2)\right],
 \qquad 0\le d\le\pi/4 .
```
At $`d=\pi/4`$ this loop is close to the nonzero constant $`-2i\sin(\pi/4)`$ and has winding zero. At $d=0$ it changes sign under $`\theta\mapsto\theta+\pi`$, so if nonvanishing it has odd winding. In fact any lifted argument gains an odd multiple of $`\pi`$ over each half turn, the same multiple by continuity. Winding cannot change along a continuous family of nonvanishing loops, since sufficiently close such loops have a ratio admitting an argument near zero. Thus $F$ must vanish. The corresponding angular parameters differ by $`\pi+d`$, so the two inputs have distance at least a constant times $r$ for fixed $`t_1`$. They give the same actual readings.

If $`t_1=0`$ the two remaining times already fail by the [two-sample lower bound](few.md#7-what-if-the-next-sample-time-depends-on-the-data). This proves exact nonidentification.

## 5. Why tiny first times cannot rescue a continuous choice

To get a noise bound uniform over policies, first track how the exact collision in section 4 depends on $`t_1`$. Write $`e=\eta(t_1)>0`$. Use the coordinates $(u,v)=(eU,V)$ and fix the first transformed reading at $e^2 r^2$. After division by $e^2$ its quadratic form is
```math
 U^2+UV+\frac{g(e)}{e^2}V^2 .
```
This is uniformly positive definite, including in the limit $`e\to0`$. The normalized higher terms are $O(r^4/e)$ for $`|(U,V)|\le C r`$, since $H(0,w)=0$ and $`\partial_\eta H=O(\|w\|^4)`$. Their radial derivatives are $O(r^3/e)$ by the same analytic estimates. Hence for $`r=\delta\sqrt e`$ with sufficiently small constant $`\delta>0`$, radial solution gives a curve uniformly close after rescaling to the ellipse in section 4, with relative radial error $`O(\delta^2)`$.

We check the same small error for the interpolated matrix. Let $`b=\max_i\eta_i`$, so $`b\ge e`$. The second divided difference of $H$ is $O(r^4/b)$. Indeed if the span of the nodes is at least $b/2$, use the bound on the first derivative. Otherwise all nodes are at least $b/2$, and $`\partial_\eta^2H=O(r^4/\eta)`$ there by the exponents in section 4. Thus $`U_3-v^2=O(r^4/b)`$. The first divided differences of $g$ are $O(b)$, so $`U_2-uv=O(r^4)`$. Evaluating at the first node and using $g(e)=O(e^2)$ gives $`U_1-u^2=O(er^4)`$. Consequently
```math
 \left(\frac{U_1}{e^2},\frac{U_2}{e},U_3\right)
   =(U^2,UV,V^2)+O(r^4/e).
```
The transformed matrix again satisfies the first affine constraint exactly. The deviation from the twice-wound loop after normalization is $`O(\delta^2)`$, so the winding argument applies uniformly. Returning to physical coefficients gives an exact collision separated by at least $`c e r\ge c' t_1^{21}`$.

### A complementary ambiguous pair for any policy

No continuity is needed for this step. Fix a small radius $r>0$, let $`v_0=(0,1)`$ and feed the instrument the real history
```math
 \bar y(t)=\tfrac12\big(y(t,r v_0)+y(t,-r v_0)\big).
```
This determines all three times. We construct two possible true inputs $`w_\pm=\pm r v_0+r^6 d`$ for one bounded real vector $`d=(d_1,d_2)`$. Taylor expansion in physical coefficients, uniformly for bounded $d$, gives
```math
 y(t,w_\pm)-\bar y(t)
 =\pm r^7\left(t^{18}B(t)d_1+2t^{32}C(t)d_2+t^{117}W(t)\right)+O(r^9).
```
Here $W(t)$ is analytic by the weight of the pure second-mode seventh power. The first two terms are the directional derivative of the quadratic part. A derivative of a higher even term costs at least $r^3$ before multiplying by $r^6$, and a higher odd term has degree at least nine.

Choose $d$ to annul the bracket at $`t_2,t_3`$. Divide the bracket by $t^{18}B(t)$, using the limiting expression at zero. This asks for the affine function $`d_1+d_2 h`$ interpolating
```math
 h(t)=2t^{14}C(t)/B(t),\qquad k(t)=-t^{99}W(t)/B(t)
```
in the sense $`d_1+d_2 h(t_j)=k(t_j)`$ for $j=2,3$. The variable $h$ increases at small positive times and $k$ as a function of $h$ has bounded derivative, including at zero. Thus the interpolant has uniformly bounded coefficients even for very close times. At a tie choose a constant interpolant.

At time $`t_1`$ the bracket is $`O(t_1^{18})`$. Both inputs therefore fit the same transcript with errors at most $`C(t_1^{18} r^7+r^9)`$, and they have orbit distance at least $c r$. The construction sets the transcript first, so discontinuities of the policy cannot disrupt this comparison.

### Combining the two bounds

If $`t_1\ge\varepsilon^{1/165}`$, the exact collision gives a lower bound of order $`\varepsilon^{21/165}=\varepsilon^{7/55}`$. If $`t_1<\varepsilon^{1/165}`$, take $r$ a small constant times $`\varepsilon^{7/55}`$ in the complementary pair. Then $`t_1^{18}r^7+r^9`$ is small enough to fit both inputs. The disks contain the constructions by choosing the constants and noise threshold small. Any estimate on a shared transcript makes an error at least half the separation on one of the two inputs.

Since $`7/55<1/7`$, this proves a strict gap at each fixed sufficiently short duration. We do not assert that $7/55$ is sharp. The upper result uses a discontinuous decision between two clock settings and allows arbitrary estimation afterward. No change to the wave dynamics is assumed.

## 6. A fourth reading handles a third unknown mode

Allow also the third mode of weight 99. It is neutral under the seven station shifts. With $`\lambda=T/5`$, sample at $1,2,3$ in scaled time and choose between $4,5$. This attains the same full-history error order in section 1, whereas [five times are needed for a fixed schedule](few.md). Four adaptive times are necessary and sufficient in this larger model.

Here are the changes to sections 2 and 3. Add a scaled complex neutral coordinate $u$ to the invariants, using its invertible linear response at scaled time one as coordinate. The derivative gains $t^{99}u$. The direction test for badness allows an additional unknown complex increment $`\Delta`$ in the derivative equations, contributing $`t^{99}\Delta`$ at each time. When the seventh tensor vanishes, the four real time powers $6,20,34,99$ and the two imaginary powers $20,99$ force every increment to vanish.

To form a signature, subtract the neutral signal first. Fit a **neutral-only** wave to the first noisy reading, using the local analytic inverse at zero. Subtract its predicted readings from the second and third noisy readings. Normalize this residual pair by the real part of the second-time residual. Use any decision outside the inverse domain or when the divisor is nonpositive. Use the same distance rule with the signature defined by the pair
```math
 \big((L_t-t^{99}L_1)(pp^*)\big)_{t=2,3}
```
divided by the real part of its first entry. Positivity follows from $(1-2^{-65})^2 4AC>B^2$ by inspecting the two diagonal coefficients and the cross term at time two.

To check the normalization in the contradiction proof, include the neutral discrepancy in $d$. If the limiting seventh tensor is nonzero, $d=O(r^7)$, so scaled noise is $o(r^2)$. The analytic operation of fitting and subtracting the neutral wave gives exactly zero on the neutral-only family. Its derivative on charged invariants at zero replaces $`L_t`$ by $`L_t-t^{99}L_1`$. Consequently after division by $r^2$ the residual pair has the required limit even if the neutral term is much larger than the charged terms. The same contradiction proves the bound on $d$. Undoing the neutral scaling adds an error $`O(\varepsilon/T^{97})`$, absorbed by the seventh-root bound before saturation [as shown here](mean_noise.md#1-experiment-and-result).

The checker repeats the separation test with the following substitutions.

* Solve the three real equations at $1,2,3$ for the entries of the real symmetric $K$ with right side $t^{99}$. Its determinant is nonzero. Equality of signatures gives the same two candidate lines as before, because the imaginary residual determines the imaginary matrix entry.
* Add a fourth column $t^{99}$ to the real system defining $`U_1,U_2,U_3`$, ignoring the resulting fourth form. For the imaginary system row-reduce the columns $E t^{20},t^{99}$ at the four times to the identity above zeros. Apply those row operations to the column of forms $`I_t`$. Use the first row as $V$ and the last two as $F,G$.
* The paired line, tangent form and polynomial rank tests then apply without further changes. All ranks are again $14,18,196$ as in section 3.

### Four are necessary even with arbitrary feedback

Restrict all three modes to the real sine slice. Require the first reading to be zero, which fixes the second time. If the first time is zero, the [two-sample obstruction](few.md#7-what-if-the-next-sample-time-depends-on-the-data) already applies with the neutral mode absent. Otherwise solve locally for the real neutral amplitude by the implicit function theorem. Its linear-response coefficient $N(t)=n t^{97}(1+O(t^2))$ has $`n\ne0`$, while the charged linear terms vanish. The solved amplitude starts in degree two.

If the second time is positive and distinct from the first, the remaining second reading has definite quadratic part. Indeed let $`Q_t`$ denote the charged quadratic form before elimination. After elimination and division by $`N(t_2)`$ the form is $`Q_{t_2}/N(t_2)-Q_{t_1}/N(t_1)`$. The three coefficients of $`Q_t/N(t)`$ are
```math
 n^{-1}\big(A t^{-93}(1+O(t^2)),\ B t^{-79}(1+O(t^2)),\
 C t^{-65}(1+O(t^2))\big).
```
The analytic corrections can be differentiated termwise. The derivative is definite with fixed sign for every sufficiently small positive $t$, since $`4AC\cdot93\cdot65>B^2\cdot79^2`$. Integrating proves the assertion even for arbitrarily close distinct times.

A small nonzero level of the second reading on the appropriate side of zero therefore contains a circle, by radial solution as in the two-mode lower bound. If the second time repeats the first or is zero, simply take a small circle in the remaining parameters. The first two readings are constant on this circle, fixing the third time. Its single real output cannot distinguish every point. Distinct charged points on the real slice are inequivalent under cyclic shifts. This proves the adaptive minimum is four.

Run `python3 -I -B metric/check_binary.py` for [the exact rank tests](check_binary.py) and [recorded output](binary_results.txt). The interpolation, winding and uniform noise arguments are analytic.
