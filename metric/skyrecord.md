# A two-pass curvature experiment with the three triangle moves

**Sixteen carefully chosen beam directions recover the vacuum curvature at one event up to an electric–magnetic rotation.** Fifteen fixed directions can never guarantee that much information from the same observable. In a particular two-pass scanner the difference between a successful and an unsuccessful test is precisely whether the detector keeps the first extra arithmetic direction digit.

This is a conditional design theorem. We choose the experiment, including the two meridians, control rule and memory requirements. The triangle moves supply a control sequence. We separately assume the vacuum equation and how the controls steer the instrument. [Changing the number of laps](#allowing-one-more-lap-makes-12-states-optimal) keeps the direction count at sixteen and reduces the optimum from **168 to 12**.

See [adaptive measurements](skyfeedback.md) when the controller can use earlier readings and [the joint memory theorem](scanmemory.md) when several controls share a device.

## 1. What is being counted

Work in four-dimensional Ricci-flat spacetime at a single event in an oriented observer frame. For a direction with complex stereographic coordinate $z$, launch an infinitesimal initially parallel light bundle. Normalize its null tangent to unit energy at launch. From the [screen curvature formula](nullsky.md) the datum is
```math
 I(z)=6(1+|z|^2)^4\lim_{L\downarrow 0}\frac{-\log(A(L)/A(0))}{L^4}=|p(z)|^2.
```
Here $L$ is affine length, $A$ is beam area and $p$ is the Weyl spinor polynomial of degree at most four. At infinity use the homogeneous evaluation. The five complex coefficients are an invertible linear encoding of the complex trace-free symmetric matrix $E+iH$ of electric and magnetic curvature. Section 5 checks that all of these data occur in actual vacuum metrics.

Each datum is a **short-distance coefficient**, potentially requiring many readings. The count below is a count of distinct directions, with no noise, no measurement of beam shape and no promise about lower-order algebraic type. The goal is recovery up to one common complex phase. No number of such coefficients can determine that phase in general.

### Why fifteen are insufficient

We use [Conca, Edidin, Hering and Vinzant, Proposition 5.4](https://arxiv.org/pdf/1312.0158#page=9). In complex dimension $2^k+1$ at most $4(2^k+1)-5$ squared magnitudes of fixed linear measurements never determine every vector up to phase. Take $k=2$. Each evaluation is such a measurement. This also excludes any list whose real linear functionals on the Hermitian matrix $`cc^*`$ of coefficients span at most fifteen dimensions. Retain a basis of the original measurements and compute every other reading by linear combination. The conclusion concerns fixed lists, without a claim for adaptive direction choices.

## 2. Exactly when two sets of eight work

Fix the unit complex number $`\zeta=(5+12i)/13`$ from [the outer child triangle](densehopf.md). More generally require $`\zeta^2`$ to have order greater than four, including infinite order. Our choice has infinite order since the only roots of unity in $`\mathbb Q(i)`$ are the four units. Choose eight distinct positive real slopes $`r_j`$ and eight distinct positive real slopes $`s_j`$. Take readings at
```math
 z=r_j,\qquad z=\zeta s_j,\qquad j=0,\ldots,7.
```
These are two meridians on the observer's sky. Then
```math
 \boxed{\text{Recovery for every }p\text{ up to phase}\quad\Longleftrightarrow\quad
             \prod_j r_j\ne\prod_j s_j.}
```

Indeed each meridian gives a real polynomial in $t$ of degree at most eight. The two polynomials share their constant and leading coefficients, $`|c_0|^2`$ and $`|c_4|^2`$. This defines a real vector space of pairs of dimension sixteen. A pair vanishing at the sixteen chosen samples must be
```math
 \left(d\prod_j(t-r_j),\quad d\prod_j(t-s_j)\right)
```
by the shared leading coefficient. If the products differ, the constants force $d=0$. Thus a linear solve recovers both intensity polynomials. If the products coincide, the nonzero pair with $d=1$ shows the sampling map on that vector space has rank at most fifteen. The same holds on Hermitian coefficient matrices since their two evaluation polynomials also lie in that space. Section 1 proves actual failure of phase recovery. Dimension counting on the polynomial space alone would not justify that conclusion.

To see sufficiency, suppose $p,q$ give the same two entire intensity polynomials and $q$ is nonzero. The rational function $f=p/q$ has unit modulus on both lines away from zeros and poles. Reflection across the real axis gives $`f(z)\overline{f(\bar z)}=1`$ as a rational identity. Reflection across the other line gives the same identity with $`\bar z`$ replaced by $`\zeta^2\bar z`$. Hence $`f(\zeta^2 z)=f(z)`$. A generic nonzero point has at least five distinct points in its orbit, whereas a nonconstant rational function of degree at most four has at most four preimages of a generic value. Thus $f$ is a constant phase. The zero case follows immediately from the first line.

The angle condition is sharp for two complete meridians. If $`\zeta^2`$ has order $`k\le4`$, the polynomials $z^k+i$ and $z^k-i$ have identical intensities on both lines because $z^k$ is real there. They are inequivalent under constant phase.

This builds on the two-circle phase retrieval construction of [Bodmann and Hammen, Theorem 2.3](https://arxiv.org/pdf/1302.5487#page=3). For an explicit inverse one can factor the first intensity polynomial, assign each pair of nonreal conjugate roots between $p$ and its reflected polynomial in all possible multiplicities, and halve the even multiplicities of real roots. Fix the leading coefficient positive. Keep the candidate that agrees on the second line. This is an exact algorithm, with no good conditioning implied.

## 3. An arithmetic realization

We impose the following scanner rules. They spell out where the numbers enter the answer.

1. At one odd prime $`p_0`$, a pass visits **each coarse projective direction once** and returns to its starting direction. Use the root pair $(1,3)$, applying one forward letter between successive readings. Repeat the same word without resetting the arithmetic state.
2. A fixed lookup assigns a positive real slope to each stored arithmetic record. It has no access to the pass number, unbounded integer history or position in the word. The first and second pass use the same lookup. An external setting rotates the second meridian by $`\zeta`$. The launch directions are fixed in advance.
3. Memory is a [branch-compatible quotient](../arithmetic/README.md#all-branch-compatible-refinements-at-one-odd-prime) of triangle data at finite prime-power precision and must retain the **full** base triple. First minimize the number of launch directions, counting each scheduled reading, then minimize the number of possible memory states. The word sequencer and the meridian setting are external.

The lookup is a calibration table decided in advance, separate from the count of arithmetic states. A pass has $`p_0+1`$ stops. The lower bound forces $`2(p_0+1)\ge16`$. At the optimum of sixteen this gives $`p_0=7`$. The following word shows that this count can actually be attained. Letters are applied from left to right, with a reading just **before** each letter.

```math
 W=CCCCCCAB.
```

On the pair coordinates the updates are
```math
 A(u,v)=(u,2u+v),\quad B(u,v)=(v,u+2v),\quad C(u,v)=(v,2v-u).
```

The first pass visits $`3,4,0,\infty,2,5,6,1`$ modulo seven. It ends at $(41,95)$, congruent to $-(1,3)$ modulo seven. The base triple therefore repeats at every corresponding stop of the second pass. But $`95-3\cdot41=-28`$ is nonzero modulo 49. Invertibility of each prefix preserves this difference of projective directions modulo 49. All sixteen fine directions are distinct.

For instance, use the rational slope $v/u$ of the actual integer pair at each of these sixteen stops. This is a **fixed table** on their distinct fine directions. It can be completed arbitrarily with positive values elsewhere. The products differ, as can be checked by multiplication in the [script](check_skyrecord.py). A simpler table numbers the coarse positions in the order of the first pass and assigns slopes $`1,2,\ldots,8`$ to both passes. Change just the second visit to the initial coarse direction from $1$ to $9$ using the fine record. The products then have ratio nine. The required distinction is visible in one extra direction digit.

### Why a different word cannot save the base memory

For the specified root, **every** eight-letter forward word that makes one closed visit to all eight directions returns its pair to the original up to sign modulo seven. Here is a short proof. Projectively the moves send $t$ to $t+2,2+1/t,2-1/t$. The cycle must include $`0\to\infty\to2`$ and $`1\to3`$, hence also $`6\to1`$. Directions 4 and 5 have to fill 0 and 6, so 3 and 2 fill 4 and 5. Excluding shorter cycles leaves precisely
```math
 3,5,0,\infty,2,4,6,1\qquad\text{or}\qquad
 3,4,0,\infty,2,5,6,1 .
```
The words have form $XXUVXXYZ$ with $X=A$ or $C$ throughout, $U,V$ each in $`\{B,C\}`$ and $Y,Z$ each in $`\{A,B\}`$. Relative to the normalized representatives $(1,t),(0,1)$ the first case uses only multipliers $`\pm1`$ modulo seven. In the second the four $X$ multipliers multiply to $`3\cdot4\cdot2\cdot5\equiv1`$ modulo seven and the others are $`\pm1`$.

We can also verify the lemma exhaustively. Start from $(1,3)$ and for each of the $3^8$ words record the projective direction before each letter. Discard a word if these eight values repeat or the final direction differs from three. The remaining 32 words all have final residue $(1,3)$ or $(6,4)$. The [exact enumeration](check_skyrecord.py) gives the full test. For sixteen words the extra digit changes, and for the other sixteen even the direction modulo 49 returns.

Thus the base triple always repeats on the second pass. With only this base memory the two lists of slopes agree entry by entry. Repeated slopes within a pass already fail by the fifteen-measurement bound. Otherwise equal products force failure by section 2. The [classification of the allowed memories](../arithmetic/README.md#all-branch-compatible-refinements-at-one-odd-prime) now gives the smallest strict refinement. It adds the projective direction modulo 49, giving
```math
 \frac{7^2-1}{2}\cdot7=168.
```
The word and table above attain the bound. This is the number of reachable states required for closure under all three moves. The scan itself reads only sixteen of them.

## 4. What removes the selection

* Allow a separate scalar lookup for each pass. The change from $1$ to $9$ can then be programmed externally with just the 24 base records.
* Keep a shared lookup but use $CCCCCCAB$ first and $AABBAAAA$ second. At direction two the first visit has triple $(1,6,3)$ and the second $(2,5,6)$ modulo seven. Assign slopes one through eight by the first ordering of the directions. Override just triple $(2,5,6)$ with slope nine. The ratio of products is $9/5$, so the 24 base records suffice again.
* Drop the requirement to keep the full base triple. The 56 projective directions modulo 49 suffice for the same word and table.
* Require only detection of zero curvature. [Five distinct directions suffice](nullsky.md), with no need for this sixteen-direction test.
* Ask for the actual electric and magnetic tensors in the chosen frame. The sixteen intensities leave a phase. Choosing a nonzero reading, the two real components of its trace-free screen curvature fix that phase by complex division. They are available in the signed second derivative of the transverse Jacobi map with a calibrated screen. If every reading is zero the curvature already vanishes.

The selection uses a specified hardware and sampling problem. Changing the rule for the external controller can remove the arithmetic advantage. The spinor here is the spacetime curvature spinor. No identification with the detector's internal spin representation or of the tensor sharing cost with a physical energy is needed.

### Allowing one more lap makes 12 states optimal

Keep the two calibrated meridians and the same base-triple, lookup and update requirements. Allow the device to take the **same positive number of complete laps on each meridian** before changing or stopping. The arithmetic word for one lap still repeats unchanged throughout. For a sixteen-reading design with $m$ laps on each meridian we need
```math
 m(p_0+1)=8.
```
Besides $`m=1,p_0=7`$ there is exactly one possibility, $`m=2,p_0=3`$.

At three, take the word $BBBB$. Starting at $(1,3)$ the four directions modulo three are $`0,\infty,2,1`$ in order. The direction returns to zero after a lap. The **starting** directions modulo nine on four successive laps are $3,0,6,3$. Within a lap the four prefix maps are invertible modulo nine. Thus the first three laps visit all twelve fine directions, and the fourth repeats the first. At three there is only one nonzero scalar up to sign, so these twelve states retain the full triple modulo three.

Assign slopes $(1,2,3,4)$ on the first lap, $(5,6,7,8)$ on the second and $(9,6,7,8)$ on the third. The fourth necessarily gets $(1,2,3,4)$. There are eight different slopes on each meridian and their products have ratio $9/5$. Thus twelve states work. Four base states give at most four distinct slopes per meridian. The arithmetic classification leaves no intermediate memory. This proves optimality in the enlarged design class.

Both designs use the minimum possible sixteen directions. The external timing of the change of meridian can even be the same, after eight readings. What changes is the requirement to complete exactly one lap of the coarse arithmetic directions in those eight readings. This is why the minimum direction count alone cannot select seven or 168.

## 5. Why all the input polynomials are physically admissible locally

Here we check the scope of the lower bound. Given arbitrary real symmetric trace-free $E,H$ at an event, we produce local vacuum data with precisely that electric and magnetic curvature. Use the [conformal constraint identities (6)–(9) of Choquet-Bruhat, Isenberg and Pollack](https://arxiv.org/pdf/gr-qc/0610045#page=3) with no matter. Use the convention $`K(X,Y)=g(\nabla_X V,Y)`$ for a future unit normal $V$.

In oriented Euclidean coordinates set
```math
 T_{ij}(x)=\frac13 x^m(\epsilon_{mia}H_{aj}+\epsilon_{mja}H_{ai}),\quad
 h=\psi^4\delta,\quad K=\psi^{-2}T .
```
Indices repeated within a term are summed. Symmetry of $H$ gives zero trace and zero divergence of $T$. Contracting the epsilon symbols yields $`\epsilon_{bmn}\partial_m T_{nj}=H_{bj}`$. The momentum constraint follows from conformal covariance. The scalar constraint $`R(h)=|K|_h^2`$ reduces to
```math
 \Delta\psi=-\frac{|T|^2}{8\psi^7}.
```
Solve near zero with $`\psi(0)=1`$, $`d\psi(0)=0`$, $`\partial_i\partial_j\psi(0)=-E_{ij}/2`$. Indeed take the trace and first normal derivative on $x^3=0$ from the polynomial $`1-x^{\mathsf T}Ex/4`$. The analytic Cauchy–Kowalevski theorem applies with the second normal derivative isolated. It supplies exactly the remaining Hessian entry since $T(0)=0$ and $`\mathrm{tr}\,E=0`$. The solution is positive after shrinking the ball.

Apply the vacuum [local development theorem, as stated by Sbierski, Theorem 2.6](https://arxiv.org/pdf/1309.7591#page=12). At zero $K=0$ so the Gauss equation and vacuum identify the electric part with $`\mathrm{Ric}_h=-2\nabla^2\psi-2(\Delta\psi)\delta=E`$ at that point. Codazzi gives the magnetic part as the curl computed above. This proves realizability at one event. There is no global or asymptotic assertion.

Run **python3 -I -B metric/check_skyrecord.py** for [the exhaustive word test and finite algebra checks](check_skyrecord.py) and [results](skyrecord_results.txt). The odd-degree obstruction to fifteen measurements and the local existence theorem are mathematical inputs to the proof. No priority is claimed.
