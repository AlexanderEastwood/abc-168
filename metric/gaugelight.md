# Two clock rates recover spacetime from cones and gauge data

Here is a way to cross from the [gauge experiment](gaugesky.md) to a Lorentzian metric, **if we impose the Einstein equation**. Suppose we know the labelled light cones and leading planar gauge readings everywhere in a connected four-dimensional region. The gauge readings can be squared areas for a positive metric. That metric and the light cones together still leave room for both an expanding universe and a contracting one, even if we add one absolute clock rate.

**Two clock rates suffice**, and the two events can be chosen before reading either clock. This holds whenever gauge stress is nonzero somewhere. The squared-area case even gives strictly positive stress on every nonzero null direction. One absolute rate and one redshift on a chosen light ray also work. We can even recover an unknown constant cosmological term.

## 1. The data and the price of changing assumptions

One calibration gives the proper-time rate on one specified timelike tangent at a labelled event. It supplies a single positive number, without its derivatives. A clock history contains more information. We assume smooth fields, exact data, a known coupling $`\kappa>0`$, and existence of a solution. Identifications of events are fixed. The light data do not include affine lengths or travel times in clock units.

| Gauge stress on the region | Clock rates sufficient | Lower bound |
|---|---:|---|
| Strictly positive on all null directions at one point | 2 fixed from the field and cone data | 2 even with known zero cosmological term |
| Nonzero somewhere | 2 fixed from the field and cone data | 2 even with known zero cosmological term |
| Unrestricted, cosmological term known | 5 | 5 already for zero field |
| Unrestricted, cosmological term unknown | 6 | 6 already for zero field |

Choose a smooth Lorentzian representative $g$ of signature $(-+++)$ from the light cones. Indeed a second form vanishing on the same null vectors $(1,n)$ for all unit spatial $n$ has vanishing mixed entries by comparing $n$ with $-n$, then a spatial block proportional to the identity. Our physical metric is
```math
 \widehat g=u^{-2}g,\qquad u>0 .
```
A clock rate fixes $u$ at that event. Recovering $u$ suffices.

Write $F$ for the Yang–Mills curvature with its positive internal inner product. The standard covariant stress in $g$ is
```math
 T_{ab}=\langle F_{ac},F_b{}^c\rangle
       -\tfrac14 g_{ab}\langle F_{cd},F^{cd}\rangle.
```
This is known without resolving the missing four-form in the [planar data](gaugesky.md#2-twenty-planar-readings-and-one-missing-entry), since contracting a four-form against a symmetric metric gives zero. It has zero trace. In $`\widehat g`$ the stress is $u^2T$. In a null frame with $k$ paired with a second null vector and two orthonormal spacelike screen vectors $`e_1,e_2`$,
```math
 T(k,k)=\sum_{i=1}^2 \|F(k,e_i)\|^2\ge 0 .
```
In the squared-area case each term is positive since $`k,e_i`$ are independent. For the upper bounds any gauge group with this stress and data works. We use the field law
```math
 \mathrm{Ric}(\widehat g)=\Lambda\widehat g+\kappa u^2T ,
```
where $`\Lambda`$ is constant. We need no further field equation for uniqueness.

## 2. The clock equation and a null comparison

Put $p=du$, $`P=\mathrm{Ric}(g)/2-R(g)g/12`$. All differentiations and raising of indices use $g$. The equation above is equivalent to
```math
 \nabla_a p_b=-uP_{ab}+b_0u^3T_{ab}+h g_{ab},
 \qquad h=\frac{p_cp^c+\Lambda/3}{2u},\qquad b_0=\kappa/2.
```
Indeed the Schouten tensor of $u^{-2}g$ is $`P+u^{-1}\nabla^2u-|du|_g^2g/(2u^2)`$, obtained by substituting the connection change
$`-u^{-1}(\delta^a_b p_c+\delta^a_c p_b-g_{bc}p^a)`$.
See also [Gover and Nurowski, §2, equations (2.10)–(2.12)](https://arxiv.org/pdf/math/0405304#page=5) for the conformal method in the Einstein case. Given $`u,p,\Lambda`$ at one point, integrate along any path. This is a smooth first-order ordinary differential system where $u>0$, so at most one solution exists on the connected region.

On a $g$-affinely parametrized null geodesic with velocity $k$,
```math
 u''=-P(k,k)u+b_0 T(k,k)u^3 .
```
Knowing $u$ at **both ends** fixes its launch derivative. In fact for two positive candidates $u,v$ put $w=v/u$. Then
```math
 (u^2 w')'=b_0 T(k,k) u^4(w^3-w).
```
If $w=1$ at both ends, multiply by $w-1$ and integrate. The left gives $`-\int u^2(w')^2`$ while the right is nonnegative. Thus $w=1$ throughout. This scalar boundary problem needs no knowledge of $`\Lambda`$. For recovery one can vary the launch derivative to match the endpoint on the positive branch. Existence is assumed.

The second endpoint calibration can also come from the redshift of a test ray with known observer directions. Normalize those directions as $g$-unit vectors $V$. The physical unit velocities are $uV$, and $u^2k$ is affine for $`\widehat g`$ by the connection change above. Hence the observed frequency is proportional to $-u g(k,V)$ with the same proportionality constant at both ends. A frequency ratio and the first calibration give the second.

## 3. How much of the derivative is already known?

Use the convention $`[\nabla_a,\nabla_b]p_c=R_{abcd}p^d`$ on covectors, with
```math
 R_{abcd}=W_{abcd}+g_{ac}P_{bd}-g_{bc}P_{ad}-g_{ad}P_{bc}+g_{bd}P_{ac}.
```
Here $W$ is trace-free Weyl curvature. For $`C(S)_{abc}=\nabla_a S_{bc}-\nabla_b S_{ac}`$ define
```math
 \begin{aligned}
 D(p)_{abc}&=3(p_a T_{bc}-p_b T_{ac})
       +g_{bc}T_{ad}p^d-g_{ac}T_{bd}p^d,\\
 A(t)p&= W_{abcd}p^d-tD(p)_{abc},\qquad t=b_0u^2 .
 \end{aligned}
```
At fixed clock reading $u$ there is a linear equation
```math
 \boxed{A(t)p=-uC(P)+b_0u^3C(T).}
```
To check it, differentiate $h$ to obtain $`\nabla_a h=-P_{ad}p^d+tT_{ad}p^d`$. Differentiate the clock equation and antisymmetrize in the first two indices. The $Pp$ terms cancel the four non-Weyl terms displayed above. The remaining terms give the box. All coefficients are known after the first calibration.

### Kernel bounds

Identify covectors with vectors using $g$. Write $`N=\ker A(t)`$, with $t>0$. For $`p\in N`$, contract with $p^c$. The Weyl term vanishes by antisymmetry. The result is $`p_a T_{bd}p^d-p_b T_{ad}p^d=0`$. Thus every nonzero vector in $N$ is an eigenvector of the stress endomorphism, with the same eigenvalue throughout $N$ by linearity.

If $T(k,k)>0$ for every nonzero null $k$, no null vector lies in $N$. If $N$ had dimension at least two, it would therefore be spacelike. Take orthonormal $`e_1,e_2`$ in $N$ and a nonzero null $k$ perpendicular to both. Since $`A(t)e_i=0`$,
```math
 W(e_i,k,k,e_i)=3tT(k,k).
```
The sum over $i=1,2$ must vanish by Weyl trace-freeness in a null frame. This contradicts strict positivity. Hence $`\dim N\le 1`$.

Even without strict positivity, $`T\ne0`$ implies $`\dim N\le 2`$. Otherwise $`T-\lambda g`$ has rank at most one for the common eigenvalue $`\lambda`$. Rank zero is impossible by tracelessness. Thus $`T=\lambda g+c n\otimes n`$ for a nonzero covector $n$ and $`c\ne0`$, and $`N=\ker n`$. Choose two orthonormal spacelike vectors in this three-plane. In their Lorentzian orthogonal two-plane some null $k$ has $`n(k)\ne0`$, since its null lines span it. Now $`T(k,k)=c n(k)^2\ne0`$, again contradicting the trace identity.

### Choosing the ray before either clock is read

In the strict case one null endpoint fixes the remaining derivative provided the launch tangent $k$ does not annihilate the possible kernel line. We can avoid all such lines simultaneously, even before knowing $t$.

If $D$ is injective, a four-row minor of $A(t)$ has nonzero leading coefficient, so at most four values of $t$ can have a kernel. If $D$ has a kernel, its nonzero members must be timelike. Indeed the same eigenvector argument excludes null vectors, and for a unit spacelike member $e$, evaluation of $D(e)$ on $(e,k,k)$ with $k$ null perpendicular to $e$ gives $3T(k,k)>0$. Thus $`\ker D`$ is a timelike line, say spanned by $v$. Any eigenvector of the stress is either parallel to $v$ or perpendicular to it. Distinct eigenvalues give orthogonality, and a second independent eigenvector with its eigenvalue would give a null eigenvector in their span. On $`v^\perp`$, $D$ is injective, so a three-row minor there leaves at most three exceptional values of $t$. The timelike line itself pairs nontrivially with every null direction.

Only finitely many spacelike lines therefore need avoiding. Their orthogonality circles cannot cover the launch sky. Choose a short ray in any remaining direction. With both rates known, solve the boxed system and the one derivative condition for $p$. Under the weaker $`T\ne0`$ hypothesis we may instead choose up to two rays after finding $N$. Evaluations on null vectors span the dual of $N$ since null vectors span the full tangent space.

### Recovering the cosmological term

Differentiate the boxed system along a vector $X$ at launch. All terms are known from $u,p$ and the given fields except for the contribution $`h A(t)(g(X,\cdot))`$ from $`\nabla_X p`$. Choose $X$ making its coefficient nonzero, possible by the rank bounds. This gives $h$ and hence $`\Lambda`$, proving the strict bound and a preliminary three-rate bound. This step can use fourth derivatives of the representative metric. The result is an exact identifiability statement, with no noise guarantee.

### Two adaptive rates under a weaker hypothesis

We can go further unless the nonzero stress at launch has the pure radiation form $`T=c\,n\otimes n`$ with $n$ null. The only new case is $`\dim N=2`$. Then $D$ is injective on $N$ under this exclusion. Indeed for nonzero $`v\in N`$ with $D(v)=0$, let $`\sigma`$ be its stress eigenvalue. The defining equation of $D$ forces each column of $`3T+\sigma g`$ to be proportional to $v$, hence $`3T+\sigma g=c\,v\otimes v`$ by symmetry. Here $`c\ne0`$ by tracelessness and $`T\ne0`$. Tracing gives $`4\sigma=c\,g^{-1}(v,v)`$. If $v$ is null this is the excluded case. Otherwise the $`\sigma`$ eigenspace is one-dimensional, impossible because it contains $N$.

After one rate, solve the boxed linear system as $`p=p_0+v`$ with $`v\in N`$. Differentiate it as above, but keep $h$ as an independent unknown. Along each $X$ the only terms beyond known affine functions of $v$ are
```math
 h A(t)(g(X,\cdot))-2b_0u\,v(X)D(v).
```
Indeed the quadratic comes from differentiating $t$, while $`\nabla_Xp`$ is prescribed by the clock equation. Pick $X$ annihilated by $N$ with $`g(X,\cdot)\notin N`$. Such an $X$ exists since otherwise the two-plane $N$ would equal its orthogonal complement, impossible in Lorentzian signature. This determines $h$ as an affine function of $v$. Using all $X$ now expresses $`v\otimes D(v)`$ as an affine function of $v$.

Apply a left inverse of $D$ on $N$ to the second factor, extending the inverse linearly to the ambient space. Thus every quadratic monomial in the two coordinates of $v$ equals an affine function on the candidate set. Repeated substitution reduces all polynomials to the span of three functions. There can be **at most three candidates**, since polynomials interpolate arbitrary values on any finite set of distinct points by products of linear separators. Choose one null direction separating their evaluations, avoiding finitely many proper plane sections of the sky. Its endpoint clock picks the correct derivative by section 2, giving uniqueness.

### Pure radiation also needs at most two rates

Suppose $`T=c\,n\otimes n`$ with $n$ null and $`c\ne0`$, and $`\dim N=2`$. All eigenvalues vanish, so $N$ is contained in $`n^\perp`$. The preceding argument still gives an affine formula for $`v\otimes D(v)`$. If $D$ is injective on $N$ the result already follows. Otherwise the column argument forces its kernel on $N$ to be exactly the line spanned by $n$. Write $v=a n+d e$ with $e$ a unit spacelike covector in $N$ orthogonal to $n$. Since $`D(e)\ne0`$, the products $d^2,ad$ are affine functions of $a,d$. Thus $d$ takes finitely many values. If the expression for $d^2$ contains $a$ with nonzero coefficient, solve for $a$ and substitute in the other equation to give a genuine cubic in $d$. Otherwise a quadratic suffices.

Crucially $a$ is bounded by the known data. For four independent null directions take short affine segments in both senses from launch of parameter length $L$. On these segments the null equation gives $`|u''|\le M`$ whenever $`0\lt u\le u(0)`$, with known $M$. A derivative of magnitude greater than $ML+u(0)/L$ would in the decreasing sense force $u$ through zero before length $L$, since the slope stays below $-u(0)/L$ until then. Thus all components of $p$ are bounded.

Choose a null covector $l$ orthogonal to $e$ with $g^{-1}(l,n)=-1$. Up to time orientation take the null launch tangent dual to $`n+\delta e+\delta^2 l/2`$. Then $`v(k)=d\delta-a\delta^2/2`$. For sufficiently small known $`\delta>0`$, different possible $d$ give disjoint ranges by the bound on $a$. At fixed $d$ the reading separates all $a$. This proves the two-rate bound even in this case.

### The two locations can always be chosen in advance

We finish the weaker case by removing the dependence of the chosen ray on the first reading. It suffices that the numerical choices of $t$ requiring exceptional handling are finite. For each such $t$ the launch value $`u=\sqrt{t/b_0}`$ is already specified for that calculation. We can therefore predict the finite list of differences to separate, or the kernel line to avoid, before taking either reading. Impossible data at an exceptional value impose no restrictions.

If $D$ is injective, the four-row minor argument already gives this finiteness. If $`\ker D`$ contains a non-null vector, the column calculation above shows that its eigenspace is that single line, and $D$ has no other kernel direction. Every possible kernel vector of $A(t)$ outside the line lies in its orthogonal complement. On that three-dimensional space $D$ is injective, so again only finitely many $t$ can contribute additional directions. Avoid orthogonality to the fixed line as well.

Only pure radiation remains. In that case every kernel lies in $`n^\perp`$ and **at most one positive value of $t$ admits a spacelike kernel vector**. Indeed if $`p_i`$ are unit spacelike kernel vectors at $`t_1\ne t_2`$, then for null $k$ the Weyl symmetries give
```math
 3t_2 c\,g(p_1,p_2)n(k)^2
 =W(p_1,k,k,p_2)=W(p_2,k,k,p_1)
 =3t_1 c\,g(p_1,p_2)n(k)^2.
```
Here we again identify the covectors with their metric duals. Hence the two vectors are orthogonal. Take a null $k$ perpendicular to both with $`n(k)\ne0`$, using the second null line in their orthogonal plane. The Weyl trace equation would give $`3(t_1+t_2)c\,n(k)^2=0`$, impossible.

Find that exceptional value, if present, by rank tests on $A(t)$ restricted to $`n^\perp`$, factoring out the line of $n$ in the domain if $`W_{abcd}n^d=0`$. Everywhere else only that line could remain. For the exceptional value choose the separating direction above. It can always be chosen to pair nontrivially with $n$, including in the case with bounded $a$ and finitely many $d$. In that case $`n(k)=-\delta^2/2`$ up to time orientation. This proves the two fixed location claim whenever the stress is nonzero somewhere.

## 4. Why one calibration can fail even with full transport data

Use the [homogeneous Yang–Mills solution](gaugesky.md#6-the-same-loss-with-an-ordinary-yangmills-field) of [Bielefeld and Caldwell, equations (5)–(8)](https://arxiv.org/pdf/1503.05222#page=2) in conformal coordinates. Take $f''+2f^3=0$, $C=f'^2+f^4>0$, on a short interval with $`ff'\ne0`$. Fix the **same** potential $`A_i=fT_i`$, $`A_0=0`$ for both solutions and set
```math
 \widehat g_\pm=a_\pm^2(-d\eta^2+dx^2),\quad
 a_\pm=a_*\pm\sqrt{\kappa C/2}\,(\eta-\eta_*).
```
For any chosen calibration time $`\eta_*`$ take $`a_*`$ large enough to keep both positive throughout. Both metrics obey the Einstein–Yang–Mills equations with $`\Lambda=0`$ since $a''=0$ and $`a'^2=\kappa C/2`$. Their light cones, unparametrized null paths, full gauge transport on every labelled path and positive gauge area metric coincide. Even the clock rates everywhere on the entire slice $`\eta=\eta_*`$ coincide. Yet at the calibrated event the two future comoving expansions are $`3a_\pm'/a_*^2`$ with opposite signs. The future velocity is selected by the unique timelike stress eigenline. Thus a single rate cannot suffice in the worst case.

## 5. When there need be no field at all

Four independent null tangents and their short endpoints, together with the launch calibration, determine $p$ by section 2. For known $`\Lambda`$ this suffices. Otherwise take a point $z$ strictly inside one of the four ray segments. We know $u$ on that segment. Launch a new null ray from $z$ in a different direction, with one new endpoint calibration. It fixes the transverse derivative there.

Indeed for two candidates with the same first five readings the difference of their gradients along the original ray satisfies
```math
 \nabla_k(p_2-p_1)=(h_2-h_1)g(k,\cdot).
```
It vanishes at launch, so it has the form $`c\,g(k,\cdot)`$. Consequently
```math
 c'=c\,u'/u+(\Lambda_2-\Lambda_1)/(6u),\qquad
 (c/u)'=(\Lambda_2-\Lambda_1)/(6u^2).
```
Distinct null directions pair nontrivially. Equality of the new transverse reading therefore forces $c(z)=0$, proving $`\Lambda_2=\Lambda_1`$ and uniqueness.

For sharpness take the flat representative $g$ on a small bounded ball and the zero connection. For constant $a>0$, covector $B$ and scalar $d$, put
```math
 u(x)=a+B(x)+d g(x,x),\qquad \Lambda=12ad-3g^{-1}(B,B).
```
Direct substitution gives $`\nabla^2u=2d g=h g`$. A six-dimensional open family stays positive on the ball. With fixed $`\Lambda`$ solve for $d$ and use a five-dimensional open family, shrinking the ball if necessary. Each rate is a smooth scalar function of the parameters. Even for adaptive choices, start on a connected open parameter patch. At each stage the preceding answers fix the next query. If its value is constant locally, retain that patch. Otherwise take a point with nonzero differential and retain a connected local level patch of codimension one. After fewer readings than the initial dimension there are distinct candidates left. They give different metrics on the labelled ball. This proves both lower bounds.

Run **python3 -I -B metric/check_gaugelight.py** for [exact checks](check_gaugelight.py) and [results](gaugelight_results.txt). These calculations test the identities and examples. The general uniqueness arguments are analytical. We make no priority claim.
