# A detector wave that carries a full SU(3) field

**There are exact positive examples.** The five-level detector can obey its own wave equation and produce a noncommuting solution of the source-free Yang–Mills equation on a spacetime region. In the first example, two field components at a **single event** generate all eight rotations of the fine triplet. Two pulses can record which path a probe took, even though either member of an entangled pair looks completely random. [Section 6](#6-can-the-same-method-reach-both-blocks-and-the-relative-phase) gives a second wave with all twelve directions of the paired group.

The linear gauge wave itself belongs to the classical family of [Coleman](https://www.sciencedirect.com/science/article/pii/0370269377903446). The question here is whether it can come from the particular detector dynamics, with no independent gauge connection in the construction. We give the settings explicitly. This is a mathematical example with no claim of priority.

The [coupled solution](../metric/beam.md) includes the stress of both the wave and the settings after an Einstein action is supplied.

## 1. The settings

Use the [metric and splitting model](README.md) on a flat background

```math
ds_{\rm spacetime}^2=-2\,du\,dv+dx^2+dy^2 .
```

The labels 1 and 2 are coarse, 3 through 5 fine. Write $`E_{ij}`$ for a matrix unit. Use units in which the displayed transverse coordinates and exponential arguments are dimensionless. Fix

```math
T=E_{13}-E_{31},\quad P=\mathrm{diag}(p,q,p,p+1,p+1),
\quad p=\frac{-1+1/\sqrt5}{2},\quad q=-4p-2 .
```

Here $P$ is a generator, distinct from the band projector. It is traceless and commutes with $T$. Their Frobenius norms squared are both two. The normalization of $P$ is convenient for the gravity calculation.

Take two smooth complex row vectors $a(u), b(u)$ with entries indexed by $j=4,5$, and define

```math
N(u)=2\sum_{j=4,5}\big(a_j(u)E_{3j}+b_j(u)E_{1j}\big),\qquad
G(u)=I+\int_{u_0}^u N(w)\,dw .
```

Every product $N(w)N(u)$ is zero. Thus $G^{-1}G'=N$ and $`\det G=1`$. Choose any two real functions $`s,\theta`$ of $u,x,y$ for which $`s+i\theta`$ is holomorphic in $x+iy$ at each $u$. Set

```math
g=G(u)e^{\theta T}e^{sP},\qquad
h=(g^{-1})^\dagger g^{-1}.
```

The moving split is given by the first two and last three columns of $g$. This is an allowed point of the original setting space. Complex amplitudes, the split, the wave-map action and the choice of initial motion are inputs. The arithmetic does not determine this preparation.

## 2. The full setting equation

Write $`\Theta=g^{-1}dg`$. For $i=x,y$,

```math
\Theta_i=T\,\partial_i\theta+P\,\partial_i s .
```

Its block anti-Hermitian projection is zero. The two derivatives are combinations of commuting normal matrices, each commuting also with the other's adjoint. Because the fields are independent of $v$, the null derivatives do not contribute to the wave-map tension. Only the transverse directions remain.

This solves the equations against **all** compactly supported variations. For $`\delta g=g\epsilon`$, the change in $`\Theta_i`$ is $`\partial_i\epsilon+[\Theta_i,\epsilon]`$. The kinetic pairing uses the real Frobenius product after discarding the block anti-Hermitian part. Since $`\Theta_i`$ is already perpendicular to that part, we may pair with the full variation. The bracket contributes zero by $`[\Theta_i^\dagger,\Theta_i]=0`$. The derivative term vanishes after integration by parts because both $s$ and $`\theta`$ are harmonic. The term paired with $`\partial_v\epsilon`$ has a $v$-independent coefficient, so it too integrates to zero. This tests the full 36 settings.

## 3. The measured field

Write $`K(z)=\sum_{j=4,5}(z_j E_{3j}-\bar z_j E_{j3})`$. In the $u$ direction, in addition to the two horizontal derivative terms, the Maurer–Cartan form contains

```math
e^{-sP}e^{-\theta T}N e^{\theta T}e^{sP}
=2e^s\sum_{j=4,5}\left[
(a_j\cos\theta+b_j\sin\theta)E_{3j}
+(b_j\cos\theta-a_j\sin\theta)E_{1j}\right] .
```

Projecting onto the block anti-Hermitian part gives

```math
A=\Phi\,du,\qquad
\Phi=e^s\big(\cos\theta\,K(a)+\sin\theta\,K(b)\big).
```

This conclusion holds up to an exact central phase under the [second comparison law](local.md) as well. Indeed $G^{-1}$ fixes the first two coordinate vectors and $`e^{\theta T}`$ is unitary. The resting upper block of $h$ is $`\mathrm{diag}(e^{-2ps},e^{-2qs})`$. Both phase functions depend only on the same real variable $s$, so $`f\,dr`$ is an exact differential on this patch. It leaves curvature and relative transport between common endpoints unchanged.

For this potential $`F_{iu}=\partial_i\Phi`$ for the two transverse indices and all other independent entries vanish. The vacuum equation reduces to $`\Delta_\perp\Phi=0`$. The commutator in the divergence vanishes because $`F^{u\nu}=0`$. The two scalar profiles in $`\Phi`$ are real and imaginary parts of $`e^{s+i\theta}`$, so the equation holds identically.

Two convenient choices are

* $`s+i\theta=x+iy`$, giving a smooth exponential and trigonometric profile.
* $`s+i\theta=\log(x+iy)`$ on a patch avoiding the origin with a chosen branch, giving the linear plane wave $`\Phi=x K(a)+y K(b)`$. The potential itself extends across zero. This particular setting formula need not.

A finite-energy pulse on the entire transverse plane is not asserted. In the linear example the gauge energy density is constant across that plane at a fixed retarded time.

## 4. Noncommutation at one point

Take $a=m(u)(1,0)$ and $b=m(u)(i,1)$ for real $m$. Define

```math
J_{ij}=E_{ij}-E_{ji},\quad I_{ij}=i(E_{ij}+E_{ji}),\quad H_{ij}=i(E_{ii}-E_{jj}),\qquad
A_1=J_{34},\quad A_2=I_{34}+J_{35}.
```

At any event with $`m\ne0`$ the two transverse curvatures in the linear example are $`mA_1,mA_2`$. The exponential example gives an invertible real recombination. In either case

```math
[A_1,A_2]=2H_{34}-J_{45},\qquad
[A_1,[A_1,A_2]]=-4I_{34}-J_{35}.
```

The second identity and $`A_2`$ isolate $`I_{34}`$ and $`J_{35}`$. Their brackets with the available generators give $`H_{34}, I_{35}, H_{35}, J_{45}, I_{45}`$. This is the whole $`\mathfrak{su}(3)`$. The squared norm of the first commutator is 10. Conjugation cannot turn it into zero.

Infinitesimal rectangular loops put both curvature values in the restricted holonomy algebra. Their brackets therefore put the full algebra there. After removing the exact central term every potential is confined to that same fine block, so the connected local holonomy is **exactly $SU(3)$**. This concerns rotations obtained by parallel transport, with no identification of the three states as physical quarks.

The field is still special. It is null and has a common $du$ factor, so $`F\wedge F=0`$. The background depends on at most three independent variables, and this lift is singular in the sense of the [acceleration theorem](propagation.md). In fact, contracting the original curvature with $P$ gives block commutators with a diagonal matrix. Only the pairs 12, 34 and 35 have unequal diagonal values within a block. This gives at most six real directions plus one possible central correction. The $T$ and $u$ contractions each have rank at most twelve, so together the three contractions have rank at most 31 out of 36. This construction does not give arbitrary vacuum data or a general nonlinear scattering law.

## 5. A two-path signal with no discarded runs

Use the linear profile and two separated pulses of $m$ each with integral one in $u$. The probe stays at $`(\pi/2,0)`$ for one pulse and $`(0,\pi/\sqrt2)`$ for the other. Exchange the order of the two positions between the arms. Route both paths through the same logarithm patch in the field-free gaps. Give them common endpoints and the same sufficiently large positive $dv/du$ to make both paths timelike. Assume no other coupling to the probe.

Up to a common endpoint phase the two elementary transports on the triplet are

```math
U=\exp(-\pi A_1/2)=I-A_1+A_1^2,\qquad
V=\exp(-\pi A_2/\sqrt2)=I+A_2^2 .
```

Here $`A_1^3=-A_1`$ and $`A_2^3=-2A_2`$. The first rotation swaps the 3 and 4 labels up to signs, the second swaps 4 and 5 up to phases. Therefore $UV$ and $VU$ have no common nonzero matrix position and

```math
\mathrm{tr}((UV)^\dagger VU)=0 .
```

Start with the [maximally entangled fine pair](../joint/interferometer.md) and apply the transport to its first member. The two final joint states have overlap zero by the trace identity. Each member alone is still $`I_3/3`$ on either arm. The unsorted balanced output is $1/2$ at every imposed path phase. Using the same order on both arms instead gives full contrast in the ideal experiment. These are simulator predictions. No experiment is reported.

## 6. Can the same method reach both blocks and the relative phase?

**Yes.** A second solution generates the entire connected group $`S(U(2)\times U(3))`$ by local transport. It works even with the added phase coefficient set to zero. Here the relative rotation appears in the original metric law itself.

Use the same $`T=E_{13}-E_{31}`$. Replace the diagonal transverse generator with $iT$, a Hermitian off-block matrix. Write $`\pi`$ for the projection onto the block anti-Hermitian part. Define

```math
\begin{aligned}
M &=\tfrac53(2E_{14}-iE_{15}-2E_{23})-\tfrac54 i E_{53}
+\tfrac{25}7 i E_{13},\\
z &=x+iy-\tfrac{25}{14}i\,b(u),\qquad
g=\exp(b(u)M)\exp(zT).
\end{aligned}
```

Here $b$ is any smooth real function, independent of the earlier row vector notation. The matrices $T,iT$ are orthogonal commuting normal generators with squared norms two. As in section 2, their transverse derivatives solve the full setting equation. The first two columns of $`\exp(-bM)`$ are unchanged from identity. Consequently the resting upper metric is $`\mathrm{diag}(\cosh(2\mathrm{Im} z),1)`$ and the extra central phase is again exact.

The term $`z_uT`$ is horizontal. The measured potential, up to that exact phase, is

```math
A=b'(u)\,\pi(C(z))\,du,\qquad C(z)=e^{-zT}M e^{zT}.
```

Every entry of $C$ is holomorphic in $z$. The real-linear projection $`\pi`$ therefore has harmonic components. This proves the vacuum equation, just as in section 3.

Choose an event with $b'=1$, $`\mathrm{Im}z=0`$, $`\cos x=3/5`$, $`\sin x=4/5`$. Then

```math
C'(z)=[C(z),T],\qquad
F_{xu}=\pi(C')=J_{21}+J_{34}+i(E_{11}-E_{33}),\qquad
F_{yu}=\pi(iC')=I_{21}+I_{34}+J_{35}.
```

The [exact check](check_beam.py) produces **12 independent Lie words including the starting pair** by integer elimination modulo 101. The relative central component can also be seen directly in the two block traces of $`F_{xu}`$, which are $i$ and $-i$. The full connection lies in the 12-dimensional paired algebra, so the rank certificate proves equality. Both curvature values belong to the local holonomy algebra by infinitesimal loops. This gives the whole connected group on every sufficiently small neighborhood of the chosen event.

The number 12 is stable under small changes in the coefficients. At the same real value of $z$, take any traceless complex matrix $M$ whose first two columns vanish. The preceding harmonic and exact-phase arguments still apply. The determinant of the selected Lie words in a fixed real basis is polynomial in the real and imaginary parts of $M$. Since it is nonzero here, full rank holds on an open dense subset of this family. For the orthogonality used in the gravity calculation take $`z=x+iy-b(u)\mathrm{tr}(T^\dagger M)/2`$ and choose the event on the shifted coordinates accordingly.

This is a result about **transport around loops in spacetime** on one actual detector solution. The [original moving-plane calculation](../joint/README.md) instead varied the measurement settings freely. The existence of one such solution supplies neither a selection principle for these settings nor a particle spectrum. The field is still null. A [coupled version](../metric/beam.md#both-blocks-in-the-coupled-model) retains the full holonomy.

The checks verify the two constructions, their Lie spans and the pulse readout. See the [results](beam_results.txt).
