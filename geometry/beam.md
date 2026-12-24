# A detector wave that carries a full SU(3) field

**There are exact positive examples.** The five-level detector can obey its own wave equation and produce a noncommuting solution of the source-free Yang–Mills equation on a spacetime region. In the example below, two field components at a **single event** generate all eight rotations of the fine triplet. Two pulses can record which path a probe took, even though either member of an entangled pair looks completely random.

The linear gauge wave itself belongs to the classical family of [Coleman](https://www.sciencedirect.com/science/article/pii/0370269377903446). The question here is whether it can come from the particular detector dynamics, with no independent gauge connection in the construction. We give the settings explicitly. This is a mathematical example with no claim of priority.

The [coupled solution](../metric/beam.md) includes the stress of both the wave and the settings after an Einstein action is supplied.

## 1. The settings

Use the [metric and splitting model](README.md) on a flat background

$$
ds_{\rm spacetime}^2=-2\,du\,dv+dx^2+dy^2 .
$$

The labels 1 and 2 are coarse, 3 through 5 fine. Write $E_{ij}$ for a matrix unit. Use units in which the displayed transverse coordinates and exponential arguments are dimensionless. Fix

$$
T=E_{13}-E_{31},\quad P=\operatorname{diag}(p,q,p,p+1,p+1),
\quad p=\frac{-1+1/\sqrt5}{2},\quad q=-4p-2 .
$$

Here $P$ is a generator, distinct from the band projector. It is traceless and commutes with $T$. Their Frobenius norms squared are both two. The normalization of $P$ is convenient for the gravity calculation.

Take two smooth complex row vectors $a(u), b(u)$ with entries indexed by $j=4,5$, and define

$$
N(u)=2\sum_{j=4,5}\big(a_j(u)E_{3j}+b_j(u)E_{1j}\big),\qquad
G(u)=I+\int_{u_0}^u N(w)\,dw .
$$

Every product $N(w)N(u)$ is zero. Thus $G^{-1}G'=N$ and $\det G=1$. Choose any two real functions $s,\theta$ of $u,x,y$ for which $s+i\theta$ is holomorphic in $x+iy$ at each $u$. Set

$$
g=G(u)e^{\theta T}e^{sP},\qquad
h=(g^{-1})^\dagger g^{-1}.
$$

The moving split is given by the first two and last three columns of $g$. This is an allowed point of the original setting space. Complex amplitudes, the split, the wave-map action and the choice of initial motion are inputs. The arithmetic does not determine this preparation.

## 2. The full setting equation

Write $\Theta=g^{-1}dg$. For $i=x,y$,

$$
\Theta_i=T\,\partial_i\theta+P\,\partial_i s .
$$

Its block anti-Hermitian projection is zero. The two derivatives are combinations of commuting normal matrices, each commuting also with the other's adjoint. Because the fields are independent of $v$, the null derivatives do not contribute to the wave-map tension. Only the transverse directions remain.

This solves the equations against **all** compactly supported variations. For $\delta g=g\epsilon$, the change in $\Theta_i$ is $\partial_i\epsilon+[\Theta_i,\epsilon]$. The kinetic pairing uses the real Frobenius product after discarding the block anti-Hermitian part. Since $\Theta_i$ is already perpendicular to that part, we may pair with the full variation. The bracket contributes zero by $[\Theta_i^\dagger,\Theta_i]=0$. The derivative term vanishes after integration by parts because both $s$ and $\theta$ are harmonic. The term paired with $\partial_v\epsilon$ has a $v$-independent coefficient, so it too integrates to zero. This tests the full 36 settings.

## 3. The measured field

Write $K(z)=\sum_{j=4,5}(z_j E_{3j}-\bar z_j E_{j3})$. In the $u$ direction, in addition to the two horizontal derivative terms, the Maurer–Cartan form contains

$$
e^{-sP}e^{-\theta T}N e^{\theta T}e^{sP}
=2e^s\sum_{j=4,5}\left[
(a_j\cos\theta+b_j\sin\theta)E_{3j}
+(b_j\cos\theta-a_j\sin\theta)E_{1j}\right] .
$$

Projecting onto the block anti-Hermitian part gives

$$
A=\Phi\,du,\qquad
\Phi=e^s\big(\cos\theta\,K(a)+\sin\theta\,K(b)\big).
$$

This conclusion holds up to an exact central phase under the [second comparison law](local.md) as well. Indeed $G^{-1}$ fixes the first two coordinate vectors and $e^{\theta T}$ is unitary. The resting upper block of $h$ is $\operatorname{diag}(e^{-2ps},e^{-2qs})$. Both phase functions depend only on the same real variable $s$, so $f\,dr$ is an exact differential on this patch. It leaves curvature and relative transport between common endpoints unchanged.

For this potential $F_{iu}=\partial_i\Phi$ for the two transverse indices and all other independent entries vanish. The vacuum equation reduces to $\Delta_\perp\Phi=0$. The commutator in the divergence vanishes because $F^{u\nu}=0$. The two scalar profiles in $\Phi$ are real and imaginary parts of $e^{s+i\theta}$, so the equation holds identically.

Two convenient choices are

* $s+i\theta=x+iy$, giving a smooth exponential and trigonometric profile.
* $s+i\theta=\log(x+iy)$ on a patch avoiding the origin with a chosen branch, giving the linear plane wave $\Phi=x K(a)+y K(b)$. The potential itself extends across zero. This particular setting formula need not.

A finite-energy pulse on the entire transverse plane is not asserted. In the linear example the gauge energy density is constant across that plane at a fixed retarded time.

## 4. Noncommutation at one point

Take $a=m(u)(1,0)$ and $b=m(u)(i,1)$ for real $m$. Define

$$
J_{ij}=E_{ij}-E_{ji},\quad I_{ij}=i(E_{ij}+E_{ji}),\quad H_{ij}=i(E_{ii}-E_{jj}),\qquad
A_1=J_{34},\quad A_2=I_{34}+J_{35}.
$$

At any event with $m\ne0$ the two transverse curvatures in the linear example are $mA_1,mA_2$. The exponential example gives an invertible real recombination. In either case

$$
[A_1,A_2]=2H_{34}-J_{45},\qquad
[A_1,[A_1,A_2]]=-4I_{34}-J_{35}.
$$

The second identity and $A_2$ isolate $I_{34}$ and $J_{35}$. Their brackets with the available generators give $H_{34}, I_{35}, H_{35}, J_{45}, I_{45}$. This is the whole $\mathfrak{su}(3)$. The squared norm of the first commutator is 10. Conjugation cannot turn it into zero.

Infinitesimal rectangular loops put both curvature values in the restricted holonomy algebra. Their brackets therefore put the full algebra there. After removing the exact central term every potential is confined to that same fine block, so the connected local holonomy is **exactly $SU(3)$**. This concerns rotations obtained by parallel transport, with no identification of the three states as physical quarks.

The field is still special. It is null and has a common $du$ factor, so $F\wedge F=0$. The background depends on at most three independent variables, and this lift is singular in the sense of the [acceleration theorem](propagation.md). For example the relative block scale pairs trivially under the original contraction. For the modified law there are still invisible tangents, since the $T$ contraction sees at most twelve directions, the $P$ contraction only the extra central term, and the $u$ contraction at most twelve more. This construction does not give arbitrary vacuum data or a general nonlinear scattering law.

## 5. A two-path signal with no discarded runs

Use the linear profile and two separated pulses of $m$ each with integral one in $u$. The probe stays at $(\pi/2,0)$ for one pulse and $(0,\pi/\sqrt2)$ for the other. Exchange the order of the two positions between the arms. Route both paths through the same logarithm patch in the field-free gaps. Give them common endpoints and the same sufficiently large positive $dv/du$ to make both paths timelike. Assume no other coupling to the probe.

Up to a common endpoint phase the two elementary transports on the triplet are

$$
U=\exp(-\pi A_1/2)=I-A_1+A_1^2,\qquad
V=\exp(-\pi A_2/\sqrt2)=I+A_2^2 .
$$

Here $A_1^3=-A_1$ and $A_2^3=-2A_2$. The first rotation swaps the 3 and 4 labels up to signs, the second swaps 4 and 5 up to phases. Therefore $UV$ and $VU$ have no common nonzero matrix position and

$$
\operatorname{tr}((UV)^\dagger VU)=0 .
$$

Start with the [maximally entangled fine pair](../joint/interferometer.md) and apply the transport to its first member. The two final joint states have overlap zero by the trace identity. Each member alone is still $I_3/3$ on either arm. The unsorted balanced output is $1/2$ at every imposed path phase. Using the same order on both arms instead gives full contrast in the ideal experiment. These are simulator predictions. No experiment is reported.

The [checks](check_beam.py) verify the matrices, the two independent transverse harmonic factors, the full Lie span and the pulse readout. See the [results](beam_results.txt).
