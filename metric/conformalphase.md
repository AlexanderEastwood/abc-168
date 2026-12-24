# Can we leave the spacetime volume unspecified?

**Yes for selecting the action, under a stronger local test of which waves can meet.** Require just a real Lorentzian light cone for the curvature triple. There is no prescribed function selecting volume, and we do not require the complex curvature to give a real volume in any fixed convention. In the normalized holomorphic chiral class, the ability to continue arbitrarily weak versions of the [separated incoming pulses](preparation.md) through their meeting, with the regularity specified there, forces the Einstein action locally.

This proof trades a pointwise assumption for one on a neighborhood. It eliminates an unknown phase using the curvature of a conformally related metric. It does **not** identify the units a clock couples to. Even after the action is fixed, the [clock counterexample](realscale.md) still applies.

## 1. Two ways to state the test

Use the [same normalized spectral densities](waverigidity.md#1-what-we-assume) with $`d_A(PF)=0`$, $`P=f_X`$ and $`U=3X/\mathrm{tr}X-I`$. Work locally near de Sitter of radius one. The three curvature forms must span the chiral two-forms of some real Lorentzian metric. Only the conformal class is specified. We use no matter sources. Assume either of these conditions.

* **Preparation.** For each mixture in Section 2 there is a sequence of nonzero amplitudes tending to zero admitting smooth continuations as in [the pulse test](preparation.md#3-what-continuation-is-needed). A converging real representative of the conformal class suffices.
* **Local response.** For each such mixture there are exact solutions on a neighborhood fixed along that sequence about the meeting event $p$, approaching the background connection and conformal structure smoothly, with $`U_t/t\to V`$ through five spacetime derivatives, where $V$ is the specified sum of the individual first variations throughout that neighborhood. It suffices for the unscaled connection and a real representative to converge in $C^{10}$. The neighborhoods and sequences can depend on the mixture. In particular this holds if the exact individual analytic wave families can be combined to first order as **germs**.

Preparation implies local response by the [propagation estimate](preparation.md#4-the-equations-force-the-sum). The converse for the Einstein member comes from the [local analytic construction](tangents.md) for analytic profiles and the [smooth evolution argument](preparation.md#5-consequences-and-limitations) for separated pulses. Only the sufficiency direction uses an Einstein initial value problem.

**Result.** With the nonzero normalized quadratic response specified above, either assumption implies, near $X=I$,

```math
 f(X)=f_E(X)=2\,\mathrm{tr}X-\tfrac23(\mathrm{tr}\sqrt X)^2 .
```

Undoing normalization permits the usual overall factor and trace term. The test assumes stationary chiral dynamics from the start. It does not infer those dynamics from information conservation.

## 2. Six real input families

Use the three directions $+z,-z,+x$ and the corresponding matrices $`M_j=v_jv_j^{\mathsf T}`$ from [the earlier eight-family argument](waverigidity.md#5-eight-fixed-families-in-three-directions-suffice). The profiles are **different** here. Write $`k_j=du_j(p)=e^0-d_j\cdot e`$ with propagation direction $`d_j`$. The first variations in a background frame are [the exact wave profiles](preparation.md#1-an-incoming-pulse-with-two-independent-polarizations)

```math
 V_j=4(h'_j-i b'_j)M_j/r_j
```

in each wave's adapted frame, with analytic frame changes into one common frame. Choose $q$ a short timelike step from $p$ along the central background geodesic so each $`u_j(q)\ne0`$. Use an analytic coordinate ball containing the segment. For the pulse version choose $q$ inside the region where the cutoffs are identically one. After the construction it suffices that the response near $p$ agrees with the germs of the analytic profiles below.

Use arbitrary real linear combinations of the following **six** variations. The same phase $`\lambda=(3+4i)/5`$ specifies the real polarization functions on every ray. A dash means no input is needed. There is no claim that six is minimal. The count concerns input families, with a continuum of mixtures and exact limiting data.

| Direction | Value | First derivative | Second derivative | Third derivative |
|---|---|---|---|---|
| $+z$ | $`\lambda`$ | — | $`\lambda`$ | $`\lambda`$ |
| $-z$ | $`\lambda`$ | $`\lambda`$ | — | — |
| $+x$ | $`\lambda`$ | — | — | — |

Use $`h-i b=\lambda u/4`$ for a value profile. For a derivative of order $`l\ge1`$ take

```math
 h-i b=\frac{\lambda\,u^{l+1}}{4(l+1)!}\left(1-\frac{u}{u_j(q)}\right)^6 .
```

At $p$, all derivatives below order $l$ vanish and the leading derivative is $`\lambda k_j^{\otimes l}\otimes M_j`$. At $q$ these derivative profiles have zero variation through order four. Thus varying their coefficients changes neither the value of $V$ at $p$ nor its derivatives through order four at $q$. This extra point is how we separate changes in the unknown phase from changes due to the interaction.

## 3. A complex metric fixed by the curvature

In a matched frame write

```math
 F=-R(U)\Sigma(h),\qquad R(U)=\frac{3\sqrt{I+U}}{\mathrm{tr}\sqrt{I+U}},
 \qquad h=e^{i\varphi}g
```

with $g$ real and $`\varphi`$ real near zero. Here $h$ denotes a metric, distinct from the profile functions. Indeed the coefficient matrix in a chiral coframe times its transpose is proportional to $I+U$. The orthogonal factor of the matrix square root can be removed by internal gauge, and the nonzero complex scalar multiplying the two-forms can be absorbed into the metric. Its modulus fixes our auxiliary real representative $g$. Its phase is $`\varphi`$. Both then converge to their background values. In a common background-matched coframe the polar gauge transformation tends to the identity in $C^9$ from the unscaled convergence. Thus conjugation preserves the specified limit $`U_t/t\to V`$ in $C^5$. This construction uses only the conformal reality assumption. In particular there is **no** assumed relation between $`\varphi`$ and $U$ alone.

Set $D=(I-P/2)R-I$. If $`f\ne f_E`$ as a germ, the [first nonzero homogeneous term](realscale.md#3-the-two-possible-departures) $`D_n`$ has degree $`n\ge2`$ and is holomorphic, symmetric and traceless. Indeed if the first difference on the trace-three slice has degree $n+1$, Euler homogeneity puts the trace of the gradient difference one degree above its leading traceless part. Put $`Z=D_n(V)`$. We have $`D(U_t)/t^n\to Z`$ in $C^5$.

Let $`\Gamma`$ denote the chiral Levi-Civita connection of $h$. The same [invertible closure equation](waverigidity.md#2-where-the-first-departure-would-enter) works complex linearly. Namely $`d_A[(I+D)\Sigma(h)]=0`$ gives

```math
 (A-\Gamma)/t^n\longrightarrow a,\qquad
 \epsilon_{ijk}a_j\wedge\Sigma_k=-(\nabla Z_{ij})\wedge\Sigma_j
```

through four derivatives, with background quantities on the right. Consequently the difference of curvatures divided by $t^n$ tends to $`d_{\Gamma_0}a`$ through three derivatives.

Use the Schouten tensor $`\mathsf P(h)=(\mathrm{Ric}(h)-\mathrm{Scal}(h)h/6)/2`$ and define

```math
 S=\mathsf P(h)-h/2 .
```

Consider curvature in the adapted frame of $h$. Its two chiral bases are the complex rescalings of the two real-metric chiral bases. Do not conjugate the common rescaling. The opposite block of $F(A)$ is zero and its same-chirality trace is $-3$. Those two pieces for $`F(\Gamma)`$ determine the trace-free Ricci tensor and scalar curvature by the [block calculation](waverigidity.md#6-recovering-the-density-and-the-metric), also over the complex numbers. More explicitly, for Riemann blocks $`E=\mathcal R_{EE}`$, $`N=\mathcal R_{BB}`$ and $`H=\mathcal R_{EB}`$ the opposite block is

```math
 \beta=\tfrac12[-N-E+i(H^{\mathsf T}-H)].
```

Its symmetric and antisymmetric parts recover $E+N$ and $`H^{\mathsf T}-H`$, and the same-chirality trace gives $`(\mathrm{tr}E-\mathrm{tr}N)/2`$ since $`\mathrm{tr}H=0`$ by Bianchi. These determine the Ricci tensor by contraction. Thus

```math
 S/t^n\longrightarrow \mathcal S Z \quad\text{in } C^3
```

for a complex-linear operator of order two. We need just its temporal principal part. On a second derivative $`(e^0)^2\otimes Y`$ with symmetric traceless $Y$, the [time calculation](waverigidity.md#3-a-time-derivative-detects-every-symmetric-matrix) gives the opposite block of $`d_{\Gamma_0}a`$ equal to $-Y/2$. The block for the Levi-Civita curvature difference therefore gives $+Y/2$. The spatial traceless part of the Schouten tensor is the spatial traceless part of $-(E+N)/2$, so

```math
 (\mathcal S[(e^0)^2]Y)_{ij}^{\mathrm{tf}}=Y_{ij}/2.
```

Finally the Weyl tensor of $g$ divided by $t$ has a limit $W(V)$ through at least two derivatives. In the complex metric the chiral Weyl block to first order is $-V/2$ since $R=I+U/2+O(U^2)$ and $`n\ge2`$. The real representative has the same limiting block by conformal invariance and $`\varphi\to0`$. Its other block is the conjugate. Thus $W$ is a real-linear algebraic function of $V$ in the background frame. If $`\det V\ne0`$, the Weyl endomorphism of bivectors is invertible. In particular contraction of its first index with a vector is injective, since otherwise all wedges of that vector with a second vector would lie in the kernel.

## 4. What a varying phase can hide

Use $`\nabla`$ for the Levi-Civita derivative of the real representative $g$ in the next identities. Set $`B=-2\,\mathrm{Im}\,S`$. The [Schouten transformation, equation (12)](https://arxiv.org/pdf/1107.1675#page=4) with exponent $`i\varphi/2`$ gives

```math
 \begin{aligned}
 B&=\nabla^2\varphi+\sin\varphi\,g,\\
 \mathsf P(g)&=\mathrm{Re}\,S+\tfrac12\cos\varphi\,g+
 \tfrac14 d\varphi\otimes d\varphi-\tfrac18 |d\varphi|_g^2 g .
 \end{aligned}
```

The formula extends to complex conformal factors by the same connection substitution. Define $`(\mathrm{Curl}\,B)_{abc}=\nabla_a B_{bc}-\nabla_b B_{ac}`$. With the [Riemann sign used here](commonwave.md#1-a-local-robinsontrautman-wave), commutation on the one-form $`d\varphi`$ gives

```math
 (\mathrm{Curl}\,B)_{abc}
 =-\big[W(g)+g\wedge\mathrm{Re}\,S\big]_{dcab}\nabla^d\varphi .
```

Indeed insert $`\mathrm{Riem}(g)=W(g)+g\wedge\mathsf P(g)`$, where

```math
 (g\wedge K)_{dcab}=g_{da}K_{cb}-g_{db}K_{ca}-g_{ca}K_{db}+g_{cb}K_{da}.
```

The cosine term cancels the derivative of the sine. The two gradient-square terms cancel in the contraction with $`\nabla\varphi`$.

Write $`\nabla^0`$ for the de Sitter derivative and define the limiting real tensor

```math
 H(V)=\mathrm{Curl}_0[-2\,\mathrm{Im}\,\mathcal S D_n(V)] .
```

Thus $`\mathrm{Curl}\,B/t^n\to H(V)`$ through two derivatives. On an open patch where $`\det V\ne0`$, divide the tensor in brackets in the curl identity by $t$. It converges through two derivatives to $W(V)$, since $`n\ge2`$. As a contraction map on covectors it has a smooth local left inverse, obtained by retaining four independent rows in a frame. Therefore $`d\varphi/t^{n-1}`$ converges in $C^2$ to some one-form $b$. The formula for $`B/t^{n-1}\to0`$ now gives convergence of $`\sin\varphi/t^{n-1}`$ in $C^1$ to a scalar $`\chi`$ by taking a trace. Differentiating the sine gives the last equation in

```math
 H(V)_{abc}=-W(V)_{dcab} b^d,\qquad
 \nabla^0 b=-\chi g_0,\qquad d\chi=b.
```

This is the key restriction. The unspecified phase has left at most five initial numbers, with a fixed transport rule. The derivation needs only the sequential first-order limit of the curvature shape from Section 1. The preparation argument obtains that limit without assuming differentiability of the continuations in amplitude.

## 5. Eliminate the five numbers

Fix generic coefficients of the three value profiles. Then $`\det V`$ is nonzero at both $p$ and $q$, independently of the remaining three coefficients. Indeed at $p$ the determinant is $`4\lambda^3 a_1a_2a_3`$ for value coefficients $`a_j`$. At the nearby $q$ the three value profiles are still nonzero multiples of independent null dyads, by continuity of the three generating vectors. The derivative profiles vanish at both points.

Obtain $`b,\chi`$ near $p$ as above and transport them along the fixed background geodesic to $q$ using the last two equations. The relation $H=-W b$ and its first covariant derivative hold also at $q$. Here are the details, including the case where the given solutions exist only as germs.

* The chosen limiting profiles have explicit analytic extensions along the segment. Thus $H(V),W(V)$ and their covariant derivatives are analytic along it. Only these profiles and the background enter, even for the smooth pulse test with cutoffs.
* Transport is an ordinary linear equation with analytic coefficients. The transported quantities are analytic along the segment. Near $p$ they obey $H=-W b$ and $`\nabla^0 H=-(\nabla^0 W)b+W\chi`$, with the last term denoting the derivative index in the contracted slot. Both equalities therefore persist along the segment by the one-variable identity theorem. No extension of an unknown nonlinear solution or invertibility along the entire segment is required.

At $q$, injectivity determines $b$ from $H$. The derivative relation then determines $`\chi`$ because $W$ is nonzero. These equations use at most fourth derivatives of $V$ at $q$. By construction they do not depend on the derivative-profile coefficients. Transporting back shows that $b$ at $p$ is also independent of those coefficients. And $W(V)$ at $p$ itself uses just the value profiles.

It follows that **$H(V)$ at $p$ is independent of the three derivative-profile coefficients**. This holds for generic value coefficients and hence identically by polynomiality. In particular every mixed coefficient involving at least one derivative profile vanishes. The curl need not have been zero for arbitrary data.

## 6. Detecting every first departure

Let $Y$ be the polarization of $`D_n`$ on any tuple of the three **unphased** dyads containing both labels 1 and 2. Let $`\mathcal K=\mathrm{Curl}_0\mathcal S`$ and write its principal part on a symmetric third derivative in brackets. Consider these mixed coefficients of $H(V)$ at $p$.

1. In one slot of label 1 use a third-derivative profile, using value profiles everywhere else. Lower derivatives of the product vanish. The result is a nonzero real combinatorial factor times the imaginary part of $`\lambda^n\mathcal K[k_1^3]Y`$.
2. In one slot of label 1 use a second derivative and in one slot of label 2 a first derivative. This tests the imaginary part of $`\lambda^n\mathcal K[\mathrm{Sym}(k_1^2 k_2)]Y`$ in the same way, with $`\mathrm{Sym}`$ denoting the average over tensor permutations.

Each coefficient must vanish. The factor $`\lambda^n`$ comes from complex multilinearity of the polarized $`D_n`$. Repeated value labels contribute only nonzero multinomial factors. Interchange labels 1 and 2 in the tuple and rotate the resulting identities by $`\pi`$ about the first spatial axis. This exchanges $`M_1,M_2`$ and $`k_1,k_2`$ while fixing $`M_3`$. It gives the remaining two cubic terms without further experiments.

The binomial combination gives $`\mathrm{Im}(\lambda^n\mathcal K[(k_1+k_2)^3]Y)=0`$. But $`k_1+k_2=2e^0`$. At $(e^0)^3$ the spatial traceless part of the $0ij$ component of the curl symbol is $`Y_{ij}/2`$ by Section 3. Thus $`\lambda^n Y`$ is real.

Now $`O=\mathrm{diag}(-1,1,-1)`$ is a real rotation carrying each $`M_j`$ to its complex conjugate. Since $`D_n`$ is equivariant and real on real matrices,

```math
 OYO^{\mathsf T}=\overline Y=\lambda^{2n}Y .
```

Applying the rotation twice gives $`Y=\lambda^{4n}Y`$. This forces $Y=0$. Indeed $`\lambda=(2+i)/(2-i)`$ cannot be a root of unity. If $(2+i)^m=(2-i)^m$ for a positive integer $m$, reduction modulo five with $`i\mapsto2`$ would give $4^m=0$ modulo five.

Pure one-label terms vanish by the [single-wave identity](commonwave.md#3-why-all-the-stationary-equations-agree-here). The [three-dyad argument](waverigidity.md#5-eight-fixed-families-in-three-directions-suffice) now applies verbatim. Vanishing on the first two dyads' span covers all two-dyad restrictions by complex orthogonal conjugation. The span of all three realizes an open set of invariant pairs. Hence $`D_n`$ vanishes identically, a contradiction. This proves the result.

## 7. When is the canonical metric itself real?

Once the action is fixed we have $`A=\Gamma(h)`$, $`\mathrm{Ric}(h)=3h`$ and $S=0$. Thus

```math
 \nabla^2\varphi=-\sin\varphi\,g,\qquad
 W(g)_{dcab}\nabla^d\varphi=0.
```

Suppose the real Weyl tensor is nonzero somewhere. In that open region a non-null gradient would leave only components of the Weyl tensor in the orthogonal three-space. The resulting algebraic curvature tensor has zero Ricci contraction and so vanishes, impossible. Indeed in a nondegenerate orthonormal three-frame its three off-diagonal Ricci entries fix the three mixed curvature entries and the three diagonal ones fix the sectional entries. Therefore $`|d\varphi|_g^2=0`$ on this region. Differentiating gives $`\sin\varphi\,d\varphi=0`$. A point with nonzero gradient would have a neighborhood with identically zero sine, a contradiction. Thus the gradient and by the Hessian equation the phase itself vanish there on our small branch. Uniqueness for the equations for $`\varphi,d\varphi`$ along paths propagates zero throughout the connected patch. **The canonical metric is real Einstein in this case.**

The conformally flat exception is genuine. With $s>0$ and a small real constant $`\epsilon`$, take

```math
 h=(s-i\epsilon)^{-2}(-ds^2+d\mathbf x^2),\quad
 g=(s^2+\epsilon^2)^{-1}(-ds^2+d\mathbf x^2),\quad
 \varphi=2\arctan(\epsilon/s).
```

On a patch away from $s=0$ this is analytic continuation by a constant imaginary translation of planar de Sitter. Its curvature identities therefore give $`\mathrm{Ric}(h)=3h`$ and zero Weyl curvature. Thus $`F=-\Sigma(h)`$ and $U=0$. The light cone is real while $h$ need not be.

## 8. Limits

Two follow-up tests examine the missing physical input on the real branch. One uses [a conserved spinor current](spinflux.md), the other [relative states in freely falling laboratories](spinclock.md). They specify different couplings and exhibit ways for a detector to evade each test.

The argument selects the **stationary connection action** and supplies an Einstein metric on its canonical complex branch. Calling a particular real representative the spacetime of physical clocks requires additional input. The proof uses neither a general reality constraint for deformed theories nor a prescribed clock. We have not established the existence of the required preparation devices or ruled out singular evolution, extra fields, different actions outside the analytic class, or couplings that alter the vacuum equations. In particular no value of Newton's constant or empirical cosmological scale follows.

Run [the finite checks](check_conformalphase.py) for the [results](conformalphase_results.txt). They test the conformal cancellation, separated profile derivatives, phase transport and cubic symbols. The analytic continuation and propagation estimates are not finite tests.
