# How long can a modified action imitate one standing wave?

Consider a single linearly polarized standing wave on a periodic de Sitter background. Its first curvature variation has a zero longitudinal row and column. A determinant correction to the action can therefore remain invisible longer than its ordinary Taylor degree suggests. How long?

**Result under the assumptions below.** Compare the normalized action densities on complex symmetric matrices. Give the quadratic shape invariant weight one and the determinant weight two. If the first change to Einstein's density has weight $W$, a real Lorentzian light cone is possible through amplitude order $2W-2$ and impossible at order $2W-1$. Higher coefficients may depend on all three spatial coordinates. Given the background, branch and wave number below, the only prescribed perturbation is the first variation of the curvature shape.

| First change, apart from the common trace factor | $W$ | Last order with some real continuation | First impossible order |
| --- | --- | --- | --- |
| Any nonzero combination of $D$ and $J^2$ | 2 | 2 | 3 |
| Any nonzero combination of $JD$ and $J^3$ | 3 | 4 | 5 |
| $D^2$ | 4 | 6 | 7 |
| $D^m$, $m\ge 1$ | $2m$ | $4m-2$ | $4m-1$ |

For $D^2$, the [previous bound](../limits.md#1-no-fixed-finite-order-determines-the-holomorphic-action) carries over the Einstein solution through order five. The new step is that a change of metric and connection repairs order six. A spatial harmonic at order seven defeats every further repair. The [scalar calculation](sampling.md) gives a finite test for each specified weight and an example that defeats a single evaluation.

This is a conditional result about formal solutions of a specified class of classical field equations. It neither determines a physical volume prescription nor tests all theories of gravity. The note is AI-assisted. It has not received independent peer review. Priority is unestablished.

## 1. Statement and conventions

Use the [normalized holomorphic pure-connection class](../cone.md#1-statement). Let $F$ be the curvature of a complex chiral connection $A$, and take $`\nu=\mathrm{vol}(g_0)`$ in the chosen orientation, so $X_0=I$. Define

```math
 X_{ij}=\frac{F_i\wedge F_j}{-2i\nu},\qquad U=\frac{3X}{\mathrm{tr}\,X}-I,\qquad
 J=\mathrm{tr}\,U^2,\qquad D=\det U.
```

The variable $X$ is a complex symmetric three-by-three matrix. All derivatives and comparisons of germs are on this space. Curvature products are symmetric because two-forms commute under the wedge product. For instance, an extension away from this space could add $`\mathrm{tr}((X-X^T)^4)/(\mathrm{tr}\,X)^3`$ without changing any field equation on it.

The action density $f$ is holomorphic near $I$, homogeneous of degree one, invariant under complex orthogonal conjugation and real on real inputs. Assume nonzero quadratic response at isotropy. Normalize by scaling and adding a trace term so $f_X(I)=0$ and the derivative of $f_X$ there is the traceless projection. Use the trace pairing for this derivative. Compare with

```math
 f_E=2\,\mathrm{tr}\,X-\frac23(\mathrm{tr}\,\sqrt X)^2,\qquad
 f-f_E=(\mathrm{tr}\,X)\Phi(J,D),\qquad
 \Phi=\sum_{a,b\ge0}c_{ab}J^aD^b.
```

This identity is needed only as a power series. Homogeneity reduces the problem to the trace-three slice. Restrict each invariant homogeneous Taylor polynomial to real diagonal matrices. Symmetric polynomials in three eigenvalues summing to zero are generated freely by $J,D$. Orthogonal diagonalization and polynomial continuation give the result on the entire traceless slice. The coefficients are real. Normalization gives $`c_{00}=c_{10}=0`$. For a different germ set

```math
 W=\min_{c_{ab}\ne0}(a+2b),\qquad G=\sum_{a+2b=W}c_{ab}J^aD^b,\qquad
 r=2W-2,\qquad n=r+1.
```

Then $W\ge2$. A solution through a positive integer degree $N_{\rm amp}$ is a real-amplitude expansion in $t$ with smooth periodic coefficients on a nonempty open interval of $\eta\lt 0$ times the full $2\pi$-periodic three-torus. Require $`d_A(f_X F)=0`$ and the curvature triple to span one chirality of a real Lorentzian conformal class modulo $t^{N_{\rm amp}+1}$. Use a smooth real coframe expansion, the actual unit de Sitter background $g_0=a^2(-d\eta^2+dx^2+dy^2+dz^2)$, $p=-\eta$, $a=1/p$, and the background chiral Levi-Civita connection. We reuse $a$ for the scale factor from here on. In an oriented orthonormal coframe use $\Sigma_i=-i e^0\wedge e^i+e^j\wedge e^k$ for cyclic $ijk$, with $`F_0=-\Sigma(g_0)`$.

For any real constant $\delta$, put $s=\sin(p+\delta)$, $c=\cos(p+\delta)$ and prescribe

```math
 U=tV+O(t^2),\qquad V=4p^3(c\cos z\,P-is\sin z\,Q),\qquad
 P=\mathrm{diag}(1,-1,0),\quad Q=e_1e_2^T+e_2e_1^T ,
```

where $e_i$ here denote Cartesian unit vectors. The spatial wave number is one. All changes of frame and coordinates in the argument start at the identity.

**Theorem.** With these hypotheses a normalized non-Einstein germ on complex symmetric matrices allows some continuation through degree $N_{\rm amp}$ exactly when $N_{\rm amp}\le r$. The Einstein density has a [local analytic family](../limits.md#exact-polarized-solution-germs) with this variation. Consequently, existence of a continuation at every finite order selects the Einstein germ by holomorphicity. This criterion requires neither convergence of the amplitude expansion nor compatibility between different truncations. No fixed finite order suffices for the entire class, and a prescribed volume law could impose additional conditions.

The proof separates [construction and component algebra](calculation.md), the elimination of free data below, and [separation of all coefficients of a given weight](sampling.md).

| Notation | Meaning in this proof |
| --- | --- |
| $t$, $p=-\eta$, $z$ | Amplitude, positive time variable and longitudinal coordinate |
| $W$, $r=2W-2$, $n=r+1$ | First changed weight, repair order and first obstructed order |
| $J,D$ | Shape invariants, distinct from the Schouten defect $\mathcal J$ |
| $N,T$ | Curvature matrix and change in the closure equation |
| $\langle\cdot\rangle$, $[v]_k$ | Average over $x,y$ and coefficient of $e^{ikz}$ after averaging |
| $K$ | Number of weight coefficients in the sampling note, cross-product matrix in the component calculation |

## 2. Which part of the field equation changes first?

Assume a solution through $n$. By [matching the coframe and absorbing the scalar modulus](../cone.md#2-the-first-term-that-could-change-the-equations), on the branch through the background we can write

```math
 \gamma=e^{i\varphi}g,\qquad F=N\Sigma(\gamma),\qquad N=-R,\qquad
 R=\frac{3\sqrt{I+U}}{\mathrm{tr}\,\sqrt{I+U}},\qquad
 T=(I-f_X/2)R-I .
```

Here $N$ denotes the curvature matrix, $g$ is real, and $\varphi$ is a real phase with zero constant term.

**Lemma 1 (periodic matching).** The displayed representation can be achieved by a periodic internal gauge through the identity. Start with $F=M\Sigma(\tilde g)$ in a real coframe through the background. Since $`I+U=3MM^T/\mathrm{tr}(MM^T)`$, put

```math
 S=\sqrt{I+U},\quad h=\sqrt{\mathrm{tr}(MM^T)/3},\quad
 O=-S^{-1}M/h,\quad \kappa=h\,\mathrm{tr}\,S/3 .
```

Then $OO^T=I$ and $O_0=I$, so $O$ is special orthogonal over the complex numbers. Applying $O^T$ gives $F^\sharp=-\kappa R(U^\sharp)\Sigma(\tilde g)$ with $U^\sharp=O^T U O$. Take $g=|\kappa|\tilde g$ and $`\varphi=\mathrm{Im}\,\log\kappa`$. These are formal algebraic and power-series operations near the identity on smooth periodic coefficients. They need no choice of a global logarithm away from that branch. We suppress the sharp below.

Differentiating the Einstein density gives $`I-(f_E)_X/2=R^{-1}`$, so $T$ vanishes identically in that case. Since $(I+T)\Sigma=-(I-f_X/2)F$, stationarity and Bianchi imply

```math
 d_A[(I+T)\Sigma(\gamma)]=0,\qquad d_A[(N+I+T)\Sigma(\gamma)]=0.
```

Write $U=tV+t^2Y+\cdots$, $\rho=Y_{33}$, $`Z=\mathrm{diag}(1,1,-2)`$. Then

```math
 J=t^2j+O(t^3),\quad j=16p^6(\cos 2z+c^2-s^2),\qquad
 D=-t^4j\rho/2+O(t^5).
```

Indeed the transverse block of $V$ has determinant $-j/2$ and the longitudinal entries vanish. This explains the weights. Direct differentiation gives

```math
 f_X-(f_E)_X=(\Phi-2J\Phi_J-3D\Phi_D)I+
 3[2\Phi_J U+\Phi_D(U^2-JI/3)].
```

Only $G$ contributes to $T$ through order $r+1$. Its first two possible coefficients satisfy

```math
 T=t^r bZ+t^{r+1}T_{r+1}+O(t^{r+2}),\qquad
 b=-jG_D/4,\qquad (T_{r+1})_{\perp,\mathrm{tf}}=\ell V_\perp,\qquad
 \ell=-3G_J+(3\rho/2-j/8)G_D ,
```

where the derivatives are at $(j,-j\rho/2)$ and $\perp,\mathrm{tf}$ takes the traceless part of the transverse two-by-two block. To see this, $V^2-jI/3=jZ/6$, the transverse traceless part of $VY+YV$ is $-\rho V_\perp$, and $R=I+tV/2+O(t^2)$. Changes of the scalar coefficient multiplying $Z$ contribute only to the axial part. The trace starts at order at least $r+2$ since $`\mathrm{tr}(ZV)=0`$. The test below drops the two mixed transverse-longitudinal entries of $T_{r+1}$ without assuming they can be chosen freely.

For sufficiency, start with the diagonal Einstein family. At degree $r$ the [explicit repair](calculation.md#2-repair-at-order-r) changes the lapse, longitudinal metric and connection for the real source $bZ$ evaluated on that family. For $W=2$ the source depends on $j$ alone. For $W>2$ the repair does not change $Y$. Thus there is no circular determination of $b$ and this proves existence through $r$.

## 3. Fixing the first metric up to a constant spatial tensor

Let $\Gamma$ denote the chiral Levi-Civita connection of $\gamma$ and $\mathsf P$ the Schouten tensor. Set $\mathcal J=\mathsf P(\gamma)-\gamma/2$. The [closure and curvature-block identities](../cone.md#2-the-first-term-that-could-change-the-equations) give

```math
 A-\Gamma=O(t^r),\qquad \mathcal J=O(t^r),\qquad
 -2\,\mathrm{Im}\,\mathcal J=\nabla_g^2\varphi+g\sin\varphi .
```

**Lemma 2 (closure and curvature).** To justify the first two identities, at each degree below $r$ subtract $d_\Gamma\Sigma=0$ from the first closure equation. If the lower differences vanished, the new difference $\alpha$ solves $`[\alpha]_\times\wedge\Sigma_0=0`$, where $[v]_\times w=v\times w$. With internal rows write its spatial matrix as $L$ and its temporal column as $z_0$. The spatial wedge forces $L=L^T$. The remaining rows give $`[z_0]_\times+i(I\,\mathrm{tr}\,L-L^T)=0`$. Taking the skew part and then the trace forces both $z_0$ and $L$ to vanish. This proves the first identity inductively. The curvature difference then starts at $r$ as well.

In a coframe for $\gamma$ let $\beta$ be the opposite chiral block and $\sigma$ the trace of the same chiral block of $F(\Gamma)$. They agree through degree $r-1$ with $0,-3$ because $N=-R$ has trace $-3$. By the [curvature contractions](calculation.md#3-curvature-response), the Schouten components in that frame are

```math
 \begin{aligned}
 \mathsf P_{00}&=\sigma/6-\mathrm{tr}\,\beta/2,\\
 \mathsf P_{0i}&=i(\beta_{jk}-\beta_{kj})/2,\\
 \mathsf P_{\rm spatial}&=\mathrm{sym}\,\beta-
   (\sigma/6+\mathrm{tr}\,\beta/2)I .
 \end{aligned}
```

Thus $\mathsf P(\gamma)=\gamma/2$ through degree $r-1$. Finally the [conformal transformation of Schouten, Eq. (12)](https://arxiv.org/pdf/1107.1675#page=4), with conformal exponent $i\varphi/2$, adds $-i\nabla_g^2\varphi/2$ and real gradient products to $\mathsf P(g)$. Taking the imaginary part after subtracting $\gamma/2$ gives the last identity in coordinates.

In degree one, taking the real part gives $[\mathsf P(g)-g/2]_1=0$ even before fixing $\varphi_1$. Because $r\ge 2$, $F(A)$ and $F(\Gamma)$ agree through first order. The chiral Weyl block in the curvature convention of $F$ is $-V/2$ at that order since $N=-I-tV/2+O(t^2)$. Conformal invariance and zero background Weyl curvature transfer this coefficient to $g$. The other block follows by conjugation. The same holds for the [reference wave](calculation.md#1-reference-geometry). The difference of the two real first metrics therefore solves the linearization of unit constant curvature.

Use a real periodic infinitesimal diffeomorphism to make this difference synchronous, $a^2 h_{ij}dx^i dx^j$. For a generator $\xi$ the scaled time and mixed entries of the Lie derivative are $-2(\partial_\eta\xi^0+a\xi^0)$ and $`\partial_\eta\xi^i-\partial_i\xi^0`$. Solve these time equations in turn. The formal pullback preserves $V$ since $U_0=0$ and the reference volume cancels by homogeneity. Rematch the coframe by Lemma 1 after changing coordinates. An infinitesimal internal gauge through the identity also preserves $V$. At order two these operations change $Y$ by terms of the form $\mathcal L_\xi V$ and $[\omega,V]$ for the coordinate and internal generators. Both terms have zero 33 entry because the longitudinal row and column of $V$ vanish. Terms acting only on $U_0$ vanish as well. Thus $\rho$ is invariant under these choices.

Primes denote $\partial_\eta$. For each nonzero Fourier mode rotate the symbol so the spatial vector points along axis 3 with length $k$. The mixed and spatial constant-curvature equations give, for $A,B=1,2$,

```math
 h'_{iA}=0,\qquad k^2h_{AB}+a\delta_{AB}h'_{33}=0 .
```

Indeed the mixed-index second fundamental form varies by $h'/(2a)$. Codazzi gives $`\partial_jh'_{ik}=\partial_kh'_{ij}`$, and the $A3B3$ Gauss row adds the intrinsic variation $k^2 h_{AB}/(2a^2)$ to $`(h'_{AB}+\delta_{AB}h'_{33})/(2a)`$. Thus $`h_{AB}=S\delta_{AB}`$ is constant in time. Residual synchronous generators have $\xi^0=\tau/a$ and $\xi^i=\lambda^i+L\partial_i\tau$, where $L'=1/a$ and $\tau,\lambda$ are time independent. They add $`2\tau\delta_{ij}+2L\partial_i\partial_j\tau+\partial_i\lambda^j+\partial_j\lambda^i`$ to $h_{ij}$. On the slice $L=0$ choose

```math
 \tau=S/2,\qquad \lambda^A=h_{A3}/(ik),\qquad
 \lambda^3=(h_{33}-S)/(2ik).
```

This reproduces the mode for all times. Subtract it. Opposite modes pair to give real generators and rapid Fourier decay gives smoothness. No rotation of the lattice is needed. At zero frequency the spatial Gauss equation makes the metric wedge of $h'$ zero, so $h'=0$ by contraction. We retain the possible constant symmetric matrix $H$.

The resulting real metric has first spatial variation $a^2(2uP+H)$ with $u=2(s-pc)\cos z$ and unchanged lapse and shift at first order. Choose the corresponding symmetric spatial coframe. No coordinate gauge for the higher coefficients is needed.

## 4. A shear equation eliminates the early phases

Write $\langle\cdot\rangle$ for the normalized average over $x,y$. Suppose the first nonzero phase is $\chi=\varphi_h$ with $1\le h\lt r$. Then $`\nabla_0^2\chi=-g_0\chi`$. The traceless spatial Hessian kills every nonzero spatial frequency because a nonzero rank-one matrix cannot be proportional to the three-dimensional identity. The remaining spatial equation gives $\chi'=a\chi$, so $\chi=C/\eta$.

Take half the averaged $xx-yy$ difference of the phase equation at order $h+1$. The left side vanishes. For $h+1\lt r$ this is immediate. At $h+1=r$ the background linear response to the transversely averaged axial source $\langle b\rangle Z$ gives equal transverse diagonal entries by rotational symmetry. Averaging commutes with the background operator since it has spatially constant coefficients.

The term involving $\varphi_{h+1}$ vanishes under this projection. The remaining terms have $`\delta\Gamma^0_{ij}=a(2uP+H)_{ij}+u'P_{ij}`$ for the real metric in spatial indices. The constant tensor terms cancel by $\chi'=a\chi$. The equation becomes

```math
 0=-(2au+u')\chi'+2a^2u\chi=-u'\chi'.
```

Since $u'=-2ps\cos z$ is nonzero somewhere in every time interval, $C=0$. We conclude $\varphi=O(t^r)$, including at $r=2$. We do not set $\varphi_r$ to zero.

## 5. The transverse test and the longitudinal second harmonic

There is a potential loophole in any argument by averaging. The average of a nonlinear polynomial in $\rho$ need not be its value at the average. The field equations close that loophole.

For a Fourier mode with a nonzero transverse part, rotate the transverse axes to put the mode at $(q,0,k)$ with $q>0$. Use $`B_R,B_I`$ for the Fourier coefficients of $`\mathrm{Re}\,b,\mathrm{Im}\,b`$ separately. Taking imaginary parts precedes Fourier transformation throughout. Write $E$ for the Fourier coefficient of $`\mathrm{Im}\,\mathcal J_r`$ in coordinates and $\psi$ for that of $\varphi_r$. The [three Schouten entries](calculation.md#3-curvature-response) and phase equation are

```math
 (E_{02},E_{11}-E_{22},E_{13})
 =(-3kqB_R/2,\ q^2B_I,\ -kqB_I/2),\qquad
 -2(E_{02},E_{11}-E_{22},E_{13})=(0,-q^2\psi,-kq\psi).
```

For $k\ne0$ this forces $`B_R=B_I=0`$. Hence $b-\langle b\rangle$ is independent of $z$. At each time there is a $z$ at which $j=0$, and there $b=0$ identically. Thus $b=\langle b\rangle$.

If $G$ has determinant degree at least two, at fixed $j\ne0$ the expression for $b$ is a nonconstant polynomial in $\rho$. Its leading term comes from the unique monomial with largest determinant exponent. The connected transverse torus must map to a single root of the equation fixing $b$, even at a multiple root. Continuity extends this conclusion across the zero set of $j$. For determinant degree at most one, $b$ is independent of $\rho$ and $\ell$ is affine in $\rho$. Therefore in both cases $b,\langle\ell\rangle$ are given by Section 2 with $\rho$ replaced by $\langle\rho\rangle$.

To fix the highest mode of $\langle\rho\rangle$, compare the putative solution to the diagonal construction through order two. Let $\Delta$ denote their difference. The matrix $N+I+T$ has constant coefficient zero and first coefficient $N_1=-V/2$. The two solutions have the same $T_2$. It vanishes for $W>2$ and equals $-\lambda jZ/4$ for $W=2$, where $G=\mu J^2+\lambda D$. At order two their difference in the second closure equation therefore gives

```math
 d_{\Gamma_0}(\Delta N_2\Sigma_0)
   =-d_{\Gamma_0}(N_1\Delta\Sigma_1)
    -[\Delta A_1]_\times\wedge(N_1\Sigma_0).
```

The unknown second metric and phase do not enter. The first coframe and connection differences are homogeneous in space by Sections 3 and 4. Thus the right side has only longitudinal frequencies $\pm1$. The spatial part on the left is proportional to the row divergence of $\Delta N_2$ since $`\sum_j e_j\times Me_j=0`$ for symmetric $M$. Averaging the third row fixes $`\partial_z\langle\Delta N_{2,33}\rangle`$ up to modes $\pm1$. Since $\Delta N_2=-\Delta Y/2$, the longitudinal frequencies with absolute value at least two agree exactly with those of the reference construction.

Write $[v]_k$ for the coefficient of $e^{ikz}$ in a transversely averaged field, reserving amplitude indices for the previously defined Taylor components. The [reference and repair](calculation.md) give

```math
 j_*= [j]_2=8p^6,\qquad
 \rho_*=[\langle\rho\rangle]_2=
 -2p^3(p-sc)-j_*/12+\mathbf{1}_{W=2}\lambda j_* .
```

Use $\lambda=0$ outside weight two. The reference calculation has no modes above frequency two in $\rho$, and the closure comparison proves the same bound for $\langle\rho\rangle$ for every completion. The negative second harmonic has the same real coefficient. Each monomial of $b,\langle\ell\rangle$ has ordinary degree $W-1$ in $j,\langle\rho\rangle$, so they have frequency at most $r$ in absolute value. Their $\pm r$ coefficients use only the two displayed numbers. This holds even for free complex coefficients at the lower frequencies.

## 6. The surviving harmonic

At order $r+1$ take the $xy$ row of the phase equation, average in $x,y$, and select frequency $n=r+1$. The $\varphi_{r+1}$ term drops out by periodicity. The reference first metric is diagonal and depends only on $\eta,z$, so its $xy$ component and its connection coefficients with both lower indices $x,y$ vanish. The extra constant tensor acts on $\langle\varphi_r\rangle$ without increasing frequencies. The averaged $zz-xx$ difference of the phase equation at order $r$ expresses $`\partial_z^2\langle\varphi_r\rangle`$ in terms of the background Schouten response to $bZ$. This bounds its frequency by $r$ as well.

On the curvature side, terms quadratic in the connection correction or $T$ have order at least $2r>r+1$. The order-$`r+1`$ response therefore uses the background operator on $T_{r+1}$ and its first variation on $bZ$. Every term due to $H$ in that first variation has frequency at most $r$. This includes converting from coframe to coordinate components, where $H$ multiplies order-$`r`$ Schouten entries. In particular the constant $H_{xy}$ multiplying an order-$`r`$ trace term cannot produce frequency $r+1$. After transverse averaging the background operator commutes with rotations about axis 3. Thus the axial and mixed longitudinal entries cannot contribute to the transverse traceless $xy$ row. Only $\langle\ell\rangle V$ and the reference first variation acting on $bZ$ remain. The [component calculation](calculation.md#4-the-xy-row) gives the necessary condition

```math
 \mathcal R=\frac{1}{i}[\mathrm{Re}\,\mathcal O]_n=0,
 \qquad
 \mathcal O=6(b_z u'-b'u_z-2ab u_z)
 -g_1''-g_{1,zz}-2f_{1,z}'-4a(f_{1,z}+g_1')-6a^2g_1,
```

where $`f_1=4p^3c\cos z\,\langle\ell\rangle`$ and $`g_1=-4p^3s\sin z\,\langle\ell\rangle`$ are scalar response coefficients. The action coefficients are real, and the extreme harmonics of $j$ and $\langle\rho\rangle$ are real and equal in each opposite pair. Hence the extreme pair of $\mathcal O$ gives a real sine harmonic in position space. Taking the real part of the individual positive Fourier coefficient instead would erase it.

By the [separation formula](sampling.md), no nonzero $G$ makes $\mathcal R$ vanish on an open interval. This contradiction establishes necessity. The diagonal repair already proved sufficiency. Only the explicit harmonic is analytically continued in this argument. The unknown higher coefficients are merely smooth.

## 7. A check from the original equations

For $G=D^2$, a [separate implementation](direct.md) reconstructs curvature, differentiates the action and solves all twelve connection equations without using the scalar formula. It tests two choices of diagonal Einstein initial data at $p=1,\delta=\pi/2-1$ and retains every spatial harmonic in a finite time expansion in $h=\eta+1$. Through amplitude degree six it checks the real-cone condition through $h^2$ and stationarity through $h^1$.

At amplitude degree seven the chiral curvature relation fails for these trial fields. Closure at that degree uses the chiral ansatz and no longer establishes stationarity. The mixed curvature wedge gives the same coefficient $52160$ as the [scalar calculation](sampling.md#2-evaluation-when-the-sine-vanishes). Changing the initial data changes the fifth harmonic from $-384064$ to $182336$ while preserving the seventh.

The wedge and block projections share the same computed curvature, and both data sets use the same routines. Agreement checks the projection and the value of the coefficient. Existence on an interval and the exclusion of all higher corrections rely on the proof in Sections 2–6.

### Can other spatial corrections cancel the cubic signal?

A [separate cubic calculation](cubic/README.md) works directly from curvature and closure for the two weight-two parameters. It allows the free fourth spatial harmonic to couple to the negative fundamental. Even after treating 40 extra coefficients and products as independent, the retained equations force both changes to vanish. The Einstein correction gives zero residual on substitution. The [code](cubic/cubic.py) and [transcript](cubic/transcript.txt) cover a finite set of modes and time derivatives at one phase.

## 8. What the earlier results cover

The [prior-work comparison](prior-work.md) distinguishes the proposed threshold from earlier algebra, linearized dynamics and scattering results. Bengtsson already gives the curvature reality condition and treats the conformal factor separately in [Eqs. (14)–(16)](https://arxiv.org/pdf/gr-qc/9506007#page=5). Herfray, Krasnov and Shtanov separate reality of the conformal class from the choice of volume in their [pure-connection construction, Eqs. (35)–(37)](https://arxiv.org/pdf/1510.05820#page=15). Krasnov and Mitsou also impose a scalar reality condition in [Eq. (5.19)](https://arxiv.org/pdf/2012.05706#page=21). Following [Eq. (5.66)](https://arxiv.org/pdf/2012.05706#page=29), they conclude that only the maximally symmetric solution remains for nonzero discriminant in their polynomial family. They leave the [general Hamiltonian case](https://arxiv.org/pdf/2012.05706#page=27) open. A generic count alone cannot decide whether a given first variation has an exceptional continuation.

The two weight-two parameters already appear in graviton scattering. Write $g_k$ for the derivative couplings denoted $g^{(k)}$ by Delfino, Krasnov and Scarinci. Contracting their [Eqs. (9)–(10) and (17)](https://arxiv.org/pdf/1210.6215#page=5) with repeated traceless $U$ gives the terms $`-g_2J/4+g_3D/2-g_4J^2/24`$ in the Taylor expansion. In our normalization the Einstein triple is $(-2,-3/2,-13/8)$. On $X=I+U$ the weight-two modification contributes $3(\lambda D+\mu J^2)$, so $\Delta g_3=6\lambda$ and $\Delta g_4=-72\mu$. Consequently

```math
 \frac{4g_3-3g_2}{g_2}=-12\lambda,\qquad
 \frac{2g_4-g_3-7g_2/8}{g_2}=72\mu+3\lambda .
```

These combinations occur in their [one-minus amplitude, Eq. (165)](https://arxiv.org/pdf/1210.6215#page=41), and [all-plus contact contribution, Eq. (167)](https://arxiv.org/pdf/1210.6215#page=42). This comparison identifies Taylor parameters only. [Hinkulov's Proposition 14](https://doi.org/10.5281/zenodo.25395065) also recovers the traceless order-two response to $\lambda D$ by [a change of normalization](prior-work.md#the-algebraic-overlap). [Krasnov's all-orders amplitude argument](https://arxiv.org/pdf/1410.8006#page=16) uses Lorentzian reality and S-matrix unitarity. The question here is the first impossible order in a classical periodic deformation problem with one prescribed curvature variation. We impose no scattering or unitarity hypothesis.

## Reproduce the component checks

In this directory, with Python 3.12 and SymPy 1.14, run

```sh
python -I verify.py
```

Compare with the [recorded output](checks.txt). For the separate seventh-order calculation run `python -I direct.py` and compare with [its own transcript](direct.txt). The [metric calculation](gauge.py) differentiates the constant-curvature tensor and checks the residual gauge. The [diagonal calculation](polar.py) checks the reference geometry, repair and a second choice of phase for polynomial separation. The [coordinate calculation](phase.py) checks the closure equations and the longitudinal second harmonic. The [frame calculation](xy.py) checks the Schouten response including arbitrary complex mixed terms. The [scalar calculation](audit.py) checks the sine-zero formula using exact Fourier arithmetic through weight 12 and tests 24 mixed polynomials at other phases. The [independent coordinate implementation](forms.py) rebuilds the exterior closure map, checks the Einstein equations and all 18 components of the repaired curvature, and tests the first-order gauge reduction using minors of the linearized Riemann equations. It also checks the weight-two response by differentiating in all six symmetric directions. These are algebraic checks. The general theorem, periodic gauge reduction and sampling argument rely on the written proofs.
