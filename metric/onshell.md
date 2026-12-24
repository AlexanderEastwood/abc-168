# Testing the two wave amplitudes on actual solutions

**Start with the [five-page determinant calculation](../paper/Bianchi-I.pdf) or its [LaTeX source](../paper/Bianchi-I.tex).** The homogeneous integration is already in [Herfray, Krasnov and Shtanov, Sections 3–4, equations (51)–(70)](https://arxiv.org/pdf/1510.05820#page=18). They explicitly discuss [special real Lorentzian solutions](https://arxiv.org/pdf/1510.05820#page=12). The question here is narrower. Does that special family pass the particular canonical and metric reality tests of [Krasnov and Mitsou, printed page 28, immediately after (5.66)](https://arxiv.org/pdf/2012.05706#page=29)? The example below appears to pass. An independent check of the conventions and admissible sector is needed. This calculation is separate from the triangle matrices.

**The algebraic backgrounds in the [wave test](nullscore.md) can be replaced by solutions.** Every nearby positive diagonal curvature shape occurs on a spatially homogeneous solution of the candidate theory with a real Lorentzian metric. Its principal symbol has the same amplitude count as the algebraic test, after a phase conversion described below. The symbol test still counts complex amplitudes before linearized reality constraints. Real backgrounds alone do not show that physical perturbations can propagate on them.

There are two different senses of how much this tests. With arbitrary nearby preparations, watching the shape change through just one fixed expansion factor determines the normalized analytic law. With **any finite list of preparations**, even complete homogeneous histories, all their principal symbols and exact one-versus-two brightness comparisons can agree with general relativity while the law elsewhere differs.

## 1. An expanding family for every density

Use the hypotheses and Hessian normalization of [the local theorem](nullscore.md#1-inputs-and-statement). Write $`P=f_X`$, $`\Pi M=M-I\,\mathrm{tr}(M)/3`$, and normalize $P(I)=0$ by the zero minimum. The derivative of $P$ at $I$ is $`\Pi`$. Work on real symmetric $X$ of trace three near $I$. Then

```math
 Z(X)=\Pi P(X)
```

is an analytic coordinate with derivative the identity on traceless increments. This follows from the inverse function theorem, including at repeated eigenvalues. Rotation covariance gives a covariant inverse by local uniqueness. In particular both maps preserve diagonal matrices by sign symmetries. Denote the local inverse by $D$. Work in a ball about zero in $Z$ small enough that $D(Z)$ is positive.

Use the Bianchi I ansatz of [Krasnov and Shtanov, equations (24)–(30)](https://arxiv.org/pdf/1712.05579#page=6). Use time $s$, spatial coordinates $y^i$, coordinate volume $`V=ds\wedge dy^1\wedge dy^2\wedge dy^3`$, positive real $`a_i`$, and cyclic indices. Put

```math
 \begin{aligned}
 A_i &= i a_i(s)\,dy^i, &
 F_i &= i a_i'\,ds\wedge dy^i-a_j a_k\,dy^j\wedge dy^k,\\
 m &=a_1 a_2 a_3, &
 b_i &=a_i'/a_i,\qquad \sum_i b_i=1,\\
 Y_{ij} &=\frac{F_i\wedge F_j}{-2iV}, &
 Y &=m\,\mathrm{diag}(b_i)=\frac{m}{3}X.
 \end{aligned}
```

Here $`X=\mathrm{diag}(3b_i)`$ is the **positive shape**, using the sign convention of the [phase clock](phaseaction.md#4-the-two-stationary-laws-actually-disagree). In the convention with denominator $+2iV$ the argument would be $-Y$. There is a natural homogeneous continuation $`f(M)=\tfrac13\mathrm{tr}(M)f(3M/\mathrm{tr}(M))`$ wherever the normalized shape is in our neighborhood and the trace is nonzero. Thus $f(-Y)=-f(Y)$, $P(-Y)=P(Y)=P(X)$. The overall action sign does not affect stationarity. Alternatively, define the experiment directly with denominator $-2iV$ and compare the two symbols as in Section 2.

Write $`p_i=P(X)_{ii}`$. By the full connection equation $`d_A(PF)=0`$, the coefficient on $`ds\wedge dy^j\wedge dy^k`$ divided by $`-a_j a_k`$ is

```math
 p_i'+(b_j+b_k)p_i-b_jp_j-b_kp_k
 =p_i'+p_i-\frac{f(X)}3.
```

All other components vanish by repeated differentials. Thus the equations here test arbitrary compactly supported connection variations, including inhomogeneous ones. They also ensure stationarity of the real part under unrestricted complex variations. We did not impose a reality constraint on the variations before varying the action.

Subtracting the mean of the three equations gives $Z'=-Z$. Conversely this equation leaves only a scalar residual, whose weighted mean with weights $`b_i`$ vanishes. Indeed Euler's identity gives $`\sum_i b_i p_i=f(X)/3`$, and differentiating it gives $`\sum_i b_i p_i'=0`$. Hence for any nearby diagonal $`X_0`$ the exact solution is

```math
 \boxed{X(s)=D(e^{-s} Z(X_0)),\qquad
 a_i(s)=a_i(0)\exp\left(\frac13\int_0^s X_{ii}(u)\,du\right).}
```

It exists locally on both sides of zero and for all $`s\ge0`$ in this chart. This asserts no geodesic completeness. One can use a small initial band and any fixed finite interval instead. Distinct eigenvalues stay distinct at finite times, since the covariant inverse preserves coincidences. The formula avoids dividing by the action density, which vanishes at isotropy in our normalization.

The parameter $s$ tracks $m(s)/m(0)=e^s$. In the prescribed slicing the spatial curvature matrix with columns ordered $23,31,12$ has determinant $-m^2$. Its determinant is unchanged by internal rotations, and the ratio cancels a common time-independent spatial coordinate change. This is a curvature clock relative to the chosen slicing. Converting it to proper time or metric spatial volume needs a scale prescription.

### Real disturbances already test the full homogeneous background

Take a unit spatial three-torus. In this family even the restricted [clock visibility test](phaseaction.md#5-when-visibility-forces-stationarity) suffices. Starting from any such homogeneous background in the chosen time gauge, perturb $`a_i`$ to $`a_i\exp(\pm\epsilon u_i(s))`$ with real smooth functions compactly supported in the time interval. Use the same random sign throughout the experiment and keep the reference fixed. For small disturbances the $`b_i`$ stay positive, the mixed conjugate wedges still vanish and the real metric construction below still works with the perturbed, unnormalized $`b_i`$. Keep $s$ fixed even though the perturbed sum of the $`b_i`$ may differ from one.

For $`S=\int f(Y)V`$, one has $`\delta m=m\sum_i u_i`$ and $`\delta b_i=u_i'`$. On the unperturbed background integration by parts gives

```math
 \delta S=
 \int m\sum_i\left(\frac{f(X)}3 u_i+p_i u_i'\right)ds
 =-\int m\sum_i\left(p_i'+p_i-\frac{f(X)}3\right)u_i\,ds .
```

With equal sign probabilities and the ideal phase response, the visibility loss is $`\epsilon^2(\delta S)^2/2+O(\epsilon^4)`$. Requiring the quadratic term to vanish for all three pulse families, one axis at a time, forces each residual to vanish pointwise. This gives the **full complex field equation on these backgrounds**, even though all pulses stay within a real Lorentzian family. There is no inference that general solutions are homogeneous or that an arbitrary clock programs this $S$. The disturbance class and the demand for protection are extra physical inputs.

## 2. A real metric and the phase of the symbol

Choose a positive volume $`v\,mV`$ with $v$ a positive smooth function of shape. Set

```math
 N^4=v b_1b_2b_3,\quad l_i=\frac{N a_i}{\sqrt{b_j b_k}},
 \qquad e^0=N\,ds,\quad e^i=l_i\,dy^i,\qquad
 g=-(e^0)^2+\sum_i(e^i)^2 .
```

The volume is as stated. In this real coframe,

```math
 F_i=i\sqrt{b_i/v}\,\left(e^0\wedge e^i+i e^j\wedge e^k\right).
```

This proves the mixed conjugate wedges vanish, with purely imaginary trace of the wedge products. The forms span the self-dual subspace for a real Lorentzian metric. In particular the light directions used here are $e^0+e^i$ at the event. They do not depend on the scale $v$. The [volume based on the action in equation (31)](https://arxiv.org/pdf/1712.05579#page=6) needs care if one uses a loss that vanishes at equality. Adding a positive multiple of the trace to this normalized loss gives a nonvanishing representative without changing the interior equation. For the square-root action one can use $`v=(\sum_i\sqrt{b_i})^2`$, as in the phase clock.

**One explicit canonical check.** The choice $v=1/3$ is also realized by a local normalization of the auxiliary constraint. To see this, the gradient image is a graph $P=Z+h(Z)I$ by Section 1. Define $`\Phi(P)=\mathrm{tr}P-3h(\Pi P)`$, where $`h(Z)=\mathrm{tr}(P(D(Z)))/3`$. Its normal $`\Phi_P`$ is $X$, since $`\mathrm{tr}(X\,dP)=0`$ by homogeneity and $`\mathrm{tr}\Phi_P=3`$. Homogeneity and analyticity give these relations locally also over the complex numbers.

Use [Krasnov and Mitsou, equations (2.7)–(2.12)](https://arxiv.org/pdf/2012.05706#page=5), with the trace shift chosen so $U=P-2I$ is invertible. Put

```math
 B=UF,\qquad \psi=U^{-1},\qquad
 \mathcal H(\psi)=-\Phi(2I+\psi^{-1}),\qquad
 C=\mathcal H_\psi=UXU .
```

Then $C$ is real positive definite, $`\mathcal H=0`$, $`F=\psi B`$, $`d_A B=0`$ by Bianchi, and $`iF_i\wedge F_j/2=(mV/3)(\psi C\psi)_{ij}`$. The [Urbantke volume in equation (3.16)](https://arxiv.org/pdf/2012.05706#page=8) is

```math
 \frac i6\sum_{ij}(C^{-1})_{ij}B_i\wedge B_j=\frac m3 V .
```

The span of the $`B_i`$ agrees with that of the $`F_i`$, so this construction gives the same cone. Other regular positive normalizations can change the conformal scale. In particular this check does not identify an absolute physical metric or assume that every candidate connection is Levi-Civita.

Take $v=1/3$ at the test. In this orthonormal coframe $`F_i`$ is exactly $i$ times the algebraic triple from the wave test with $`x_i=X_{ii}`$. The phase comparison is made on the curvature triples after computing the connections. With the $+2i$ convention the first-variation map $`K_k`$ is multiplied by $i$, and the density Hessian at $-X$ is minus that at $X$. Therefore $`K_k^{\mathsf T} f_{XX} K_k`$ is unchanged. With $-2i$ the map acquires a factor $-i$ and the Hessian is unchanged, giving the opposite overall symbol sign. The coordinate amplitudes $`\iota_u F`$ span the same complex space and gauge amplitudes are unchanged. Common positive rescaling of the $`x_i`$ is immaterial by homogeneity.

There is also a check using only positive real arguments of $f$ in the original $+2i$ convention. Take the conjugate connection with $`A_i=-i a_i\,dy^i`$. Now the curvature is $-i$ times the conjugate algebraic triple, $`F_i\wedge F_j/(2iV)=Y_{ij}`$, and the same equations follow by conjugation. With $+2i$ in the denominator, $`K_k`$ becomes $i$ times the conjugate algebraic map for real $k$, so the symbol is minus the conjugate algebraic symbol. Its complex kernel dimension is unchanged. This alternative exchanges chirality. The first construction preserves it.

**Conclusion.** The requirement of two complex symbol amplitudes on every nearby algebraic triple in the local theorem is equivalent to that requirement on these solutions in the three indicated directions. It even suffices to take one fixed axis and every ordering of the initial shapes by cyclic symmetry. These are solutions of each candidate's own equations. Real homogeneous solutions do not guarantee that the nonlinear evolution of general perturbations preserves metric reality. In particular this is not a proof of two freely propagating real modes.

### Check against the minimal polynomial normalization

For the [polynomial constraint of the two-amplitude family](nullscore.md#3-three-directions-make-the-gradient-surface-flat-in-invariant-coordinates), use

```math
 G(P)=\mathrm{tr}P-\sigma_2(P)+c\det P,\qquad
 G_P=\alpha X,\qquad \alpha=\mathrm{tr}(G_P)/3 .
```

Here $`\alpha`$ is real positive near $I$ in shape space. To avoid any reliance on a freely chosen volume, take exactly the [minimal polynomial prescription, equations (4.15)–(4.19)](https://arxiv.org/pdf/2012.05706#page=12), with coefficients $(c,2c-1,4c-3,8c-6)$ and discriminant $4c-3$ in the notation of the [cubic comparison](nullscore.md#4-one-cubic-coefficient-fixes-the-remaining-parameter). Its pre-Hamiltonian is $`\widetilde H=\det(\psi)G(2I+\psi^{-1})`$. On the constraint,

```math
 \widetilde H_\psi=-\alpha\det(\psi)C,\qquad
 H_{\rm KM}=\frac{\widetilde H}{\det(\widetilde H_\psi)},\qquad
 (H_{\rm KM})_\psi=\frac{C}{\alpha^2\det X}.
```

Indeed $`\det C=(\det U)^2\det X`$. Thus the multiplier four-form in (2.10) and the volume in (3.16) are both $`\alpha^2(\det X)mV/3`$. This sets $`v=\alpha^2(\det X)/3>0`$. The curvature equation, constraint and covariant closure still hold. In particular the metric and its first time derivative are real along the solution.

**A special sector that needs care.** The statement after [Krasnov and Mitsou, equation (5.66)](https://arxiv.org/pdf/2012.05706#page=29) suggests that a nonzero discriminant allows only the maximally symmetric solution with the spatial momentum proportional to the magnetic field. The homogeneous solutions above appear to be exceptions to a literal reading of that inference. In these solutions the ratio matrix between the spatial two-forms $B$ and $F$ is $U$, nonscalar for distinct shapes. In (5.66) the time derivative of $`\psi`$ is real diagonal and its spatial covariant derivatives are purely imaginary off-diagonal, since the spatial connection is imaginary and $`\psi`$ is homogeneous real diagonal. With real diagonal internal metric the time-space contractions vanish and the other contractions are real. The [potential in equation (4.57)](https://arxiv.org/pdf/2012.05706#page=16) is real here. The displayed tertiary test therefore vanishes throughout this sector.

For example take the determinant theory $c=1$, with discriminant one. It lies in their $`\lambda_E=0,\lambda_S\ne0`$ family. Its equivalent [equation (4.29)](https://arxiv.org/pdf/2012.05706#page=13) is especially simple. Shifting the momentum from $P-2I$ to $P-I$ gives $`\psi_*=(P-I)^{-1}`$ and pre-Hamiltonian $`1+\det\psi_*`$. Put $`g_*=(\det X)^{1/3}`$ and $`w_i=1-p_i=g_*/X_{ii}`$, so $`\prod_i w_i=1`$. Then $`G=1-\det(I-P)`$ and $`\alpha=1/g_*`$. The prescribed metric has

```math
 v=g_*/3,\qquad N=g_*/3,\qquad
 l_i=a_i/\sqrt{w_i},\qquad
 \frac{w_i'}{w_i}=3b_i-1,\qquad
 \frac{l_i'}{N l_i}=\frac{1-b_i}{2N}.
```

The derivative follows from the full field equation. In the shifted variables the pre-Hamiltonian derivative is precisely $`\mathrm{diag}(w_i)`$, of determinant one. Thus the fixed normalization again gives $`v=g_*/3`$. In the diagonal metric the spatial sectional curvatures for planes $i,j$ are $`(l_i'/N l_i)(l_j'/N l_j)`$, by substitution of $`\Gamma^s_{ii}=l_i l_i'/N^2`$ and $`\Gamma^i_{si}=l_i'/l_i`$. They differ for distinct $`b_i`$, excluding constant curvature.

The anisotropy is not confined to this disconnected family. For each fixed real $c$, choose $`b_i=1/3+\epsilon_i`$ with $`\epsilon`$ tending to zero along a fixed direction with distinct entries and zero sum. Section 1 gives $`b_i'=-\epsilon_i+O(\|\epsilon\|^2)`$. Since the prescribed $N$ is a smooth symmetric function of shape, $`N'/N=O(\|\epsilon\|^2)`$. Differentiating $`l_i`$ thus gives $`l_i'/l_i=1/3-\epsilon_i/2+O(\|\epsilon\|^2)`$, again implying unequal sectional curvatures. In particular this applies for $c$ arbitrarily near $3/4$.

This is a local check of the displayed equations with real couplings. It makes no claim of a regular inhomogeneous phase space or unconstrained local degrees of freedom. A count of freely specifiable functions is a different question from existence of exceptional families depending on finitely many constants.

**A separate check in canonical variables.** For $c=1$, use the shifted momentum with pre-Hamiltonian $`1+\det\psi_*`$. Denote the diagonal magnetic components by $`\mathcal B_i`$ to distinguish them from the earlier two-forms. In the conventions of [equations (4.21), (4.24)](https://arxiv.org/pdf/2012.05706#page=12) and [the action (6.1)](https://arxiv.org/pdf/2012.05706#page=29) take

```math
 A_i=i a_i,\quad \mathcal B_i=-m/a_i,\quad
 E_i=w_i m/a_i,\quad \widehat N=g_*/(3m).
```

Use zero shift, Gauss and reality multipliers. The Gauss and vector constraints hold by homogeneity and diagonality. The constraint $`\widehat H=\det E+\det\mathcal B`$ vanishes. The densitized inverse spatial metric has entries $`-E_i\mathcal B_i=w_i m^2/a_i^2>0`$, giving the same $`l_i`$. Since $`\det\mathcal B=(A_1A_2A_3)^2`$ here, the equations with independent multiplier $`\widehat N`$ read

```math
 A_i'=i\widehat N\,m^2/E_i=i b_i a_i,\qquad
 E_i'=-i\widehat N\,2\det\mathcal B/A_i=2b_i E_i .
```

These are the derivatives above. Off-diagonal variations of the algebraic determinant terms vanish at these diagonal matrices. Spatial derivative terms integrate to zero against compact variations since all coefficients are spatially constant. The canonical check therefore also tests variations outside the ansatz.

One explicit parameterization takes positive constants $`d_i`$ near one with product one. Solve $`\prod_i(d_i+u)=e^{3s}`$ through $u(0)=0$. Then

```math
 w_i=e^{-s}(d_i+u),\qquad X_{ii}=u'/(d_i+u),\qquad
 a_i=a_i(0)\left[(d_i+u)/d_i\right]^{1/3}.
```

Differentiating the product gives trace three, $`g_*=e^{-s}u'`$ and $`w_i'=g_*-w_i`$. This supplies the claimed solution independently of inverting the gradient graph.

**Independent four-dimensional check.** Use an orthonormal frame and denote proper time derivatives by $`\dot f=N^{-1}df/ds`$. Put $`x_i=1/w_i`$, $`S=\sum_i x_i`$, $`H_i=\dot l_i/l_i`$. Then $`\prod_i x_i=1`$ and

```math
 N=1/S,\qquad \dot x_i=(S-3x_i)x_i,\qquad
 H_i=(S-x_i)/2,\qquad \sum_i H_i=S.
```

Compute the Ricci tensor directly from the diagonal metric. Its off-diagonal components vanish, and the remaining components are

```math
 R_{00}=-\sum_i(\dot H_i+H_i^2),\qquad
 R_{ii}=\dot H_i+S H_i .
```

Compare with the trace reversal of [equation (4.65)](https://arxiv.org/pdf/2012.05706#page=17), which gives $`R_{ab}=T_{ab}/4+\eta_{ab}V`$ here. Use the shifted pre-Hamiltonian $`1+\det\psi_*`$, so $`\psi_*=-\mathrm{diag}(x_i)`$, its normalized Hamiltonian derivative is $`M=\mathrm{diag}(1/x_i)`$ and $`\Delta=1`$. In [equation (4.57)](https://arxiv.org/pdf/2012.05706#page=16) the coefficients $`(\lambda_E,\lambda_S,\lambda_B)=(0,-1,0)`$ give $`V=\sigma_2(x)`$. Write $`T_{ab}=\mathrm{tr}(M D_a\psi_* M D_b\psi_*)`$. Time differentiation is diagonal. In spatial direction $i$ the connection acts by $`i\,a_i/l_i`$ times the generator in the complementary plane. Thus $T$ is diagonal with

```math
 T_{00}=\sum_i (S-3x_i)^2,\qquad
 T_{ii}=-2(x_j-x_k)^2.
```

Here the factor $`a_i^2/(l_i^2 x_j x_k)`$ is one. Substituting into the two independent calculations gives

```math
 R_{00}-T_{00}/4=-\sigma_2(x),\qquad
 R_{ii}-T_{ii}/4=\sigma_2(x).
```

For unequal $`x_i`$ the real metric is not even Einstein. For example $`R_{00}+R_{ii}=\big[4(x_j-x_k)^2+6(x_i-x_j)(x_i-x_k)\big]/4`$ is strictly positive when $`x_i`$ is a strict extremum. This check uses the published effective equations only to cross-check the solution already constructed.

## 3. One expansion factor can identify the law

Fix any $`s_*>0`$ and $`q=e^{-s_*}`$. Suppose two candidate laws give the same shape at $`s_*`$ from **every** nearby diagonal starting shape. Then they agree locally after normalization. In fact $`T=Z_2\circ D_1`$ satisfies $T(qz)=qT(z)$ on traceless diagonal inputs and $T'(0)=I$. Iterating gives $`T(z)=\lim_{n\to\infty}q^{-n}T(q^nz)=z`$. Thus the gradients agree on trace-three tangent directions. The values agree at $I$, so integration, rotation invariance and homogeneity prove the claim. Without normalization a common rescaling and a trace term are invisible.

There is a particularly small test once both symbol amplitudes have been required. The [gradient constraint](nullscore.md#3-three-directions-make-the-gradient-surface-flat-in-invariant-coordinates) then reads $`\mathrm{tr}P-\sigma_2(P)+c\det P=0`$. For $E=X-I$, normalizing its gradient to trace three gives

```math
 E=Z+c\Pi(Z^2)+O(\|Z\|^3).
```

Indeed the gradient is $`I+P-\mathrm{tr}(P)I+c\,\mathrm{adj}(P)`$ and $`\mathrm{tr}P=O(\|Z\|^2)`$. Inverting, contracting by $q$ in $Z$, and returning to $E$ gives

```math
 E(s_*)=q E(0)-c q(1-q)\Pi(E(0)^2)+O(\|E(0)\|^3).
```

For $`E(0)=d\,\mathrm{diag}(2,-1,-1)`$ define $`u(d)=(X_{11}(s_*)-X_{22}(s_*))/3`$. When $m$ doubles,

```math
 \lim_{d\to0}\frac{u(d)+u(-d)}{2d^2}=-c/4 .
```

The square-root theory predicts $-3/16$ and the determinant theory $-1/4$. These are conditional predictions for preparing and tracking a connection. The cubic brightness coefficient of the [detector comparison](nullscore.md#4-one-cubic-coefficient-fixes-the-remaining-parameter) would be $(3+16L)/27$ if $L$ is this measured limit and the same law governs the detector and the field. No observation of that correspondence is assumed.

## 4. Why a finite set of histories is different

Start from the normalized square-root density $`f_0`$ and its coordinate $`Z_0`$. For any finite set of these solutions, take one nonzero $`Z_0`$ from each nonisotropic history and include $`\mathrm{diag}(2,-1,-1)`$. Let $`\mathcal R`$ be the finite set of their numbers $`\rho=(\mathrm{tr}Z_0^3)^2/(\mathrm{tr}Z_0^2)^3`$, interpreting the added matrix as a $`Z_0`$ direction. These ratios are constant along the histories. For $`Z=Z_0(X)`$, extended constantly on positive rays, add to $`f_0`$ the term

```math
 \epsilon\,\mathrm{tr}X
 \prod_{\rho\in\mathcal R}
 \left[(\mathrm{tr}(Z^3))^2-\rho(\mathrm{tr}(Z^2))^3\right]^4,\qquad \epsilon>0.
```

It is analytic, rotation invariant, homogeneous of degree one, nonnegative on the real positive slice and nonzero for some arbitrarily small anisotropies. Indeed the ratio varies continuously between zero for $`\mathrm{diag}(1,0,-1)`$ and $1/6$ for $`\mathrm{diag}(2,-1,-1)`$ along a nonzero path, and $`Z_0`$ is a local coordinate. The added term and its derivatives through order three vanish along every chosen history, including isotropy. All those fields therefore still solve the equations with identical symbols. Every axial comparison agrees as well because two equal eigenvalues give a repeated pair in $`Z_0`$, hence ratio $1/6$ away from zero. Higher even powers conceal any fixed finite derivative order.

Thus no finite set of such histories alone justifies extrapolating the two-amplitude condition to the full neighborhood. The statement concerns the full analytic class before imposing that condition universally.

Run [the finite checks](check_onshell.py) for the [results](onshell_results.txt). The last check compares Laurent polynomial coefficients for the determinant example over the whole positive family. The earlier finite samples cover additional examples. Transcription of the field equations, the treatment of unrestricted variations, local existence, reconstruction and identifiability require the written arguments.
