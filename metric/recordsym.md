# Can every freely moving detector preserve the same information?

**A nonzero field can pass the following protection test in at most one rest frame.** In that frame a positive result has an unexpectedly strong consequence. If the test passes throughout a region and the field obeys the source-free $SU(2)$ Yang–Mills equation, spacetime is locally conformal to a static product with constant-curvature spatial slices. Its Weyl tensor vanishes. The positive geometry inferred from gauge interference, where nondegenerate, has constant sectional curvature $+1$ or $-1$.

This uses **no gravitational field equation**. It also allows an arbitrary space- and time-dependent conformal factor on the physical spacetime. We will see exactly which test gives this restriction, why observer covariance alone does not require it, and why it would exclude generic gravitational tides.

## 1. An adjustable apparatus that needs only a local clock and axes

Use an oriented Lorentzian four-manifold of signature $(-+++)$, a smooth $SU(2)$ connection with coupling absorbed into the potential, and the [generator conventions](gaugesky.md#1-what-a-pair-of-paths-measures) of the gauge comparison. In a future orthonormal frame $`v_0,v_1,v_2,v_3`$ write
```math
 E_i=F(v_0,v_i),\qquad B_i=F(v_j,v_k)
```
for cyclic $i,j,k=1,2,3$. The columns of $E,B$ are real internal three-vectors. For a positive setting $`\lambda`$ take the three probe bivectors
```math
 P_i(\lambda)=\frac{v_0\wedge v_i+\lambda v_j\wedge v_k}{\sqrt{2\lambda}}.
```
Each triple is orthonormal for the wedge pairing in the observer's four-volume units. The ratio $`\lambda`$ adjusts the relative weights of time-space and purely spatial comparisons. Spatial rotations act on the three columns in the same way for every ratio. These settings use the physical frame directly. There is no need to infer the field in order to set the probe plane.

Use the [three-mode interference experiment](gaugechannel.md#1-a-coherent-probe-of-three-curvature-modes), making only the common binary click classical. Signed linear combinations of timelike path comparisons synthesize the three columns at leading order, even though the individual bivectors are not simple. No definiteness of the curvature is needed for the path expansion itself. At small path scale $l$ the click effect is
```math
 \frac{l^4}{48}H_\lambda+O(l^5),\qquad
 H_\lambda=\frac{(E+\lambda B)^T(E+\lambda B)}{2\lambda}.
```

**Test.** The full three-dimensional input, including entanglement with any reference, should admit exact heralded restoration with failure probability $o(l^4)$ at three distinct positive settings. The decoder can depend on the setting and the field. By the [binary instrument lemma](gaugechannel.md#2-binary-instrument-lemma) the optimal failure coefficient is the difference between the greatest and least eigenvalues of $`H_\lambda`$, divided by 48. Thus the test amounts to $`H_\lambda`$ being scalar at those settings, including possible zero responses. Equivalently the leading click probability carries no information about the input state, including relative phases. Ordinary preservation of a closed apparatus does not require this.

### Three settings suffice and two can be fooled

The trace-free part of $`2\lambda H_\lambda`$ is quadratic in $`\lambda`$. Vanishing at three settings implies vanishing identically. In particular $E^TE,B^TB$ and $E^TB+B^TE$ are all scalar. Therefore
```math
 \boxed{E=eO,\qquad B=bO,\qquad O\in SO(3),\qquad e,b\in\mathbb R .}
```
Indeed each nonzero matrix is a signed scalar times a rotation. If both are nonzero, the relative rotation has scalar symmetric part. Its fixed axis forces that part to be the identity, so it fixes every vector. This also proves sufficiency. Wherever the field is nonzero, a nonvanishing matrix from the pair supplies a smooth local choice of $O$ and both coefficients.

For any $`0<\lambda_1<\lambda_2`$ prescribe $`E+\lambda_1 B=(1+\lambda_1)I`$ and $`E+\lambda_2 B=(1+\lambda_2)R`$ with a small nonidentity rotation $R$. Solve these linear equations for $E,B$. At any other setting the pencil is a combination $aI+cR$ with $`ac\ne0`$, so its Gram is nonscalar. Even $EB^T+BE^T$ remains positive definite for sufficiently small rotation since at $R=I$ it equals $2I$. Its trace-free part is nonzero by expanding the same solution. The two tests therefore miss an actual violation of the area law.

Arbitrary $E,B$ at one event occur even for source-free solutions on a flat slab. Prescribe initial data depending only on the first spatial coordinate $x$. Pick internal vectors $C,D$ with $`C\times D=B_1`$. Start with
```math
 A_0=A_1=0,\qquad
 A_2=C\cos x+B_3\sin x,\qquad A_3=D\cos x-B_2\sin x .
```
The magnetic columns at $x=0$ are the desired ones. Set $`\partial_t A_0=0`$ and the transverse velocities $`\partial_t A_2=E_2,\partial_t A_3=E_3`$ constant. Choose $`\partial_t A_1=U(x)`$ by
```math
 U(0)=E_1,\qquad U'=-[A_2,E_2]-[A_3,E_3].
```
This is periodic since the right side has zero mean. The data satisfy Lorenz gauge and the Gauss constraint. The [reduced wave argument](gaugestability.md#a-common-time-interval) provides a smooth local solution. Thus sharpness **at an event** survives the field law. This construction does not prescribe the two-test equalities throughout a neighborhood.

### Boosting the apparatus

Suppose a nonzero field passes. Rotate the spatial axes and the internal axes so the boost is along axis one and $O=I$. At rapidity $`\xi`$, write $`s=\sinh\xi,c=\cosh\xi`$. The first column of $`E'+\lambda B'`$ is unchanged. The second is
```math
 c(e+\lambda b)\,\mathbf e_2 + s(b-\lambda e)\,\mathbf e_3
```
in the internal basis, and the third is its quarter turn in that plane. Thus the boosted eigenvalue spread is exactly
```math
 \boxed{\lambda_{\max}(H'_\lambda)-\lambda_{\min}(H'_\lambda)
 =\frac{1+\lambda^2}{2\lambda}(e^2+b^2)\sinh^2\xi.}
```
Even a **single** setting fails in every other rest frame. Requiring protection in every local inertial frame therefore forces zero curvature. This does not follow from Lorentz covariance. A covariant experiment may yield different readings when the apparatus changes velocity relative to the field. In the passing frame the gauge stress has density $3(e^2+b^2)/2$, zero flux and isotropic pressure one third of the density, by direct contraction. Its unique timelike eigenline identifies the rest frame intrinsically.

## 2. What follows if the test passes throughout a region?

Assume a smooth choice of passing observers on an open region with nonzero field. Equivalently one can use the smooth future timelike stress eigenline just identified. Impose the source-free Yang–Mills equations. We will derive a local normal form for the pair of fields without assuming spatial homogeneity, a cosmological metric or the Einstein equation.

Define the normalized metric
```math
 g_*=\sqrt{e^2+b^2}\,g .
```
A rescaling of the physical metric by $`\Omega^2`$ divides the orthonormal field components by $`\Omega^2`$, so $`g_*`$ depends only on the conformal class and field. In this metric reuse $e,b$ for the normalized components, with $e^2+b^2=1$. Write $`e=\cos\phi,b=\sin\phi`$ locally. Source-free Yang–Mills is unchanged because the Hodge star on two-forms is conformally invariant in four dimensions, by cancellation of two inverse metrics against the volume density.

In an aligned orthonormal coframe $`(t,\theta_1,\theta_2,\theta_3)`$ of $`g_*`$ set
```math
 U_i=t\wedge\theta_i,\qquad H_i=\tfrac12\epsilon_{ijk}\theta_j\wedge\theta_k,\qquad
 F=eU+bH .
```
Here $t$ is the time one-form dual in the coframe sense, so $t(V)=1$ for the normalized observer $V$. From now on $H$ denotes the spatial two-form triple. Write $`(a\times b)_i=\epsilon_{ijk}a_j\wedge b_k`$ with summation, $`D=d+A\times`$ on internal triples, $`F=dA+\tfrac12 A\times A`$. With our orientation $`*U=-H,*H=U`$. Bianchi $DF=0$ and $`D*F=0`$ become
```math
 DU=-d\phi\wedge H,\qquad DH=d\phi\wedge U .
```

### The normalized observers have no shear, expansion or acceleration

Write $`d\phi=h t+p`$, where $`p=\sum p_i\theta_i`$ is spatial. Let $`*_3`$ act on spatial forms in the oriented coframe. We claim
```math
 dt=-*_3 p,\qquad D\theta_i=t\wedge(\mathbf p\times\theta)_i+hH_i,
 \qquad \mathbf p=(p_1,p_2,p_3)^T .
```
For detail write $`dt=t\wedge a+*_3w`$ and $`D\theta_i=t\wedge K_i+*_3L_i`$ with spatial one-forms on the right. The $DU$ equation gives $w=-p$ and $`*_3L_i=a\wedge\theta_i+hH_i`$. The purely spatial part of $`DH_i=\epsilon_{ijk}D\theta_j\wedge\theta_k`$ requires the coefficient matrix of $L$ to be symmetric. The $a$ term is skew and injective in $a$, hence $a=0$. The time part gives
```math
 \epsilon_{ijk}K_j\wedge\theta_k=-p\wedge\theta_i.
```
Taking the spatial star gives the matrix $`(\mathrm{tr}K)I-K^T`$, an invertible linear operation on matrices. Substitution yields $`K_i=(\mathbf p\times\theta)_i`$.

It follows that $`\mathcal L_V t=0`$ and $`\mathcal L_V\theta`$ is a skew rotation of $`\theta`$ since
$`\mathcal L_V\theta=(\mathbf p-A(V))\times\theta`$.
Thus $V$ is a unit Killing field of $`g_*`$. We still have to rule out rotation of its congruence.

### The possible twist vanishes

Choose spatial coframes invariant along $V$ by transport along its flow, rotating the internal frame with them to maintain alignment. Locally these rotations lift to $SU(2)$. The $`\theta_i`$ are then pulled back from the three-dimensional space of flow lines, carrying the metric $`\gamma=\sum_i\theta_i^2`$. The form $p$ also descends there since $`dt=-*_3 p`$ and $`t,\theta`$ are invariant. Taking $d^2t=0$ gives $`\mathrm{div}_\gamma p=0`$ using the metric dual. Moreover
```math
 dh=\mathcal L_V d\phi=V(h)t,\qquad
 0=d^2h=d(V(h))\wedge t+V(h)dt .
```
Consequently $V(h)=0$ wherever $`p\ne0`$.

Let $`\omega`$ be the spatial connection vector of $`\gamma`$, pulled back from the flow-line space, so $`d\theta+\omega\times\theta=0`$. Comparing with the equation for $`D\theta`$ yields
```math
 A=\omega+\mathbf p\,t+f\theta,\qquad f=h/2.
```
The time component follows by contraction with $V$, and the spatial part is unique by the same invertible matrix operation as above. Contract the curvature with $V$. In these frames $`\mathcal L_V A=V(f)\theta`$ and
```math
 e\theta=\iota_V F=\mathcal L_V A-D\mathbf p
      =V(f)\theta-d_\omega\mathbf p-f\theta\times\mathbf p .
```
Here $`d_\omega`$ is the covariant derivative for $`\omega`$. The last term has zero spatial trace. Taking the trace gives $`3e=3V(f)-\mathrm{div}_\gamma p=3V(f)`$. Hence $e=0$ throughout the open set where $`p\ne0`$. But $`\cos\phi`$ identically zero on an open set implies $`d\phi=0`$ there. This contradiction proves $p=0$ everywhere.

### A forced conformal geometry

Now $dt=0$, so take $`t=d\eta`$ locally. Both $`\phi`$ and $f$ depend only on $`\eta`$. The curvature is
```math
 F=f' U+F_\omega+f^2 H,\qquad F_\omega=d\omega+\tfrac12\omega\times\omega .
```
Comparing with $eU+bH$ gives $f'=e$ and $`F_\omega=(b-f^2)H`$. The coefficient depends only on $`\eta`$ but the spatial quantities are time-independent, so $K=f^2-b$ is constant. The curvature matrix of the spatial connection is $`(\epsilon_{ikj}(F_\omega)_k)_{ij}`$, thus $`F_\omega=-KH`$ means constant sectional curvature $K$.

We have proved the following local classification.
```math
 \boxed{\begin{aligned}
 g &= \Omega(\eta,x)^2(-d\eta^2+\gamma_K),\qquad A=\omega+f(\eta)\theta,\\
 e&=f',\quad b=f^2-K,\quad f''+2f(f^2-K)=0,\quad
 f'^2+(f^2-K)^2=1 .
 \end{aligned}}
```
The second-order equation follows from $e'=-h b$. The last equation is the chosen normalization. Conversely any such solution with **arbitrary positive smooth** $`\Omega`$ satisfies both covariant exterior equations by direct substitution and passes every ratio test. The homogeneous Yang–Mills ansatz on a prescribed cosmological metric is familiar. Compare [Gal'tsov and Davydov, equations (1)–(5)](https://arxiv.org/pdf/1012.2861#page=2), with opposite magnetic sign. The argument here starts with the protection condition and derives the product representative and the ansatz. We make no priority claim.

## 3. Which gravity survives?

**The Lorentzian metric is conformally flat.** For the normalized product, spatial Ricci is $`2K\gamma_K`$ and time Ricci is zero. The Schouten tensor $`\mathrm{Ric}/2-Rg_*/12`$ equals $`K(t^2+\gamma_K)/2`$. Its metric product in the curvature decomposition accounts for the whole Riemann tensor. Thus the Weyl tensor vanishes, and conformal rescaling preserves that vanishing. See [Gover and Nurowski, §2](https://arxiv.org/pdf/math/0405304#page=5) for the conformal curvature formulas.

**The internal geometry has constant curvature wherever $`eb\ne0`$.** The wedge matrix $EB^T+BE^T=2ebI$ there gives the [squared-area law](gaugesky.md#the-test-uses-only-the-planar-data). In the normalized frame the positive metric is
```math
 q=\frac{e^2}{|b|}d\eta^2+|b|\gamma_K .
```
Indeed its squared areas of time-space and spatial planes are $e^2,b^2$ and the remaining mixed term in the gauge Gram matrix is a four-form. Write $`r=\sqrt{|b|}`$ and $`ds=e\,d\eta/r`$. Then $`dr/ds=\mathrm{sign}(b) f`$ and $`d^2r/ds^2=\mathrm{sign}(b)r`$. For $`q=ds^2+r^2\gamma_K`$ the mixed and spatial sectional curvatures are $-r''/r$ and $(K-r'^2)/r^2$ in $s$, from $`\Gamma^s_{ij}=-rr'\gamma_{ij}`$ and $`\Gamma^i_{sj}=(r'/r)\delta^i_j`$ with the remaining spatial connection that of $`\gamma_K`$. Both equal $`-\mathrm{sign}(b)`$, and components with just one time index vanish. This strengthens the Einstein condition in this model. The exceptional zero product matters. For example $f=0,K=1$ gives a purely magnetic field that passes protection but has degenerate planar data.

**No Einstein dynamics follows.** Take $K=0$ and a local solution with $`f(0)=1/\sqrt2`$ and $`f'(0)=\sqrt3/2`$. With $`\Omega=1`$ the physical spacetime is flat even though the gauge stress has positive null contraction in every null direction. It cannot satisfy an Einstein equation sourcing that stress with nonzero coupling, for any cosmological constant. The same field passes for every $`\Omega`$. For instance $`\Omega=\exp(c\eta^2)`$ has the same value and first derivatives at the origin for all $c$, but changes the spacetime scalar curvature there to $12c$ by the conformal scalar-curvature formula.

Requiring all three protection tests to pass in a preferred rest frame selects a narrow family of geometries, with both a dynamical gauge law and an information postulate supplied as inputs. Demanding the same protection for all velocities removes the field. Neither alternative explains why nature should choose a particular detector record or the scale factor of spacetime.

## 4. Four extra memory states remove the restriction

Is the full-state requirement itself forced by rotational symmetry and lossless use of the three input modes? Consider an extra **coherent** register of dimension $m$ bypassing the field. Encode the input $`v\in\mathbb C^3`$ before one run by
```math
 Wv=\frac{1}{\sqrt3}\sum_{i=1}^3 |i\rangle\otimes V_i v ,
 \qquad V_i:\mathbb C^3\to\mathbb C^m.
```
Use one fixed encoder for all fields. The memory stays accessible for recovery. To exclude just routing every input into one fixed probe mode, require equal average use of the probe, meaning that a maximally mixed input produces a maximally mixed probe. This holds automatically for an encoder intertwining spatial rotations with a product action on the probe and memory, since the only three-by-three matrices commuting with all rotations are scalar. Sign flips of pairs of axes and cyclic permutations already prove this.

Under the single coherent click and no-click convention of section 1, the exact minimum $m$ permitting perfect restoration for **every field** is
```math
 \boxed{\ \ 4\ \text{with a field-dependent decoder},\qquad
          9\ \text{with a single universal decoder}.\ \ }
```
Here the decoder may use the classical outcome, the apparatus settings and the path length. The conditions are imposed for all sufficiently short paths. Both encoders attaining the bounds respect spatial rotations on the modes.

**Why four are needed.** Exact restoration forces the compressed click effect to be scalar. Already in the leading term the available effects span all real symmetric three-by-three matrices. Indeed at a point take $B=0$ and arbitrary $E$. The data in section 1 realize these fields on a flat slab.

Consequently $`W^\dagger(S\otimes I)W`$ is scalar for every real symmetric $S$. Its scalar is $`\mathrm{tr}(S)/3`$ by equal average use. Taking matrix units on the diagonal and their symmetric combinations gives
```math
 V_i^\dagger V_j+V_j^\dagger V_i=2\delta_{ij}I .
```
Each $`V_i`$ is an isometry, so $`m\ge3`$. If $m=3$ make $`V_1=I`$ by a memory rotation. Then $`V_2,V_3`$ are invertible skew-Hermitian matrices anticommuting with each other, impossible in odd dimension by determinants.

**Why four suffice even at finite path length.** For $m=4$, put
```math
 V_i v=(-v_i,\ \mathbf e_i\times v)\quad\text{in}\quad \mathbb C\oplus\mathbb C^3
```
with the real cross product extended complex linearly. The dot and cross products make $W$ intertwine rotations. The displayed block identities follow from the vector triple product, and $`\mathrm{tr}(V_i^\dagger V_j)=3\delta_{ij}`$ gives equal average use. The exact click effect of our singlet experiment is real symmetric. In fact its entries are proportional to
```math
 \mathrm{tr}\big((U_i-U_0)^\dagger(U_j-U_0)\big),
```
which is real since each product of two compared $SU(2)$ transports has real trace. This uses the matched phases and singlet of the specified instrument. Both effects therefore compress to scalars for this encoder. Undo each scaled isometry on its image, with knowledge of the actual branch maps. This works for every velocity and every field. Even so, the memory alone does not carry an exactly recoverable copy. Some $`V_i^\dagger V_j`$ for $`i\ne j`$ are nonzero skew matrices, so discarding the probe would violate the scalar compression condition for arbitrary matrix units.

**Why nine for unknown branch maps.** If the same decoder must work for every field, fix a path length and use a common isometric dilation of that decoder for the click branch. Every encoded click output must map to $`v\otimes\xi_F`$ with a vector $`\xi_F`$ depending on the field but independent of $v$. Purity and linearity force this, with the norm absorbing the click probability. Thus cross products of any two encoded branch maps compress to scalars by taking inner products, as in the [common-code argument](gaugechannel.md#a-common-code-without-knowing-the-response). The leading cross products before encoding, divided by $l^4$, include a common nonzero multiple of $`E^T\widetilde E`$ for arbitrary real $`E,\widetilde E`$ by the same initial data and singlet expansion. These span every matrix unit. Hence $`V_i^\dagger V_j=\delta_{ij}I`$ under equal average use. Three mutually orthogonal three-dimensional images require at least nine memory states. If the encoder varies with path length, take a convergent subsequence of isometries as $`l\to0`$ to obtain the same necessary identities in the limit.

Nine suffice by preparing a rotationally invariant maximally entangled pair of three-level systems on the probe and the first memory factor, while keeping the input on the other memory factor. The decoder returns that factor untouched. In this limiting example the bypass is complete.

The four-state construction is a direct counterexample to selecting the geometric restriction by demanding symmetry of the encoder and exact preservation of the **logical** input alone. The information postulate in section 1 must protect the physical input modes without such auxiliary encoding. Nothing in ordinary unitarity mandates that choice.

Run **python3 -I -B metric/check_recordsym.py** for [exact algebra checks](check_recordsym.py) and [results](recordsym_results.txt). The differential classification uses the proof. No experimental confirmation is claimed.
