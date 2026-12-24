# One axis can work if we read different components

Every [axial speed](characteristics.md#6-one-direction-misses-a-sign-that-a-second-measurement-recovers) misses a sign in a family of matched beams. So does the whole axial response of the [single gauge scalar](probe.md). Does the axis itself lose the information?

**No.** One drive and four scalar response channels, all constructed from the gauge curvature, suffice to distinguish the full sphere of hidden settings within the model. With more channels we can also reconstruct the entire shifted speed spectrum, including multiplicities, from three response **matrices** at the fixed timelike arguments $-1,-2,-4$. Each matrix requires multiple source and readout channels. All results below refer to the ideal local linear principal response.

## 1. Restrict the probes so gravity is consistent

Use the [sphere, event and frame calibration](probe.md#1-an-exactly-matched-family) of the preceding test. Denote the two gauge matrices by $`C=F_{xu}`$ and $`D=F_{yu}`$. In the 12-dimensional gauge algebra let

```math
S=\mathrm{span}(C,D)^\perp,\qquad \dim S=10 .
```

For $`E\in S`$ use the scalar $`\mathcal I_E=\langle E,F_{uv}\rangle`$. The color $E$ must transform with the field. We explain how to supply it using the same curvature below. We take the null and transverse axes as calibrated external directions on a patch, with $`\partial_v`$ along the common null annihilator. Add $`j\mathcal I_E`$ to the Lagrangian, with $j$ a small scalar drive, and read $`\delta\mathcal I_{E'}`$.

Since $`F_{\mu v}=0`$ identically on the background, changes of $E$ and of the volume density multiply zero. Under an infinitesimal spacetime gauge change with generator $`\xi`$, the possible variation at fixed axes is $`\langle E,F_{u\mu}\rangle\partial_v\xi^\mu=0`$. This is why we project onto $S$ **throughout the patch**. In fact, for setting variation $w$ the exact first variation in these adapted coordinates is

```math
\delta\mathcal I_E=-\langle E,L_u\partial_v w\rangle .
```

This follows immediately from $`F_{uv}=B(X_u,X_v)`$ and $`X_v=0`$, using a $v$-independent background frame. Thus the source force on the settings, after integration by parts, is orthogonal to every background derivative $`X_\mu`$ since $`\langle E,L_u X_\mu\rangle=\langle E,F_{\mu u}\rangle=0`$. Direct metric forcing vanishes. The linearized gravitational divergence constraint is respected. This argument does not justify arbitrary unprojected sources or prescribe a finite-drive stress for external rulers.

Take $`k^\sharp=\partial_u+h\partial_v`$, $`z=k^2=-2h<0`$. Then $`k_v=-1`$. The same forced-symbol calculation as for the [single scalar](probe.md#2-drive-and-read-the-same-scalar) gives the operator on $S$

```math
R(z)=g_0\,\Pi_S L_u P(k)^{-1}L_u^*|_S
=\frac1r\Pi_S Z(zI-Z)^{-1}|_S,\qquad
Z=\rho L_u(I+\rho P_\perp)^{-1}L_u^*,
\quad r=\gamma/g_0,\quad \rho=\gamma/\sigma.
```

Here $`g_0`$ is an unknown common positive gain. Relative gains and signs between channels are calibrated. The response for input $E$ and output $E'$ is $`\langle E',R E\rangle`$. With a nonorthonormal list of colors one must raise the output index using its Gram matrix to get the operator $R$.

## 2. One drive, four outputs

Write $`J_{ij}=E_{ij}-E_{ji}`$ and $`I_{ij}=i(E_{ij}+E_{ji})`$ in terms of matrix units. Drive in direction $Q$ and read in directions $`U_1,U_2,U_3,Q`$,

```math
Q=i\,\mathrm{diag}(2,-2,2,-1,-1),\quad
U_1=I_{35},\quad U_2=I_{34}-I_{21},\quad U_3=J_{35}-I_{21}.
```

They lie in $S$ at the event. To specify any one of them without external color axes, choose twelve independent bracket words in $C,D$ using the [full-rank certificate](../geometry/beam.md#6-can-the-same-method-reach-both-blocks-and-the-relative-phase). Expand the desired reference matrix in this basis once at the calibrated event. Use the same real coefficients on the measured bracket words and project away $C,D$ by Gram subtraction at every point nearby. These operations commute with internal changes of frame, and their first variations drop out as explained above. All background matrices used for this calibration are the same across the sphere.

Let $`t_i`$ denote the $z^{-1}$ coefficient of $`\langle U_i,R(z)Q\rangle`$ for $i=1,2,3$ and let $`t_4`$ use $Q$ as output. Put $`m=g_0/\sigma`$. Then

```math
(t_1,t_2,t_3,t_4)
=m\left(8a,\frac{32d-7b}{4},-\frac{32b+7d}{4},
\frac{26041}{288}+\frac{118}{1+\rho}\right).
```

These are matrix elements of $Z/r$. Since $a^2+b^2+d^2=1$ we obtain

```math
m=\sqrt{(t_1/8)^2+16(t_2^2+t_3^2)/1073},\qquad
n=\frac1m\left(\frac{t_1}{8},-\frac{4(7t_2+32t_3)}{1073},
\frac{4(32t_2-7t_3)}{1073}\right),\qquad
\rho=\frac{118}{t_4/m-26041/288}-1 .
```

The off-diagonal readouts retain signs that eigenvalues can miss. The coefficient at infinity can be recovered by rational interpolation at 24 distinct negative $z$ values per channel. Indeed the denominator degree is at most 12 and the numerator degree at most 11, so cross multiplication gives degree at most 23. This is a sufficient count in exact arithmetic. It can be poorly conditioned.

There is also an existence result at just **one fixed argument** with all four channels. For $`0<\rho\le R_0<\infty`$ and every sufficiently large finite $-z$, apply the formulas above to $z$ times the four responses. After factoring out $m$ the matrix is smooth at $`\rho=0`$ since $Z$ is divisible by $`\rho`$. The processed map converges in $C^1$ on the sphere times $`[0,R_0]`$ to $`(n,\rho)`$. The short-arc Lipschitz argument of the [single scalar test](probe.md#4-finite-measurements-at-principal-order) proves injectivity of the exact data, even with unknown common gain. This states no universal numerical threshold.

## 3. Can projection hide entire modes?

In the decomposition $`S\oplus S^\perp`$ write

```math
Z=\begin{pmatrix}A&B\\ B^*&D_0\end{pmatrix}.
```

We need two facts, $Z>0$ and $`\mathrm{rank}B=2`$.

**Positivity.** At this event the phase curvature correction is zero and $`L_u w=\pi[X_u,w]`$. The adjoint on block anti-Hermitian $Y$ is $`[X_u^\dagger,Y]`$, which is horizontal. Thus the adjoint kernel consists of block generators commuting with $`X_u`$. The upper block of $`X_u`$ is $`4(E_{12}+E_{21})/3`$, and its upper right rectangle is

```math
V=\begin{pmatrix}-i/2&2&-i\\-2&0&0\end{pmatrix}.
```

The coarse block of $Y$ commutes with both the upper block and $`VV^\dagger`$. Since the latter has unequal diagonals this forces a scalar $`i\alpha I_2`$. The fine block then has eigenvalue $`i\alpha`$ on the image of $`V^\dagger`$, spanned by $`e_3,2e_4+i e_5`$. Commuting with the fine block of $`X_u`$ gives that eigenvalue also on $`(4/3)e_4+(7i/24)e_5`$, its image of $`e_3`$. These vectors span all three fine levels. Total tracelessness forces $`\alpha=0`$, so $`L_u`$ has rank 12.

**Cross block.** A two-by-two minor, with rows $`U_1,U_2`$ and columns $C,D$, has paired entries $`\langle U_i,Z(C,D)\rangle/\rho`$ equal to

```math
\begin{pmatrix}
-\dfrac{32a\rho+8a+52\rho+25}{3(4\rho+1)}&0\\
\dfrac{7b-32d}{12}&\dfrac{576(a^2+b^2+d^2)-1327}{288}
\end{pmatrix}.
```

Neither diagonal vanishes on the unit sphere. Hence no eigenvector of $Z$ lies entirely in the unmeasured plane. Even on a repeated eigenspace the projection to $S$ is injective. The residue of $R$ at a shifted eigenvalue $`\lambda`$ is $`\lambda/r`$ times the compressed orthogonal eigenprojection, of rank equal to the multiplicity. We next avoid taking residues altogether.

**Exact proof of the entries.** The [script](check_axial.py) checks both the four outputs and the minor using the matrices in the original setting basis. After multiplying by $`(1+\rho)(1+4\rho)`$, the degree in $`\rho`$ is at most two by the [cubic operator identity](characteristics.md#5-recovering-one-continuous-parameter). The degree in $a,b,d$ is at most two because $`L_u`$ is affine. Three ratios and ten vectors suffice. Use zero, the six signed coordinate vectors and the three pairwise sums of distinct positive coordinate vectors. These determine every constant, linear, square and cross coefficient. In this check the norm is allowed to vary algebraically.

## 4. Three timelike matrices reconstruct the spectrum

Take three distinct $`z_i<0`$ and measure $`R_i=R(z_i)`$. No assumption on simple roots is necessary. The following linear algebra works for any positive $Z$ with a ten-dimensional observed block and rank-two coupling to a two-dimensional hidden block.

1. **Find the gain ratio.** Each $`R_i`$ is negative definite. For the true positive $r$ set
   $`Q_i=z_i[I-(I+rR_i)^{-1}]`$. Block inversion gives
   $`Q_i=A+B(z_i I-D_0)^{-1}B^*`$. The difference $`Q_1-Q_2`$ has rank two. Since $`Q_i=z_i r(R_i^{-1}+r I)^{-1}`$, multiplying the difference on the left and right by the respective denominators proves that
   $`(z_1 R_2^{-1}-z_2 R_1^{-1})/(z_2-z_1)`$ has $r$ as an eigenvalue with eigenspace dimension eight. No other eigenvalue can have that property. Hence the required $r$ is determined by the data.

2. **Find the hidden block in visible coordinates.** Put
   $`\Delta_{ij}=(Q_i-Q_j)/(z_j-z_i)=B[(z_i I-D_0)(z_j I-D_0)]^{-1}B^*`$.
   Both $`\Delta_{12},\Delta_{13}`$ have image $`V_0=\mathrm{im}B`$. Restrict to $`V_0`$ and form $`T_0=\Delta_{13}(\Delta_{12})^{-1}`$. Through the isomorphism $B$ from the hidden plane onto $`V_0`$, this is $`(z_2 I-D_0)(z_3 I-D_0)^{-1}`$. Therefore
   $`\widetilde D=(T_0-I)^{-1}(z_3 T_0-z_2 I)=BD_0 B^{-1}`$ on $`V_0`$.

3. **Reassemble the operator.** Regard $`E=\Delta_{12}`$ as mapping $S$ into $`V_0`$ and let $`\iota:V_0\to S`$ be inclusion. Recover
   $`A=Q_1-\iota(z_2 I-\widetilde D)E`$ and
   $`BB^*=(z_1 I-\widetilde D)(z_2 I-\widetilde D)E`$ with codomain $`V_0`$. On the abstract direct sum $`S\oplus V_0`$ the matrix

```math
\begin{pmatrix} A&\iota\\ BB^*&\widetilde D\end{pmatrix}
```

is similar to $Z$ by transport with $`\mathrm{diag}(I,B)`$. All twelve eigenvalues, including repetitions, follow. Also $A/r$ gives the four coefficients of section 2 directly. The [exact example](axial_results.txt) uses $z=-1,-2,-4$ and verifies similarity by multiplication after generating the observations from the full setting equation.

The experiment trades angular coverage for component access. Nothing in this calculation says that nature supplies such sources or that three matrix measurements have the cost of three scalar measurements.
