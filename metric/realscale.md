# Adding waves fixes the action but leaves a choice of clocks

Can the [weak-wave test](waverigidity.md) tolerate a metric scale that depends on the curvature **and its complex conjugate**? Yes, if the scale is real analytic and invariant under changes of chiral frame. **Seven fixed real wave families suffice** when their first effects can mix with arbitrary real coefficients. The test still selects the Einstein action within the normalized chiral class. It fixes the phase of the metric prescription but leaves a positive real analytic invariant function free, normalized to one at zero. An explicit example below shows why this matters for physics.

## 1. Precise extension

Keep the [normalized holomorphic density, full stationary equation and local regularity hypothesis](waverigidity.md#1-what-we-assume) near de Sitter. Change only the class of admissible scalar prescriptions in

```math
 F=-s R(U)\Sigma(g),\qquad U=3X/\mathrm{tr}X-I,\qquad
 R(U)=3\sqrt{I+U}/\mathrm{tr}\sqrt{I+U}.
```

Allow $`s=s(U,\bar U)`$ complex-valued and real analytic in the real and imaginary entries, with $s(0)=1$. Write $`P=f_X`$ for the gradient of the density as before. Require invariance under $`U\mapsto O U O^{\mathsf T}`$ with $`O\in SO(3,\mathbb C)`$, transforming $`\bar U`$ by $`\bar O`$. In particular, this includes boosts. No dependence on a preferred observer, external fields or derivatives is included.

Write $`s=\rho e^{i\phi}`$ near zero with $`\rho>0`$ and $`\phi`$ real, $`\phi(0)=0`$. Set $`\widehat g=\rho g`$. Since $`\Sigma(\widehat g)=\rho\Sigma(g)`$ in the correspondingly scaled coframe, this removes $`\rho`$ from the equation. The shape $U$ is independent of volume. The distinction between a conformal class and a choice of scale is also visible in [Krasnov and Mitsou, equation (5.30)](https://arxiv.org/pdf/2012.05706#page=23).

**Claim.** Requiring all real linear combinations of the seven first variations below, through two spacetime derivatives of $U$ at one event, to arise from actual real solution germs is equivalent to

```math
 f=f_E=2\,\mathrm{tr}X-\tfrac23(\mathrm{tr}\sqrt X)^2,\qquad \phi=0.
```

In this case $`\mathrm{Ric}(\widehat g)=3\widehat g`$ in our units. There is no further restriction on $`\rho`$ within the class above. Conversely, take the [local analytic Einstein families](tangents.md) and put $`g=\widehat g/\rho`$. This realizes the required mixtures. The earlier result for holomorphic $s$ is recovered since a holomorphic positive real function is constant on the local complex domain.

## 2. Which seven experiments?

Use the [common exact waves](commonwave.md) and their normalization up to real rescaling. Put

```math
 v_1=(1,i,0)^{\mathsf T},\qquad v_2=(1,-i,0)^{\mathsf T},\qquad v_3=(0,1,i)^{\mathsf T},
 \quad M_j=v_jv_j^{\mathsf T},\qquad \lambda=(3+4i)/5 .
```

For $`k_j=e^0-d_j\cdot e`$ in the listed direction $`d_j`$, the value, first-derivative and second-derivative profiles give the indicated leading data $`M_j`$, $`k_j\otimes M_j`$ and $`k_j^2\otimes M_j`$ respectively, multiplied by the phase shown. Lower derivatives vanish in each case. Real rotations about the ray supply each phase.

| Direction | Value | First derivative | Second derivative |
|---|---|---|---|
| $+z$ | $`\lambda`$ | $`\lambda`$ | $`\lambda`$ |
| $-z$ | $`\lambda`$ | $`\lambda`$ | — |
| $+x$ | $1,i$ | — | — |

All these waves remain exact for the new prescriptions. On a single ray $`U=z M_j`$, the transformation taking $`v_j`$ to $`t v_j`$ and $`\bar v_j`$ to $`t^{-1}\bar v_j`$ while fixing the third axis along the ray is complex orthogonal of determinant one for $t>0$. By invariance and continuity as $`t\to0`$, $`s(z M_j)=1`$. Thus the original real wave metric works. Invariance under spatial rotations alone would not justify this step.

The phase $`\lambda`$ is chosen so $`\lambda^n`$ is never real for positive integer $n$. Otherwise $`(2+i)^n=\pm(2-i)^n`$, since $`\lambda=(2+i)/(2-i)`$. Reducing Gaussian integers modulo five by $`i\mapsto2`$ makes the left side nonzero and the right side zero.

## 3. The two possible departures

Set $`P_E=(f_E)_X`$ and

```math
 D(U)=(I-P/2)R(U)-I=-\tfrac12(P-P_E)R(U),\qquad
 T=e^{i\phi}(I+D)-I .
```

If $`f-f_E`$ is nonzero on $X=I+U$, let its lowest homogeneous term be $`h_m(U)`$ with $`m\ge3`$ by normalization. Its derivatives along traceless directions start at degree $m-1$. The trace of the gradient difference starts at least one degree later since homogeneity gives

```math
 \mathrm{tr}(P-P_E)=(f-f_E)-\mathrm{tr}\big((P-P_E)U\big).
```

More explicitly, the right side uses only the traceless gradient in the contraction with $U$. Hence the first term of $D$ is $`-\tfrac12\nabla_0 h_m`$ in degree $m-1$, with $`\nabla_0`$ the gradient on traceless symmetric matrices using the bilinear trace. It is nonzero, traceless, holomorphic and real on real inputs. Equality of the two densities on the trace-three slice would instead imply equality by homogeneity.

The real scalar $`\phi`$ has no invariant linear term on traceless matrices. If either departure exists, take $`n\ge2`$ to be the earliest degree of either, using zero for the other term at that degree if necessary. Then

```math
 T_n=D_n+i\phi_n I .
```

Let $B$ be the **real** symmetric multilinear polarization of $`T_n`$. Its traceless part $`B_D`$ is complex multilinear, and its scalar part is $`iB_\phi I`$ with $`B_\phi`$ real multilinear and real-valued. This distinction prevents treating a phase rotation as multiplication by $i$ on the whole expression.

## 4. The timelike test and the action

The [leading curvature calculation](waverigidity.md#2-where-the-first-departure-would-enter) applies with $`\widehat g`$ real. It differentiates in real parameters and needs no holomorphicity of $T$. Equivariance gives the covariant chain rule, including the conjugate connection on conjugate arguments. If $V$ is the first variation of $U$, then $`\mathcal L T_n(V)`$ is Hermitian. The operator $`\mathcal L`$ is the opposite-chirality curvature response obtained by solving the connection equation at the background. Real polarization preserves Hermiticity. The product rule at the event gives the same pure and mixed symbol tests as in [the wave argument](waverigidity.md#4-making-a-timelike-test-from-exact-waves), now requiring Hermiticity of each output.

Take $`Y=B(W_1,\ldots,W_n)`$ with each slot chosen from $`\lambda M_1,\lambda M_2,M_3,iM_3`$, including both axial labels 1 and 2. Repeated slots are allowed since one can assign several real mixing coefficients to a single profile and sum them. Use the second-derivative profile in a type 1 slot and values elsewhere, then first derivatives in a pair of slots of types 1 and 2 and values elsewhere. This tests $`k_1^2`$ and $`k_1\otimes k_2+k_2\otimes k_1`$. To test $`k_2^2`$, swap the two axial labels throughout, use the first test and rotate its identity by $`\pi`$ about $x$. This exchanges the two axial labels, keeps the two transverse values fixed and preserves Hermiticity. Since $`k_1+k_2=2e^0`$, addition and the [temporal symbol formula](waverigidity.md#3-a-time-derivative-detects-every-symmetric-matrix) give

```math
 \mathcal L[(2e^0)^2]Y=\mathrm{tr}(Y)I-2Y
 \quad\text{Hermitian}.
```

Taking its trace yields $`B_\phi=0`$ on the tuple. Its traceless part forces $`B_D`$ to be Hermitian.

* If a type 3 slot occurs, replacing $`M_3`$ by $`iM_3`$ or conversely makes $`B_D`$ change by $`\pm i`$. Thus $`B_D=0`$.
* If only the two axial types occur with unequal multiplicity, rotation around $z$ multiplies $`B_D`$ by a nonconstant phase because the two dyads have opposite rotation weights $`\pm2`$. Real orthogonal conjugation preserves Hermiticity. Hence $`B_D=0`$.
* If the two axial counts agree, remove the common factor $`\lambda^n`$ from $`B_D`$. The remaining matrix is real since conjugation swaps $`M_1,M_2`$, the counts agree and the holomorphic polynomial has real coefficients. It is symmetric, so the nonreal factor $`\lambda^n`$ rules out Hermiticity unless this matrix is zero.

It follows that $`D_n`$ vanishes on the complex span of $`M_1,M_2`$, using also the pure tuples since $`D(zM_j)=0`$. As in [the three-direction proof](waverigidity.md#5-eight-fixed-families-in-three-directions-suffice), generic two-label sums are orthogonally conjugate to diagonal matrices with spectrum $(a,-a,0)$, which occur in this axial span. Thus all two-label restrictions vanish. Together with the already proved mixed terms this kills $`D_n`$ on the whole complex span of the three dyads. Section 5 below explains why this suffices on the full matrix space.

## 5. The phase and the role of boosts

With $`D_n=0`$, only the scalar $`iB_\phi I`$ remains. For every tuple containing label 1 the pure second-derivative experiment alone kills this term. Indeed

```math
 \mathcal L[k_1^2]I=\tfrac12
 \begin{pmatrix}1&-i&0\\ i&1&0\\0&0&0\end{pmatrix}
```

is nonzero Hermitian. For a direct check in the [wedge equation](waverigidity.md#3-a-time-derivative-detects-every-symmetric-matrix) the connection amplitudes are $`(i e^1+e^2,-e^1+i e^2,-i k_1)/2`$. The same label swap handles tuples containing label 2. Purely transverse tuples vanish by the boost argument of Section 2, including arbitrary real mixtures of $`M_3`$ and $`iM_3`$.

Thus both polynomials vanish on the following **real** four-dimensional space:

```math
 Y=a\lambda M_1+b\lambda M_2+\lambda d M_3,\qquad a,b\in\mathbb R,\quad d\in\mathbb C .
```

For $x=ab$, $y=a+b$ its invariants are

```math
 \lambda^{-2}\mathrm{tr}(Y^2)=8x-2dy,\qquad \lambda^{-3}\det Y=4xd.
```

These fill a real open set of complex invariant pairs. Take $a=1$, $b=2$, $d=i$. The map to $(x,y)$ is locally invertible. Holding $xd$ fixed gives $`\delta d=-d\,\delta x/x`$, so fixing the first invariant gives $`8\delta x-2d(\delta y-y\delta x/x)=0`$. Taking real and imaginary parts forces both real increments to vanish. The inverse function theorem now applies. At that sample the spectrum is simple since $`(16-6i)^3\ne54(8i)^2`$. These are polynomial tests of Taylor coefficients, so the sample values need not lie in the original small neighborhood.

Each simple-spectrum traceless symmetric matrix with one of these invariant pairs is complex orthogonally conjugate to such a $Y$ by diagonalization. For the scalar polynomial, apply the conjugate transformation simultaneously to $`\bar Y`$. Full frame invariance is essential here. Hence each polynomial vanishes on an open set and thus identically. This proves first the extension used for $`D_n`$, then the one for $`\phi_n`$. Here invariance and equivariance of the Taylor polynomials hold globally for each fixed frame change, by comparing germs at zero. Their simultaneous vanishing contradicts the definition of $n$, proving the claim. The count of seven is sufficient, with no claim of minimality or finite measurement precision.

## 6. A real scale that changes the gravitational equation for clocks

Choose the Einstein action and

```math
 \rho=\exp\!\left(\kappa\,\mathrm{Re}\,\mathrm{tr}(U^2)\right),\qquad
 g=\widehat g/\rho,\qquad \kappa\ne0\text{ real}.
```

This passes every wave mixture above. If clocks couple to $g$, that metric can fail the vacuum Einstein condition. For a direct example take a diagonal metric $`\widehat g=-d\tau^2+\sum l_j^2(dy^j)^2`$ with positive scale factors and directional rates

```math
 H_j=\dot l_j/l_j,\qquad H_1=h=(3-k^2)/(2k),\qquad H_2=H_3=k=\tanh(3\tau/2)
```

at large finite $`\tau`$. The dot denotes differentiation in $`\tau`$. Differentiation gives $`\dot H_j+(h+2k)H_j=3`$ and $`\sum(\dot H_j+H_j^2)=3`$, so the [diagonal Ricci formula](onshell.md#check-against-the-minimal-polynomial-normalization) gives $`\mathrm{Ric}(\widehat g)=3\widehat g`$. The spatial chiral connection $`A_j=iH_j l_j dy^j`$ gives the coefficient matrix $`N=\mathrm{diag}(-k^2,-hk,-hk)`$ of the chiral curvature. Hence

```math
 U=3N^2/\mathrm{tr}(N^2)-I=\mathrm{diag}(2u,-u,-u),\qquad
 u=\frac{k^4-(hk)^2}{k^4+2(hk)^2}.
```

Here $`u<0`$ and $`\dot u>0`$ since $k$ increases and $hk=(3-k^2)/2$ decreases to one. These events approach the scalar background.

Put $`\omega=-3\kappa u^2`$, so $`g=e^{2\omega}\widehat g`$. Its directional rates in its own proper time are $`e^{-\omega}(H_j+\dot\omega)`$. The same Ricci formula in a $g$-orthonormal frame yields

```math
 \mathrm{Ric}(g)_{11}-\mathrm{Ric}(g)_{22}
   =2e^{-2\omega}\dot\omega(h-k)\ne0.
```

Thus the chiral action and light cones can agree while a proposed clock metric is not Einstein. A coupling to physical clocks or another independent scale principle is needed to resolve that ambiguity. We have assumed a stationary chiral field and the ability to mix weak disturbances. Information preservation alone has not supplied those premises.

Run [the exact checks](check_realscale.py) for the [results](realscale_results.txt). They cover the symbols, phases, invariant map and anisotropic counterexample. The all-orders argument is analytic.
