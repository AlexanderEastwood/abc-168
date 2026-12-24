# When adding weak waves fixes the gravitational action

**Conditional local theorem.** Among the analytic chiral actions and algebraic metric prescriptions specified below, a single regularity requirement on real solutions near de Sitter space fixes both the action and the prescription. Demand that first variations of actual local solutions can be added. It suffices to demand this just for the [individual waves](commonwave.md) and just for their curvature data through two derivatives at one event. **Eight fixed real wave families arriving from three directions suffice** if all real combinations of their first variations are allowed.

This route does **not** require the earlier [frozen wave bound](wavebound.md), a detector contrast comparison, a postulate about which two signals exist, or a reality propagation formula for a special polynomial family. The individual waves are exact solutions for **every** candidate. We test a sum only to first order. The finite fields can interact in any way consistent with the equations.

**Relation to prior work.** [Krasnov](https://arxiv.org/abs/1103.4498) gave the pure connection action for GR. [Krasnov and Mitsou, Sec. 5.9.2](https://arxiv.org/pdf/2012.05706#page=28) study Lorentzian reality constraints in a chiral polynomial class. The [homogeneous example](onshell.md) tests existence of a special real solution. Here we require that combinations of distinct first variations extend to real solutions. Existence alone cannot supply this premise.

A separate [Krasnov and Mitsou paper, Sections 5.2.2–5.4](https://arxiv.org/pdf/2106.05803#page=15) works with a real $`\mathrm{SO}(1,3)`$ connection and six internal components. Their determinant action in (5.27) involves a sixth root. They distinguish two degrees of freedom in the linearization about a symmetric background from five on generic configurations of their special deformations. Here there are three complex chiral components, a cube root in the determinant alternative, and a different question about real solution families. The arguments do not establish equivalence between the two classes. Neither selection test depends on A, B or C.

**Follow-up.** A [separated pulse experiment](preparation.md) derives the addition property from a continuation assumption. One can [allow the scale to depend on conjugate curvature](realscale.md), or [drop the scale prescription altogether](conformalphase.md) by testing a neighborhood. A separate [measurement converse](wavescore.md) shows when a score is already fixed by detector assumptions.

## 1. What we assume

Take the [normalized actions](nullscore.md#1-inputs-and-statement) near a nonzero scalar curvature matrix. Use a complex three-component connection $A$, curvature $F$, and the holomorphic stationary equation

```math
 d_A(PF)=0,\qquad P=f_X,\qquad df=\mathrm{tr}(P\,dX),\qquad
 X_{ij}=\frac{F_i\wedge F_j}{-2i\nu},\qquad U=\frac{3X}{\mathrm{tr}X}-I .
```

Here $`\nu`$ is any nonzero local volume, the sign agrees with the [real backgrounds](onshell.md), and the equation is for the full connection before restricting solutions to a real metric. Use the branch near $X=I$. The function $f$ is holomorphic, rotation invariant, homogeneous of degree one and real on the real slice. Subtract a trace term and choose scale so that $P(I)=0$ and $`dP_I`$ projects onto traceless symmetric matrices. This assumes a nonzero quadratic response.

**Metric input.** Require a real Lorentzian metric $g$ with the orientation and chirality of the [common wave calculation](commonwave.md). In a matched internal frame let

```math
 F=-s(U)R(U)\Sigma(g),\qquad
 R(U)=\frac{3\sqrt{I+U}}{\mathrm{tr}\sqrt{I+U}},\qquad
 \Sigma_i=-i e^0\wedge e^i+e^j\wedge e^k
```

in a real orthonormal coframe with cyclic spatial indices. The prescribed scalar $s$ is any holomorphic rotation invariant of $U$ with $s(0)=1$. It need not take real values on complex $U$. This specifies the metric volume as well as the chiral subspace. Indeed the coefficient matrix of $F$ in a chiral frame times its transpose is proportional to $I+U$. Factor out the analytic square root. The remaining orthogonal matrix can be absorbed into the chiral frame near the chosen background. Equivalently, use an internal gauge transformation to bring the coefficients to symmetric form for a given real coframe. The unit fixes the de Sitter radius.

For example, in the [minimal polynomial normalization](onshell.md#check-against-the-minimal-polynomial-normalization) with $`G_P=\alpha (I+U)`$ one has

```math
 s(U)=\frac{\mathrm{tr}\sqrt{I+U}}{3\alpha\sqrt{\det(I+U)}} .
```

Divide the wedges by the prescribed metric volume to obtain $`X=(I+U)/(\alpha^2\det(I+U))`$. The relation is algebraic and continues from distinct real shapes. Different choices of how to define a real metric are substantive changes of the problem.

**Regularity input.** Use real analytic solution germs, meaning fields on an arbitrarily small open neighborhood of an event $p$. A tangent is the derivative of an actual analytic one-parameter family through the fixed de Sitter background. Let $V$ denote its first variation of $U$. Ask that any finite real linear combination of the common waves' data

```math
 (V, D V,D^2 V)_p
```

be the corresponding data of some tangent. Derivatives here are background covariant derivatives. Everything is compared in one background frame. Since the background $U$ vanishes identically, a change of coordinates or internal gauge infinitesimally about the identity adds zero to $V$. Fixed background isometries rotate the data and are allowed. There is no quotient that identifies different propagation directions.

**Conclusion.** On the local branch,

```math
 \boxed{\quad s=1,\qquad f(X)=2\,\mathrm{tr}X-\tfrac23(\mathrm{tr}\sqrt X)^2.\quad}
```

The trace term and the nonzero overall scale have no effect on the interior stationary equation. This is the [pure connection Einstein action](https://arxiv.org/abs/1103.4498). Conversely the normalized Einstein member admits all these combinations locally, even preserving each given wave along its own parameter axis. See [local analytic existence](tangents.md).

## 2. Where the first departure would enter

Set

```math
 I+T(U)=s(U)(I-P/2)R(U).
```

This matrix is symmetric since the spectral gradient commutes with $U$. Because $`dP_I`$ is the identity on traceless increments, $R=I+U/2+O(U^2)$ and the invariant scalar has no linear term, $T$ starts at order two or vanishes identically. The Bianchi identity gives the equivalent stationary equation

```math
 d_A\big[(I+T)\Sigma\big]=0.
```

Let $`\Gamma`$ be the chiral Levi-Civita connection of $g$, so $`d_\Gamma\Sigma=0`$. Suppose $`T_n`$ is the first nonzero homogeneous Taylor polynomial of $T$, of degree $`n\ge2`$. Along a real solution family parametrized by $t$, put $`Z=T_n(V)`$. Then

```math
 A-\Gamma=t^n a+O(t^{n+1}),\qquad
 \epsilon_{ijk} a_j\wedge\Sigma_k=-(D Z_{ij})\wedge\Sigma_j
```

where the second equation uses the background. To see why, the equation for $`A-\Gamma`$ is algebraic with coefficient $`[(I+T)\Sigma]`$ in the wedge product. The coefficient is invertible at zero, as checked below, and $T(U(t))=t^n Z+O(t^{n+1})$ also through two spacetime derivatives. Thus the connection expansion holds through one derivative. No values of higher amplitude corrections can alter this leading term.

Write $`[\cdot]_{-}`$ for the coefficient matrix along $`\overline\Sigma`$ in a triple of two-forms. Since $F(A)$ is chiral, a necessary condition on every such tangent is

```math
 \mathcal L Z := [d_\Gamma a]_{-}\quad\text{is Hermitian}.
```

Indeed $`[F(\Gamma(g(t)))]_{-}`$ is Hermitian for **any** real metric. In the ordered pairs $E=(01,02,03)$ and $B=(23,31,12)$ let $`\mathcal R`$ be the real matrix of the fully lowered Riemann tensor. Pair exchange makes it symmetric. From $`F^i(\Gamma)=-R^{jk}+iR^{0i}`$ the coefficient is

```math
 \tfrac12[-\mathcal R_{BB}-\mathcal R_{EE}
       +i(\mathcal R_{BE}-\mathcal R_{EB})] .
```

For the perturbed metric use its own frame and projection. Subtract the two curvatures, divide by the real $t^n$ and pass to the limit. This gives the asserted reality requirement on the **complex-linear** second-order operator $`\mathcal L`$ at the background.

## 3. A time derivative detects every symmetric matrix

For $`a_j=z_j e^0+L_{jb} e^b`$, take the spatial volume and $`e^0\wedge B_b`$ components of $`\epsilon_{ijk}a_j\wedge\Sigma_k`$, with $`B_b`$ here denoting the corresponding spatial two-form. They are

```math
 \epsilon_{ijk}L_{jk},\qquad
 \epsilon_{ijb}z_j+i(\delta_{ib}\mathrm{tr}L-L_{bi}).
```

Zero spatial part implies $L$ is symmetric. Zero time part then forces $z=0$ by antisymmetry and $L=0$ by taking a trace and substituting back. This proves the twelve-dimensional invertibility used above.

Let $`\mathcal L[\xi^2]M`$ denote the principal part applied to a second derivative $`\xi\otimes\xi\otimes M`$, with lower derivatives zero. At $`\xi=e^0`$ the right side of the algebraic equation for the first derivative is purely temporal with coefficient $-M$. Thus $z=0$ and

```math
 i(I\,\mathrm{tr}L-L)=-M,\qquad
 \mathcal L[(e^0)^2]M=-iL/2.
```

The last formula projects $`e^0\wedge (L_{ib}e^b)`$ onto $`\overline\Sigma`$. Hence this symbol is injective on symmetric matrices, **including** the scalar part. By a real Lorentz change of coframe the same holds at every timelike covector. The chiral and opposite-chirality bases change by invertible transformations, and the simultaneous internal transformation acts by complex orthogonal conjugation on $M$.

## 4. Making a timelike test from exact waves

Let $`B_n`$ denote the symmetric complex multilinear polarization of $`T_n`$ so $`T_n(V)=B_n(V,\ldots,V)`$. For any $n$ individually available waves $`V_j`$, the coefficient of $`b_1\cdots b_n`$ in $`\mathcal L T_n(\sum b_j V_j)`$ is

```math
 n!\,\mathcal L B_n(V_1,\ldots,V_n).
```

The data for the sum are available by assumption for arbitrary **real** $`b_j`$. The coefficient must therefore be Hermitian. We use this with profiles for which the product inside the operator has zero value and first derivative at $p$.

The [exact wave profiles](commonwave.md) provide, for each spatial direction $d$ of unit length, a null covector $`k=e^0-d\cdot e`$ and a complex symmetric traceless matrix $`M=vv^{\mathsf T}`$, $v$ a rotation of $`(1,i,0)^{\mathsf T}`$ carrying the third axis to $d$. They work for any of our $s$ since a holomorphic rotation invariant on these nilpotent inputs equals its value at zero by the same axial phase argument as for $P$. They provide three separate choices of leading data after real rescaling.

* A profile with $V(p)=M$.
* A profile with $V(p)=0$, $`DV(p)=k\otimes M`$.
* A profile with $V(p)=DV(p)=0$, $`D^2V(p)=k\otimes k\otimes M`$.

Higher derivatives in each case are unrestricted. Rotating around $d$ multiplies the indicated leading matrix by any unit complex phase, without changing $k$. Only real rotations of real solutions are needed.

Fix the $n$ directions and matrices and put $`Y=B_n(M_1,\ldots,M_n)`$. Use a second-derivative profile in one slot and value profiles elsewhere. Next use first-derivative profiles in two distinct slots and value profiles elsewhere. The product rule and the vanishing lower derivatives give, respectively, that

```math
 \mathcal L[k_j^2]Y,\qquad
 \mathcal L[k_j\otimes k_l+k_l\otimes k_j]Y
```

are Hermitian. The bracket denotes application of the principal part to the indicated symmetric derivative tensor. In each experiment rotating just one profile to multiply its leading datum by $i$ makes $i$ times the same output Hermitian as well. A matrix and its multiple by $i$ can both be Hermitian only if the matrix is zero.

If any two directions differ, $`k_j+k_l`$ is timelike since its squared length is $`-2(1-d_j\cdot d_l)`$. Adding the vanishing terms gives

```math
 \mathcal L[(k_j+k_l)^2]Y=0,\qquad Y=0 .
```

This is a linear combination of local derivative tests. It does not propose sending a timelike gravitational wave. Tuples with all directions equal follow by continuity since $`n\ge2`$. Finally the $M$ span all complex traceless symmetric matrices. For each pair of coordinate axes the two dyads of $`e_j\pm i e_l`$ give both a diagonal difference and a symmetric off-diagonal entry by addition and subtraction. Hence $`B_n=0`$, contradicting the first nonzero Taylor coefficient.

## 5. Eight fixed families in three directions suffice

Choose just

```math
 v_1=(1,i,0)^{\mathsf T},\qquad v_2=(1,-i,0)^{\mathsf T},\qquad v_3=(0,1,i)^{\mathsf T},\qquad M_j=v_jv_j^{\mathsf T}.
```

These correspond to rays along $+z,-z,+x$. A spatial rotation at the event is realized by a local de Sitter isometry fixing the event, for example by rotating the tangent space in the hyperboloid model and fixing its normal. Here are the eight real wave families. Each entry lists the phases used for that leading profile. A dash means none is needed.

| Direction | Value | First derivative | Second derivative |
|---|---|---|---|
| $+z$ | $1$ | $1,i$ | $1,i$ |
| $-z$ | $1$ | $1$ | — |
| $+x$ | $1$ | — | — |

Take any tuple of the three dyads with repetitions that contains both $`M_1`$ and $`M_2`$. For $Y$ as above, the second-derivative experiment on a slot of type 1 gives $`\mathcal L[k_1^2]Y=0`$. The two first-derivative profiles on slots of types 1 and 2 give the vanishing mixed term. Each time the type 1 profile supplies the phase variation. To get the other pure term, first swap all labels 1 and 2 in the tuple and use the already proved $`k_1^2`$ identity. Rotate the resulting tensor equation by $`\pi`$ about the $x$ axis. This exchanges $`k_1,k_2`$ and $`M_1,M_2`$ and keeps $`M_3`$ fixed. By rotation equivariance this gives $`\mathcal L[k_2^2]Y=0`$ for the original tuple. No new realizability assumption is used. Now $`k_1+k_2=2e^0`$, so the time calculation alone forces $Y=0$.

For tuples with a single label we already have $`T(z M_j)=0`$ for small complex $z$, because $`P=zM_j`$, $s=1$ and $`R=I+zM_j/2`$ there. Thus $`T_n`$ vanishes on the complex span of $`M_1,M_2`$ and in particular on every $`a(M_1+M_2)=\mathrm{diag}(2a,-2a,0)`$. For any other two labels, generic sums of their dyads are traceless of rank two with distinct eigenvalues $`\lambda,-\lambda,0`$. These are conjugate to one of the same diagonal matrices by a complex orthogonal matrix of determinant one. Indeed the eigenbasis is orthogonal for the bilinear product, so no basis vector has zero norm, and signs can be chosen for orientation. The spectral polynomial $`T_n`$ is equivariant under these transformations by holomorphic rotation invariance. Hence it vanishes on all two-label spans by continuity. Polarizing each restriction now gives zero for every remaining tuple. Consequently $`T_n`$ vanishes on the complex span of all three dyads.

For $`Y=aM_1+bM_2+dM_3`$, direct multiplication gives

```math
 \mathrm{tr}(Y^2)=8ab-2d(a+b),\qquad \det Y=4abd.
```

At $(a,b,d)=(1,1,0)$ the eigenvalues are $2,-2,0$ and the Jacobian determinant of the two invariants in $(a,d)$ is $32$. Thus every nearby invariant pair occurs in this span. These invariants determine the characteristic polynomial of a traceless matrix. The same diagonalization proves that $`T_n`$ vanishes on an open set and therefore identically. Its polynomial nature permits arguments of any size in this step.

Eight is a sufficient count, with no minimality claim. The hypothesis concerns a continuum of real mixing coefficients and exact limiting data. It is not a prescription for eight finite-precision measurements.

## 6. Recovering the density and the metric

Holomorphicity gives $T=0$ locally. Write $`q(X)=-(2/3)(\mathrm{tr}\sqrt X)^2`$. Inverting the defining relation for $T$ gives

```math
 d(f-2\,\mathrm{tr}X)=s^{-1}dq .
```

Here $dq$ has matrix gradient $-2R^{-1}$, and $s$ depends only on shape. Euler homogeneity gives $`f-2\,\mathrm{tr}X=s^{-1}q`$. Differentiation forces $`q\,d(s^{-1})=0`$. Since $q$ is nonzero nearby and $s(0)=1$, the conclusion follows.

Now $`d_A\Sigma=0`$ forces $`A=\Gamma(g)`$ by the same invertibility. Its curvature has no opposite-chirality component. Here is the [Einstein reconstruction](https://arxiv.org/pdf/1103.4498#page=2) directly in blocks. Write $`S=\mathcal R_{EE}`$, $`H=\mathcal R_{EB}`$, $`N=\mathcal R_{BB}`$. Vanishing of the opposite block gives $N=-S$ and $H$ symmetric. Contraction then gives $`\mathrm{Ric}_{00}=\mathrm{tr}S`$, $`\mathrm{Ric}_{0i}=0`$ by antisymmetric contraction of $H$, and $`\mathrm{Ric}_{ij}=-S_{ij}+\delta_{ij}\mathrm{tr}N-N_{ij}=-\delta_{ij}\mathrm{tr}S`$. The chiral block $S-iH$ has trace $-3$ by the choice of scale, so $`\mathrm{tr}S=-3`$ and $`\mathrm{Ric}=3g`$. Conversely every nearby real Einstein metric at this scale gives the same square-root branch and a stationary connection. The [analytic constraint construction](tangents.md) then establishes sufficiency.

## 7. What the physical claim would cost

A continuously differentiable solution map on open data with differentiable lifts of the wave curves through the same data point would suffice. Add velocities in data space and apply the derivative of the solution map, in a topology controlling the indicated curvature derivatives. Continuity of a well-posed evolution by itself would not guarantee this. The necessity proof uses only first differentiability in amplitude with convergence through the indicated spacetime derivatives. We have not deduced such regularity from information preservation. A theory with singular solution branches may reject it. The [two-wave example](wavepair.md) shows the failure explicitly in a one-parameter family. This is a local necessity and sufficiency test within the specified class, independent of any claim of historical priority.

We assumed a four-dimensional Lorentzian sector, de Sitter background, chiral stationary dynamics, nondegeneracy, a holomorphic dependence on curvature and an algebraic volume prescription. We have no exclusion here of nonanalytic laws, metrics defined with derivatives, extra fields, or alternative ways of imposing reality. The result fixes neither the measured cosmological scale nor Newton's constant. It supplies no mechanism turning the finite ABC records into this field or requiring the particular measurement law.

Run [the exact checks](check_waverigidity.py) for the [results](waverigidity_results.txt). They test the component maps, reality, spanning and polarization steps. The analytic proof is needed for the assertion at all orders.
