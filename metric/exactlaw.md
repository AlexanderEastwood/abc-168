# An exact test for arbitrary functions of the Einstein tensor residual

**Three independently expanding spatial directions and a motionless detector suffice to expose every nonzero correction in this class.** The correction can start at arbitrarily high order, so it can pass all [formal perturbation tests](riemannlaw.md#8-requiring-only-a-test-on-small-disturbances). The distinguishing solutions here need not be small disturbances.

[Section 5](#5-a-moving-hopf-detector-and-arbitrary-scalar-dependence-on-its-gradient) allows separate dependence on a moving detector under additional symmetries.

## 1. Precisely what the law can use

Take the [original four-dimensional action](dynamics_test.md#1-precise-classification) and the [tensor residual](riccilaw.md)
```math
 \mathcal E=G+\Lambda g-\kappa S,\qquad Y=g^{-1}\mathcal E .
```
Consider the competing integrand
```math
 cL_0+H(Y),\qquad H(0)=0,\qquad dH(0)=0 .
```
Here $c$ is any constant and $H$ is an oriented natural scalar, real analytic on the **entire** space of Lorentz-self-adjoint endomorphisms in an orthonormal frame. It has no dependence on the detector or its gradients except through $Y$. The trace, determinant and traces of powers can all enter together. Terms with identically zero local variation can be ignored. This includes the round Hopf model and the larger setting space. The restriction on the correction is significant. General coefficients in the [Ricci classification](riccilaw.md) can depend separately on the detector.

**Theorem.** Equality of the two sets of local analytic solutions is equivalent to $`c\ne0`$ and $H=0$. In fact if there is equality just among histories with constant detector and spatially flat diagonal homogeneous metric, the same conclusion follows. No restriction on fourth metric derivatives is used.

Every original solution still solves the competitor since $H$ has vanishing value and gradient at zero. For the converse, take the detector constant. Its stress vanishes and has zero first variation, since all detector terms have at least two gradient factors. Thus the detector equation holds for any metric. Here $`Y=g^{-1}G+\Lambda I`$. Write
```math
 F(y_0,y_1,y_2,y_3)=H(\mathrm{diag}(y_0,y_1,y_2,y_3)).
```
The time entry is $`y_0`$. The real analytic function $F$ is symmetric under **all** permutations. For spatial permutations use signed rotations. For a time-space swap, expand $H$ at zero. Each homogeneous polynomial is invariant under conjugation by boosts. The polynomial identity extends to complex rapidity, and at $`i\pi/2`$ conjugation interchanges the two diagonal entries. Thus the permutation identity holds near zero and then everywhere by real analyticity.

The diagonal restriction also determines $H$. Near a diagonal matrix with distinct real eigenvalues, self-adjoint matrices have distinct real eigenvalues and an orthogonal basis of non-null eigenvectors. The basis may be chosen oriented. Agreement there implies agreement everywhere by analyticity. No assumption about real diagonalizability away from this open set is needed.

## 2. Detecting a nonsingular spatial Hessian

On a spatial three-torus take
```math
 g=-N^2dt^2+\sum_{i=1}^3 e^{2z_i(t)}(dx^i)^2,\qquad
 D=N^{-1}\partial_t,\quad u_i=Dz_i,\quad a_i=Du_i,\quad
 \theta=\sum_i u_i,\quad w=e^{\sum_i z_i}.
```
By direct contraction of the Gaussian-time curvature, with proper time derivative $D$,
```math
 R=2\sum_i a_i+\theta^2+\sum_i u_i^2,\qquad
 y_0=\Lambda-\sum_{i\lt j}u_i u_j,\qquad
 y_i=\Lambda+a_i+\theta u_i-R/2 .
```
Indeed the mixed time Ricci entry is $`\sum_i (a_i+u_i^2)`$ and the spatial entries are $`a_i+\theta u_i`$. The full metric equations follow from variation of the reduced action $`\int N L\,dt`$ where
```math
 L=w\{c(R-2\Lambda)+F(y)\}.
```
Translations and simultaneous reversals of two axes force the metric Euler tensor to be homogeneous and diagonal. Independent variations of the lapse and three $`z_i`$ therefore test every surviving component. In the isotropic restriction all three spatial equations coincide by the additional permutation symmetry.

Set $N=1$ after variation and denote ordinary derivatives by dots. The lapse equation is zero energy,
```math
 0=\sum_i\{u_i(L_{u_i}-\dot L_{a_i})+a_i L_{a_i}\}-L .
```
In fact a lapse variation $n$ changes $`u_i`$ by $`-nu_i`$ and $`a_i`$ by $`-2na_i-\dot n u_i`$. Integration by parts gives the displayed equation. Its left side is constant along solutions of the spatial Euler equations, as follows by differentiation. This formula works for any number of the variables and is unchanged by adding a total proper time derivative of a function of positions and velocities.

If the spatial three-by-three principal block of $F''$ is invertible at some $y$, choose such a $`y\ne0`$. Choose $`u_1=u_2=1`$ and solve for $`u_3`$ to obtain the prescribed $`y_0`$. Then choose $a$ to achieve the three other entries. The acceleration matrix for these entries is $`A=I-\mathbf 1\mathbf 1^\top`$, with eigenvalues $1,1,-2$. Thus
```math
 L_{aa}=w A^\top (F_{y_i y_j})_{1\le i,j\le3} A
```
is invertible. The energy equation has nonzero coefficient row $`-u^\top L_{aa}`$ on the three initial third derivatives. Choose them to solve it. The spatial Euler equations have matrix $`L_{aa}`$ on the fourth derivatives, giving a regular analytic ordinary differential system. Its local solution satisfies every equation, with $`Y\ne0`$ initially. This is the required extra history.

## 3. What if that determinant vanishes everywhere?

Permutation symmetry now makes **every** principal minor of size three vanish everywhere. A real symmetric four-by-four matrix of rank three has a nonzero such minor, since its adjugate is a nonzero scalar times the outer square of a kernel generator. Two alternatives remain.

### Rank at most two everywhere

Fix a real mean $m$ and restrict to $`y=m\mathbf1+v`$ on the three-plane $`\sum v_i=0`$. If the restriction is nonconstant its Taylor expansion at $v=0$ starts, after the constant, with a nonzero invariant homogeneous polynomial $p(v)$ of degree at least two. An invariant linear form on this plane is zero. The Hessian determinant of $p$ on the plane vanishes identically, by taking the lowest possible degree in the vanishing determinant of the restricted Hessian.

Use the ternary zero-Hessian theorem over the complex numbers, as proved in [Watanabe and de Bondt, Theorem 5.3](https://arxiv.org/pdf/1703.07624#page=16). It says that a homogeneous polynomial in three variables with identically vanishing Hessian determinant can be made independent of one variable by a linear change. Thus the subspace of constant directions annihilating $p$ is nonzero. It is permutation invariant, hence the entire complexified plane. Indeed subtracting a transposed vector with two unequal entries from a given nonzero vector gives a nonzero multiple of a coordinate difference, and the orbit of that difference spans the plane. This contradicts the degree of $p$. Consequently $`F=f(\sum y_i)`$ for some analytic $f$.

A nonzero $f$ must have $`f''\ne0`$ somewhere away from zero. Take the isotropic metric with $`z_i=b`$, $`\dot b=h\ne0`$ initially. The argument of $f$ is $`4\Lambda-6\dot h-12h^2`$, so we can achieve that value. The single acceleration Hessian is $36w f''$, invertible. The same energy and evolution argument as in section 2 supplies an extra solution. This also gives a direct proof for the trace case at arbitrary $`\Lambda`$.

### Rank four somewhere

On a small patch with invertible Hessian, take the local Legendre transform
```math
 p=\nabla F(y),\qquad U(p)=p\cdot y-F(y).
```
Its Hessian is $(F'')^{-1}$, with zero diagonal by the vanishing minors. Consequently on a small box $U$ is a polynomial of degree at most one in each coordinate, by successive affine interpolation. Use that polynomial on all of $`\mathbb R^4`$. Both identities
```math
 \nabla U(\nabla F(y))=y,\qquad
 \nabla F(\nabla U(p))=p
```
extend globally by analyticity. In particular $U''$ is everywhere invertible. The polynomial $U$ is symmetric, since its gradient is the inverse of the permutation-equivariant $`\nabla F`$ and an additive constant in a permutation identity vanishes at zero.

Write $`U=\sum_{j=0}^4 b_j e_j(p)`$ in elementary symmetric polynomials, with $`e_0=1`$. At $`p_0=p_1=0`$ its $01$ Hessian entry is
```math
 b_2+b_3(p_2+p_3)+b_4p_2p_3 .
```
If $`b_3`$ or $`b_4`$ is nonzero, choose real $`p_2,p_3`$ making this zero. Then rows zero and one coincide by symmetry and the zero diagonal. This contradicts invertibility. Thus $`U''=b_2(\mathbf1\mathbf1^\top-I)`$, $`b_2\ne0`$. Inverting and applying the vanishing value and gradient of $F$ at the origin leaves just
```math
 F=d\left(\sum_i y_i^2-\frac13\left(\sum_i y_i\right)^2\right),\qquad d\ne0 .
```
This exceptional quadratic really does have a singular spatial acceleration Hessian. It requires a separate test.

## 4. The exceptional quadratic

Write $`z_i=b+\beta_i`$ with $`\sum_i\beta_i=0`$, $h=Db$ and $`s_i=D\beta_i`$. Use the ordinary inner product on the two-dimensional shear plane. Then $w=e^{3b}$ and
```math
 y_0=\Lambda-3h^2+|s|^2/2,\qquad
 y_i=B+(Ds_i+3hs_i),\qquad B=\Lambda-2Dh-3h^2-|s|^2/2 .
```
The quadratic becomes $`F=d(|Ds+3hs|^2+2y_0^2/3-2y_0B)`$. Subtract from $L$ the proper time derivative of
```math
 w\{6ch+4d[(\Lambda+|s|^2/2)h-h^3]\}.
```
This removes all $Dh$ dependence. Denote the remaining expression by $J(b,h,s,Ds)$. It is independent of $`\beta`$ itself. At $s=Ds=0$ one obtains
```math
 J=-w(6h^2+2\Lambda)(c+2d\Lambda/3).
```
If the final factor is zero, **every** isotropic history solves all equations by the isotropic reduction. Choose one with $`y_0\ne0`$.

Otherwise, at $s=Ds=0$ the Hessian of $J$ in $(h,Ds)$ has scalar block $`-12w(c+2d\Lambda/3)`$ and shear block $2wd I$, with zero cross block. Hence it stays invertible for small nonzero $s$. Set $N=1$ and use the two conserved shear momenta $`p=J_s-\partial_t J_{\dot s}`$ from the cyclic coordinates $`\beta`$. Together with $`J_b-\partial_t J_h=0`$ these equations solve for $`\dot h,\ddot s`$ by this same Hessian. The energy constraint is
```math
 hJ_h+s\cdot p+\dot s\cdot J_{\dot s}-J=0 .
```
Choose $h$ with $`\Lambda-3h^2\ne0`$, small nonzero $s$ and $`\dot s=0`$ initially. Choose $p$ to meet the constraint, possible since $`s\ne0`$. Solve the regular analytic system and integrate $`\dot\beta=s`$. This gives another full solution, with $`y_0\ne0`$ at the start.

This exhausts all nonzero corrections. If $H=0$ and $c=0$, every history solves the competing equations, which also fails equality. The remaining case is precisely the original local dynamics.

## 5. A moving Hopf detector and arbitrary scalar dependence on its gradient

There is a much larger class with the same conclusion. Use the round [Hopf setting space](winding.md#2-which-part-of-the-curvature-does-gravity-see) with $`\sigma,\gamma,\kappa>0`$. Allow
```math
 P=cL_0+H(g,q,X,Y),\qquad X=dq,\qquad H|_{Y=0}=0,\qquad H_Y|_{Y=0}=0 .
```
Require real analyticity on the whole space of these arguments, oriented spacetime naturality and target $SO(5)$ symmetry. Impose just one more symmetry. **At fixed $g,q,X$, conjugating $Y$ by an oriented Lorentz transformation preserves $H$.** Thus the law can combine the determinant and traces of powers of $Y$ with arbitrary scalar data of the detector and its gradient, with no factorization requirement. Direct comparisons of the axes of the residual with those of the detector gradient are outside this test. An example outside is $`\mathrm{tr}(Yg^{-1}QYg^{-1}Q)`$ with $Q$ the pulled-back target metric.

**Theorem.** Equality of all local analytic solution sets again holds exactly when $H=0$ and $`c\ne0`$.

Use oriented orthonormal frames. As in [the Hopf block analysis](riccihopf.md#2-symmetry-blocks-and-the-role-of-analyticity), we can test $`X=\mathrm{diag}(v,x_1,x_2,x_3)`$, $`x_i>0`$. Indeed every invertible gradient can be brought to diagonal form by diagonalizing the Lorentz form relative to the positive form $Q$ and then rotating the target frame. The spatial signs can be put into the time entry by pair flips. Transitivity on the sphere makes the choice of $q$ immaterial. Write $F(v,x;y)$ for $H$ on diagonal $X$ and diagonal $Y$. Because of the extra symmetry, the argument of section 1 works at fixed gradient. Hence $F$ is symmetric in $y$ **independently** of $v,x$. This diagonal restriction determines $H$ even on noncommuting data. For each fixed $X$ the conjugates of diagonal $Y$ already cover an open set.

### A regular acceleration and velocity test

Use the [homogeneous three-sphere geometry](dynamics_test.md#homogeneous-tests-with-freely-adjustable-expansion) directly in the competing theory. In the unit quaternion coframe $`\alpha_i`$ write
```math
 g=-N^2dt^2+\sum_i e^{2z_i}\alpha_i^2,\qquad
 q(t,r)=(\cos\chi(t),\sin\chi(t)\,r),\quad r\in S^3 .
```
Use the variables $D,u,a,w$ of section 2. Then $`v=D\chi`$, $`x_i=e^{-z_i}\sin\chi`$, using compatible orientations. Any specified $v$ and positive $`x_i`$ are available initially at $`\chi=\pi/2`$. The variations of $`N,z,\chi`$ test the full equations here. Left translations together with target rotations carry any spatial point to any other. At the identity simultaneous conjugations by imaginary basis units flip any two spatial axes and preserve both fields with the corresponding target rotations. Hence the metric equation is diagonal, and only the $`\chi`$ direction of the setting equation can survive.

At fixed $`z,\chi,u`$ the residual entries take the form
```math
 y_0=C_0+\tfrac12 k v^2,\qquad
 y_i=C_i+(Aa)_i-\tfrac12 k_i v^2,
 \qquad
 k=\kappa(\sigma+\gamma\sum_j x_j^2),\qquad
 k_i=k-2\kappa\gamma x_i^2 .
```
Here $A$ is the matrix of section 2. Spatial curvature contributes only terms independent of $a,v$. In particular $`C_0=\Lambda-R_{\rm spatial}/2-\sum_{i\lt j}u_i u_j+\kappa S_{00}|_{v=0}`$. The velocity terms follow by contracting the [Hopf stress](winding.md#2-which-part-of-the-curvature-does-gravity-see). In that frame the scalar kinetic energy contributes $`\sigma v^2/2`$ to $`S_{00}`$ and every $`S_{ii}`$. The gauge term contributes $`\gamma v^2\sum_j x_j^2/2`$ to $`S_{00}`$ and $`\gamma v^2(\sum_j x_j^2-2x_i^2)/2`$ to $`S_{ii}`$. The velocity term of $`L_0`$ is $kv^2$. Again one may prescribe **all four** $y$ entries while holding $v,x$ fixed by taking $`u_1=u_2=1`$, solving for $`u_3`$ and choosing $a$.

Let $L=wP$. If its four-by-four Hessian in $(a,v)$ is invertible anywhere with $`y\ne0`$, there is an extra local analytic solution there. Indeed in proper time introduce momenta $p$ by adjoining $`p\cdot(\dot z-u)`$ to $`L(z,u,\dot u,\chi,\dot\chi)`$ with $`\dot u=a`$. The equations are
```math
 \dot z=u,\qquad \dot p=L_z,\qquad
 \partial_t L_a=L_u-p,\qquad \partial_t L_v=L_\chi .
```
These are regular evolution equations by the Hessian hypothesis. The lapse condition is $`u\cdot p+a\cdot L_a+vL_v-L=0`$ by the same variation as before. It is conserved and fixes one component of $p$ initially since $`u_1=1`$. This proves the claim. Thus equality of solutions requires the mixed Hessian to be singular for every $v,x,y$.

### Why independently permuting the residual now matters

Let $J$ be the spatial Hessian $`(F_{y_i y_j})_{i,j=1}^3`$. Write $`F_i=F_{y_i}`$ and use $v$ subscripts for differentiation with the residual held fixed. The velocity direction in the $y$ variables is $`(kv,-k_1v,-k_2v,-k_3v)`$. At each event change the basis of the Hessian in $(a,v)$ by using $`A\,\delta a`$ as spatial coordinates and adding $`A^{-1}(k_i v)_i`$ in the acceleration slots of the velocity direction. This cancels the first-order variations of the spatial $`y_i`$ in that direction. It is a change of tangent basis on the Hessian, so the second derivatives of $`y_i`$ still contribute. Dividing out $w$, the resulting matrix is
```math
 \begin{pmatrix}
 J & b\\ b^\top & D_0-\sum_{i=1}^3 k_i F_i
 \end{pmatrix},
 \qquad b_i=F_{iv}+kv F_{i0},
```
```math
 D_0=2ck+F_{vv}+2kv F_{0v}+k^2v^2 F_{00}+kF_0 .
```
The Einstein term is affine in the accelerations, so it adds no further Hessian entries.

If $J$ were invertible anywhere, take an open set where it is invertible and the $`x_i`$ are pairwise distinct. Singularity of the displayed matrix forces
```math
 \sum_i k_i F_i = D_0-b^\top J^{-1} b .
```
At fixed $`v,x,y_0`$ permute only the three spatial residual entries. The right side is invariant, because $J,b$ transform together. The left side pairs the permuted derivatives with **unchanged** $`k_i`$. Transpositions and the distinct $`k_i`$ force $`F_1=F_2=F_3`$ throughout that open set. Differentiating gives equal rows of $J$, a contradiction. This is where the active gauge term and its coupling enter the proof.

### Eliminating the two exceptional forms

For each fixed $v,x$, section 3 now applies to $F$ as a function of $y$. Either it uses only $`\sum y_i`$, or it is the exceptional quadratic. If the latter ever occurs its full Hessian is invertible and it occurs on an open set of gradient data. The quadratic coefficient is read analytically from the Hessian at zero, for example as $`d=-3F_{01}(v,x;0)/2`$. Analytic continuation then makes the quadratic formula valid for all gradients with this coefficient, possibly zero at some gradients.

For that quadratic the spatial Hessian $`J=2d(I-\mathbf1\mathbf1^\top/3)`$ has just the kernel $`\mathbf1`$ wherever $`d\ne0`$. Singularity of the four-by-four matrix forces $`\sum_i b_i=0`$ since the other two eigenvalues of $J$ are nonzero. But
```math
 \sum_{i=1}^3 F_i=-2d y_0,\qquad \sum_i b_i=-2(d_v y_0+dkv).
```
We can vary $`y_0`$ freely at fixed $v,x$ with $`v\ne0`$ and $`d\ne0`$. This is impossible since $k>0$.

It follows that $H$ depends on $Y$ only through its trace $`4\Lambda+\kappa\sigma T-R`$. Any such analytic correction obeys the [scalar exact-solution theorem](dynamics_test.md#8-what-if-we-insist-on-exactly-the-same-solutions). That theorem permits arbitrary dependence on the first detector derivatives. The normalization and vanishing conditions here force the correction to be zero and $`c\ne0`$, as claimed.

This result uses a stronger experimental requirement than agreement of every perturbation. It excludes any additional analytic history, however distant from the original ones. The theorem leaves open corrections that correlate the principal directions of the two tensors.

## 6. A test that compares the axes of the two tensors

Here is a complementary result that permits genuinely mixed contractions. Replace the independent conjugation assumption of section 5 by a specified list of measurements. On the round Hopf sphere require the competing scalar to be invariant under all target isometries, including reflections. Normalize $c=1$. Write
```math
 M=g^{-1}Q,\qquad f_j=\mathrm{tr}(M^jY),\qquad 1\le j\le r,\qquad 1\le r\le3 .
```
Add a real analytic scalar $U(g,q,X;f)$ to $`L_0`$ with $`U=U_f=0`$ at $f=0$. Coefficients may depend on the gradient. The $f$ variables are the only way $Y$ enters the correction.

**If the Hessian $`U_{ff}`$ is nonsingular anywhere at a diagonal gradient with $v=0$, $`x_i>0`$, the law admits extra local analytic solutions.** The test of the Hessian allows arbitrary real inputs $f$. For example this detects every nonzero correction $`a(\mathrm{tr}(MY))^n`$ with constant $`a\ne0`$, $`n\ge2`$, and sums of separate powers of the first two or all three measurements with nonzero coefficients and exponents at least two. An interaction that vanishes whenever the detector has rank at most three can evade this particular test.

### Freezing the latitude

Use the same homogeneous setting as section 5 with $`\chi=\pi/2`$ identically. Reflection in the equator fixes this entire setting and reverses the only possible component of its equation. Thus the setting equation is automatic even for a moving metric. The original reduced Hopf Lagrangian has this reflection symmetry since its gauge term uses the ordinary norm on bivectors. The metric equations still reduce to the three logarithmic scale factors and lapse.

Now the three $`x_i=e^{-z_i}`$ can be prescribed freely at launch. Take them pairwise distinct by a small perturbation. Write $B$ for the three-by-$`r`$ matrix with entries $`B_{ij}=x_i^{2j}`$. Then
```math
 f=B^\top(C+A a),\qquad C=(C_1,C_2,C_3)^\top .
```
The matrix $B$ has independent columns by the Vandermonde determinant and the positivity of the $`x_i`$. Consequently $f$ can be varied independently at fixed metric and rates. The symmetric matrix $`B^\top A B`$ is invertible, since $A$ has signature $(-++)$ and the first column of $B$ has strictly negative squared length
```math
 -2\sum_{i\lt j} x_i^2 x_j^2 .
```
Any subspace containing this vector is the orthogonal sum of that line and a positive definite space.

### The auxiliary variables and the lapse

At these fixed $`x_i`$ choose $`f\ne0`$ arbitrarily small with $`U_{ff}`$ invertible. Such choices exist by analyticity of the determinant and its nonzero value somewhere in the same fiber. Then $`\lambda=U_f`$ is arbitrarily small. Work in a local inversion patch in $`(z,\lambda)`$ and put $`V=\lambda\cdot f-U`$, so $`V_\lambda=f`$ at the inverse. Replace $U$ in the reduced Lagrangian by
```math
 \lambda\cdot B^\top(C+Aa)-V(z,\lambda).
```
The $`\lambda`$ equation restores the original expression, including in the lapse variation. Integrate the acceleration term by parts in proper time, writing $K=AB$. Since $K$ depends only on $z$, the added expression including the volume factor becomes
```math
 w(\lambda\cdot B^\top C-V)-u^\top D(wK)\lambda-wu^\top K D\lambda .
```
In the original Einstein term the acceleration contribution $`2w\sum_i a_i`$ integrates to $`-2w(\sum_i u_i)^2`$ up to an endpoint term. The original kinetic term is therefore $`w u^\top A u`$. The remaining original terms are independent of rates at fixed latitude.

The first-order Lagrangian now has velocity Hessian, in $`(u,D\lambda)`$,
```math
 w\begin{pmatrix}
 2A+O(|\lambda|)&-K\\
 -K^\top&0
 \end{pmatrix}.
```
The estimate follows directly from the two terms linear in $`\lambda`$ that involve $u$. There are no derivatives of the inverse map in this Hessian. At $`\lambda=0`$ the Schur complement of $2A$ is $`-B^\top A B/2`$, invertible. Thus the velocity matrix is regular for sufficiently small chosen $`\lambda`$ even if the inversion patch itself excludes zero.

Choose $u$ with $`u^\top K\ne0`$. The lapse equation is the zero-energy condition for this first-order action. Its row on $`D\lambda`$ is $`-wu^\top K`$, since the only term involving this velocity is bilinear in the two velocities. We may therefore satisfy the condition at launch. Local analytic ordinary differential evolution exists, preserves zero energy and remains in the inversion patch on a sufficiently short interval. The resulting history has the chosen nonzero $f$ initially and is an additional solution.

This proof also works for other lists of linear residual contractions on this sector that give the same displayed form for $f$ with an invertible Gram matrix $`B^\top A B`$. Sections 5 and 6 use different assumptions. Neither covers unrestricted simultaneous tensor dependence.

The [noncommuting test](noncommuting.md) addresses changes that vanish whenever the two tensors commute.

Run **python3 -I -B metric/check_exactlaw.py** for [rational checks](check_exactlaw.py) and [recorded output](exactlaw_results.txt). They test the event construction, Hessian alternatives, lapse equation exceptional reduction and mixed Hessian. The exhaustive argument is the proof above. It does not guarantee that initial data for the additional histories are physically accessible.
