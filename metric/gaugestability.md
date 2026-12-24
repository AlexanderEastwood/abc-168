# How close to Einstein is a nearly perfect area reading?

**The error can be arbitrarily large, even for source-free Yang–Mills fields.** On a fixed region of flat spacetime, a sequence of smooth fields has leading planar and mixed coefficients converging to those of a [perfect connection](gaugesky.md#3-the-geometry-forced-by-the-ambiguity). Their first derivatives converge too. Yet the trace-free Ricci curvature of the inferred positive metric diverges at an event where all these values and first derivatives agree exactly. At that event one can even prescribe all nine components of the trace-free Ricci tensor arbitrarily.

There is a complementary stability estimate. Controlling **two** derivatives of the area discrepancy, measured using the inferred geometry itself, bounds the failure of the Einstein condition. The distinction is how fast a small mismatch can vary. The positive metric in this test describes gauge transport. The Lorentzian metric on which the Yang–Mills fields propagate is prescribed separately.

## 1. Which metric to infer from imperfect data?

Use the [normalizations for planar measurements](gaugesky.md#2-twenty-planar-readings-and-one-missing-entry). Work with smooth definite $SU(2)$ connections. Orient locally so that the curvature forms $`F_i`$ have positive definite wedge matrix. Use the positive metric $q$ making their span self-dual, with volume
```math
 \mu=\frac16\sum_i F_i\wedge F_i,\qquad
 M_{ij}=\frac{F_i\wedge F_j}{2\mu},\qquad
 S=M^{1/2},\qquad \Sigma=S^{-1}F .
```
This is [Fine's metric for definite connections, Definitions 1.3–1.5](https://arxiv.org/pdf/1111.5005#page=4) using $1/6$ in place of $1/3$ for the displayed component forms, with our generator and area conventions. The three $`\Sigma_i`$ form an orthogonal self-dual frame of squared lengths two. The eigenvalues of $M$ sum to three. The area test passes exactly for $M=I$.

**Planar readings alone determine this metric smoothly throughout the definite regime.** Keep any fixed coordinate orientation for this reconstruction, allowing either sign of the wedge matrix. Let $`G=f^{\mathsf T}f`$ be the curvature Gram matrix in the ordered bivector basis $(01,02,03,23,31,12)$, with $J$ the wedge pairing in coordinate volume units. Planar coefficients give any representative $H=G+cJ$. Split $JH$ into its upper and lower triples of eigenvalues. Let $K$ act by $+1$ on the upper spectral space and $-1$ on the lower. Let $v$ be half the difference of their mean eigenvalues. Then the matrix of inner products on bivectors is
```math
 Q=\wedge^2 q=v JK .
```
Here $`\wedge^2 q`$ has entries $`q_{ik}q_{jl}-q_{il}q_{jk}`$. To check the identity, $cI$ shifts all eigenvalues equally. In a positively oriented $q$-orthonormal basis, $JG$ acts by a matrix with spectrum $`2\,\mathrm{spec}(M)`$ on self-dual bivectors and by zero on the other half if the curvature span is self-dual. In the reverse case its nonzero eigenvalues are $`-2\,\mathrm{spec}(M)`$ on anti-self-dual bivectors. In both cases the upper triple is on the positive wedge space of this metric, $K=J$ in that frame and $v=1$. In general coordinates the eigenvalues of $JG$ scale by the positive volume density, since the wedge pairing is expressed in coordinate units. Equivalently if the frame change to coordinate vectors is $L$ and $`W=\wedge^2 L`$, then $`W^{\mathsf T}JW=(\det L)J`$ and $JG$ transforms by similarity times $`\det L`$. This proves the formula. The two triples are separated by a gap, so the projectors are smooth even at repeated eigenvalues within a triple, for example by integrating the resolvent on separate contours. The [cofactor reconstruction](rigidity.md#1-recover-all-inner-products-from-areas) recovers $q$ smoothly from $Q$.

This fixes the inference rule even when the data fail the perfect area test. It is independent of the unknown four-form in $H$.

## 2. The two-derivative bound

For each simple bivector $B$ the area discrepancy is
```math
 R(B)=G(B,B)-Q(B,B)=u^{\mathsf T}(M-I)u,\qquad u_i=\Sigma_i(B).
```
Indeed $`|u|^2=Q(B,B)`$, and unit simple bivectors give every unit $u$ by taking planes through one fixed unit vector. For $j=0,1,2$, let $`r_j`$ be the supremum of the absolute $j$-th covariant derivative of this discrepancy at a point, over $q$-unit simple $B$ and $j$ unit differentiating directions. Differentiate the coefficient tensor using the Levi-Civita connection of $q$, then evaluate on $B,B$. The result is independent of the choice of Gram representative since parallel transport preserves simplicity. Equivalently, letting $`\Gamma`$ be the connection induced by Levi-Civita on the internal bundle through $`\Sigma`$, these quantities are the operator norms of the ordered derivatives $`\nabla_\Gamma^j(M-I)`$ maximized over the differentiating directions. Here $`\Sigma`$ is parallel for the combined connection, and every such internal matrix is symmetric.

If $`r_0\le 1/2`$ at the point, an absolute constant gives
```math
 \boxed{\quad |\mathrm{Ric}_0(q)|_q\le C(r_2+r_1^2).\quad}
```
The subscript denotes the trace-free part in four dimensions. In particular the dependence on derivatives cannot in general be dropped.

To prove it write $`a=A-\Gamma`$ in the vector representation of $`\mathfrak{so}(3)`$, identifying a vector with its cross product action. Bianchi and parallelism give
```math
 [a,F]=-(\nabla_\Gamma S)\wedge\Sigma .
```
The map $`b\mapsto[b,F]`$ on triples of one-forms is invertible by the [quaternion calculation](gaugesky.md#how-many-actual-gauge-fields-are-left). In orthonormal frames it and its inverse have uniformly bounded norm for $`\mathrm{spec}(M)\subset[1/2,3/2]`$ by compactness. The matrix square root has bounded first and second derivatives there. Thus $`|a|\le C r_1`$. Taking one covariant derivative in the displayed linear equation and applying the same inverse gives
```math
 |\nabla_\Gamma a|\le C(r_2+r_1^2).
```
Here the differentiated map on the left contributes a term bounded by $`C|a|\,r_1`$ since $`\nabla_\Gamma F=(\nabla_\Gamma S)\Sigma`$. Consequently
```math
 F_\Gamma=F-d_\Gamma a-\tfrac12[a,a]
```
has anti-self-dual part bounded by $`C(r_2+r_1^2)`$, since $F$ itself is self-dual for $q$.

For clarity, this part of $`F_\Gamma`$ measures the off-diagonal block of the Riemann curvature operator between opposite dualities. Infinitesimal rotations of the tangent frame act on the self-dual forms by their self-dual component, with the anti-self-dual component acting trivially. This follows by acting with the coordinate plane rotations on the three forms $e^{01}+e^{23},e^{02}+e^{31},e^{03}+e^{12}$. Thus a bound on this part of $`F_\Gamma`$ bounds the off-diagonal block up to a fixed normalization. For a block-diagonal curvature operator, complementary orthonormal planes have equal sectional curvature because the operator commutes with the Hodge star. Summing sectional curvatures through each basis vector gives equal Ricci values in every orthonormal frame. Hence the trace-free Ricci contraction vanishes on the diagonal blocks, proving the estimate by linearity.

**A weaker test needs only one derivative.** Suppose $`r_0\le 1/2`$ throughout a region and $`\phi`$ is a smooth symmetric two-tensor compactly supported there. Then
```math
 \left|\int\langle\mathrm{Ric}_0(q),\phi\rangle_q\,\mu\right|
 \le C\int\left(r_1|\nabla\phi|+r_1^2|\phi|\right)\mu .
```
Indeed the linear map taking the anti-self-dual part of $`F_\Gamma`$ to the trace-free Ricci tensor is parallel. It is built from the frame identification by $`\Sigma`$, the rotation action, the two duality projections, transpose of the off-diagonal block and Ricci contraction, all parallel operations. Integrate the $`d_\Gamma a`$ term against the corresponding parallel map applied in adjoint form to $`\phi`$. Integration by parts moves the derivative onto $`\phi`$, while $[a,a]$ costs only $`C r_1^2`$. Thus the same experiment can constrain signed averages against slowly varying tensors even when pointwise inference fails.

## 3. A high-frequency counterexample on actual Yang–Mills solutions

Use coordinates $(t,x,y,z)$ on flat Minkowski spacetime with $x=x^1$, and the generators of [the homogeneous example](gaugesky.md#6-the-same-loss-with-an-ordinary-yangmills-field). The comparison solution is
```math
 A^*_0=0,\qquad A^*_i=b(t)T_i,\qquad
 b''+2b^3=0,\qquad b(0)=b'(0)=1 .
```
Take a small fixed time interval about zero so $b,b'>0$. Its normalized $M$ is the identity. Its inferred metric is hyperbolic,
```math
 q_*=(b'/b)^2 dt^2+b^2(dx^2+dy^2+dz^2).
```
Use the following Cauchy data for integers $`n\ge2`$ and a parameter $`k_n>0`$,
```math
 p_n(x)=\frac{k_n}{3n^2}(\cos nx-\cos(2nx)),\qquad
 A_\mu(0,x)=A^*_\mu(0,x),\qquad
 \partial_t(A-A^*)_\mu(0,x)=(0,0,p_n T_2,-p_n T_3)_\mu .
```
The initial electric fields are aligned with the corresponding spatial potentials. Only the transverse components vary along $x$, so the Gauss constraint $`\sum_i D_i F_{0i}=0`$ holds exactly. Take $`k_n=\log n`$ for divergence.

### A common time interval

Here is why the solutions exist throughout the same slab. Work with spatially periodic data on the covering space, independent of $y,z$ in this first example. Put $`Z=\partial^\mu A_\mu`$, $`D_\mu=\partial_\mu+[A_\mu,\,\cdot\,]`$, raising indices with the Minkowski metric. Solve the reduced system
```math
 D^\mu F_{\mu\nu}+\partial_\nu Z=0 .
```
Its leading operator is $`-\partial_t^2+\sum_{j=1}^3\partial_j^2`$, and the remaining terms are polynomials in $`A,\partial A`$. See also [Selberg and Tesfahun, §3.1](https://arxiv.org/pdf/1309.1977#page=7) for the Lorenz formulation. The identity $`D^\nu D^\mu F_{\mu\nu}=0`$ follows by commuting and contracting, since each commutator of a curvature component with itself vanishes. Thus $`D^\nu\partial_\nu Z=0`$, a linear homogeneous wave equation with zero data. Indeed $Z=0$ initially by the chosen data and $`\partial_t Z=0`$ by Gauss and the reduced time equation. Hence $Z=0$ and the fields solve the full source-free equations.

For a uniform existence estimate, allow the three spatial variables needed in section 4. Take unknowns $`U=(A,\partial_t A,\partial_1 A,\partial_2 A,\partial_3 A)`$. The system is
```math
 \partial_t U=\sum_{j=1}^3 H_j\partial_j U+P(U).
```
The constant symmetric $`H_j`$ exchange the time derivative and the $j$-th spatial derivative blocks and vanish elsewhere. The source $P$ is polynomial. The spatial derivative identities persist since their evolution equations are the spatial derivatives of $`\partial_t A`$.

For $`s\ge0`$ use the spatial norm $`\|U\|_s=\sum_m(1+|m|)^s|\widehat U(m)|`$ on Fourier modes $`m\in\mathbb Z^3`$. The free group multiplies each mode by a unitary matrix. The norm is an algebra norm for scalar products by convolution. The integral equation with this group is therefore a contraction on a bounded ball of continuous functions of time in norm zero on a short fixed slab, using the uniform initial bound for $`k_n=\log n`$ or $`k_n=1`$. Higher norms propagate on the same slab. Indeed in a product of fixed degree the output weight is bounded by a constant times the sum of the input weights. This bounds $`\|P(U)\|_s`$ by $`C_s(1+\|U\|_s)`$ when $`\|U\|_0`$ is bounded. Local contraction in each norm and Grönwall give continuation there, hence smoothness. On uniformly bounded sets in norm $s$, the difference equation gives Lipschitz dependence in that norm.

For $`0<\alpha<1`$, the initial difference from the background in norm $`1+\alpha`$ is $`O(k_n n^{\alpha-1})`$ by the two frequencies. This bound thus holds uniformly in time. It implies convergence of $U$ in spacetime $`C^{1,\alpha}`$. Indeed the first derivatives have difference bounded at that rate in norm $`\alpha`$ by the system, giving the spatial Hölder bound. The undifferentiated difference is Lipschitz in time in norm zero at the same rate. For a spatial derivative difference use the integral evolution over a time increment $h$. Its source difference is bounded in norm zero at that rate, and the free group minus identity costs at most $`C|h|^\alpha`$ from norm $`\alpha`$ to norm zero by the mode multipliers. This proves the time Hölder estimate as well, including for the time derivative by the system.

In particular $F$ converges in $`C^{1,\alpha}`$ for **every** $`\alpha<1`$ in the indicated range. The Gram coefficients, the leading planar and mixed data for bounded coordinate vectors, and the inferred $q$ converge in the same norms by smooth algebra, with definiteness uniform for large $n$. All these claims refer to gauge-field measurements, with no back reaction on spacetime required.

### Exact second derivatives at the origin

Let $`\Delta`$ mean the perturbed value minus the background value at the same point. At $t=x=0$ all differences in $A$ through order two vanish by the data and the reduced equation, since $`p_n(0)=p_n'(0)=0`$. Differentiating that equation once, the lower order terms still agree, so the third derivative differences obey the differentiated free wave equation at this point. The only nonzero ones, up to permutations, are
```math
 \partial_t\partial_x^2\Delta A_i=\partial_t^3\Delta A_i=k_n D_{ii}T_i,\qquad
 D=\mathrm{diag}(0,1,-1)
```
for the spatial indices, without summing $i$. Write $f=(E,B)$ with columns $`F_{01},F_{02},F_{03}`$ and $`F_{23},F_{31},F_{12}`$, respectively. Here $B$ is the magnetic matrix. At this point $E=B=I$ and all their first derivative differences vanish. The only nonzero second differences are
```math
 \partial_t^2\Delta E=\partial_x^2\Delta E=k_n D,\qquad
 \partial_t\partial_x\Delta B=k_n L,\qquad
 L_{23}=L_{32}=1
```
with other entries of $L$ zero. The mixed signs come from $`F_{31}`$ containing $`-\partial_x A_3`$ and $`F_{12}`$ containing $`+\partial_x A_2`$.

For any second derivative pair, denote its differences on $E,B$ by $U,V$. These are symmetric trace-free matrices. The second derivative difference on $q$ is purely spatial, with spatial matrix **$U-V$**. To see this, the lower derivatives agree, so only the linearization at $E=B=I$ matters. The volume derivative for this variation vanishes since $`\mathrm{tr}(U+V)=0`$. The derivative of $M$ is $U+V$. Thus the derivative of the normalized triple $`\Sigma`$ in electric and magnetic columns is
```math
 \left(\tfrac12(U-V),-\tfrac12(U-V)\right).
```
This is exactly the variation of the standard self-dual triple for the spatial coframe change $`I+\tfrac12\epsilon(U-V)`$, leaving $dt$ fixed. Indeed the spatial two-form basis transforms by the cofactor matrix, whose derivative is the negative of this symmetric trace-free increment. Uniqueness of the inferred metric proves the claim.

At the origin $`q=q_*=I`$ and their first jets coincide. Therefore in the Ricci difference the quadratic first derivative terms cancel, leaving
```math
 \Delta\mathrm{Ric}_{ij}
 =\tfrac12\sum_a\left(
 \partial_a\partial_i h_{aj}+\partial_a\partial_j h_{ai}
 -\partial_a^2 h_{ij}-\partial_i\partial_j h_{aa}\right),\qquad h=q-q_* .
```
Only transverse $y,z$ entries of $h$ have nonzero second derivatives, all in $t,x$, with zero trace. Consequently
```math
 \boxed{\quad\mathrm{Ric}_0(q)(0)=k_n\,\mathrm{diag}(0,0,-1,1).\quad}
```
The Riemannian contraction **adds** the $t$ and $x$ second derivatives that cancel in the Lorentzian wave equation. This is why imposing the Yang–Mills equation still permits the instability. In fact at the event $`r_0=r_1=0`$ and $`r_2`$ is of order $`k_n`$ since $`\partial_t^2\Delta M=k_n D`$. The derivative order in section 2 is sharp in this sense.

Taking $`k_n=1`$ instead gives a family bounded in $C^{1,1}$ for $F$ and $q$, with the same convergence in every weaker $`C^{1,\alpha}`$ norm and a fixed nonzero Ricci defect. The uniform second derivative bound in this variant follows from the same Fourier estimate with $s=2$. Section 2 needs a **small** second derivative error to guarantee a small defect.

## 4. All nine trace-free Ricci components can be prescribed

In fact **any given symmetric trace-free four-by-four matrix** can replace the diagonal matrix in the boxed formula. Use linear combinations in the **initial data**. Nonlinear evolution still gives exact superposition of the relevant derivative differences at the event because all lower derivatives there agree. The Fourier argument gives the same convergence for every fixed finite combination.

In the initial velocity perturbation use $`p_n(x)C`$ on the $y,z$ block, with internal directions as rows and spatial directions as columns. For the skew choice only, also add $`-2P_n(x)T_1`$ to $`\partial_t A_1`$ where
```math
 P_n(x)=\frac{k_n}{3n^3}\left(\sin nx-\tfrac12\sin(2nx)\right),\qquad P_n'=p_n .
```
The commutator contribution to Gauss is $`(C_{32}-C_{23})p_n T_1`$, equal to $`2p_n T_1`$ for the skew matrix below and zero in the other cases. The longitudinal addition commutes with $`T_1`$ and its divergence cancels this contribution. It vanishes through second spatial order at the origin. Thus all the previous third derivative rules hold with $D$ replaced by the embedded $C$.

The following outputs are $`\mathrm{Ric}_0(q)(0)/k_n`$, writing $e^{ij}$ for the symmetric matrix with ones in the two off-diagonal positions $ij,ji$.
```math
\begin{aligned}
 \begin{pmatrix}1&0\\0&-1\end{pmatrix}&\longmapsto \mathrm{diag}(0,0,-1,1),\\
 \begin{pmatrix}0&1\\1&0\end{pmatrix}&\longmapsto -e^{23},\\
 \begin{pmatrix}1&0\\0&1\end{pmatrix}&\longmapsto \tfrac13\mathrm{diag}(1,1,-1,-1),\\
 \begin{pmatrix}0&-1\\1&0\end{pmatrix}&\longmapsto -\tfrac13e^{01}.
\end{aligned}
```
Here is an explicit calculation rule also implemented in the [checker](check_gaugestability.py). For each second derivative pair, use the resulting differences $`\dot f=(U,V)`$ as variations at $f=(I,I)$. Write $v$ for volume density and $`T=\dot f J f^{\mathsf T}`$. Linearizing $`\Sigma^{\mathsf T}\Sigma=Q+vJ`$ with $`\Sigma`$ in component rows gives
```math
\begin{aligned}
 \dot v&=\mathrm{tr}(T)/3,\qquad
 \dot M=(T+T^{\mathsf T})/2-\dot v I,\\
 \dot Q&=\dot f^{\mathsf T}f+f^{\mathsf T}\dot f-f^{\mathsf T}\dot M f-\dot v J,\\
 \dot q_{ij}&=\tfrac12\sum_a\dot Q_{ia,ja}-\dot v\delta_{ij}.
\end{aligned}
```
The last identity contracts the derivative of $`\wedge^2 q`$ at identity. For the table, $`\dot f/k_n`$ equals $(C,0)$ on $tt,xx$ and $`(0,V/k_n)`$ on $tx$, with the latter magnetic columns $`0,-C_{\cdot3},C_{\cdot2}`$ after adjoining zero entries in direction 1. All other pairs vanish. Substitution in the Ricci formula gives the displayed outputs.

Cyclically permute the spatial axes and corresponding internal axes, preserving the comparison field. The first two rows now span the five spatial trace-free components. The third adds the remaining diagonal direction and the fourth gives all three time-space components. Gauss remains exact under linear combinations since the initial spatial potential stays fixed. With $`k_n=1`$ the prescribed defect persists even as the readings converge with all their first derivatives. In these examples $`r_1`$ tends uniformly to zero. The signed averages in section 2 against fixed smooth compactly supported test tensors therefore tend to zero, since the metrics converge with their first derivatives.

Run **python3 -I -B metric/check_gaugestability.py** for [exact checks](check_gaugestability.py) and [results](gaugestability_results.txt). These test the spectral reconstruction, the curvature jets, the metric linearization and the Ricci contraction. Smooth existence and the estimates use the arguments above. No experimental or priority claim is made.
