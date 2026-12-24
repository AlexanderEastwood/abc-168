# Extra gravitational histories that disappear from every commuting test

Two tensors can be diagonal in different frames. A term built from their commutator can vanish on every configuration used in a [diagonal test](exactlaw.md#5-a-moving-hopf-detector-and-arbitrary-scalar-dependence-on-its-gradient), including its first variation. **Allowing the detector to move relative to the expanding spatial axes exposes every nonzero analytic function of the two commutator invariants below.** These are additional local solutions of a mathematical model. Their physical availability and stability are separate questions.

First we prove a test that applies much more generally. It needs only a ten-by-ten Hessian at a single event. The issue is whether that event can occur on an actual solution with all four gravitational constraints satisfied.

## 1. An algebraic obstruction to equality of exact solution sets

Use the [round Hopf model](winding.md#2-which-part-of-the-curvature-does-gravity-see) with $`\kappa,\sigma,\gamma>0`$, fixed $`\Lambda`$, signature $(-+++)$ and
```math
 X=dq,\quad Q=q^*g_{S^4},\quad M=g^{-1}Q,\quad
 \mathcal E=G+\Lambda g-\kappa S,\quad Y=g^{-1}\mathcal E .
```
Here $G$ is the Einstein tensor and $S$ is the original detector stress. Use the [normalization](dynamics_test.md#1-precise-classification) with
```math
 L_0=R-2\Lambda-\kappa\sigma\,\mathrm{tr}M
 -\tfrac12\kappa\gamma\big[(\mathrm{tr}M)^2-\mathrm{tr}(M^2)\big].
```
Consider a competing scalar $P(g,q,X,G)$, real analytic on the full space of its arguments, invariant under oriented spacetime changes of coordinates and target $SO(5)$. Vary the metric and the setting in $`\int P\,dV_g`$. No independent symmetry of $G$ relative to $X$ is required.

At a point choose a unit timelike vector $n$. Vary the six spatial components of $G$ with $`G(n,\cdot)`$ fixed. Independently vary the four components of $X(n)$ with spatial $X$ fixed. Hold $g,q$ fixed and form the Hessian of $P$ in these ten variables. **Use $G$, not $Y$, as the independent curvature variable in this differentiation**, since $S$ varies with the setting velocity.

**Test.** If the Hessian is invertible at even one point in the space of arguments, the competing equations have a local analytic solution with $`\mathcal E\ne0`$ at an event. Thus equality of the local analytic solution sets implies identically vanishing determinant for every $n$. The converse is not claimed.

The proof uses homogeneous spatial three-spheres with a general spatial metric. The three rotation constraints will determine three momenta. The remaining constraint will fix a fourth.

## 2. Homogeneous fields and the constraints

Write $r$ for a unit quaternion and $`\alpha=r^{-1}dr`$ for the vector of three left-invariant one-forms in the imaginary quaternion basis. Use
```math
 g=-N^2dt^2+h(\alpha+B\,dt,\alpha+B\,dt),\qquad
 q(t,r)=(\cos\chi(t),\,\sin\chi(t)\,r a(t)).
```
Here $N>0$ is the lapse, $B$ an imaginary quaternion giving the shift, $h(t)$ an arbitrary positive definite symmetric three-by-three matrix, $a(t)$ a unit quaternion and $`0<\chi<\pi`$. Write $`d=(\chi,a)`$ in a local chart of four coordinates.

The full equations follow from varying these functions of time. Indeed spatial left translations combined with target rotations preserve the fields. Thus the metric Euler tensor is spatially homogeneous, and the setting Euler vector is determined by its four components at $r=1$. The ten metric variations and four setting variations at that point span the respective spaces. Pairings against homogeneous variations have constant spatial integrands relative to the invariant volume, so there is no cancellation in the spatial integral.

For a unit quaternion $b$ let $`R_b`$ act on imaginary quaternions by $`v\mapsto b^{-1}vb`$. Under pullback by $`r\mapsto rb(t)`$,
```math
 h\mapsto R_b^\top hR_b,\qquad a\mapsto ba,\qquad
 B\mapsto R_b^{-1}(B+b^{-1}\dot b).
```
This follows by differentiating $rb$. The transformations on $(h,d)$ form a left group action. Write $`\rho_\xi h,\rho_\xi d`$ for its infinitesimal generators at the imaginary quaternion $`\xi`$, with zero $`\chi`$ component. On a tangent vector to the matrix space, $`\rho_\xi`$ acts by the same linear map as on $h$.

Set
```math
 U=(\dot h-\rho_B h)/N,\quad V=(\dot d-\rho_B d)/N,\quad
 A=(\dot U-\rho_B U)/N.
```
The action per unit invariant spatial volume has the form $`\int N L(h,d,U,V,A)\,dt`$, where $L$ is the expression in the gauge $N=1,B=0$ including the volume factor $`\sqrt{\det h}`$. To verify this, solve $`\dot b=-bB`$ to remove $B$ and pass to proper time. Each of $U,V,A$ is then carried to its corresponding derivative by the transformation, by the chain rule. The expression in the new frame agrees by invariance under constant $b$. In this gauge $`U=\dot h`$, $`A=\ddot h`$, $`V=\dot d`$. Curvature involves no higher derivatives.

Introduce an independent $U$ by adding the term
```math
 p\cdot(\dot h-\rho_B h-NU)
```
to $NL$, with $p$ a six-component covector on symmetric matrices. This imposes precisely the definition of $U$. Its own equation of variation in $U$ determines $p$ uniquely, since the multiplier coefficient is $-N$. Eliminating them restores the original variational equations. After variation choose $N=1,B=0$. The evolution equations are
```math
 \dot h=U,\quad \dot p=L_h,\quad
 \partial_t L_A=L_U-p,\quad \partial_t L_V=L_d .
```
If the Hessian in $(A,V)$ is invertible, these give a regular local analytic ordinary differential system. The lapse equation and the three shift equations are
```math
 p\cdot U+L_A\cdot A+L_V\cdot V-L=0 ,
```
```math
 p\cdot\rho_\xi h+L_A\cdot\rho_\xi U+L_V\cdot\rho_\xi d=0
 \qquad\text{for all }\xi .
```
The first left side is conserved by differentiating and using the evolution equations. The derivative of the second is
```math
 L_h\cdot\rho_\xi h+L_U\cdot\rho_\xi U+L_A\cdot\rho_\xi A
 +L_d\cdot\rho_\xi d+L_V\cdot\partial_t(\rho_\xi d),
```
which vanishes by constant rotation invariance of $L$. Thus the constraints need only hold initially.

At a diagonal $h$ with three distinct eigenvalues, the three $`\rho_\xi h`$ for a basis of imaginary quaternions span the off-diagonal directions. Indeed they are commutators with all skew matrices. If $U$ has any nonzero diagonal component, all four equations can therefore be solved simultaneously for $p$ regardless of the other entries.

## 3. Realizing the point data

By openness we may perturb the point of invertibility to have $`\mathcal E\ne0`$ and three independent spatial setting derivatives with distinct singular values. Take oriented spatial and target frames, using the fourth target direction if needed for orientation, so these derivatives are orthogonal with prescribed positive lengths. Set $`\chi=\pi/2`$, $a=1$ at launch. The three spatial derivatives are the imaginary basis vectors in the invariant frame. Thus diagonal entries of $h$ equal to the inverse squared lengths realize the prescribed derivatives in a spatial orthonormal frame. The velocity $V$ gives arbitrary $X(n)$ because $`d\mapsto q(t,1)`$ is a coordinate chart. A target rotation positions the event as desired.

Here are the curvature controls. Use $K=U/2$ and the spatial metric $h$ for contractions. With spatial scalar curvature $`R_h`$ the Gaussian-time identities are
```math
 G_{ni}=(\mathrm{div}_h K)_i-\partial_i\mathrm{tr}_h K,\qquad
 G_{nn}=\tfrac12\big[R_h+(\mathrm{tr}_h K)^2-|K|_h^2\big] .
```
These are the usual initial constraints, also obtained from the [Arnowitt–Deser–Misner equations (3.14)–(3.15)](https://arxiv.org/pdf/gr-qc/0405109#page=7), with $`K=+\dot h/2`$ here. They follow directly from $`\Gamma^0_{ij}=K_{ij}`$ and $`\Gamma^i_{0j}=K^i{}_j`$ in spatial coordinates, using the intrinsic spatial connection for the remaining spatial symbols.

The trace of $K$ is spatially constant. For a left-invariant spatial vector field $W$ generated by $`\xi`$, the flow is right multiplication by $`\exp(t\xi)`$, so $`\mathcal L_W h=\rho_\xi h`$. Integrating the first identity by parts on the closed three-sphere gives
```math
 G(n,W)=-\tfrac12\langle K,\rho_\xi h\rangle_h ,
```
since both integrands are spatially constant. The off-diagonal part of $K$ thus sets all three mixed components arbitrarily. The remaining constraint expression for $`G_{nn}`$ involves the diagonal expansion rates $`k_i=K_{ii}/h_{ii}`$ only through $`\sum_{i\lt j} k_i k_j`$. Take $`k_1=k_2=1`$ and solve for $`k_3`$. In particular $U$ meets the requirement at the end of section 2.

Finally $`G_{ij}`$ has acceleration dependence
```math
 A\longmapsto \tfrac12(A-h\,\mathrm{tr}_h A).
```
Indeed spatial Ricci contains $`\dot K`$ and spacetime scalar curvature contains $`2\,\mathrm{tr}_h\dot K`$, with no other second time derivatives. The map is invertible in three spatial dimensions. Thus we can realize every desired $`G_{ij}`$ as well. At fixed lower data the change from $(A,V)$ to the variables in the test is affine with invertible linear part, so it preserves invertibility of the Hessian. Solve the four constraints for $p$ and evolve as above. This proves the test.

## 4. Interactions depending on two commutator invariants

The endomorphisms $Y,M$ are self-adjoint for $g$. Lowering the first index of their commutator gives a two-form
```math
 C=g[Y,M],\qquad [Y,M]=YM-MY .
```
In an oriented orthonormal frame put $`e=(C_{01},C_{02},C_{03})`$, $`b=(C_{23},C_{31},C_{12})`$ and
```math
 s=|b|^2-|e|^2,\qquad t=e\cdot b .
```
These are intrinsic since $`s=C_{ij}C^{ij}/2`$ and $`C\wedge C=2t\,dV_g`$.

**Theorem.** In the class
```math
 P=L_0+f(g,q,X;s,t),\qquad f(g,q,X;0,0)=0
```
with $f$ jointly real analytic in all its listed arguments and the symmetries of section 1, equality of the local analytic solution sets forces $f$ to vanish identically. In particular, every nonzero constant multiple of $s^j$ or $t^j$, $`j\ge1`$, yields additional exact solutions. These corrections are invisible to first variation whenever the tensors commute throughout a history. For $`j\ge2`$ these examples start at order at least four in the tensor residual and hence share [all formal perturbative solutions](riemannlaw.md#8-requiring-only-a-test-on-small-disturbances) around every original history.

### Six independent variations

Fix invertible $X$ so $Q$ is positive definite. The mixed tensor $M=g^{-1}Q$ has an orthonormal eigenframe by diagonalizing $g$ relative to $Q$. We may choose distinct eigenvalues and a timelike $n$ with all four eigenframe components nonzero. Such pairs are dense among invertible gradients and timelike directions. A variation of $G$ in its six spatial entries gives a self-adjoint $`\delta Y`$ annihilating $n$. If $`[\delta Y,M]=0`$ then $`\delta Y`$ is diagonal in that eigenframe. It annihilates $n$ only if zero. Consequently the map from these six variations to all six entries of $C$ is an isomorphism.

### A polynomial fact

For any nonzero real homogeneous polynomial $p(s,t)$ of degree $`j\ge1`$, the Hessian of $`p(|b|^2-|e|^2,e\cdot b)`$ in the six components of $(e,b)$ is invertible somewhere. Take $e=(u,0,0)$, $b=(v,0,0)$. Each of the two transverse blocks is
```math
 \begin{pmatrix}-2p_s & p_t\\ p_t & 2p_s\end{pmatrix},
```
and the remaining block is the Hessian of $r(u,v)=p(v^2-u^2,uv)$. These blocks do not mix. The substitution covers all $(s,t)$ since $s+2it=(v+iu)^2$, so $r$ is nonzero.

A binary homogeneous polynomial of degree $`m\ge2`$ with identically singular Hessian is a power of one linear form up to scale. Indeed writing $r=u^m h(v/u)$, the determinant condition gives $mhh''=(m-1)(h')^2$. On an interval with $`h\ne0`$, the second derivative of $`|h|^{1/m}`$ is zero. The resulting real linear-power identity extends by polynomiality. But $r(-v,u)=(-1)^j r(u,v)$ would then leave a real zero line invariant under a quarter-turn. This is impossible. Thus the binary determinant is nonzero on a dense open set. The transverse determinants are also generically nonzero. This proves the fact.

### Combining the tests

Choose the first nonzero homogeneous term $p$ of $f$ in $(s,t)$, of degree $j$. If none exists then analyticity gives $f=0$. By openness choose generic $X,n$ as above where $p$ is nonzero as a polynomial. Hold these fixed. Choose a residual giving $`C_*`$ where the six-component Hessian is invertible, then scale the residual by a small nonzero $`\epsilon`$, so $`C=\epsilon C_*`$. Denote the spatial curvature variables of section 1 by $Z$ and the detector velocities by $V$.

The original integrand $`L_0`$ is affine in $G$ with coefficients independent of $V$. Its $VV$ Hessian is positive definite, proportional to the [original velocity matrix](dynamics_test.md#2-why-the-required-initial-data-exist). If $`j\ge2`$, the $ZZ$ block of the correction Hessian equals $`\epsilon^{2j-2}`$ times a matrix approaching an invertible limit by the isomorphism and polynomial fact. Its $ZV,VV$ blocks are $`O(|\epsilon|^{2j-2})`$ by the chain rule, even though a velocity variation can change the residual at order one. Eliminating the $ZZ$ block therefore leaves the original positive velocity block up to a vanishing correction.

If $j=1$, work first at zero residual. The entire correction Hessian there is
```math
 (\partial_{Z,V}C)^\top\, p_{CC}\,(\partial_{Z,V}C)
```
where $`p_{CC}`$ is the Hessian of the quadratic in the six entries of $C$. It is invertible, as is $`\partial_Z C`$. Thus the correction has invertible $ZZ$ block and rank exactly six. Its own Schur complement is zero. The full Schur complement is precisely the original positive velocity matrix. Invertibility persists for nearby nonzero residuals.

In both cases section 1 supplies an additional solution. Only the proof required $X$ to be invertible. The conclusion on $f$ covers singular gradients by continuity. We have not classified every possible simultaneous dependence on $Y$ and $M$, and the argument does not deduce the underlying Einstein–detector action from arithmetic.


### Exact agreement at launch

When $j=1$ the regular test can be made directly at zero residual. In this case we can prescribe a whole homogeneous initial three-sphere on which both histories have the same metric through its second derivatives and the same setting through its first derivatives. Choose the generic data above with $`\mathcal E=0`$. Section 3 realizes them as $h,U,A,d,V$ in the gauge there. They satisfy the original constraints. The original analytic evolution exists and uniquely determines the spatial metric acceleration $A$ by the spatial Einstein equations. The setting acceleration is fixed by the positive time matrix. Spatial homogeneity is preserved by uniqueness and symmetry.

For the competitor the four independent constraint rows leave two components of $p$ free. Distinct choices change $`(\dot A,\dot V)`$ because the regular Hessian is invertible and $p$ enters the evolution equations injectively. At most one such choice gives the original derivatives. The other solutions initially agree in the stated data and then depart. This does not assert that a higher-derivative theory has multiple evolutions for its own complete initial data.

## 5. Even a preexisting correction leaves at most six exceptions

One might try to cancel this effect by starting from an entirely different detector-dependent gravitational law. Fix **any** normalized analytic law with the symmetries of section 1
```math
 P_0=L_0+H(g,q,X,Y),\qquad H=O(|Y|^2)
```
as in the [Ricci classification](riccilaw.md), removing terms of zero local variation. The correction can now compare all axes without restriction. For any nonzero real homogeneous polynomial $p(s,t)$ of degree $`j\ge1`$ consider $`P_\lambda=P_0+\lambda p(s,t)`$.

**At most six real values of $`\lambda`$ can avoid an additional local analytic solution.** There might be no exceptions at all. Throughout this family every original solution survives, and the first variations on commuting histories are identical. The bound is uniform over $j$. It gives no estimate for how far the additional solutions are from an original one.

Use $`X=\delta X_*`$ for a fixed generic gradient as in section 4, with small positive $`\delta`$. Then $`M=\delta^2 M_*`$. Choose $`Y_*`$ by section 4 for $`M_*`$ and put $`Y=\epsilon Y_*`$. This is a choice of arguments for the test, made **before** varying $Z,V$ to take Hessians. Put $m=2j-2$. Let $`D(\epsilon,\lambda)`$ be the determinant tested in section 1, at fixed $`\delta`$. The two contributions to the matrix are
```math
 A_\delta+O(\epsilon)
   +\lambda\epsilon^m\big(B_\delta+O(\epsilon)\big).
```
Here $`A_\delta`$ is the Hessian of $`P_0`$ at zero residual. Write $T$ for the six-by-six Hessian of $p$ in the entries of $C$, evaluated at $`C_*=g[Y_*,M_*]`$. By the chain rule and homogeneity,
```math
 B_\delta=\delta^{4j} J_\delta^\top T J_\delta,\qquad
 J_\delta=\delta^{-2}\left.\partial_{Z,V} C\right|_{Y=0,\,X=\delta X_*}.
```
Indeed the derivative of $p$ of order one contributes only at order $`\epsilon^{m+1}`$ in the Hessian. The $Z$ columns of $`J_\delta`$ are a fixed invertible matrix $`J_Z`$. Its $V$ columns tend to zero, because variation of $M$ is multiplied by the zero residual and the velocity derivative of the original stress is $`O(\delta)`$.

Take the Taylor coefficient of $`\epsilon^{6m}`$ in $D$. For $m>0$ this is a polynomial in $`\lambda`$ of degree at most six. For $m=0$ the same statement holds for the constant term since $`B_\delta`$ has rank six. In either case the coefficient of $`\lambda^6`$ equals that in $`\det(A_\delta+\lambda B_\delta)`$. Divide that coefficient by $`\delta^{24j}`$ and let $`\delta\to0`$. The limit is
```math
 \det(J_Z^\top T J_Z)\,\det\big((A_0)_{VV}\big)\ne0.
```
The second determinant is the original positive velocity determinant. At $X=0$ and zero residual the correction $H$ has no velocity Hessian, since its first residual derivative vanishes and the velocity derivative of the stress is zero. Thus a single sufficiently small fixed $`\delta`$ gives a polynomial of degree exactly six. Every coupling that avoids additional solutions must annul this polynomial by section 1. This proves the bound.

For $`j\ge2`$, if $H$ itself starts at cubic or higher residual order, the entire family has precisely the original formal solutions around original histories while the bound on exact solutions still applies.

Run **python3 -I -B metric/check_noncommuting.py** for the [exact checks](check_noncommuting.py) and [recorded output](noncommuting_results.txt). The script tests the constraint maps, a nonaligned velocity example, the polynomial blocks and the quadratic cancellation.
