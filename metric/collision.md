# When the hidden orientations meet

In the [Hopf preparation](winding.md) separate regions can hide different twists from every gravitational observation before their signals meet. **Can gravity read those twists later?** Yes, for an explicit family. A little after first overlap, one measurement of the spatial Ricci tensor at each midpoint determines the relative signs. One more nearby measurement per pair, at the same time, determines all the relative orientations. With a flux component available, [one observer and six numbers](event.md) suffice at a suitably chosen location.

This is a comparison of classical waves. The role of overlap is reminiscent of an interference experiment. There is no quantum measurement rule or loss of global quantum coherence in this calculation. Both gravitational and gauge interactions come from the specified action.

## 1. Initial data and what is hidden

Use a spatial three-sphere of radius $A$ with zero extrinsic curvature. At every point the setting $`\Phi`$ is initially at the same pole of the unit Hopf four-sphere. Give it initial proper velocity $V n(x)$, with

```math
W=\sqrt{6/(\kappa\sigma)},\qquad V=W/A,\qquad
n:S^3\longrightarrow S^3\subset T_{\rm pole}S^4 .
```

The [constraints and strict observer test](winding.md#3-independent-signs-on-a-closed-spatial-slice) hold for sufficiently large $A$. The physical assumptions include known profiles, initial positions and axes, and access to the gravitational tensor. Evolve the initial observers along the normal geodesics and parallel transport their frames. Use one common elapsed proper time. All identifications in the experiment use these labelled observers.

Write $`n_0`$ for a constant exterior direction and identify $`n_0^\perp`$ with $`\mathbb R^3`$. Arrange $N$ small disjoint balls along a short great-circle arc. Give each angular radius $`\ell R`$ and each neighboring pair angular separation $`2\ell d`$, where $d>R>0$. In spatial normal coordinates scaled by $`\ell`$ at one center the reference profile is

```math
n_{\rm ref}(y)=\cos\psi(|y|)\,n_0+\sin\psi(|y|)\frac{y}{|y|}.
```

The angle decreases strictly from $`\pi`$ to zero, has negative derivative inside, is flat at $R$ and extends by zero beyond. Near zero require $`\pi-\psi`$ to be smooth odd in the radial argument with positive first derivative. This makes the map smooth at the center. An example for $R=1$ is $`\psi(r)=\pi[1-\tanh(r/(1-r^2))]`$ inside the ball.

Obtain successive reference profiles by spatial point reflection about each intervening midpoint. This reverses their reference degree at each step. In ball $j$ transform the transverse part by an arbitrary unknown $`O_j\in O(3)`$, leaving $`n_0`$ fixed. The different choices glue smoothly. Each ball carries degree $+1$ or $-1$, its known reference degree times $`\det O_j`$.

Before two balls can influence the same event, all choices have identical spacetime metrics by target isometry and finite propagation. A common left multiplication of every $`O_j`$ remains invisible to gravity throughout any common evolution. Target isometries of the reduced Hopf system preserve its stress.

**The initial shape is accessible.** Let $`D=n^*g_{S^3}`$ and let $h$ be the initial spatial metric. For spatial components in the transported frame,

```math
\lim_{t\to0}\frac{\mathrm{Ric}_{ij}(t)}{\kappa V^2t^2}
=(\sigma-\gamma V^2)D_{ij}
+\tfrac12\gamma V^2 h_{ij}\mathrm{tr}_h D .
```

Indeed the spatial setting gradients start with $`Vt\,\partial_i n`$, the electric curvature with $`V^2t\,B(n,\partial_i n)`$ and the magnetic curvature at order $t^2$. Use the Hopf bivector identity in the stress formula. Both trace and trace-free parts are invertible for $`\gamma V^2<\sigma`$. On each open ball the profile is an immersion. Two immersions giving the same $D$ differ by a single round-sphere isometry there. Match their value and differential at one point, then use local geodesic uniqueness and connectedness. Fixing the common exterior direction leaves precisely the freedom of independent $O(3)$ actions in this class.

## 2. A controlled limit through the collision

Near the chain use scaled spatial coordinates $`x=\mathrm{Exp}_o(\ell y)`$ on the unit sphere. Write physical time as $`t=A\ell s`$, spacetime metric as $`g=(A\ell)^2\widetilde g`$ in the scaled chart and $`\Phi=\mathrm{Exp}_{\rm pole}(\ell U)`$. In these target normal coordinates the Einstein equation reads

```math
\mathrm{Ric}(\widetilde g)_{\mu\nu}=
\kappa\sigma\ell^2\left[h_\ell(U)(\partial_\mu U,\partial_\nu U)
+\frac{\gamma}{\sigma A^2}\widetilde T_{\mu\nu}\right].
```

Here $`h_\ell`$ is the target metric evaluated at $`\ell U`$ and $`\widetilde T`$ uses $`\widetilde g`$ and the curvature $`B(\ell U)(dU,dU)`$ with the overall amplitude factors removed. The matter equation is obtained from a kinetic term with metric $`h_\ell`$ and a quartic term with relative coefficient $`\gamma/(\sigma A^2)`$. There are no divisions by $`\ell`$ in these rescaled evolution equations. Initially $U=0$ and $`U_s=W n`$. The scaled spatial metric tends smoothly to Euclidean on every bounded chart, and the profiles converge smoothly to their Euclidean versions.

As $`\ell\to0`$ and $`A^{-1}\to0`$ the solution on fixed bounded regions through overlap converges to the Minkowski metric and the free wave with these data. In inertial coordinates the latter is the spherical mean

```math
U(s,y)=Ws\frac{1}{4\pi}\int_{S^2} n(y+s\omega)\,d\omega .
```

One can verify the formula by differentiating the spherical mean twice and checking the initial values. The convergence here includes one derivative with respect to the orientation parameters.

For detail, use the [symmetric hyperbolic reduction](characteristics.md#2-a-sufficient-condition-for-causal-evolution) in harmonic coordinates, choosing initial unit lapse, zero shift and the corresponding harmonic gauge derivatives. The limiting system has strictly positive energy matrices on the fixed smooth solution. On a chart larger than the observation region and its causal past, the rescaled equations and data converge in every fixed smooth norm. Iterate local energy estimates over a finite covering of the desired time interval, taking the parameters small enough to keep the same positive margin. Outside the chain's domain of influence the homogeneous solution applies. Local uniqueness matches the descriptions. For parameter derivatives use the linearized equations in a few lower Sobolev orders. Their coefficients and data converge by the same estimates. Equivalently the solution plus a small parameter increment times the linearization has quadratic residual and initial error in lower norms. The difference estimate then gives the derivative. The estimates are uniform by compactness of $O(3)^N$ and smoothness of the initial family. Normal observers and frames converge by the corresponding ordinary differential equations. For the estimates used here see [Ifrim and Tataru, §§3.4–3.5](https://arxiv.org/pdf/2008.05684#page=10).

The scaled signal speed is bounded above by $1+o(1)$ in this chart. For any fixed $`0<\eta\lt d-R`$, the common gravitational history consequently includes $`0\le s\le d-R-\eta`$ for sufficiently small parameters. One can let $`A\ell`$ grow without bound, increasing the physical size and duration together. The orthonormal Ricci signals themselves scale down as $A^{-2}$.

## 3. A time when the overlap is informative

Center the limiting coordinates at a neighboring midpoint with the right center at $`de_1`$. Let $`D_R(s,y)`$ be the spatial derivative matrix of the transverse part of the isolated right wave, without its unknown orthogonal action. Its initial velocity divided by $W$ is

```math
F(y)=H(|y-de_1|)(y-de_1),\qquad H(r)=\sin\psi(r)/r
```

inside the ball and zero outside. A possible overall sign from the chain is shared by the pair and cancels. The reflected left wave has derivative $`-D_R(s,-y)`$. By radial symmetry $`D_R(s,0)=M=\mathrm{diag}(a,b,b)`$.

There is a time $`s_*`$ arbitrarily close above $d-R$ with $`a<0\lt b`$. To see this, put $`m_k(s)=\frac{1}{4\pi}\int_{S^2}\omega_k F_k(s\omega)d\omega`$. Differentiating the mean and integrating tangentially by parts on the unit sphere gives

```math
(D_R(s,0))_{kk}=\frac{W}{s}\frac{d}{ds}(s^2m_k(s)).
```

The first moment is zero at $d-R$ and strictly negative for $`d-R\lt s\lt d`$ because the active cap has $`\omega_1>0`$ and $`s\omega_1\lt d`$. Hence the first derivative in this formula is negative at some arbitrarily early point of overlap. For $k=2$ the moment is $`\frac{s}{4\pi}\int_{S^2}\omega_2^2 H(|s\omega-de_1|)d\omega`$. On the cap just after contact $H$ decreases with radius and $`\partial_s|s\omega-de_1|<0`$ because $`s^2\lt d^2-R^2`$. Thus $`s^2m_2(s)`$ has strictly positive derivative there. Choose a single such $`s_*\lt d-R+\eta`$ for the whole chain, close enough that no third ball enters any measurement cone. The theorem first fixes this time and only then takes the limits of section 2.

## 4. One midpoint reveals relative parity

By the rescaled Einstein equation of section 2, in the transported orthonormal spatial frame the matrix $`A^2\mathrm{Ric}_{ij}/(\kappa\sigma)`$ converges to the spatial Gram matrix of $`\partial_i U`$. At the midpoint the component along $`n_0`$ is even and has zero spatial derivative. Write $`C=O_R^\top O_L`$. The limiting reading is therefore

```math
M^\top(2I-C-C^\top)M .
```

Multiply on the left by $`M^{-\top}`$ and on the right by $M^{-1}$. For the sorted eigenvalues $`\lambda_1\le\lambda_2\le\lambda_3`$ of this normalized reading,

```math
\lambda_1-\lambda_2+\lambda_3=2-2\det C .
```

Indeed the eigenvalues of $C$ are $`\det C`$ and a conjugate unit pair, including real degeneracies. The symmetric expression thus has one eigenvalue zero or four and a repeated eigenvalue between them. Thresholding the statistic at two remains correct if the total operator norm error **after normalization** is below $2/3$, since each eigenvalue changes by at most that norm. Uniform convergence gives this separation at small finite parameters. The known alternating reference degrees then give every relative degree in the chain.

There is a real limit to this midpoint reading. Interchanging the two orientations replaces $C$ by $`C^\top`$. Point reflection in the midpoint exchanges the reference profiles, fixes the central normal observer and acts by minus the identity on its spatial axes. Thus the spatial Ricci tensor there cannot distinguish this interchange even at finite parameters while the pair is isolated.

## 5. A second position reveals the full relative orientation

At the same elapsed proper time add a sample starting at scaled transverse offset $`y=u e_2`$ with small fixed $`u\ne0`$. At both positions subtract the known limiting contributions from the component along $`n_0`$ and each isolated transverse wave. Up to the overall minus sign the remaining linear dependence on $C$ is

```math
D_R(s_*,y)^\top C D_R(s_*,-y)+
D_R(s_*,-y)^\top C^\top D_R(s_*,y).
```

The midpoint already gives the symmetric part. The radial derivative matrices at the two offsets have the form

```math
D_\pm=D_0\pm v J,\qquad
D_0=\mathrm{diag}(a',b',c')\to M,\qquad
J=E_{12}+E_{21},\qquad v/u\to-(a-b)/d.
```

This follows by differentiating a radial vector field around $`de_1`$. For a skew matrix $K$ with entries $`K_{12}=p`$, $`K_{13}=q`$, $`K_{23}=r`$, the remaining part is

```math
D_+ K D_--D_- K D_+=2v(JKD_0-D_0 KJ).
```

After division by $2v$ its entries $11,13,23$ are $-2a'p,c'r,c'q$. These determine the three unknowns since $a',c'$ and $v$ are nonzero. Together the two limiting measurements have rank nine on all real three-by-three matrices.

**Why this works at finite parameters.** Each exact pair of readings depends only on $C$ by locality and orthogonal target symmetry. Subtract the fixed limiting offset and apply a fixed left inverse of the limiting linear measurement. The result on $O(3)$ is the inclusion $`C\mapsto C`$ plus an error small in both value and first derivative by section 2. On either determinant component the shortest rotation path has length at most $`\pi/2`$ times the Frobenius chord, by the half-angle formula. Hence the derivative bound makes the error Lipschitz with constant below one there. Opposite components have Frobenius distance at least two, handled by the uniform value error. This proves exact injectivity for small finite parameters. The limiting linear inversion alone is an approximation to that nonlinear inverse.

Repeat on adjacent pairs to determine the list up to one common left orthogonal action, the unavoidable symmetry of this gravitational observation. If only the two possible signs of one specified reflection are used, the midpoint readings alone determine all relative choices. In particular for two regions they distinguish total degrees zero and absolute two after the earlier time of identical metrics.

Nothing here asserts universal recovery for arbitrary collisions. Positions, timing, profiles and normalization are controlled. Inverting $M$ can amplify noise severely near first contact. The state evolution in these equations is classical, with no implication for collapse or a quantum double-slit experiment.

## 6. Reproduction

Run `python3 -I -B metric/check_collision.py`. The [script](check_collision.py) checks the limiting rank and parity formulas with rational arithmetic, separates the 48 signed permutation matrices and integrates the spherical mean derivatives for a smooth example. See the [recorded output](collision_results.txt). The nonlinear conclusion follows from the uniform perturbation argument. The script does not simulate nonlinear Einstein evolution.
