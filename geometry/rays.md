# Can all the wave polarizations travel?

A short-wavelength gauge wave has two transverse polarizations for each of twelve internal generators. In this model **one detector configuration admits all 24 amplitudes in every direction at a single event**. A second test asks whether those amplitudes can keep moving according to the vacuum equation.

The answer can change completely. Some analytic detector waves have that full instantaneous capacity, reproduce gauge data satisfying Gauss on an initial patch and pass the vacuum equation at its center. Yet in every direction **no nonzero amplitude satisfies both the leading constraint in a neighborhood and the next transport test at the event**. These are necessary tests in a linear high-frequency expansion. They do not assume that the detector background solves the vacuum equation nearby. The [acceleration theorem](propagation.md) addresses the separate nonlinear question.

## 1. Which equations must hold?

Use the [wave-map model and notation](current.md). A variation $v$ of the settings induces a potential variation

```math
\delta A_\nu=a_\nu+D_\nu\chi,\qquad
a_\nu=B(v,X_\nu),\qquad \chi=\alpha(v)
```

in a local section, by differentiating the pullback. A moving choice of frame adds another gauge term. We study short waves in the **settings** and ask what their transverse gauge amplitudes would do. We use a regular expansion in a fixed smooth background, with bounded leading setting amplitude and no extra input fields.

Take a linear phase $`\phi`$ with null covector $`k=d\phi`$ and ray vector $`\ell=k^\sharp`$. Write the perturbation as $`e^{i\phi/\epsilon}(v+O(\epsilon))`$, reusing $v$ for the leading coefficient. The expansion is formal with smooth coefficients. Choose two orthonormal spacelike vectors $`e_1,e_2`$ perpendicular to the ray and representing the two transverse directions. Write $`X_w=dq(w)`$ and $`L_w v=B(v,X_w)`$ in this note.

* The linearized wave map has principal part $`\nabla^\mu\nabla_\mu v`$ and an algebraic target-curvature term, by commuting variation and differentiation in the wave-map equation. Thus $`\nabla_\ell v=0`$ at transport order.
* The vacuum gauge residual varies by $`D^\mu(D_\mu a_\nu-D_\nu a_\mu)+[a^\mu,F_{\mu\nu}]`$. Its $`\epsilon^{-2}`$ coefficient on the null cone requires **$`a_\ell=0`$**. The other gauge component along the covector $k$ is immaterial. The observable transverse pair is $`(a_{e_1},a_{e_2})`$.
* If $`a_\ell=0`$ holds in the wave region, then at order $`\epsilon^{-1}`$ the transverse equations require **$`D_\ell a_{e_A}=0`$**. Indeed, apart from the common imaginary factor, the derivative terms are $`2D_\ell a_\nu-D_\nu a_\ell-k_\nu D^\mu a_\mu`$. The next amplitude contributes only a multiple of $`k_\nu`$ at this order. Differentiating the leading constraint also gives $`D_\ell a_\ell=0`$.

The gauge term $`D\chi`$ changes the linearized residual by $`[J,\chi]`$, of order one even if $`D\chi`$ itself is large. These two high-frequency tests are therefore unaffected. On a background that fails the vacuum equation they test the high-frequency part of a residual. They do not turn that background into a solution. For a curved wavefront the setting equation becomes $`2\nabla_\ell v+(\partial_\mu\ell^\mu)v=0`$. The common expansion term in the two transport laws cancels on comparison using frames parallel along the ray.

See [Gérard and Wrochna, equations 2.15–2.16](https://arxiv.org/pdf/1403.7153#page=13) for linearized Yang–Mills on vacuum backgrounds and [Dolan](https://arxiv.org/abs/1806.08617) for geometric optics and polarization transport.

## 2. Counting instantaneous amplitudes

Stack the three maps into

```math
T_\ell v=(L_\ell v,L_{e_1}v,L_{e_2}v).
```

The number of independent transverse amplitudes subject to $`L_\ell v=0`$ is exactly $`\mathrm{rank}T_\ell-\mathrm{rank} L_\ell`$. These are real dimensions per quadrature, or complex dimensions after complexification.

Take $`X_0=0`$ and the three spatial tangents in the [regular triple](local.md#2-a-rank-certificate) at the anisotropic setting $`g_0`$. For any future null ray normalize $`\ell=(1,n)`$ with $`|n|=1`$. Use spatial $`e_1,e_2`$ perpendicular to $n$. Projection from $`\ell^\perp`$ onto the spatial slice is invertible. Thus the matrix for these three contractions is just the spatial matrix with its three block rows rotated and an overall sign from the order of the curvature arguments.

For the added phase with any fixed $`c\ne0`$ the absolute determinant is $`2276133803016192\,|c|`$ for every such direction. All 24 amplitudes are possible and each determines a unique $v$ in the kernel of $`L_\ell`$. This property holds in an open neighborhood of these values and gradients by compactness of the sphere of directions. With a fixed direction it holds on an open dense set by real analyticity.

For the original metric law $c=0$, one common tangent is invisible. For a fixed direction the generic ranks are 35 and 12, as witnessed by the same triple for $n$ along its first axis. Hence the generic count is 23. Rank loss in the longitudinal row can change this subtraction at exceptional directions.

### A limit even for singular realizations

Fix **any** first derivatives at the event. Write $s$ for the rank of the four contractions stacked over all spacetime axes, and $r$ for the maximum rank of $`L_\ell`$ over null directions. On an open dense set of directions of full area measure the longitudinal rank equals $r$. For $r>0$ the exceptional set lies in the zero set of a nontrivial analytic minor on the sphere. The number $N$ of instantaneous transverse amplitudes there satisfies

```math
N\le\min(s-r,2r)\le\lfloor 2s/3\rfloor .
```

The first bound $s-r$ follows from the stack. For the second, vary the normalized ray smoothly with initial derivative $w$ in either spatial transverse direction. Since the longitudinal rank is locally constant, **every** $`v\in\ker L_\ell`$ extends to a smooth family $v(u)$ in the moving kernels. This follows by solving with a fixed invertible minor. Differentiation gives $`L_w v=-L_\ell v'(0)`$, so each transverse output lies in the same $r$-dimensional image. This argument varies direction at one event and uses no transport law.

**Consequence for the [vacuum examples](propagation.md#3-explicit-vacuum-fields-passing-the-initial-test).** No wave-map realization using at most 36 scalar settings and one fixed target connection can both reproduce those fields on a neighborhood and supply all 24 instantaneous amplitudes on an open set of directions at the event. A regular realization is already ruled out by the acceleration theorem. Every possible singular one has $`s\le35`$ and hence at most **23** amplitudes for an open dense set of directions. This does not rule out a singular realization of the field alone.

The direction qualifier is essential. In the original metric model take the first two spatial tangents of the certified triple and set the time and third tangents to zero. Their two-row stack has rank 24. Exactly along the third spatial axis the longitudinal contraction vanishes and all 24 transverse amplitudes are present. In every other direction the longitudinal rank is 12, the three-row stack still has rank 24 and only 12 amplitudes remain.

## 3. Transport can remove every amplitude

Require the leading constraint throughout the wave region. Imposing it only at one event would leave $`D_\nu a_\ell`$ free in the transverse equations. Hold the initial transverse frame constant along the ray. Substituting $`\nabla_\ell v=0`$ gives the three necessary derivative tests

```math
M_w(v):=D_\ell a_w
=(\nabla^\alpha_{X_\ell}B)(v,X_w)+B(v,S_{\ell w})=0,\qquad
w=\ell,e_1,e_2 .
```

**All directions in the same experiment.** Use the [matched initial-data construction](propagation.md#4-matching-the-patch-with-actual-detector-waves) at the certified triple. Fix the spatial connection and the chosen spatial lift. Vary only the parameter $`\lambda`$ in the initial electric field. At the event the first derivatives of the settings and their spatial Hessians stay fixed, $`X_0=0`$, and $`S_{0i}=\lambda X_i`$. Gauss holds on the patch and $J=0$ at the event for every $`\lambda`$.

For a spatial transverse $w$, the change in $`M_w`$ relative to $`\lambda=0`$ is precisely $`\lambda L_w`$. The stack $`(L_\ell,M_{e_1},M_{e_2})`$ is therefore invertible for all sufficiently large $`|\lambda|`$, **uniformly in direction**. Divide its last two block rows by $`\lambda`$. The result tends uniformly to the invertible matrix $`T_\ell`$ on the compact set of orthonormal spatial frames. Thus no nonzero amplitude passes. The acceleration mismatch in the companion example occurs already at any nonzero $`\lambda`$. For large $`|\lambda|`$ this separate polarization test fails in every direction too.

**Generic Hessians for one fixed ray.** At any first derivatives with $`T_\ell`$ invertible, the same conclusion for that ray holds on an open dense set of wave-map Hessians, even imposing $J=0$ at the event. Here are the free variations explicitly. Complete the frame to $+,-,1,2$ with $`+=\ell`$, both $+,-$ null and $`\eta_{+-}=-1`$. Set $`\delta S_{+A}=tX_{e_A}`$ for the two transverse slots. Allow symmetric changes in the other slots with $`-2\delta S_{+-}+\delta S_{11}+\delta S_{22}=0`$. The current then varies as

```math
\delta J_\nu=L_+\delta S_{-\nu}+L_-\delta S_{+\nu}
-L_1\delta S_{1\nu}-L_2\delta S_{2\nu}.
```

This follows by differentiating the pullback formula at fixed first derivatives. Use $`S_{-+}`$ to set $`J_+`$, adjusting $`S_{11}`$ to enforce the trace. Next use $`S_{-A}`$ for $`J_A`$, then $`S_{--}`$ for $`J_-`$. Each uses surjectivity of $`L_+`$ and leaves the previous equations fixed. The determinant of $`(L_+,M_1,M_2)`$ along this family has leading term $`t^{24}\det T_\ell`$. A nonzero polynomial cannot vanish on an open set. No assumption about solving $J=0$ in a spacetime neighborhood enters this genericity statement.

## 4. Can fine tuning restore all 24?

Fix $`c\ne0`$ in the phase law. Even allowing any Hessian, **for generic setting values and first derivatives at a fixed ray at most 21 amplitudes pass this necessary test**. The key is to test three changes that commute with the block part of the ray tangent. They eliminate the adjustable acceleration from three measured components.

In a horizontal adapted frame write $`X_\ell=H+iY`$ as in the [metric construction](README.md). Let $A,C$ be the traceless parts of the two and three dimensional diagonal blocks of $H$. Use three Hermitian test matrices $`W_j`$, each supported in the indicated block,

```math
W_1=A,\qquad W_2=C,\qquad W_3=3C^2-\mathrm{tr}(C^2)I_3 .
```

With $`D=\mathrm{diag}(3,3,-2,-2,-2)`$ and the [phase functions](local.md), put

```math
b(U)=(df\wedge dr)(U,X_\ell),\qquad
V_j=b(D)W_j-b(W_j)D .
```

Each $`V_j`$ represents a purely Hermitian block-diagonal perturbation. It commutes with the block part of $H$ and kills the added area term, so $`L_\ell V_j=0`$. The $`W_j,V_j`$ commute pairwise. Pair $`M_\ell(V_j)`$ with $`iW_i`$ using $`-\mathrm{tr}`$ on anti-Hermitian matrices. The central phase drops out. The Hessian term pairs to zero by cyclicity and $`[W_i,V_j]=0`$.

For the remaining term, write $`\mathfrak m`$ for the tangent complement to the block anti-Hermitian algebra. In the moving frame the Levi-Civita coefficient of the Frobenius metric is

```math
\Gamma(X,V)=\tfrac12\mathrm{pr}_{\mathfrak m}
\big([X,V]-[X^\dagger,V]-[V^\dagger,X]\big).
```

Indeed the adjoint of $`\mathrm{ad}_X`$ for the real Frobenius product is $`\mathrm{ad}_{X^\dagger}`$. The displayed coefficient is metric compatible and its antisymmetrization gives $`[X,V]_{\mathfrak m}`$, canceling the torsion from the Maurer–Cartan equation. For the three perturbations it reduces to $`\tfrac32 i[Y,V]+\tfrac12[H,V]`$. Along a parallel perturbation the components therefore vary as $`\dot H_v=-3i[Y,V]/2`$ and $`\dot Y_v=i[H,V]/2`$.

Differentiating $`B(v,X_\ell)`$ in the moving frame, changes of $`X_\ell`$ pair to zero for the same commutation reason as the Hessian. The block connection along the frame is zero and the phase commutes. Inserting the two component derivatives gives

```math
-\mathrm{tr}(iW_i M_\ell(V_j))
=2\mathrm{tr}\big([W_i,H][V_j,Y]\big).
```

The two trace terms combine by $`[W_i,V_j]=0`$. For the certified first spatial axis $b(D)=1$, $`V_j=W_j`$, and this matrix is

```math
\begin{pmatrix}12&32&60\\32&-12&-36\\60&-36&792\end{pmatrix},
\qquad \det=-1035648 .
```

Thus the derivative of the longitudinal constraint removes at least three dimensions from the 24, regardless of Hessian choices. The determinant is an analytic invariant of the setting and ray tangent and is nonzero at this example. The setting space is connected as a quotient of the connected group $`SL(5,\mathbb C)`$, and the tangent data vary over vector spaces. Its nonvanishing is therefore open dense for a fixed ray, as is regularity of $`T_\ell`$ for nonzero phase strength. The bound of 21 need not be sharp. Exceptional first derivatives, singular contractions, other dynamics and backreaction all lie outside this conclusion.

Run **python3 geometry/check_rays.py** for the [integer checks](rays_results.txt). The examples and dimension counts concern the specified comparison laws. They do not establish an observed spectrum of forces.
