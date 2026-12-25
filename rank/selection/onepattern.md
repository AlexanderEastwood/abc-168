# One pattern of two standing waves selects the Einstein action

**Conditional theorem.** In the normalized holomorphic chiral class below, one prescribed real linearized disturbance on a periodic de Sitter patch has a real nonlinear continuation if and only if the action is Einstein and the holomorphic metric scale is its canonical one. The action conclusion is local at $X=I$, up to a nonzero overall factor and a trace term. The disturbance has two perpendicular standing components with fixed relative amplitudes. There is one amplitude parameter for the entire pattern.

The result uses the waveform throughout an open set. The [earlier addition theorem](../../metric/waverigidity.md) uses a continuum of mixtures but needs only derivatives at one event. The [single-axis calculation](../standing/README.md) concerns a different, linearly polarized pattern and explicitly exhibits failure at cubic order for one theory. Here the order at which an alternative fails can depend on its action.

## Assumptions and conclusion

Start with the [three-component chiral equations](../../metric/waverigidity.md#1-what-we-assume) in four dimensions. Let $F$ be the curvature of the complex connection $A$ and $\nu$ the background volume so $X$ is near $I$. Use

```math
X_{ij}=\frac{F_i\wedge F_j}{-2i\nu},\quad
U=\frac{3X}{\operatorname{tr}X}-I,\quad
P=f_X,\quad df=\operatorname{tr}(P\,dX),\qquad d_A(PF)=0.
```

Take $f$ holomorphic near $I$, homogeneous of degree one, invariant under complex orthogonal conjugation and real on real inputs. Assume a nonzero quadratic response. After removing a trace term and fixing the overall factor, $P(I)=0$ and $dP_I$ is the traceless projection on symmetric matrices. Require a real Lorentzian metric $g$ in a matched frame with

```math
 F=-s(U)R(U)\Sigma(g),\qquad
 R(U)=\frac{3\sqrt{I+U}}{\operatorname{tr}\sqrt{I+U}},\qquad
 \Sigma_j=-i e^0\wedge e^j+e^b\wedge e^c .
```

Here $(j,b,c)$ is cyclic, the coframe is real orthonormal, $s$ is an invariant holomorphic scalar with $s(0)=1$, and the square root takes value $I$ at zero shape. Fixing $s$ specifies the volume as well as the light cone. This theorem concerns that metric prescription.

For the pattern $V$ below require a real solution family through the background with $U_t/t\to V$ in $C^2$ on a common open patch as the real amplitude $t$ tends to zero. It suffices to have a sequence of nonzero amplitudes with this convergence and unscaled fields converging to the background in $C^3$ in matched frames. A smooth family with the given first variation qualifies. The conclusion as local analytic functions is

```math
 s(U)=1,\qquad
 f(X)=f_E(X)=2\operatorname{tr}X-\frac23(\operatorname{tr}\sqrt X)^2 .
```

The Einstein member has a jointly analytic family even on a short time interval times the whole three-torus. The obstruction for other members is local. The necessity argument also works for a formal series to all amplitude orders by taking coefficients instead of limits. It does not follow from the mere existence of some nonzero real gravitational wave.

## 1. The fixed disturbance

Use conformal time $\eta<0$, $p=-\eta$, $a=1/p$ and the background $a^2(-d\eta^2+\sum_j dx_j^2)$ with each $x_j$ of period $2\pi$. Write $d_j$ for the Cartesian unit vectors, $K_j v=d_j\times v$ and

```math
 P_j=d_b d_b^T-d_c d_c^T,\quad Q_j=K_j P_j,\qquad
 S(x)=\sum_{j=1}^2(P_j\cos x_j+Q_j\sin x_j).
```

The tensor $S$ is real, symmetric, transverse and traceless. With curl acting on spatial rows, $\operatorname{curl}S=\sum K_j\partial_j S=-S$ and $\Delta S=-S$. Put

```math
 u=(1+p)\sin(p-1)+(1-p)\cos(p-1),\qquad
 h=(1-i)p^3 e^{i(\eta+1)},\qquad V=2hS .
```

The spatial coframe variation is $a u S$ in the coordinates above, with zero lapse and shift variations. Primes denote $\partial_\eta$. Directly $u''+2a u'+u=0$, $u(-1)=0$ and $u'(-1)=-1$. The relative spatial metric variation $2u S$ obeys the transverse traceless linearized Einstein equation. The same time profile multiplies both spatial polarizations, which are a quarter spatial period apart. The real spatial metric and the single complex temporal frequency in $V$ are compatible because $V$ describes one chirality.

**Checking the chiral convention.** Use spatial rows and internal columns, $A_0$ for the background spatial matrix in this paragraph, and zero temporal connection to first order. With $C=F_{\eta\,\cdot}$ and $B$ the spatial dual of $F$, the compatible connection and curvature coefficients are

```math
\begin{aligned}
 A_0&=iaI,& A_1&=(-u+i(u'+au))S,\\
 C_0&=ia^2I,& C_1&=ia^2(u+h)S,\\
 B_0&=-a^2I,& B_1&=a^2(u-h)S .
\end{aligned}
```

Indeed the spatial dual and temporal part of $\Sigma$ are $a^2(I-tuS)$ and $-ia^2(I+tuS)$ to first order. Substitution gives $d_A\Sigma=0$ at those orders, and $C=\partial_\eta A$, $B=\operatorname{curl}A+\operatorname{cof}A$ give the displayed formulas using $a^2h=iu'-au'-u$. Thus $F=-(I+t h S)\Sigma+O(t^2)$, so the variation of $U$ is precisely $V$. Every candidate obeys the same linearized equations for this disturbance since $s=1+O(U^2)$ and $(I-P/2)R=I+O(U^2)$.

## 2. One complex frequency tests the first departure

Set $T=s(I-P/2)R-I$, with all functions evaluated on the trace-three slice $X=I+U$. It is a symmetric equivariant matrix function with no constant or linear term. Invariance implies that $P$ commutes with $X$. The Bianchi identity puts the stationary equation in the form $d_A[(I+T)\Sigma]=0$.

Suppose $T_n$ is the first nonzero homogeneous Taylor term, of degree $n\ge2$. Put $Z=T_n(V)$ and let $\Gamma(g)$ denote the chiral Levi-Civita connection. By [the closure argument](../../metric/waverigidity.md#2-where-the-first-departure-would-enter), $(A-\Gamma(g))/t^n$ tends in $C^1$ to the unique triple of one-forms $\alpha$ determined at the background by

```math
 \epsilon_{ijk}\alpha_j\wedge\Sigma_k=-(D Z_{ij})\wedge\Sigma_j,
 \qquad \mathcal L Z=[d_{\Gamma_0}\alpha]_- .
```

Here $D$ is the background derivative and the subscript denotes the coefficient on the opposite chiral basis. Only the known variation enters because $T(U_t)/t^n\to T_n(V)$ through two derivatives and the closure map is invertible at the background. Chiral curvature $F(A)$ has zero opposite block, while the opposite block of the Levi-Civita curvature of any real metric is Hermitian by pair symmetry of Riemann. Taking the difference in each solution's own frame gives the necessary condition that $\mathcal L Z$ be Hermitian.

The second-order complex-linear operator $\mathcal L$ has [injective symbol at every real timelike covector](../../metric/waverigidity.md#3-a-time-derivative-detects-every-symmetric-matrix). In a rest frame, for a symmetric second derivative input $(e^0)^2Y$, the temporal connection coefficient vanishes and the spatial matrix $L$ solves $i(I\operatorname{tr}L-L)=-Y$. The opposite block $-iL/2$ vanishes only for $Y=0$. This includes the trace. A Lorentz change of frame preserves injectivity.

In the background orthonormal frame the four directional derivatives are $p\partial_\eta,p\partial_j$. The frame connection coefficients and all algebraic maps defining $\mathcal L$ are constant in that frame. Since $Z=[2(1-i)]^n p^{3n}e^{in(\eta+1)} T_n(S)$, the output has the form

```math
 \mathcal L Z=e^{in(\eta+1)}p^{3n}
  \left(B_0(x)+p B_1(x)+p^2 B_2(x)\right).
```

Hermiticity forces each $B_j$ to vanish. For fixed spatial point the two time frequencies $+n,-n$ with polynomial coefficients are independent on any open interval. For instance, after dividing by $p^{3n}$, applying $(\partial_\eta+in)^3$ kills the negative frequency and is invertible on the positive-frequency polynomials of degree at most two. All spatial coefficients are finite trigonometric polynomials, so vanishing on an open spatial patch implies vanishing of every Fourier coefficient.

## 3. Two directions recover the entire analytic law

For $j=1,2$ write $M_j=P_j-iQ_j=(d_b-i d_c)(d_b-i d_c)^T$. The coefficient of $S$ at $+d_j$ is $M_j/2$, and at $-d_j$ it is $\overline M_j/2$.

Let $Y_m$ denote the full Fourier coefficient of $T_n(S)$ at spatial frequency $m$. Each frequency is a sum of $n$ vectors chosen from $\{\pm d_1,\pm d_2\}$. Consequently $|m|\le n$ with equality only when all $n$ vectors are the same. No separation of distinct products at the same frequency is needed.

At frequency $m$ the highest power $p^2$ in the parenthesis in Section 2 comes only from differentiating the temporal and spatial exponentials twice. Derivatives of the powers of $p$ and the connection terms contribute lower powers. Up to a nonzero constant the resulting coefficient is the principal symbol applied to $Y_m$ at

```math
 \xi=n e^0+\sum m_j e^j,\qquad
 g_0^{-1}(\xi,\xi)=|m|^2-n^2 .
```

If $|m|\lt n$ this is timelike, hence $Y_m=0$. At equality the coefficient is $2^{-n}$ times $T_n$ evaluated on a single dyad $M_j$ or $\overline M_j$. A rotation about $d_j$ multiplies this dyad by a phase of weight $2$ or $-2$. Homogeneity gives weight $2n$ or $-2n$ for the output while conjugation of a symmetric matrix has weights of absolute value at most two. Equivariance therefore gives zero again.

Consequently $T_n(S(x))=0$ for all $x$. To see the strength of this restriction, set $c=\cos x_1$, $d=\cos x_2$. Direct multiplication gives

```math
 S=\begin{pmatrix}
 -d&0&\sin x_2\\
 0&c&\sin x_1\\
 \sin x_2&\sin x_1&d-c
 \end{pmatrix},\qquad
 \operatorname{tr}(S^2)=4-2cd,\qquad \det S=d-c .
```

At $(x_1,x_2)=(\pi/2,\pi/3)$ the determinant of $S$ is $1/2$. The Jacobian determinant of the two invariants with respect to $(c,d)$ is $-2(c+d)$, equal to $-1$ there. The two cosines vary independently at this point. Thus the image contains an open set of real invariant pairs. These invariants fix the characteristic polynomial of a traceless matrix. Every real symmetric traceless matrix with an invariant pair in this open set is conjugate to a value of $S$ by a proper real rotation, by the real spectral theorem and a possible eigenvector sign change. Equivariance makes $T_n$ zero on this nonempty open subset of the real traceless symmetric matrices. A complex polynomial in five variables vanishing on such a real open set vanishes identically. This contradicts the choice of $T_n$.

Now $T=0$ by holomorphicity. Writing $q_E=-2(\operatorname{tr}\sqrt X)^2/3$ gives $d(f-2\operatorname{tr}X)=s^{-1}dq_E$. Euler homogeneity gives $f-2\operatorname{tr}X=s^{-1}q_E$. Differentiation forces $q_E d(s^{-1})=0$, hence $s=1$ and $f=f_E$ locally. This conclusion is up to the trace subtraction and overall constant used in the normalization.

## 4. An actual Einstein family on the torus

The converse needs the integrated constraints on the torus. At $\eta=-1$ the first variation of the spatial metric is zero and that of its extrinsic curvature is $-S$, using $K=\tfrac12\partial_\tau q$ in proper time $\tau=-\log(-\eta)$. For real amplitude $t$ take initial data

```math
 q=\phi^4 I,\qquad K=H q-t\phi^{-2}S,\qquad \langle\phi\rangle=1 ,
```

with $H$ constant in space and brackets denoting the spatial average. The momentum constraint holds since $S$ is transverse and traceless and the conformal powers cancel in the divergence. The Hamiltonian constraint $R(q)+(\operatorname{tr}_qK)^2-|K|_q^2=6$ becomes

```math
 -8\Delta\phi+6(H^2-1)\phi^5-t^2|S|^2\phi^{-7}=0,
```

using the flat Laplacian and flat norm on the right. At $(\phi,H,t)=(1,1,0)$ the derivative in the mean-zero increment $v$ and constant $c$ is $-8\Delta v+12c$. The constant solves the mean equation, and the Laplacian is invertible on the remaining modes.

For a precise analytic construction fix $\rho>0$ and use the Fourier norm $\sum_m e^{\rho|m|}|\widehat w_m|$ on the target space. For $v$ add a factor $1+|m|^2$ in this norm and impose zero mean. The derivative is a bounded isomorphism by its multipliers. The target is a Banach algebra and the inverse powers of $\phi$ have convergent expansions near one. The analytic implicit function theorem gives real periodic data analytic in the amplitude and spatial variables, with $\phi=1+O(t^2)$ and $H=1+O(t^2)$. In particular the homogeneous expansion is free to respond. Since $|S|^2=4-2\cos x_1\cos x_2$, the first terms are

```math
 H=1+t^2/3+O(t^4),\qquad
 \phi=1-\tfrac18 t^2\cos x_1\cos x_2+O(t^4).
```

Evenness follows by uniqueness. The constant term in the Hamiltonian constraint is absorbed by the change in $H$.

With these data use the [analytic Gaussian evolution and constraint propagation](../../metric/tangents.md#4-evolve-and-return-to-the-original-coordinates). In Gaussian time the spatial equations are

```math
 \partial_\tau q=2K,\qquad
 \partial_\tau K=3q-\operatorname{Ric}(q)-(\operatorname{tr}_qK)K+2Kq^{-1}K .
```

This system is solved for the second proper-time derivatives of the spatial metric. Cauchy–Kowalevski gives a jointly analytic solution, treating the amplitude as a tangential variable. For $Z=\operatorname{Ein}(g)+3g$, with $\operatorname{Ein}$ denoting the Einstein tensor, the spatial equations imply $Z_{ij}=q_{ij}Z_{00}$. The constraints set $Z_{0\mu}=0$ initially. Contracted Bianchi then gives a homogeneous linear first-order system solved for their time derivatives, so the zero solution persists. Local analytic solutions agree by uniqueness on overlaps. Compactness of the torus gives a common short time interval and amplitude range. The linearized solution is exactly the given wave by uniqueness from the initial data. Equivalently its metric perturbation solves all the linearized Einstein equations by the chiral curvature calculation in Section 1.

Finally the [Einstein reconstruction](../../metric/tangents.md#5-transfer-to-the-chiral-fields) supplies the required exact chiral fields. Indeed the Einstein chiral curvature is $F=N\Sigma$ with $\operatorname{tr}N=-3$. The near-background branch has $\sqrt X=-N$ with the metric volume, and $P-2I=2N^{-1}$. Thus $d_A[(P-2I)F]=2d_A\Sigma=0$ and Bianchi gives stationarity. Conversely the normalized Einstein law with $s=1$ forces $A=\Gamma(g)$ and the chiral block and trace give $\operatorname{Ric}(g)=3g$.

## Scope and checks

Run `python -I onepattern.py` with SymPy 1.14 for the [finite algebra checks](onepattern.py). The program verifies the linear coframe and curvature signs, the conformal momentum and norm identities, invertibility of closure, temporal symbol rank and the two-direction invariant calculation. The arbitrary-order argument and the nonlinear existence proof are written mathematics.

Two components are sufficient. Their minimality is open. With only one of these helical components the invariant pair is constantly $(2,0)$, so this particular argument using an open range of invariants would no longer work.

This is an analytic selection criterion with a prescribed test waveform. Neither the chiral equations nor the requirement that this pattern extend are derived from observation. The test does not classify nonanalytic laws, identify a physical clock without a scale prescription, or establish novelty.
