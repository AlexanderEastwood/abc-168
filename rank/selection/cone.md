# What one wave pattern determines without fixing the volume

**Scope.** This note determines the local action at $X=I$ up to scale and a trace term. It leaves the volume prescription unspecified.

The question here is whether an unknown complex phase in the spacetime volume could let a different chiral action support the [two perpendicular standing components](onepattern.md#1-the-fixed-disturbance). It cannot under the following hypotheses. The phase and the first departure from Einstein's law would have to oscillate at different temporal frequencies.

## 1. Statement

Use the [normalized holomorphic pure-connection class](onepattern.md#assumptions-and-conclusion) and drop its prescribed metric scale $s$. Write $P=f_X$, $P(I)=0$, $dP_I$ the traceless projection. The connection has three complex chiral components and curvature $F$. In a background volume $\nu$ set

```math
 X_{ij}=\frac{F_i\wedge F_j}{-2i\nu},\qquad U=\frac{3X}{\operatorname{tr}X}-I,\qquad
 R(U)=\frac{3\sqrt{I+U}}{\operatorname{tr}\sqrt{I+U}} .
```

The equations are $d_A(PF)=0$ with the curvature triple spanning one chirality of a **real Lorentzian conformal class**. Use the orientation and coframe of the [pattern calculation](onepattern.md). We do not require a separately specified real volume or fix how matter couples to a metric.

Fix the actual unit de Sitter connection and cone at order zero, with the branch $\sqrt I=I$. Write $p=-\eta>0$ and use the prescribed first variation

```math
 V=2(1-i)p^3 e^{i(\eta+1)} S(x),\qquad
 S(x)=\begin{pmatrix}
 -\cos x_2&0&\sin x_2\\
 0&\cos x_1&\sin x_1\\
 \sin x_2&\sin x_1&\cos x_2-\cos x_1
 \end{pmatrix}.
```

For a positive integer $N$, an extension through order $N$ consists of smooth periodic coefficients of the connection and a real Lorentzian coframe in a real parameter $t$, through degree $N$, on an open time interval around $\eta=-1$ times the $2\pi$-periodic spatial torus. Require the equations and chiral span condition modulo $t^{N+1}$ and $U=tV+O(t^2)$ at the available orders. All higher data are free. The obstruction below already works on any nonempty open spacetime patch. A single slice is insufficient for this proof.

**Finite-order theorem.** Such an extension exists if and only if, on the traceless slice,

```math
 f(I+U)-f_E(I+U)=O(U^{N+2}),\qquad
 f_E(X)=2\operatorname{tr}X-\frac23(\operatorname{tr}\sqrt X)^2 .
```

The order symbol refers to total Taylor degree. For $N=1$ the density condition holds by normalization. For higher $N$ the test determines the density through degree $N+1$. The converse here allows the scale to be chosen. A separately imposed volume law would require its own check.

**All orders.** Extensions for every $N$, even if chosen independently, force the Einstein density as a germ by holomorphicity and degree-one homogeneity. Conversely the Einstein density admits an actual analytic periodic solution family on a short interval. Section 6 gives an alternative necessity statement for exact sequences without amplitude differentiability.

## 2. The first term that could change the equations

Suppose the first density difference on the slice occurs in degree $n+1$ for $2\le n\le N$. Put

```math
 D=(I-P/2)R-I,\qquad Z=D_n(V)
```

with $D_n$ the leading homogeneous term. For the Einstein density $I-P_E/2=R^{-1}$. For the difference, the trace-free part of the gradient at degree $n$ is the slice gradient of the nonzero polynomial of degree $n+1$. It cannot vanish identically. Euler's identity $\operatorname{tr}(PX)=f(X)$ puts the trace of the gradient difference one order higher. Thus $D_n$ is nonzero, symmetric, traceless and rotation equivariant. Spectral gradients commute with $X$ by invariance.

Write $F=-R\Sigma(\gamma)$ with $\gamma=e^{i\varphi}g$, $g$ real and $\varphi$ real with zero constant term. To obtain this representation, expand $F$ in a chiral basis of a real coframe. The coefficient matrix times its transpose is proportional to $I+U$. Its analytic square root, the orthogonal change of frame and a scalar near one give the stated form. Absorb the modulus of the scalar into $g$. This uses the branch through $F_0=-\Sigma(g_0)$. Changes of matched frame tending to the identity preserve $V$ because $U_0=0$. These operations all make sense on truncated real series with complex coefficients.

The Bianchi identity gives $d_A[(I+D)\Sigma(\gamma)]=0$. Let $\Gamma$ be the chiral Levi-Civita connection of $\gamma$. The [invertible closure map](../../metric/waverigidity.md#3-a-time-derivative-detects-every-symmetric-matrix) gives

```math
 A-\Gamma=t^n\alpha+O(t^{n+1}),\qquad
 \epsilon_{ijk}\alpha_j\wedge\Sigma_k=-(\nabla^0 Z_{ij})\wedge\Sigma_j
```

using the background forms and connection on the right. Consequently the curvature difference at that degree is $d_{\Gamma_0}\alpha$. The opposite chiral block of $F(A)$ is zero and the trace of its same chiral block is $-3$. These two pieces determine the Schouten tensor of the Levi-Civita curvature by the [curvature block calculation](../../metric/conformalphase.md#3-a-complex-metric-fixed-by-the-curvature). In particular, with $\mathsf P$ the Schouten tensor, define the defect $J$ by

```math
 \mathsf P(\gamma)=\frac12\left(\operatorname{Ric}(\gamma)-
              \tfrac16\operatorname{Scal}(\gamma)\gamma\right),\qquad
 J=\mathsf P(\gamma)-\gamma/2=t^n\mathcal S Z+O(t^{n+1}).
```

Here $\mathcal S$ is complex-linear of order two, formed from the opposite block and trace of $-d_{\Gamma_0}\alpha$. The real Weyl tensor of $g$ starts at order one. Write $W(g)=tW_1+O(t^2)$. The two chiral Weyl blocks of $W_1$ are $-V/2$ and its conjugate. This follows from $R=I+U/2+O(U^2)$, $n\ge2$, and conformal invariance at the conformally flat background. Where $\det S\ne0$ the Weyl endomorphism of bivectors is invertible. Contraction of $W_1$ with a vector is then injective, since otherwise every wedge of that vector with a second vector would be in the kernel. We may shrink to such a patch since $\det S=\cos x_2-\cos x_1$.

## 3. Eliminating the unknown phase

Set $B=-2\operatorname{Im}J$ and $(\operatorname{Curl}B)_{abc}=\nabla_a B_{bc}-\nabla_b B_{ac}$ with $\nabla$ for $g$. The [Schouten transformation, Eq. (12)](https://arxiv.org/pdf/1107.1675#page=4) applied with exponent $i\varphi/2$ gives

```math
 \begin{aligned}
 B&=\nabla^2\varphi+\sin\varphi\,g,\\
 \mathsf P(g)&=\operatorname{Re}J+\tfrac12\cos\varphi\,g+
 \tfrac14d\varphi\otimes d\varphi-\tfrac18|d\varphi|_g^2 g,\\
 (\operatorname{Curl}B)_{abc}
 &=-[W(g)+g\wedge\operatorname{Re}J]_{dcab}\nabla^d\varphi .
 \end{aligned}
```

In the last identity commute the two derivatives of the one-form $d\varphi$ and use the [curvature decomposition and signs](../../metric/conformalphase.md#4-what-a-varying-phase-can-hide). The cosine term cancels the derivative of the sine and the two terms quadratic in the gradient cancel in the contraction.

We can read the coefficients directly, without dividing by $t$ in a truncated ring. Suppose the first nonzero coefficient of $\varphi$ on this patch occurs at $j\lt n-1$. The degree $j+1$ curl equation gives $W_1 d\varphi_j=0$, so $d\varphi_j=0$. Next $B_j=0$ gives $\varphi_j g_0=0$, a contradiction. Hence $\varphi$ starts at order at least $n-1$. Put $\chi=\varphi_{n-1}$, allowing zero. The degree $n-1$ Hessian identity and degree $n$ curl identity now say

```math
 (\nabla^0)^2\chi=-\chi g_0,\qquad
 -2\operatorname{Im}(\mathcal K Z)=-W_1\,d\chi,\qquad
 \mathcal K=\operatorname{Curl}_0\mathcal S.
```

The last coefficient $\varphi_n$ never enters this condition. This argument does not set the undetermined phase equal to zero.

At fixed spatial position the time component of the Hessian equation is
```math
 \chi_{\eta\eta}+\eta^{-1}\chi_\eta=\eta^{-2}\chi,\qquad
 \chi=A(x)\eta+B(x)/\eta .
```
The spatial functions are smooth since the two time functions have nonzero Wronskian. Thus $W_1\,d\chi$ has only the temporal factors $e^{i\eta}$ and $e^{-i\eta}$ times Laurent polynomials in $\eta$.

In a background orthonormal frame the connection coefficients are constant and frame derivatives are $p\partial_\eta,p\partial_j$. The algebraic maps in $\mathcal K$ are constant in this frame. Since $D_n$ is holomorphic and homogeneous, $\mathcal K Z$ has just the factor $e^{in\eta}$ times a polynomial in $p$. Its imaginary part has the two factors $e^{\pm in\eta}$. The four frequencies are distinct because $n\ge2$.

Exponential functions at distinct frequencies are independent over Laurent polynomials on any open time interval. Multiply through by a power of $\eta$ and apply sufficiently many copies of $\partial_\eta-i\lambda$ for each unwanted frequency $\lambda$. These operators annihilate the unwanted terms and act invertibly on the polynomial multiplying the remaining exponential. It follows that **the entire complex expression** $\mathcal K Z$ vanishes on the patch.

## 4. Why no first departure escapes

Write $Y_m$ for the full Fourier coefficient at spatial frequency $m$ in $D_n(S(x))$. After removing the temporal exponential, $\mathcal K Z$ has powers from $p^{3n}$ through $p^{3n+3}$. Their coefficients are trigonometric polynomials in space. Vanishing on a spatial open set implies vanishing of every Fourier coefficient. In the top power all three derivatives must have hit exponentials. Up to a nonzero constant the resulting coefficient is

```math
 \mathcal K[\xi^3]Y_m,\qquad \xi=n e^0+\sum_j m_j e^j .
```

The principal symbol is injective on symmetric traceless inputs for every timelike $\xi$. At $\xi=e^0$ the spatial part $L$ of the connection response to a symmetric traceless $Y$ satisfies $i(I\operatorname{tr}L-L)=-Y$, hence $L=-iY$. The opposite-chirality block of $-d_{\Gamma_0}\alpha$ is $iL/2=Y/2$. The spatial traceless part of the Schouten response is the symmetric traceless part of that block. The $0ij$ components of the curl retain it. Lorentz covariance and homogeneity give the timelike claim. Section 7 checks a minor directly.

Now $m$ is a sum of $n$ unit vectors from the two axes with signs. If $|m|\lt n$, the covector is timelike and $Y_m=0$. This tests the **total** coefficient even when several products contribute. Equality requires all factors to have the same signed direction. Each such coefficient is then $2^{-n}D_n(M)$ for a single null dyad. Rotation around its axis gives the dyad weight $2$ or $-2$, so the homogeneous output would have weight $\pm 2n$. This is impossible for a nonzero symmetric matrix whose weights have absolute value at most two.

Thus $D_n(S(x))=0$ everywhere. As [computed for the pattern](onepattern.md#3-two-directions-recover-the-entire-analytic-law), for $c=\cos x_1$, $d=\cos x_2$,

```math
 \left(\operatorname{tr} S^2,\det S\right)=(4-2cd,d-c),\qquad
 \det\frac{\partial(\operatorname{tr} S^2,\det S)}{\partial(c,d)}
 =-2(c+d).
```

At $c=0,d=1/2$ the Jacobian is nonzero. The invariant pair fills a real open set. These invariants determine the unordered eigenvalues. Orthogonal diagonalization and equivariance imply that $D_n$ vanishes on an open set of real symmetric traceless matrices. A complex polynomial in five coordinates vanishing there is identically zero. This contradicts Section 2 and proves necessity.

## 5. Converse and a quadratic test for a smaller family

If the normalized densities agree through degree $N+1$, their gradients agree through degree $N$ on the slice and hence along its rescalings. Substitute the [exact periodic Einstein family](onepattern.md#4-an-actual-einstein-family-on-the-torus) into the candidate equation. Its conformal structure is real. Since $U=O(t)$, the difference $d_A((P-P_E)F)$ is $O(t^{N+1})$. Differentiation in spacetime preserves amplitude order. Truncating this family proves the converse.

For a sharper consequence, **add** the [polynomial family hypothesis](../../metric/nullscore.md#3-three-directions-make-the-gradient-surface-flat-in-invariant-coordinates) throughout a neighborhood of $I$,

```math
 G_c(P)=\operatorname{tr}P-\sigma_2(P)+c\det P=0,
 \qquad \sigma_2(P)=\tfrac12((\operatorname{tr}P)^2-\operatorname{tr}(P^2)).
```

Here $c$ is a theory parameter. Write $q=\operatorname{tr}U^2$, $d=\det U$ and use $O(j)$ for total degree at least $j$ in $U$. The normalized invariant expansion and its gradient satisfy

```math
 \begin{aligned}
 f(I+U)&=\tfrac12 q+b d+O(4),&
 P_{\rm tf}&=U+b(U^2)_{\rm tf}+O(3),\\
 \operatorname{tr}P&=-\tfrac12 q-2b d+O(4),&
 \sigma_2(P)&=-\tfrac12 q-3b d+O(4).
 \end{aligned}
```

The only cubic invariant on the traceless slice is a multiple of the determinant, by symmetric polynomials in the eigenvalues. Euler homogeneity gives the trace line. Since $\det P=d+O(4)$, the identity gives $b=-c$. Einstein has $b=-3/4$. **Quadratic amplitude already forces $c=3/4$** for this pattern, by the finite-order theorem at $N=2$.

One can identify the offending mode directly. Here $D_2(U)=(c-3/4)(U^2)_{\rm tf}/2$. At $m=(1,1,0)$ the coefficient of $S^2$ is $(M_1 M_2+M_2 M_1)/4$, with $M_j=P_j-iQ_j$ as in the pattern calculation. The numerator has rank at most two and trace $-2$, hence its traceless part is nonzero. The corresponding covector has squared norm $-2$.

To check uniqueness of the action at this parameter, differentiate Euler homogeneity. The symmetric Hessian of $f$ has $X$ in its kernel and rank five near $I$ by normalization. The gradient surface has normal $X$. Therefore on $\operatorname{tr}X=3$ the normal map $P\mapsto 3(G_c)_P/\operatorname{tr}(G_c)_P$ recovers $X$. Its derivative on the traceless tangent space of $G_c=0$ at zero is the identity. The inverse function theorem makes $P$ unique locally, and then $f=\operatorname{tr}(PX)$. The Einstein gradient satisfies $G_{3/4}=0$, since $\operatorname{tr}(2I-P_E)^{-1}=3/2$ and clearing this denominator gives $2G_{3/4}(P_E)=0$.

The determinant alternative in these conventions is $c=1$. The [previous linearly polarized wave](../standing/README.md) needed cubic amplitude to obstruct that theory. The present first variation uses two axes and both polarizations, so the earlier quadratic extension poses no contradiction.

## 6. Exact families and sequences

A real solution family differentiable to every order in amplitude implies the finite tests. Even that much amplitude regularity is unnecessary. Suppose exact solutions at a sequence $t\to0$ admit real conformal representatives on a fixed patch, with connection and representatives converging in $C^{10}$ to the specified background and $U_t/t\to V$ in $C^5$ in matched frames. All convergence may be taken locally on that patch.

If the analytic density differs, choose its first departure as before. The [conformal limit calculation](../../metric/conformalphase.md#4-what-a-varying-phase-can-hide) gives the two limiting identities of Section 3. In detail, $J/t^n\to\mathcal S Z$ through three derivatives. On a smaller patch with $\det S\ne0$, the contraction map $(W+g\wedge\operatorname{Re}J)/t$ has a bounded local left inverse through two derivatives for sufficiently small $t$. The curl equation thus yields convergence of $d\varphi/t^{n-1}$ in $C^2$. Taking the trace of the Hessian equation then gives convergence of $\sin\varphi/t^{n-1}$ in $C^1$ to $\chi$. Since $\cos\varphi\to1$, the limit of the scaled one-form is $d\chi$. Sections 3 and 4 now apply without an amplitude expansion of the solutions. This requires the stated control of derivatives. Pointwise smallness alone gives no such result.

## 7. Direct symbol check

The [verification program](cone.py) checks phase cancellation, time solutions, frequency gaps, the polynomial family and the following independent determinant. Rotate the spatial covector so $\xi=(w,0,0,k)$ with spatial part $v$. Put $K=[v]_\times$. Write the spatial matrix of the connection response with internal rows as $L$, and its temporal column as $z$. Define $\operatorname{ax}(L)=(L_{23}-L_{32},L_{31}-L_{13},L_{12}-L_{21})^T$. The principal closure equations for symmetric traceless input $Y$ are

```math
 \operatorname{ax}(L)=-Yv,\qquad
 [z]_\times+i(I\operatorname{tr}L-L^T)=-Y(wI-iK).
```

Set $E=wL-zv^T$ and $B=-LK$ for the temporal and magnetic components of the derivative of the response. Then $\beta=-(B-iE)/2$ and $\sigma=-\operatorname{tr}(B+iE)/2$ are the opposite block and same-block trace of its negative. The spatial Schouten symbol is

```math
 \mathcal S[\xi^2]Y\big|_{\rm spatial}
  =\operatorname{sym}\beta-
   \left(\frac{\sigma}{6}+\frac{\operatorname{tr}\beta}{2}\right)I .
```

To see the contraction, let $E_R,N_R$ denote the electric-electric and magnetic-magnetic blocks of the Riemann tensor in the ordered pairs $01,02,03$ and $23,31,12$. For its Ricci part, $\operatorname{sym}\beta=-(E_R+N_R)/2$ and $\sigma=(\operatorname{tr}E_R-\operatorname{tr}N_R)/2$. The spatial Ricci block is $-E_R-N_R+I\operatorname{tr}N_R$ and the scalar curvature is $-4\sigma$. Substitution in the Schouten formula gives the expression above. For the symbol, only the highest derivatives of curvature enter.

The closure map is square of size twelve. With zero input its first row group forces $L$ symmetric. The skew part of the remaining rows then forces $z=0$. Taking the trace and substituting back gives $L=0$. This also verifies the invertibility used in Section 2.
In the curl rows $0ij$ with $i=1,2$ we only multiply these entries by $w$. Use pairs $11,12,13,22,23$ for both these rows and the independent entries of $Y$, in that order. The determinant is

```math
 \boxed{\displaystyle \frac{w^7(w^2-k^2)^4}{32}} .
```

It never vanishes for a timelike covector. This is a symbolic check of a finite-dimensional calculation. The analytic and arbitrary-order conclusions depend on the written argument.
