# A freely falling observer can read the angle from the wavefront

In the [expanding torus](torus.md), different settings can have identical histories of gravity and gauge transport. In the [pulse experiment](remote.md) change the initial expansion on an arc away from the observer. Here a **single freely falling observer**, recording the full Riemann tensor in any parallel frame along the observer's worldline, can recover the continuous angle up to relabelling. There is no assigned spatial axis, pulse calibration, threshold on the pulse duration, required value of the winding period or prior knowledge of the three positive coupling constants. No spatial derivatives of curvature enter this version.

The assumptions are important. Use the same Einstein–Hopf equations, matter content and torus preparation. The shear has one sign near its nearest edge. Assume the evolution is smooth and expanding in the angular directions on the unperturbed side up to first contact, the observer moves in the two-dimensional base, and a single front arrives first. Work in the regular conformal chart of the [reduced equations](remote.md#2-the-reduced-evolution-and-its-validity). These conditions hold for short pulses there. The theorem also applies at any fixed scale satisfying these assumptions. It requires ideal data immediately **after** contact. For a smooth pulse supported on one side, even the entire sequence of curvature derivatives at first contact agrees with the unperturbed history.

## 1. The observer's construction

Before contact the top eigenplane of mixed Ricci is the angular plane. In a parallel orthonormal frame choose any orthonormal basis $`X_1,X_2`$ of it at one event. With $T$ the proper-time velocity, $R$ scalar curvature, start two Jacobi fields at these vectors with
```math
\nabla_T X_i=-\frac{\dot R}{2R}X_i .
```
The pre-contact derivative can be taken from the observed history. Evolve by geodesic deviation $`\nabla_T^2 X_i=-\mathrm{Riem}(X_i,T)T`$ with the convention $`\mathrm{Riem}(X,T)=[\nabla_X,\nabla_T]-\nabla_{[X,T]}`$. This uses only the measured curvature and an ordinary differential equation.

The angular translation fields are Killing fields and hence Jacobi fields on any geodesic. Explicitly, translations take the observer to a family of geodesics whose variation is the translation field. Initially the angular metric is $`a_b^2 I`$ with background radius $`a_b`$ and $`R=2\kappa\sigma/a_b^2`$. Along any base geodesic $`\nabla_T\partial_i=(\dot a_b/a_b)\partial_i`$ before contact. The chosen Jacobi fields therefore agree **throughout** with a single constant linear combination of the translations. In the translated basis their two columns form a fixed scalar multiple of an orthogonal matrix. The observer stays in the base because the two conserved angular momenta vanish.

As in the [local scalar method](scalar.md#1-recovering-a-scale-from-gravity), determine $`K=\gamma/(\kappa\sigma^2)`$ from $`-8\lambda_1/R^2`$ **before** contact. Here $`\lambda_1`$ is the second smallest eigenvalue of mixed Ricci. Use the positive square root branch to recover $`\bar Q=(\gamma/\sigma)Q`$ immediately after contact. This branch is regular by continuity from the isotropic solution. It also works if $`d\chi`$ is null.

On the two Jacobi fields form ordinary trace-free matrices
```math
S=\mathrm{tf}\big[(g(X_i,X_j))\big],\qquad
L=\mathrm{tf}\big[(\bar Q(X_i,X_j))\big].
```
Trace-free means subtract half the matrix trace times the identity in the indices of this **initially** orthonormal pair. In translated coordinates these are proportional up to common orthogonal conjugation to $`\mathrm{tf}h`$ and $`\cos(2\chi)D_\theta`$, with
```math
D=\mathrm{diag}(1,-1),\qquad D_\theta=R_\theta^\top D R_\theta .
```
The two matrices vanish up to first contact. Let $`s_*`$ be the first onset of nonzero $S$ and $s$ proper time. Then
```math
\boxed{
\lim_{s\downarrow s_*}
\frac{(\mathrm{tr}(SL))^2}
{\mathrm{tr}(S^2)\mathrm{tr}(L^2)}
=\cos^2(2\theta).}
```
This is one-to-one on $`0\le\theta\le\pi/4`$, the [classes up to relabelling](torus.md#5-counting-the-unseen-alternatives). At a diagonal angle $`\theta=\pi/4\bmod \pi/2`$, $L$ vanishes identically by symmetry. Count a persistently zero $L$ just beyond onset as the diagonal case. The proof below excludes any other such case. These diagonals are absent from the compact examples.

## 2. Why the initial shear dominates at first contact

Use physical null coordinates $u=t-Z$, $v=t+Z$. Suppose the nearer edge on the initial slice is $Z=d$, the pulse approaching from positive $Z$. First contact is at $v=d$, $`u=u_*>-d`$. The pulse function $`e(v)=\epsilon(v)`$ is smooth, supported to the right locally, and of one sign there. Choose the edge at the infimum of its support, so
```math
I(v)=\int_d^v e(w)\,dw,\qquad
E(v)=|I(v)|,\qquad
J(v)=\int_d^v I(w)\,dw
```
are nonzero for all sufficiently small $v-d>0$, with $`|J|\le (v-d)E`$. No power law of vanishing is assumed.

Write $`Y=(A,h,\chi)`$, $Y^0$ the homogeneous solution and $W=Y-Y^0$. The smooth semilinear reduced system $`Y_{uv}=\mathcal S(Y,Y_u,Y_v)`$ gives the exact difference equation
```math
W_{uv}=B_0 W+B_1 W_u+B_2 W_v.
```
The $`B_j`$ are mean derivatives of the source on the segment between the two tuples. They are bounded near the finite front segment. At $v=d$ they are the homogeneous linearization because the fields and derivatives agree there. At $u=-v$ one has
```math
W=0,\qquad
W_u=W_v=(e(v)^2/(4H),\, a^2 e(v)D,\,0)
```
where $a$ is the initial angular radius and $H>0$ the initial expansion.

Here are uniform bounds that allow even an infinitely flat edge. On $`-v\le u\le u_{\max}`$ for fixed $`u_{\max}>u_*`$ in the chart chosen before any second front arrives, set
```math
N(v)=\int_d^v\sup_{-w\le u\le u_{\max}} |W_v(u,w)|\,dw.
```
At fixed $u$ integrate from $`w=\max(d,-u)`$. This gives $`|W|\le N(v)`$ and, by the equation and Gronwall's inequality,
```math
|W_u|\le C\left(\mathbf 1_{u<-d}|e(-u)|+N(v)\right).
```
At fixed $v$ integrate the equation for $`W_v`$ from $u=-v$. The extra term from $`u<-d`$ has integral bounded by $E(v)$, so
```math
|W_v|\le C\big(|e(v)|+E(v)+N(v)\big).
```
Integrating this inequality gives $N(v)=O(E(v))$, since the pulse has one sign. These estimates include the small triangular region near the initial corner.

Let $`\mathcal T(u,v)`$ be the matrix transport solving $`\partial_u\mathcal T=B_2\mathcal T`$ with identity at $u=-v$. The preceding bounds and variation of constants give
```math
W_v(u,v)=e(v)\,\mathcal T(u,v)(0,a^2D,0)
         +O(e(v)^2+E(v)).
```
Uniformly for $`-d\le u\le u_{\max}`$, $`\mathcal T(u,v)`$ tends to the corresponding homogeneous transport along $v=d$. This follows by uniform convergence of coefficients there and the vanishing length of the extra initial segment.

That transport sends $(0,a^2 D,0)$ to $(0,M(u)D,0)$ with $`M(u)=a\,a_b(u,d)>0`$. To check it, the angular equation in null coordinates has derivative terms
```math
h_{uv}=\tfrac12 e^{2A}\mathcal E_{\rm ang}
-\tfrac14\{\mathrm{tr}(h^{-1}h_u)h_v+
           \mathrm{tr}(h^{-1}h_v)h_u\}
+\tfrac12(h_u h^{-1}h_v+h_v h^{-1}h_u)
```
where $`\mathcal E`$ is the algebraic [Ricci source](tilt.md#3-two-numbers-from-gravity). It has no $`h_v`$ dependence in that source. Vary only $`h_v`$ by a trace-free matrix at $`h=a_b^2 I`$, $`h_u=2(\partial_u\log a_b)h`$. The result on the right is $`(\partial_u\log a_b)`$ times the variation. The base trace equation contracts this variation with a scalar matrix and the scalar equation multiplies any such term by zero background derivatives of $`\chi`$. Thus the indicated subspace is preserved. Integration in $v$ now gives, uniformly for $`u\ge-d`$ on the segment,
```math
h-h^0=M(u)I(v)D+o(E(v)).
```
Indeed $`\int_d^v e(w)^2\,dw=o(E(v))`$ and $`\int_d^v E(w)\,dw=o(E(v))`$. Hence the observable shear is nonzero just after arrival and tends in direction to the original shear axis pair.

## 3. The matter response cannot stay zero

Use the remote notation $`V=\sqrt{\det h}`$, $`C=\sigma+\gamma\mathrm{tr}(h^{-1}P)`$ and $U$ for the potential. The reduced equation is
```math
\chi_{uv}
 +\tfrac12(\log(VC))_u\chi_v
 +\tfrac12(\log(VC))_v\chi_u
 =\frac{C_\chi}{2C}\chi_u\chi_v-\frac{e^{2A}}{4C}U_\chi .
```
Here $`U_\chi=O(E(v))`$ by the preceding estimates and its vanishing in the homogeneous solution. All coefficients stay bounded. Absorb the quadratic term as a bounded coefficient times $`\chi_u`$. Applying the same two integrations, now with zero initial derivatives, gives $`\chi_v=O(E(v))`$ and
```math
|\chi_u|+|\chi-\pi/4|=O(|J(v)|).
```
In detail, if $`N_\chi`$ integrates the supremum of $`|\chi_v|`$ as above, first $`|\chi_u|\le C_1(|J|+N_\chi)`$ by integration in $v$. Then $`|\chi_v|\le C_2(E+N_\chi)`$ by integration in $u$, so $`N_\chi=O(|J|)`$.

At $`\chi=\pi/4`$, the potential derivative is $`\sigma[(R_\theta h^{-1}R_\theta^\top)_{22}-(R_\theta h^{-1}R_\theta^\top)_{11}]`$. Thus for $`u\ge-d`$ along the segment,
```math
\frac{U_\chi}{I(v)}
\longrightarrow \frac{2\sigma M(u)}{a_b^4}\cos2\theta
```
uniformly. Divide the equation for $`\chi_v`$ by $I(v)$ at fixed $v$. The terms containing $`\chi_u/I(v)`$ tend uniformly to zero, and the starting segment $`-v\le u<-d`$ contributes $O(v-d)$ by the same bounds. The scalar linear equation along $u$ therefore yields
```math
\frac{\chi_v}{I(v)}\longrightarrow -\cos2\theta\,B(u),\qquad
B'+\tfrac12(\log(VC))_u B
=\frac{e^{2A}\sigma M(u)}{2C a_b^4},\qquad B(-d)=0
```
with coefficients on the unperturbed front. The integrating factor is positive and the source strictly positive, so $B(u)>0$ for $u>-d$. Integrating once more at fixed $u$ gives
```math
\chi-\pi/4=-\cos2\theta\,B(u)J(v)+o(|J(v)|).
```
The one-sign assumption makes the integrated remainder uniform. Consequently $L$ is nonzero just after arrival except in the diagonal case. The observer crosses with increasing $v$, giving the stated limit by $`\mathrm{tr}(DD_\theta)=2\cos2\theta`$.

The signal in $L$ can be smaller than every power of time since first contact. The limit proves identifiability from an ideal record. It offers no uniform finite-precision guarantee near first arrival.

## 4. A reference that cannot be removed

No observer needs a compass. The preparation itself still supplies a reference. In this experiment the applied shear is aligned with the rectangular spatial period axes. With an unknown shear orientation $`\varphi`$ replace $D$ by $`D_\varphi=R_\varphi^\top D R_\varphi`$. In shear-adapted coordinates the same proof recovers $`\cos^2(2(\theta-\varphi))`$.

There is an exact obstruction to learning more from a local record under that change. On the covering space rotate the angular coordinates by $`\beta`$. Pullback sends the whole initial preparation $`(\theta,\varphi)`$ to $`(\theta+\beta,\varphi+\beta)`$. Both the metric data and the full setting agree after this transformation. Evolution respects it by uniqueness. All local curvature and gauge histories agree under this identification, even for ideal observations far beyond initial contact in the common region of existence.

For example, take period factor $5$ and the two directions $5+0i$ and $3+4i$. They give distinct [global classes](torus.md#5-counting-the-unseen-alternatives). Rotating the shear by the same angle as the direction hides this difference locally. The covering rotation need not preserve the rectangular lattice, so global experiments that detect the periods fall outside this obstruction. The reference is a relation between the initial shear and the winding lattice.

[A returning light ray](compass.md) can supply the missing direction. A [Ricci-only version](clock.md) is possible for a comoving observer.

Run `python3 -I -B metric/check_edge.py` for the [algebraic checks](check_edge.py) and [recorded output](edge_results.txt). The wavefront estimates are analytical.
