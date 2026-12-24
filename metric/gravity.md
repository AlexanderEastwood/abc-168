# One gravitational preparation reveals the hidden sphere

**A local result with no new fields.** Take a family of detector states that produce identical spacetime geometry, gauge field and stress on an open region. Change only gravitational initial data, in exactly the same way for every member. With the known family, marked event and aligned preparation, **three components of the Hessian of the spacetime scalar curvature determine the hidden state in one resulting solution**. The response is exact at finite preparation strength. No gauge-field readout, extra coupling, wave-speed measurement or high-frequency limit is required.

The distinction between initial geometry and its evolution matters. All members have identical gravitational initial data after the change. Even the spacetime curvature tensor at the chosen event agrees across the family. Derivatives of that curvature separate them.

We assume the [Einstein and detector action](beam.md#1-the-coupled-model), a known family and access to local initial data. This is a mathematical identifiability result. It supplies neither an origin for Einstein gravity nor a way to manufacture these data from a distance.

The construction can use smooth initial data. At unit coupling ratio the [finite estimates](#6-a-smaller-finite-choice) certify the choices $s=8$ and $s=16$.

The [crossing light waves](light.md) provide an alternative dynamical probe coupled to the settings only through gravity.

## 1. The family and the observing frame

Start with the [matched sphere of beams](probe.md#1-an-exactly-matched-family) and take the pulse to be $u$ near zero. The unknown is a traceless Hermitian addition on levels 4 and 5,

```math
H(n)=\begin{pmatrix}d&a+ib\\ a-ib&-d\end{pmatrix},\qquad
n=(a,b,d),\qquad |n|=1 .
```

Each member has its own setting map $q$. They have the same metric and the same tensors $`Q_{\mu\nu}=\langle X_\mu,X_\nu\rangle`$ and $`F_{\mu\nu}=B(X_\mu,X_\nu)`$ throughout the beam region, where $`X_\mu=\partial_\mu q`$. The gauge comparisons use the matching adapted frames. The constants $`\alpha=\kappa\sigma`$ and $`\rho=\gamma/\sigma`$ are positive. Either comparison law is allowed.

Work at the [specified event](characteristics.md#4-resolving-the-difference) with unit transverse scale, $W=0$, $u=y=0$, $`\cos x=3/5`$, $`\sin x=4/5`$. Write $`U_0=\partial_u`$, $`V=\partial_v`$, $`e_x=\partial_x`$, $`e_y=\partial_y`$. The null pair has product $-1$. At this point

```math
X_V=0,\quad Q_{uu}=633/32,\quad Q_{xx}=Q_{yy}=2,\quad
C=F_{xu},\quad D=F_{yu},\quad |C|^2=|D|^2=6 .
```

Other independent entries vanish. In particular $`Q_{uu}=569/32+2`$ includes the hidden addition. Choose a positive number $s$ and a spacelike initial slice with future unit normal $T$ at the event, using

```math
k^\sharp=U_0+e_x+\tfrac12(1+s^2)V,\qquad
z=k^2=-s^2,\qquad T=k^\sharp/s .
```

A spatial orthonormal frame on that slice at the point is

```math
E=e_x+V,\qquad Y=e_y,\qquad N=T-sV .
```

We use $k$ to package the normal and scale. There is no oscillating wave in this construction. The letter $T$ in this note denotes the normal, distinct from the matrix generator in the beam construction.

**Calibration from geometry.** Specify the event, normal, time orientation and spatial orientation as part of the preparation. The positive eigenspace of the Ricci endomorphism is the transverse plane, with eigenvalue $`2\alpha`$. Its projection of $T$ is $`e_x/s`$, fixing $s$ and the signed $`e_x`$. The Ricci kernel is the null line of $V$. Normalize it by $g(T,V)=-1/s$. The other null vector in the longitudinal plane with $`g(U_0,V)=-1`$ gives $`U_0`$. Orientation fixes the remaining transverse sign. Finally

```math
\alpha=R/4,\qquad
\rho=\frac{\mathrm{Ric}(U_0,U_0)/\alpha-633/32}{12}.
```

These formulas still hold at the event after the preparation. Only the prescribed family and geometry enter them. The preparation must be aligned as stated. A randomly chosen normal is outside the theorem.

## 2. Prescribe a single change in the initial geometry

Use Gaussian time near the slice, $`g=-dt^2+h_{ij}dx^i dx^j`$, with $`K=\tfrac12\partial_t h`$. Choose the original slice so $`K=\lambda h`$ at the event with $`\lambda>0`$. The freely chosen second derivatives of a local analytic graph permit this at any prescribed normal.

Keep the entire spatial metric $h$, each member's $q$ and its unit-normal velocity fixed on the initial patch. Change $K$ to $K'$ with the **same value at the event**. Let $`\Delta K=K'-K`$ and let $`\mathcal D`$ denote the spatial covariant derivative. Use the orthonormal frame above to define symmetric spatial tensors

```math
A=E E-N N,\qquad B_1=E N+N E,\qquad B_2=Y N+N Y ,
```

where a product denotes a tensor product with indices lowered by $h$ when needed. For any prescribed finite $`\epsilon\ne0`$, arrange at the event

```math
2\mathcal D_E\Delta K=\epsilon A,\qquad
2\mathcal D_Y\Delta K=\epsilon B_2,\qquad
2\mathcal D_N\Delta K=\epsilon(A-B_1).
```

This is one tensor field with three specified spatial derivatives. Each slope is trace-free, and

```math
A E+B_2 Y+(A-B_1)N=E+N-N-E=0 .
```

Thus the required divergence change is zero. The spatial curl of $`2\Delta K`$ at the event changes by $`\epsilon(EY+YE)`$ in the displayed orientation, up to the convention for curl. By Codazzi this is a genuine change of spacetime curvature relative to the original beam. Its value is the same for every hidden state.

### Why the constraints allow it

For fixed $`h,q,\partial_t q`$ the matter energy density $`\mathcal E`$ and the momentum source $j$ in the constraints contain no $K$. They are common to every member because the original $Q,F$ agree. Write $`K'=S+\tau h/3`$ with $S$ trace-free. The Hamiltonian and momentum equations in the chosen sign convention can be written

```math
\tau=\sqrt{\tfrac32(2\kappa\mathcal E-R^{(3)}+|S|^2)},\qquad
\mathcal D^j S_{ij}-\tfrac23\mathcal D_i\tau=j_i ,
```

using the branch through $`\tau=3\lambda`$. At the event $S=0$, so the derivative of the solved trace with respect to $S$ vanishes. Hence the spatial trace derivatives must agree with the original ones there, as prescribed.

In an analytic orthonormal frame, choose a spatial coordinate with conormal $`N^\flat`$ at the event. Prescribe $`S_{EE}-S_{YY}`$ and $`S_{EY}`$ freely and solve the three momentum equations for normal derivatives of $`S_{EN},S_{YN},S_{NN}`$. The coefficient matrix is identity at the point because the derivative of the solved trace in $S$ is zero. On a transverse initial two-surface choose analytic data with the required values and tangential derivatives. The free components can also have the prescribed normal derivatives. The remaining normal derivatives are uniquely fixed. The trace and divergence checks show that they are exactly the ones requested. Cauchy–Kowalevski gives a local analytic solution.

This uses the idea of solving one constraint algebraically, as in [Rácz, equation 4.17](https://arxiv.org/pdf/1508.01810#page=11). The noncharacteristic analytic argument here does not need a smooth hyperbolic constraint solver. The same $K'$ works for **all** $n$. The resulting data evolve locally by the [causal reduction](characteristics.md#2-a-sufficient-condition-for-causal-evolution), since the setting derivatives and metric on the slice are unchanged and the beam passes the observer test. Einstein constraints propagate by stress conservation. No common large domain or global extension is claimed.

### A smooth version with a different initial slice

The same test works without analyticity. To ensure smooth local solvability of the constraints, bend the original slice to have $`K=\mathrm{diag}(\lambda,-2\lambda,\lambda)`$ at the event in the $(E,Y,N)$ frame. This is again free choice of the graph Hessian. Every displayed slope is trace-free and orthogonal to this $K$, hence gives zero change in the differentiated Hamiltonian constraint. The divergence check is unchanged.

Folate the initial three-surface locally by two-surfaces with normal $N$ at the event. Write $`t_2`$ for the tangential trace of $K'$, $w$ for its trace-free tangential part, $v$ for its two mixed components, and $l$ for its normal component. Prescribe $w$ freely. Then

```math
l=\frac{2\kappa\mathcal E-R^{(3)}-t_2^2/2+2|v|^2+|w|^2}{2t_2}.
```

At our point $`t_2=-\lambda`$, $`l=\lambda`$. In an adapted orthonormal frame the momentum equations solve for normal derivatives of $`(t_2,v)`$. Their tangential principal matrix at a covector $`\xi`$, putting the spatial derivatives on the right, is

```math
\begin{pmatrix}0&\xi^\top\\ c\xi&\xi d^\top\end{pmatrix},
\qquad c=1/2+\partial_{t_2}l=-l/t_2>0,\qquad d=\partial_v l=2v/t_2 .
```

Here prescribed derivatives of $w$ are sources. Left multiplication by
$`\left(\begin{smallmatrix}c&d^\top\\d&I+dd^\top/c\end{smallmatrix}\right)`$
makes this matrix symmetric. The multiplier is positive by completing the square. Thus this is a local symmetric hyperbolic constraint system in the sign regime of [Rácz, Theorem 4.3](https://arxiv.org/pdf/1508.01810#page=14). Prescribe the compatible tangential derivatives on the initial two-surface and the free derivatives of $w$ as above. The normal derivatives are forced to be the desired ones. Sections 3 through 6 use only the matched value of $K$ and the prescribed change in its slopes, so the same proof applies.

## 3. What the curvature measures

Let $R$ denote the spacetime Ricci scalar. The exact trace equation is

```math
R=\alpha\big(-|X_T|^2+h^{ij}Q_{ij}\big).
```

The gauge stress is traceless. On the original beam $`R=4\alpha e^{2\alpha y^2}`$, so $dR=0$ at the event and $`\nabla^2R=16\alpha^2\,dy\otimes dy`$ annihilates $T$. All spatial derivatives of $R$ on the slice stay fixed. Its normal derivative is also unchanged at the event itself because $K'=K$ there.

Define $`\mathcal H(S)`$ as the change in $`\partial_t R`$ at fixed spatial metric and matter data caused by changing $`\partial_t h`$ by a trace-free matrix $S$. We evaluate the response by algebra at the point. To realize the three readings we need only the constraint-compatible *slopes* above.

Put $`L_i w=B(w,X_i)`$ and let stars use the positive target and color metrics. The setting momentum per spatial volume in Gaussian time is

```math
M_T X_T,\qquad M_T=\sigma I+\gamma\sum_{i=E,Y,N}L_i^*L_i .
```

The only dependence of the setting acceleration on $`\partial_t h`$ comes from differentiating the volume density and inverse spatial metric in the time momentum. The trace-free change removes the volume term. Thus the acceleration change $w$ satisfies

```math
M_T w=\gamma\sum_{i,j} S_{ij}L_i^*F_{Tj}.
```

This is an affine dependence on the metric velocity, valid at finite strength. The same equation for arbitrary $S$ has an additional term proportional to its trace. Its derivative contributes nothing here, since the trace and its three changes of slope vanish at the event.

For $`X_k=dq(k^\sharp)`$ write $`L=L_{k^\sharp}`$ and use the [setting symbol](characteristics.md#1-which-waves-are-we-testing),

```math
P(k)=-s^2 M_T=\sigma\big[z(I+\rho P_\perp)-\rho L^*L\big],
\qquad P_\perp=L_x^*L_x+L_y^*L_y .
```

As $`F_{TE}=-C/s`$, $`F_{TY}=-D/s`$, $`F_{TN}=0`$, the three choices $`A,B_1,B_2`$ have respectively

```math
p_S=L_x^*C,\qquad L^*C/s,\qquad L^*D/s .
```

For each, $`w=\gamma s P(k)^{-1}p_S`$. Taking the normal derivative of the trace equation gives

```math
\mathcal H(S)=-\alpha\left[S:Q+2\gamma\langle X_k,P(k)^{-1}p_S\rangle\right].
```

Here $S:Q$ is the spatial contraction. For the three choices its values are $2-(633/32+2)/s^2$, $4/s$, and zero.

**One actual solution gives all three numbers.** On the initial patch the normal derivative of curvature changes linearly in $`\Delta K`$. On differentiating spatially at the event, changes of the coefficients multiply $`\Delta K=0`$. Since $dR=0$ there and the original mixed components vanish, the measured Hessian in the prepared solution obeys

```math
\boxed{\quad
\epsilon^{-1}\big(\nabla^2 R(T,E),\nabla^2 R(T,Y),\nabla^2 R(T,N)\big)
=\big(\mathcal H(A),\mathcal H(B_2),\mathcal H(A)-\mathcal H(B_1)\big).
\quad}
```

These are geometric contractions at the specified initial point, with no subtraction of an unobserved reference solution. The spatial derivative argument is exact. The full Riemann tensor at the event is common by Gauss, Codazzi and the common Ricci equation. Reading these components requires the calibrated normal and spatial frame of the preparation.

Even $`\epsilon`$ can be read from curvature for the [prescribed beam profile](beam.md#both-blocks-in-the-coupled-model) without added harmonic terms. The reference $`R_{TEEN}`$ vanishes, since $T,E,N$ have no $y$ component and $`W,W_y`$ vanish along $y=0$. With $`R^a{}_{bcd}=\partial_c\Gamma^a_{db}-\partial_d\Gamma^a_{cb}+\cdots`$, Codazzi gives the change $`\mathcal D_N\Delta K_{EE}-\mathcal D_E\Delta K_{EN}=\epsilon/2`$. The three unknown-dependent readings are in addition to the geometric calibration data.

## 4. Decode the readings

Set $`p=L_x^*C+L_y^*D=-P_\perp X_k`$. The identity uses $`F_{xy}=0`$. Since $`L X_k=0`$,

```math
P(k)X_k=\sigma z(X_k-\rho p).
```

Consequently the following response can be extracted without knowing $`X_k`$ itself,

```math
\chi_S=\sigma\langle p,P(k)^{-1}p_S\rangle
=\frac{-\mathcal H(S)/\alpha-S:Q-(2\rho/z)\langle X_k,p_S\rangle}{2\rho^2}.
```

The last inner products are $-6,0,0$, respectively. Set

```math
U=(I+\rho P_\perp)^{-1},\quad t=LUp,\quad K_c=LUL^*,\qquad
(v_1,v_2,v_3)=(t,C,D).
```

The vector $t$ is independent of $n$ and equals $`LU p_A`$ at this tilt. As in the [single scalar calculation](probe.md#3-the-first-setting-dependent-term), the rectangular inverse identity yields a directly computable three-vector

```math
\begin{aligned}
Y_1&=\frac{z^3}{\rho^2}\left(\chi_A-\frac{\langle p,Up_A\rangle}{z}-\frac{\rho|t|^2}{z^2}\right),\\
Y_2&=\frac{z^2}{\rho}\left(s\chi_{B_1}-\frac{\langle t,C\rangle}{z}\right),\\
Y_3&=\frac{z^2}{\rho}\left(s\chi_{B_2}-\frac{\langle t,D\rangle}{z}\right),\\
Y_j(n)&=\left\langle t,K_c\left(I+\frac{\rho}{s^2}K_c\right)^{-1}v_j\right\rangle .
\end{aligned}
```

The first three lines are the data processing. The last is the exact forward map. Reference quantities such as $t$ can be calculated in the supplied family at any one $n$, with no access to the actual gauge field.

Write $`f=1+4\rho`$ and $`d_0=(1+\rho)f`$. Dropping the resolvent factor only to compute the $`s\to\infty`$ limit gives

```math
Y_\infty(n)=c_0+M n,\qquad
M=\begin{pmatrix}
-14/(3d_0)&-7/(d_0 f)&32/(d_0 f)\\
-7(8\rho+5)/(12d_0)&-7/(8d_0)&4/d_0\\
0&13/f&-25/(3f)
\end{pmatrix}.
```

Here $`c_0`$ is the average of the limiting map at either antipodal pair. The determinant is $`-7511/[9(1+\rho)f^4]`$. Thus all signed coordinates survive at every positive ratio.

**Finite proof of the entries.** The [exact check](check_gravity.py) uses the [previous cubic identity](characteristics.md#5-recovering-one-continuous-parameter) for $`P_\perp`$. Each entry of $U$ has denominator dividing $`d_0`$ with numerator degree at most two. The added $`L_{H(n)}`$ annihilates $`P_\perp`$. Hence $t$ has no dependence on $n$. All terms in $`K_c`$ involving $H(n)$ are independent of $`\rho`$, since factors $U$ adjacent to $`L_{H(n)}`$ drop out. The code verifies $`t=LU p_A`$, the rows of $M$ and that every symmetric quadratic coefficient in $n$ is a scalar multiple of identity. These checks become polynomial identities of degree at most four in $`\rho`$ after multiplying by $`d_0^2`$. Five positive rational tests suffice. The quadratic part is constant on the unit sphere.

## 5. A finite preparation that works

No infinite boost is needed. Set $`\delta=\rho/s^2`$. For two sphere points let $`K_1,K_2`$ be the corresponding $`K_c`$ and $`J_i=(I+\delta K_i)^{-1}`$. The difference of $`K_i J_i`$ is $`J_1(K_1-K_2)J_2`$. Each $`J_i`$ is a contraction. The commutator estimate gives $`\|L\|\le\sqrt2|X_k|<7`$ and $`\|\Delta L\|\le2|\Delta n|`$. Thus $`\|K_i\|\le49`$, $`\|K_1-K_2\|\le28|\Delta n|`$ and $`\|I-J_i\|\le49\delta`$.

Consequently $`M^{-1}(Y-Y_\infty)`$ has Lipschitz constant at most

```math
b=\|M^{-1}\|_F\, |t|\sqrt{|t|^2+12}\;\frac{2\cdot49\cdot28\,\rho}{s^2}.
```

Choose any finite $s$ making $`b<1`$. The processed map $`M^{-1}(Y-c_0)`$ then separates Euclidean distances on the sphere by at least $1-b$. For instance at $`\rho=1`$, $`\|M^{-1}\|_F<5`$, $`|t|^2=237/100`$ and **$s=512$ gives $`b<1/3`$**. This is a conservative sufficient choice. Invert the exact finite map, for example by minimizing the distance between predicted and measured triples on the unit sphere. Compactness gives a minimum and injectivity gives a unique noiseless answer.

The commutator bound used above follows by duality. On a gauge matrix $Z$, $`L^*Z`$ is the horizontal projection of $`[X_k^\dagger,Z]`$. Diagonalize the skew-Hermitian $Z$ and bound its largest eigenvalue gap by $`\sqrt2|Z|`$.

The stability estimate is for **rescaled** readings. The subtractions and powers of $s$ can greatly amplify error in the original curvature data. At $`\rho=1`$ the multiplier on errors in $`\chi_A`$ is $s^6$, which is $2^{54}$ at $s=512$ and $2^{18}$ at $s=8$. Measuring a curvature Hessian already asks for local derivatives of high order. We claim no practical sensitivity. See the [recorded checks](gravity_results.txt) for direct setting-acceleration and reduced-operator comparisons. They verify the algebra. The existence and constraint arguments are analytic.

## 6. A smaller finite choice

At $`\rho=1`$ we can certify much smaller $s$ by centering the inverse near the actual matrix. This also quantifies the error of the linear part of the decoder. Write $`K(n)=K_c`$ in this section. Define $`K_*`$ as $`L_0 U L_0^*+L_{H_1}L_{H_1}^*`$ with $`L_0`$ the unmodified tilted contraction and $`H_i`$ the three coordinate generators of the hidden sphere. On the gauge space let $`\Pi`$ project onto the span of $`iH_i`$. Let $`P_n`$ be projection onto the line of $iH(n)$ and $`P_1`$ the first coordinate line. Then

```math
\Delta(n)=K(n)-K_*=\sum_i n_i C_i+4(P_1-P_n),\quad
C_i=L_0 L_{H_i}^*+L_{H_i} L_0^* .
```

Indeed the quadratic term on the three-dimensional subspace is $`4(\Pi-P_n)`$ by the two-by-two commutator. Off that subspace it is independent of $n$. The [certificate](check_finite.py) checks the full quadratic identity coefficient by coefficient and verifies $`(\mathrm{tr} C_i C_j)<100 I`$ as quadratic forms. Thus $`\Delta`$ has norm and Lipschitz constant at most 14, using $`\|P_n-P_m\|\le|n-m|`$.

Put $`R_*=(I+\delta K_*)^{-1}`$, $`R_n=(I+\delta K(n))^{-1}`$, $`w=R_*t`$. Subtract the response of $`K_*`$, then linearly recombine the three readings using vectors $`u_j`$ in the span of $`R_*v_i`$ such that $`\langle w,C_i u_j\rangle=\delta_{ij}`$. The corresponding three-by-three matrix is inverted exactly. The resolvent identity twice gives each processed component as

```math
n_j+4\langle w,(P_1-P_n)u_j\rangle
-\delta\langle\Delta(n)w,R_n\Delta(n)u_j\rangle .
```

For any vector $b$ set $`p_b=|\Pi b|`$ and
$`a_b=4p_b+\sqrt{\lambda_{\max}((\langle C_i b,C_k b\rangle)_{ik})}`$.
Then $`\Delta(n)b`$ has norm and Lipschitz constant at most $`a_b`$. Since the inverse has norm at most one and Lipschitz constant at most $`14\delta`$, the error of component $j$ has Lipschitz constant at most

```math
4p_w p_{u_j}+\delta a_w a_{u_j}(2+14\delta).
```

The [rational bounds](finite_results.txt) on the Euclidean norm of this list are **less than 0.909 at $s=8$ and 0.245 at $s=16$**. The script rounds square roots upward and uses positive leading minors to bound the largest eigenvalues. Both bounds are strictly below one, proving injectivity of the finite response on the whole sphere.
