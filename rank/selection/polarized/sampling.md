# Separating the coefficients from one scalar harmonic

For the [single-wave continuation test](README.md), one weight can contain several different invariant polynomials. Detecting each monomial separately would leave a cancellation loophole. The calculation below handles every real combination at once.

## 1. A polynomial for the highest harmonic

Fix the weight $W$ in advance. Put $M=\lfloor W/2\rfloor$, $K=M+1$, $r=2W-2$ and $n=r+1$. Use a shifted polynomial basis

```math
 G(J,D)=J^W F(D/J^2-1/24),\qquad \deg F\le M.
```

This is a polynomial identity after multiplication by $J^W$. No division by a vanishing field is needed. In products contributing to frequency $r$, every factor of $j$ and $\langle\rho\rangle$ must contribute its positive second harmonic. The [two coefficients](README.md#5-the-transverse-test-and-the-longitudinal-second-harmonic) give

```math
 j_*=8p^6,\qquad -\frac{\rho_*}{2j_*}-\frac1{24}
   =y-\mathbf{1}_{W=2}\frac{\lambda}2,\qquad y=\frac{p-sc}{8p^3}.
```

With $v=D/J^2-1/24$, differentiation gives $G_D=J^{W-2}F'(v)$ and $G_J=J^{W-1}(WF(v)-2(v+1/24)F'(v))$. In this section primes on polynomials mean ordinary differentiation in their argument. Substitution into the formulas for $b$ and $\ell$ yields

```math
 B=[b]_r=-\frac14 j_*^{W-1} F_{\rm eff}'(y),\qquad
 L=[\langle\ell\rangle]_r=-3j_*^{W-1}
  \left(WF_{\rm eff}(y)-yF_{\rm eff}'(y)\right).
```

For $W>2$ take $F_{\rm eff}=F$. For $W=2$ we have $G=\mu J^2+\lambda D$, and the shift in $`\rho_*`$ gives

```math
 F_{\rm eff}(y)=\mu+\lambda/24-\lambda^2/4+\lambda y .
```

Indeed $`2F(v)-vF'(v)=2F_{\rm eff}(y)-yF_{\rm eff}'(y)`$ at $v=y-\lambda/2$. The effective coefficients $d_m$ of $`F_{\rm eff}(y)=\sum_{m=0}^M d_m y^m`$ are invertible coordinates. At weight two the inverse is $\lambda=d_1$, $`\mu=d_0-d_1/24+d_1^2/4`$. In particular the scalar test is linear in the **effective** coefficients.

Write a dot for the total $p$ derivative at fixed $\delta$. The coefficients of $`u,f_1,g_1`$ at their highest positive frequencies are $s-pc,2p^3cL,2ip^3sL$. Using $`\partial_\eta=-\partial_p`$ in the [projected equation](README.md#6-the-surviving-harmonic) gives the scalar

```math
 \begin{aligned}
 \mathcal R={}&6[(s-pc)(\dot B-2B/p)-rBps]\\
 &+2p^3[s(r^2L-\ddot L-2\dot L/p)+2rc(\dot L+L/p)] .
 \end{aligned}
```

Only the prescribed phase, weight and effective polynomial enter. In particular $\mathcal R$ is real analytic on $p>0$ regardless of the smoothness beyond differentiability required of the free coefficients.

## 2. Evaluation when the sine vanishes

Differentiate **before** imposing $s=0$. At these times $c=\pm1$ and

```math
 \mathcal R/c=-6(p\dot B-2B)+4rp^2(L+p\dot L),\qquad
 y=1/(8p^2),\qquad p\dot y=-3y .
```

For a monomial $F_{\rm eff}(y)=y^m$ write $`T_m=j_*^{W-1}y^m`$. The values and derivatives at this phase are

```math
 \begin{aligned}
 B&=-2mp^2 T_m,& p\dot B&=(3r-3m+3)B,\\
 L&=-3(W-m)T_m,& p\dot L&=(3r-3m)L .
 \end{aligned}
```

For $m=0$ take $B=0$ directly. Substitution gives the diagonal formula

```math
 \boxed{\displaystyle
 \frac{\mathcal R}{c\,p^2(8p^6)^{W-1}}
 =\sum_{m=0}^{M} D_m d_m (8p^2)^{-m}},\qquad
 D_m=12(3r-3m+1)((r+1)m-rW).
```

All $D_m$ are strictly negative since $3r-3m+1>0$ and $(r+1)m-rW\le (1-r)W/2\lt 0$. At weight two the multipliers are $-336,-48$. If $\mathcal R$ vanishes on an interval it vanishes identically. Evaluate the explicit formula at any $K$ distinct positive $p$ with $p+\delta\in\pi\mathbb Z$. Polynomial interpolation forces all $d_m=0$, hence $G=0$. This proves the required contradiction. The calculation does not extend an actual solution outside its interval.

**Controls.** For $G=D^2$ the formula at the other phase $s=1,c=0$ gives $\mathcal R=-64p^{15}(12p^6-66p^4-404p^2-357)$, equal to $52160$ at $p=1,\delta=\pi/2-1$. Conversely $G=D+(4/21)J^2$ gives the normalized polynomial $6-48y$, which vanishes at $p=1,\delta=-1$ but not at $p=1+\pi$ for that same phase. A single zero of this scalar cannot establish a continuation.

## 3. Fixed times in any open interval

The dimension of the effective coefficient space is $K$, so fewer than $K$ real evaluations of this one scalar cannot suffice. For each known phase one can attain $K$ in any open interval. At an interior point $p_0$ the $K$ analytic column functions have independent germs by Section 2. Eliminate successive lowest Taylor coefficients to obtain a basis with distinct orders $`\nu_1\lt \cdots\lt \nu_K`$. At $p_0+jh$, $1\le j\le K$, divide column $i$ by its leading coefficient times $h^{\nu_i}$. The limiting matrix as $h\to0^+$ has entries $j^{\nu_i}$. It is nonsingular. A nonzero polynomial with at most $K$ monomials cannot have $K$ distinct positive roots, by dividing out its lowest power and applying Rolle's theorem inductively. Hence every sufficiently small positive $h$ works for that phase.

**A design independent of phase.** Choose $K+1$ positive algebraic times $p_j$ linearly independent over the rationals. These times give rank $K$ for every prescribed common phase. For instance choose positive rationals $`a_0,b_0`$ with $`[a_0,a_0+2b_0]`$ in the desired interval and set

```math
 \alpha=2^{1/(K+1)},\qquad p_j=a_0+b_0\alpha^j,\qquad j=0,\ldots,K .
```

Independence follows from Eisenstein's criterion for $x^{K+1}-2$ and $p_0\ne0$.

For a positive algebraic $p$, Section 1 expresses the row of coefficients of $\mathcal R$ as a Laurent polynomial row $A_p(e^{i(p+\delta)})$ over the algebraic numbers. At argument 1, any set of at most $K$ rows with distinct $p$ has full row rank by Section 2 and the Vandermonde determinant. This is a separate evaluation of each polynomial, without any simultaneous phase assumption.

Let $`X_j=e^{ip_j}`$ and $z_0=e^{i\delta}$. The $K+1$ numbers $X_j$ are algebraically independent over the algebraic numbers by [Lindemann–Weierstrass](https://www-sop.inria.fr/marelle/lindemann/). Indeed a polynomial relation would give a linear relation over the algebraic numbers among exponentials of distinct algebraic numbers formed by integer combinations of the $ip_j$.

Suppose a nonzero column $d$ lies in the kernel of all $`A_{p_j}(z_0 X_j)`$. Normalize one entry to one. Let $m$ count indices where the Laurent polynomial $`A_{p_j}(T)d`$ vanishes identically. These rows at argument 1 give $m$ independent algebraic linear constraints, hence $m\lt K$. With the normalization this bounds the transcendence degree of the field generated by $d$ over the algebraic numbers by $K-1-m$. Every other $`z_0 X_j`$ is algebraic over that field by its nonzero Laurent equation. Adjoining $z_0$ and the $m$ exceptional $X_j$ makes every $X_j$ algebraic over a field of transcendence degree at most $K-1-m+1+m=K$, a contradiction.

For odd $K$ this count is optimal among times fixed before the phase is chosen. Shifting $\delta$ by $\pi$ negates every row. A real square determinant of odd size must then vanish at some phase by continuity. No general optimality claim for even $K$ is needed.

The count concerns the explicitly calculated highest harmonic of a differential compatibility condition. It excludes extracting that harmonic from raw fields, numerical conditioning and observational inference. The phase belongs to the prescribed seed. If both phase and coefficients were unknown, $(\delta,d)$ and $(\delta+\pi,-d)$ would give the same readings.
