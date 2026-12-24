# When the two curvature histories must separate

Two different Hopf maps can give the [same curvature and curvature slope](inverse.md) over a whole closed spatial slice. In that homogeneous experiment **the next derivative always separates unequal pullback metrics**. The obstruction is a sign. Continued agreement would require more Ricci curvature in the two spherical directions than along the circle. Einstein’s equations require the opposite ordering. This holds for every choice of positive couplings and either sign of each setting velocity.

More precisely, take positive $`\kappa,\sigma,\gamma`$. Impose the supplied Einstein equations and the same Kantowski–Sachs ansatz on both solutions,

```math
g=-dt^2+L^2 d\theta^2+R^2 d\Omega_2^2,\qquad
q=(\cos\chi\ e^{i\theta},\sin\chi\ n),\qquad n\in S^2.
```

Use a labelled slice with common positive radii, common expansion rates and the same future normal. Assume full rank and the strict observer condition in both branches. If the two pullbacks $Q$ differ while curvature and its first derivative agree, at least one second proper-time derivative of a pressure differs. Consequently $`\nabla^2\mathrm{Riem}`$ differs there. In particular **two different such pullbacks cannot share the same open spacetime metric** in this ansatz.

After using Einstein’s equations to compare stresses, the sign argument needs only the difference of the angular Einstein equations and conservation of the Hopf stress. A common constant cosmological term is allowed, including zero as in the original model. A common round target isometry still leaves gravity unchanged. The conclusion concerns $Q$, with the displayed angular dependence fixed. Section 5 recovers this angular form from suitable data on one slice.

## 1. Locating the two branches

Dots denote derivatives in $`t/\ell`$ with $`\ell^2=\gamma/\sigma`$. Write

```math
K=\ell^2/R^2,\quad r=R^2/L^2,\quad
x=\dot R/R,\quad y=\dot L/L,\quad z=x-y,
```

```math
a=\dot\chi^2,\qquad b=K\sin^2\chi,\qquad d=rK\cos^2\chi.
```

Thus $`0\lt a<1`$ and $b,d>0$. Use dimensionless density $`\rho`$ and pressures $`p_R,p_L`$ as in the [two-branch calculation](inverse.md). Put $`U=\rho+p_R`$ and $`V=\rho+p_L`$. The required equations are

```math
\begin{aligned}
2\rho&=a+2b+d+a(2b+d)+b^2+2bd,\\
U&=(a+b)(1+b+d),\qquad V=(a+d)(1+2b),\\
\dot\rho&=-2xU-yV,\\
\mathcal R&=\dot z+(3x-z)z+K=\kappa\sigma(U-V).
\end{aligned}
```

Here $`\mathcal R`$ is the spherical minus circle mixed Ricci component in units of $`\ell^{-2}`$. Indeed the two entries are $`\dot x+(2x+y)x+K`$ on the sphere and $`\dot y+(2x+y)y`$ on the circle. Their difference removes both the trace term and any common cosmological constant.

The common curvature and its slope give common density and pressures through first order by Einstein’s equations. Suppose for contradiction that both pressures also agree through their second derivatives. The density agrees to that order as well by conservation. The geometric variables have common derivatives to the required orders by the spatial Einstein equations. All comparisons can therefore be made through second order in the common proper time. Use the parallel orthonormal frames along the normal geodesics, so the ordinary derivatives of curvature components are the corresponding covariant derivatives.

Write $p=r-2$, $`k=1+b_++b_-`$ and $`e=b_+-b_->0`$, exchanging labels once if necessary. Indeed $`b_+=b_-`$ would give the same $d$ and hence the same $a$ by density. Since $b+d/r=K$ and the trace $-a+2b+d$ is common, the difference in the four mixed strains $(-a,b,b,d)$ is $e(p,1,1,-r)$.

For clarity, let stars denote midpoints and write

```math
D_0=1+a_*+2b_*+d_*,\quad D_1=1-a_*+d_*,\quad D_3=1-a_*+2b_*-d_*.
```

The difference of the quadratic Ricci polynomials is the midpoint differential. Equal trace and Ricci give $`pD_0=D_1=-rD_3`$. Hence $`0\lt p<1`$. Solving these linear relations gives, for $`q_0=+e`$ or $-e$,

```math
A=p^2+p-1,\qquad B=p^2+3p+1,
```

```math
\alpha=2a=1-kA-pq_0,\qquad
\beta=2b=k-1+q_0,\qquad
\delta=2d=kB-1-rq_0.
```

In particular $`\mathcal R<0`$. To see this, $`a_-<1`$ gives $kA-pe>-1$, and $`b_->0`$ gives $`e\lt k-1`$. Adding the inequalities $`pe\lt kA+1`$ and $`e\lt k-1`$ yields $`e\lt kp`$. Therefore

```math
d-b=(p+3)(kp-q_0)/2>0,\qquad V-U=(d-b)(1-a+b)>0.
```

The branch identities hold through second order under the hypothesis. This follows by performing the same algebra on Taylor polynomials modulo terms of order three. Divisors such as $e$ have nonzero constant term. No exact agreement on an interval was presumed.

## 2. The expansion that matching would require

Introduce polynomials $`K_0=2rK=r\beta+\delta`$, $`H=8\rho`$, $`U_0=8U`$, $`V_0=8V`$. Each is independent of the choice of sign in $`q_0`$. The signed quantities

```math
C=K\sin(2\chi)\dot\chi,\qquad 2rC^2=\alpha\beta\delta
```

are denoted $`S=C_+`$ and $`T=C_-`$. The data give $`\dot b=C-2xb`$, $`\dot d=-rC-2yd`$. Thus

```math
\dot p=2rz,\qquad \dot k=S+T-2x(k-1),\qquad \dot e=S-T-2xe.
```

Substituting these derivatives in the next pair of equations makes each a linear equation $`X_i x+Z_i z+f_i=0`$,

```math
\dot K_0-2zK_0+2xK_0=0,\qquad
\dot H+2xU_0+(x-z)V_0=0.
```

Set

```math
D=(X_2Z_1-X_1Z_2)/8,\quad N=(Z_2f_1-Z_1f_2)/4,\quad
M=(X_1f_2-X_2f_1)/4.
```

The coefficient test below proves $D>0$. Cramer's rule forces

```math
x=N/(2D),\qquad z=M/(2D).
```

The preceding two equations hold through **first** order, since obtaining them consumed one derivative. Hence differentiating the forced expression for $z$ once must give its true derivative at the slice. We will show that this forces $`\mathcal R>0`$.

## 3. The forced Ricci difference

Use $`\Delta`$ for $2D$ times differentiation in $p,k,e$ holding $S,T$ fixed. In its coefficients substitute $x=N/(2D)$, $z=M/(2D)$ in the three derivative formulas of section 2.

Each signed velocity $C$ also varies. For each branch put

```math
\begin{aligned}
E&=2+2\beta+\delta,\\
g_0&=p(2+\alpha)+2(r-1)\beta-2\delta,\\
F&=-2NE-2N(2+\delta)-(N-M)(2+2\beta-\delta),\\
G&=\beta\delta g_0+\alpha\delta E-r\alpha\beta E.
\end{aligned}
```

Then $`2D\dot C=FC/E+DG/(rE)`$. To check this, differentiate $2r C^2=8abd$ using the formulas for $`\dot b,\dot d`$ and

```math
(1+2b+d)\dot a=-4xa(1+d)-2ya(1+2b-d)+\tfrac12 Cg_0,
```

which follows directly from energy conservation. The signs of $C$ have been retained.

Let $`\widehat\Delta M=\Delta M+2D(\partial_S M\,\dot S+\partial_T M\,\dot T)`$. Substitute the forced derivative from section 2 into $`\mathcal R`$. This gives

```math
(2D)^2\mathcal R=\widehat\Delta M- M\Delta D/D+(3N-M)M+4D^2 K.
```

Multiply by the positive $`2r E_+ E_- D`$. The result has the form $`R_0+2rR_2`$, with $`R_0`$ independent of $S,T$ and $`R_2`$ homogeneous quadratic in them. Write $`R_2=P S^2+Q_1 ST+J T^2`$ and $`I_\pm=(\alpha\beta\delta)_\pm`$. Since $`2r|ST|=\sqrt{I_+I_-}\le (I_++I_-)/2`$, it suffices to prove positivity of both polynomials

```math
2(R_0+PI_++JI_-)\ \pm\ Q_1(I_++I_-).
```

## 4. Exact sign certificate

The [checker](check_shear.py) builds the polynomials from the equations above using integer arithmetic. Its variable `L` denotes $M$ of section 2. It tests both signs and the determinant $D$. The following substitutions reduce the whole open parameter range to coefficient signs.

1. Put $u=1/k$, $v=e/k$ and clear positive powers of $u$. The requirements $`b_\pm>0`$ and $`0\lt a_\pm<1`$ imply $`|A|+pv\lt u<1-v`$.
2. Split at $`\omega=(\sqrt5-1)/2`$, the positive zero of $A$. In either interval use $`u=|A|+pv+(1-v-|A|-pv)h`$. Here $`0\lt h<1`$ and $`v=v_{\max}j`$ for $`0\lt j<1`$, with $`v_{\max}=p`$ below $`\omega`$ and $`v_{\max}=(1-p)(p+2)/(1+p)`$ above.
3. Put $`h=h_1/(1+h_1)`$, $`j=j_1/(1+j_1)`$ and use $`p=\omega w/(1+w)`$ below the split or $`p=(\omega+w)/(1+w)`$ above. Clear all positive denominators. The new variables are positive, with $w=0$ also allowed in the upper interval.
4. Reduce coefficients by $`\omega^2=1-\omega`$. Compare $`a+b\omega`$ with zero by comparing $`2a-b+b\sqrt5`$ with zero, squaring only the magnitudes of opposing signs.

All nonzero coefficients are positive. In the upper interval for each polynomial at least one positive term has $w$-degree zero. The counts are

| Polynomial | Lower interval | Upper interval |
|---|---:|---:|
| $D$ | 63 | 81 |
| Minus sign | 3,386 | 4,718 |
| Plus sign | 3,078 | 4,289 |

This proves $`\mathcal R>0`$, contradicting the strictly negative sign required by the angular Einstein equations. The examples with matching first derivatives therefore attain the largest possible order of contact in the stated family. The obstruction uses Einstein evolution as an input.

Run `python3 -I -B metric/check_shear.py` to reproduce the [certificate](shear_results.txt). It checks polynomial identities and signs over continuous ranges. No numerical integration is involved.

## 5. When the angular dependence follows from the slice

There is an extension to maps whose form is initially unknown. Work within the same reduced Einstein–Hopf model. On one labelled $`S^1\times S^2`$ slice assume the product metric, the two constant normal expansion rates and the homogeneous block-diagonal Ricci tensor of the experiment above. Require full rank, strict observer regularity and that each setting map embeds this slice into $S^4$. These conditions force the angular dependence used above, up to a round target isometry. In particular one need not assume a homogeneous evolution in advance.

Indeed the [algebraic inverse](inverse.md) gives at most two candidate mixed strains at each point, with constant eigenvalues on the slice. Subtract the common cosmological contribution first if present. The eigenspaces agree with Ricci, including scalar action on repeated spatial eigenspaces. A smooth choice on a connected slice is constant in these blocks. Consequently the setting velocity is normal to the image with fixed nonzero length, and the spatial pullback metric is

```math
v^2 d\theta^2+u^2 d\Omega_2^2
```

for positive constants $u,v$. This reasoning applies even to immersions, allowing multiple coverings.

Here is an elementary rigidity argument. With the unit normal chosen along the setting velocity, let $`B_0`$ be the shape operator. The Gauss equation in the unit sphere gives

```math
\Lambda^2 B_0=\mathrm{diag}(-1,-1,u^{-2}-1)
```

in an orthonormal bivector frame listing the two mixed planes first. A three-by-three operator of rank $j$ has second exterior power of rank $j(j-1)/2$. Rank two is impossible for that exterior power. Hence $`B_0`$ is invertible and $`u^{-2}-1=(\det B_0)^2>0`$. Under the three-dimensional Hodge identification its second exterior power is $`\det(B_0)B_0^{-1}`$ by the cofactor formula. The shape therefore has constant principal curvatures $`\mu`$ along the sphere and $`-1/\mu`$ along the circle, with $`\mu^2=u^{-2}-1`$. The sign is constant by connectedness.

On the cover $`\theta\in\mathbb R`$ the model immersion

```math
\left(\sqrt{1-u^2}\ e^{im\theta},\ u n\right),\qquad m=v/\sqrt{1-u^2}
```

has precisely this metric and shape for a suitable normal sign. One checks this by differentiating in $`\chi`$ with $`u=\sin\chi`$. Align the two positions, tangent frames and normals at one point by an element of $O(5)$. Along every curve take an intrinsic parallel tangent frame. Its ambient derivative is the sum of the shape pairing times the normal and minus the metric pairing times the position vector. The derivative of the normal is minus the shape applied to the curve velocity. This linear system with common initial values proves coincidence on the cover. Periodicity forces $m$ to be a positive integer. An embedding gives $m=1$.

The common normal speed within each preparation now fixes its initial $`\dot\chi`$, including the sign. These are precisely the homogeneous Cauchy data of the experiment. A homogeneous solution exists locally by the reduced equations, and [local uniqueness](characteristics.md) identifies the developments up to the usual choice of spacetime coordinates. The separation result therefore applies. For two immersions with the same $m>1$ the proof also works locally upon using $`m\theta`$ as circle coordinate and $L/m$ as radius. [A double covering](cover.md) shows why the matching winding assumption matters. Unequal winding can hide the second derivative as well.
