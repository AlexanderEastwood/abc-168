# Six curvature readings at one event

Can one observer recover the twist between two waves? In the [calibrated Hopf collision](collision.md), **yes**. Place the observer a little to one side, just inside both fronts. Record the spatial Ricci tensor and the flux normal to the plane of the two centers and observer. Combine that flux with the spatial trace. This gives six numbers that determine the entire relative orthogonal matrix, including its sign.

* Six is **optimal for fixed linear measurements in the limiting experiment**. The lower bound uses both components of $O(3)$. It applies to any five linear functionals on three-by-three matrices, even with arbitrary nonlinear decoding.
* For small finite parameters, six still suffice. Five bounded linear readouts cannot keep a uniform inverse sensitivity in this limit. The limit alone does not rule out a poorly conditioned five-number scheme at a fixed finite scale.
* At the chosen positions, omitting **any one** of the three Ricci components with a single normal index can leave an exact ambiguity, even at finite scales and even with all other components available.

These statements concern classical waves in a specified Einstein model. The six numbers are real measurements with calibrated axes and ideal resolution. They are neither six bits nor six arbitrary components. No source of gravity or quantum measurement law is derived here.

[Six carefully chosen observer velocities](observers.md) also work with one scalar contraction each. For adaptive access to a stored tensor, [four queries are sufficient and necessary](adaptive.md).

## 1. Choosing the observation event

Use the [preparation and convergence proof](collision.md#2-a-controlled-limit-through-the-collision) with ball radius $R$, half-separation $d>R$ and scaled time $s$ fixed just above $d-R$. Let $`r_i,e_i`$ be the distance and unit vector **from** center $i$ to the observer in the limiting Euclidean chart, $i=R,L$ denoting right and left. Take noncollinear directions, with $z$ the unit normal to their plane. Use the corresponding initial spatial frames on the round slice, adapted to reflection in the great two-sphere through the centers and the observer. Parallel transport the frames along the normal observers. Coordinates $0$ and $z$ refer to proper time and this spatial normal.

For an isolated reference wave with outward radial convention let its transverse part be $f(s,r)e$. Put

```math
a=f_r,\quad b=f/r,\quad h=f_s,\quad
D=bI+(a-b)ee^\top,\quad
c=(a^2-b^2)/h^2,\quad l=b^2/h^2 .
```

We can arrange

```math
a_i<0\lt b_i,\quad h_i>0,\qquad c_R>c_L>1,\qquad l_R>l_L>0 .
```

Here is the construction for **every** profile of [section 1](collision.md#1-initial-data-and-what-is-hidden). Write $`H(q)=\sin\psi(q)/q`$. For $r$ just below $s+R$, the spherical mean, integrated in polar angle about $e$, gives

```math
I_0=\int_{r-s}^{R}qH(q)\,dq,\qquad
J=\int_{r-s}^R(r^2+q^2-s^2)qH(q)\,dq,\qquad f=\frac{WJ}{4r^2}.
```

Indeed the radial projection of the sampled displacement is $(r^2+q^2-s^2)/(2r)$ and the angular measure is $`q\,dq/(2rs)`$. With $W>0$ as in the preparation, in units of $W/(4r^2)$ the three derivatives are

```math
a=2r I_0-2r(r-s)^2H(r-s)-2J/r,\quad
b=J/r,\quad h=2r(r-s)^2H(r-s)-2sI_0 .
```

Near the edge $H$ is positive decreasing, so $`I_0/H(r-s)\to0`$ and $`J/(r I_0)\to 2R`$. In these same units $`a+h\sim-2R I_0`$, $`a-h\sim-4rR^2 H(r-s)`$ and $`b\sim2R I_0`$. Thus $(a+h)(a-h)>b^2$ near the front, $`c\to1`$ strictly from above and $`l\to0`$ from above. First choose $`r_R`$ there and then $`r_L`$ even nearer the front. Both can be greater than $d$, satisfying the strict triangle inequalities with base $2d$. For sufficiently early overlap no third ball influences the sample. Fix this event before taking either small parameter to its limit. This choice proves existence and may give very weak signals.

## 2. The six numbers

In the transported frame use $`A^2\mathrm{Ric}/(\kappa\sigma)`$. By the rescaled Einstein equation the limiting reading is the Gram matrix of the four derivatives of the limiting field. Remove the known isolated contributions, including the common axial component, and reverse the cross term's overall minus sign from the reflected left profile. The remaining expression is

```math
E_R^\top C E_L+E_L^\top C^\top E_R,\qquad
E_i=[h_i e_i\mid D_i],\qquad C=O_R^\top O_L .
```

Thus, writing $`p=(h_R/a_R)e_R`$, $`q=(h_L/a_L)e_L`$ and $`Y=D_R C D_L`$, the spatial matrix and $0z$ entry are

```math
S=Y+Y^\top,\qquad j=p^\top Yz+z^\top Yq .
```

Choose a known constant

```math
0<\epsilon<\frac{b_R b_L}{|a_R a_L|\,|p-q|}
```

and keep the six independent entries of the symmetric matrix $`S-2\epsilon j I`$. Only the trace mixes with the flux. Equivalent readings result by applying that same linear operation to the original normalized data and then removing the fixed offset.

### Why this is injective

A nonzero difference of orthogonal matrices has ordered singular values of one of the forms

```math
(s,s,0),\quad (s,t,t),\qquad s>0,\quad 0\le t\le s.
```

Multiply by an orthogonal factor to reduce to identity minus a rotation or a reflection composed with a rotation in its orthogonal plane. Conversely every such matrix is a scaled difference, by choice of rotation angle and left and right singular bases. The second type joins opposite determinant components. These sets of directions are closed on the unit sphere.

Consider a matrix $X$ in the kernel of our six measurements. With $`Y=D_R X D_L`$ we must have

```math
Y=[x]_\times+\epsilon j I,\qquad
j=(p-q)^\top[x]_\times z ,
```

where $`[x]_\times u=x\times u`$. A nonzero kernel element has $`x\ne0`$. The second largest singular value of $Y$ is at least $`|x|`$ and its smallest is $`|\epsilon j|`$. Thus the second singular value of $X$ is at least $`|x|/|a_Ra_L|`$ while its smallest is at most $`\epsilon|p-q|\,|x|/(b_Rb_L)`$. The second type of difference is excluded.

The first type requires $j=0$. Let $`P=x^\perp`$ and let $U$ be a matrix with orthonormal columns spanning $P$. Write $`G_i=U^\top(b_iD_i^{-1})^2U`$. The two nonzero singular values of $X$ are equal exactly when $`G_R,G_L`$ are proportional. Indeed $`[x]_\times`$ on $P$ is a quarter turn $`J_2`$ times $`|x|`$, and the squares up to a common positive factor are the eigenvalues of

```math
G_L^{1/2}J_2^\top G_R J_2 G_L^{1/2}
=G_L^{1/2}\mathrm{adj}(G_R)G_L^{1/2}.
```

Each $`G_i`$ has largest eigenvalue one and equals $`I-\delta_i(U^\top e_i)(U^\top e_i)^\top`$ for $`\delta_i=1-b_i^2/a_i^2>0`$. Proportionality therefore means equality, so $x$ must be parallel to $`\sqrt{\delta_R} e_R\pm\sqrt{\delta_L} e_L`$. Both lines are in the observation plane. For $j=0$ such a line must also be parallel to $p-q$. Since the two radial vectors are independent, this requires $`\delta_R a_R^2/h_R^2=\delta_L a_L^2/h_L^2`$, contrary to $`c_R>c_L`$.

This also proves a general fact. Six linear functionals suffice to distinguish all real three-by-three orthogonal matrices. Any numerical coefficients satisfying the inequalities in this argument give an example.

### What survives at finite size

The minimum gain on the compact set of unit difference directions is positive. Call it $m$ in Frobenius norms. For the normalized Ricci entries the [controlled limit](collision.md#2-a-controlled-limit-through-the-collision) gives an error tending to zero in value and first derivative with respect to $C$. Its Lipschitz constant on the group tends to zero, using the arc to chord bound within a component and the positive distance between components as in [the two-position proof](collision.md#5-a-second-position-reveals-the-full-relative-orientation). For sufficiently small $`\ell,A^{-1}`$ the exact normalized six-number measurement therefore separates any two matrices by at least $m/2$ times their distance. A fit to the exact model within the actual error tolerance $`\eta`$ has matrix error at most $`4\eta/m`$. No uniform lower bound on $m$ near first contact is asserted. Raw curvature also falls as $A^{-2}$.

## 3. Why five linear readings cannot suffice

Suppose five linear measurements distinguished every element of $O(3)$. Their kernel contains a four-dimensional linear space, parametrized by matrices $B(x)$ for $`x\in\mathbb R^4`$ with $`B(x)\ne0`$ for $`x\ne0`$. Even just separating the two determinant components requires that the **smallest singular value be simple** everywhere on the unit $S^3$, by the second difference type above.

The smallest right singular line varies continuously. Lift it to a unit vector $`v(x)\in S^2`$ by simple connectivity of $S^3$. On the perpendicular plane the matrix has rank two. Use its polar isometry there and extend this to the unique orientation-preserving orthogonal map $T(x)$ in three dimensions. This is continuous even where the smallest singular value vanishes, since the plane restriction stays injective. At $-x$ the plane is the same and the isometry changes sign there. Consequently

```math
T(-x)=T(x)\,\mathrm{Rot}_\pi(v(x)).
```

Lift $T$ to a unit quaternion $u(x)$, again by simple connectivity. The half turn is represented by the purely imaginary unit quaternion $v(x)$. Hence $`u(-x)=\pm u(x)v(x)`$ with a constant sign by connectedness. Applying this twice gives $v(x)v(-x)=1$, or $v(-x)=-v(x)$. Such a continuous odd map $`S^3\to S^2`$ contradicts the [Borsuk–Ulam theorem](https://doi.org/10.4064/fm-20-1-177-190).

In particular five cannot even tell the two signs apart for all inputs in the linear limit. For a sequence of bounded five-channel linear measurements of the normalized Ricci data, take a converging subsequence of coefficients. The limiting measurement fails on a fixed pair of opposite signs. Its finite-scale readings on that pair must approach one another. This conclusion allows recalibration along the sequence.

Linearity and the presence of reflections matter. For comparison, [Zhou et al., Case 4](https://arxiv.org/pdf/1812.07035#page=5) use a nonlinear stereographic construction to encode rotations in five dimensions.

## 4. A missing component can make even nine readings ambiguous

The normal reflection in the observation plane acts by $`P=\mathrm{diag}(1,1,-1)`$ on transverse coordinates. It sends $C$ to $PCP$ by spatial reflection and a compensating target reflection. This is exact on the round slice because the center reflections commute with the great-sphere reflection and the radial profiles are equivariant. Take the right orientation to be identity using the common target symmetry. Both observers and their transported frames are related by the reflection, so only the three components with one $z$ index change sign. Work with an isolated pair, or use locality to exclude the rest of the chain.

Use independently chosen planar unit vectors $v,w$ and

```math
C=\begin{pmatrix}
(J_2 v)(J_2 w)^\top & v\\
w^\top & 0
\end{pmatrix}.
```

This is orthogonal and differs from $PCP$. The three reflection-odd entries, divided by $`b_R b_L`$ and with the same sign convention as above, tend to $`B_Rv+B_Lw`$, where

```math
B_i=\frac1{b_i}\begin{pmatrix}h_i e_i^\top\\ D_i|_{\rm plane}\end{pmatrix}.
```

Keep any two of these entries. Their joint zero persists at finite parameters. To prove this form $`H=B_R B_R^\top-B_L B_L^\top`$. Its spatial block is the difference of positive multiples of the two independent radial projectors, hence indefinite. Eliminating that block leaves the scalar $`1/c_L-1/c_R>0`$ by substitution in the radial basis. Thus $H$ has two positive and one negative eigenvalues. Its time entry is $`1/l_R-1/l_L<0`$. Any restriction to time and one spatial axis is therefore also indefinite.

Write $M$ for the retained two rows of $`[B_R\ B_L]`$ and $`G=\mathrm{diag}(1,1,-1,-1)`$. The matrix $`MGM^\top`$ is precisely that indefinite two-dimensional restriction. The plane spanned by the columns of $`GM^\top`$ has signature $(1,1)$ under $G$, so its orthogonal complement $`\ker M`$ also has signature $(1,1)$. Either null line in that kernel gives $`|v|=|w|\ne0`$. Normalize to unit lengths. The zero is transverse on the product of circles. Within the kernel, equal lengths cut out two distinct lines, and fixing the common length removes the radial direction. The implicit function theorem, or stability of a transverse zero under small $C^1$ perturbations, gives an exact zero of the two retained entries for small finite parameters.

All reflection-even entries agree automatically. Thus the other nine entries can agree for different relative orientations. The ambiguous pair may depend on which component was omitted and on the finite parameters. In particular the six purely spatial entries at this event fail, though adding just the normal flux and combining it with the trace suffices. This is a statement in the specified adapted frame.

## 5. Reproduction

Run `python3 -I -B metric/check_event.py`. The [script](check_event.py) checks an exact rational calibration, singular-value and reflection identities, and a smooth spherical-mean example. See the [recorded output](event_results.txt). The topological lower bound and the nonlinear persistence arguments are proofs above, outside the scope of this numerical check.
