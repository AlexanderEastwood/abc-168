# Which hidden surfaces can an expansion test distinguish?

The [rank-two ambiguity](torus.md#1-what-the-data-leave-open-locally) is tied to minimal surfaces in the Hopf four-sphere. The [torus readout](tilt.md) has a local extension. **For an analytic minimal immersion, a single suitable change of expansion distinguishes its associated angles up to a common target isometry of the marked maps.** The signal is proportional to the difference of the squared radii of the surface's curvature ellipse. If the ellipse is a circle everywhere, the associated maps are already locally congruent.

This is an active test with a known reference surface, new initial data and a marked point. For angle recovery use a noncircular point and nonzero shear $m$ there. We take $`\sigma>0,\ \gamma>0,\ \kappa>0`$ and zero cosmological constant. We prove local existence of the required constrained data. The test assumes the supplied classical Einstein and Hopf action. It does not prescribe a physical procedure for changing an existing universe.

## 1. The family

Let $q$ be the induced metric on a connected, simply connected analytic surface patch immersed minimally in $S^4$. Use an oriented orthonormal tangent basis and let $`U=\beta_{11}, V=\beta_{12}`$ be normal vectors of the immersion. The remaining component is $`\beta_{22}=-U`$. The second fundamental form evaluated twice on a unit vector of angle $t$ traces the ellipse $`U\cos 2t+V\sin 2t`$. Its squared semiaxis lengths are the two eigenvalues of

```math
G=\begin{pmatrix}U\cdot U&U\cdot V\\ U\cdot V& V\cdot V\end{pmatrix}.
```

In the [associated family](torus.md#what-the-dynamical-equations-add) the surface differential rotates by a constant $`\alpha`$ in its image plane, keeping the pulled-back tangent bundle connection fixed. The new second form is $`\beta(\cdot,R_\alpha\cdot)`$ in those common frames. Thus

```math
(U_\alpha,V_\alpha)=(U,V)R_\alpha,\qquad
G_\alpha=R_\alpha^\top G R_\alpha,\qquad
\mathrm{tr}G_\alpha=1-K_q
```

by the Gauss equation, where $`K_q`$ is the intrinsic Gaussian curvature. These facts concern the surfaces, without requiring any prior spacetime evolution. The angle here rotates the **differential in the common connection**. It equals twice the angle of the earlier Clifford torus example.

If $G$ is scalar everywhere and nonzero somewhere, locally where it is nonzero we have $`V=\pm J^\perp U`$ with a constant sign and the normal quarter turn $`J^\perp`$. The normal bundle rotation of angle $`\pm\alpha`$ is parallel and carries the old second form to the new one. Matching the positions, tangent frames and these rotated normal frames gives identical frame derivative equations. Hence the surfaces differ by a single ambient rotation there and by analytic continuation on the patch. A totally geodesic surface satisfies the same conclusion directly. This is the superminimal exception in the [classical associated family](https://arxiv.org/pdf/1202.6503#page=7).

## 2. Local constrained data

For each immersion use zero setting velocity and the same initial spatial geometry $h=a^2q+dz^2$, independent of $z$, with $a$ a positive constant and $r=a^{-2}$. Extend the setting constantly in $z$. The momentum is zero and $`\rho=\sigma r+\gamma r^2/2`$. All initial spatial gauge connections agree in corresponding frames. Work in Gaussian time $t$. Prescribe expansion $`\tfrac12 h^{-1}\dot h`$ in blocks $B$ on the surface and a constant $c$ in the $z$ direction. In an analytic orthonormal spatial frame of the surface the gravitational constraints become

```math
rK_q+\det B+c\mathrm{tr} B=\kappa\rho,\qquad
\mathrm{div} B-d\mathrm{tr} B=0 .
```

Indeed the spatial scalar curvature is $`2rK_q`$, and the third momentum equation vanishes by the product form.

At the chosen point take any symmetric $B$ with $`B_{22}+c\ne0`$ satisfying the first equation. One can prescribe a nonzero anisotropic part. For example choose $`B_{12}=0`$ and choose $`B_{22}`$ sufficiently large. Solve for

```math
B_{11}=\frac{\kappa\rho-rK_q+B_{12}^2-c B_{22}}{B_{22}+c}.
```

These data extend analytically near the point. Take analytic surface coordinates and choose the second unit vector tangent to the curves of constant first coordinate. The principal derivative terms in the two momentum equations are $`-e_1 B_{22}+e_2 B_{12}`$ and $`e_1 B_{12}-e_2 B_{11}`$ in this spatial frame. Frame derivatives enter only at lower order. With $`B_{11}`$ eliminated the system is solved for the two derivatives across a curve of constant first coordinate, with analytic right sides using only tangential derivatives. The [Cauchy–Kowalevski theorem](https://doi.org/10.1515/crll.1875.80.1) gives the extension from analytic initial functions on that curve. Zero setting velocity gives strict local evolution as in the [torus test](tilt.md#1-a-constraint-preserving-change).

## 3. The response

Write $P=(h^{ij})$ for the contravariant surface block and
$`W=(\sigma+\gamma\mathrm{tr}(Pq))P-\gamma PqP`$.
Use $q$-orthonormal axes at the marked point, so $P=rI$ initially. Define the known vector and coefficient

```math
m=(\dot P^{11}-\dot P^{22},2\dot P^{12})^\top,\qquad
b=\sigma/(\sigma+2\gamma r).
```

Here $`\dot P=-2rB`$ in these axes. Require $`m\ne0`$. Initially the map acceleration is zero by minimality and the constant spatial scaling. Differentiating the [setting flux](tilt.md#2-where-the-angle-enters) once, its normal source is the contraction of $`\dot W`$ with $`\beta_\alpha`$. The quartic part drops out because in orthonormal axes it has the form $`\gamma\det(P)I`$. The normal acceleration coefficient is $`\sigma+2\gamma r`$, so the normal part of the third time derivative of the map is

```math
J^\perp_\alpha=b (U_\alpha,V_\alpha)m .
```

For clarity, the tangential part equals the differential applied to a known vector $Y$ on the abstract surface. In coordinates put $`D=\sqrt{\det h}`$ and $`M^{ij}=\partial_t(D W^{ij})`$ at zero. Then

```math
Y^j=\frac{\partial_i M^{ij}+\Gamma(q)^j_{ik}M^{ik}}
              {D(\sigma+\gamma r)}.
```

This follows by projecting the differentiated divergence onto the tangent plane. The acceleration coefficient on this plane is $`\sigma+\gamma r`$. The initial and first-order mixed spatial fluxes in $z$ vanish. All velocity terms in the spatial flux are quadratic, and derivatives of the time coefficient multiply vanishing velocity or acceleration.

Let $`Q_0`$ denote $q$ extended by zero on the time and $z$ axes. Subtract the [known Ricci source](tilt.md#3-two-numbers-from-gravity) with trial tensor $`Q_0+t^3\mathcal L_Y q/6`$ from the measured Ricci tensor. Here $`\mathcal L_Y`$ means the Lie derivative on the surface. Let $Z$ denote this residual. Then

```math
\boxed{
\begin{pmatrix} Z^{(3)}_{11}\\ Z^{(3)}_{12}\end{pmatrix}
=-2\kappa\sigma b\,G_\alpha m .
}
```

Indeed the spatial third derivative of the actual pullback is $`\mathcal L_Y q-2\langle\beta_\alpha,J^\perp_\alpha\rangle`$ by differentiating the two tangents. The second term is trace free. The time-time component starts at order four. Time-space components can start at order two but affect the spatial source only quadratically in Gaussian coordinates. As in the torus calculation the linearized Ricci source on a surface trace-free difference is multiplication by $`\kappa\sigma`$. Thus the formulas use two third derivatives of specified gravitational quantities and known initial data.

## 4. Separation and its cost

The trace is known. A trace-free symmetric two-by-two matrix acts on every unit vector with the same norm, so its value on a single nonzero $m$ determines it. More quantitatively, for eigenvalues $`\lambda_1\le\lambda_2`$ of $G$,

```math
|(G_\alpha-G_{\alpha'})m|
=|m|(\lambda_2-\lambda_1)|\sin(\alpha-\alpha')| .
```

This follows by diagonalization and double-angle identities. At a noncircular point the two readings determine $`\alpha`$ modulo $`\pi`$, exactly the common-frame ambiguity from changing the differential's sign. Those two representatives are congruent by the moving-frame argument in [the rank-two classification](torus.md). The estimate loses sensitivity as either the shear or the eigenvalue gap tends to zero. No global preparation theorem for general compact surfaces is asserted.

Run `python3 -I -B metric/check_surface_probe.py` for the [exact algebra checks](check_surface_probe.py) and [recorded results](surface_probe_results.txt). The local existence argument uses the analytic constraint equations above.
