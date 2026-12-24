# How far must the two light directions turn?

A nonconstant angular scale in the [orthogonal torus problem](tests.md) requires singular behavior of a **ratio**, even when all metric coefficients are smooth. Multiply the rotation rates of the two base light directions as the angular position changes. Divide by the angular slope of the scale. This ratio cannot even have finite mean square. In particular, allowing just one light direction to depend smoothly on the scale alone forces the translations, however freely the other direction turns.

The singularity in the ratio does not imply that curvature or the rotation rates themselves diverge. We give a quantitative test on each full angular torus. Existence of a solution with nonconstant angular scale remains open here.

## 1. The exact identity

Use the [orthogonal metric and notation](tests.md#1-the-angular-area-test), at a fixed base point. All derivatives and area elements below are for the **flat** angular coordinates. Take any fixed Euclidean frame in the base coordinate plane. Represent the two null lines by angles $`\theta,\psi`$ in this frame. Local choices suffice, since changing an angle by $`\pi`$ or swapping the two lines leaves the expressions unchanged. Put
```math
r=(\sigma+\gamma/p)^{-1/2},\quad c=\frac{\gamma}{\sigma p+\gamma},\quad
Z=r^{-1}+\sigma r,\quad f=\nabla Z,\quad H=Df,
```
```math
J=\frac c r\,\frac{|\nabla\theta|\,|\nabla\psi|}{\sin^2(\theta-\psi)}.
```
For **every** $`\epsilon>0`$,
```math
\boxed{\displaystyle
\int\frac{J^2}{|f|^2+\epsilon^2}\,dx\,dy
=\int\frac{|H|^2}{|f|^2+\epsilon^2}\,dx\,dy .}
```
Here $`|H|`$ is the Frobenius norm. In fact $J$ is frame independent. If $p$ is nonconstant, these integrals satisfy
```math
\liminf_{\epsilon\downarrow0}
\frac1{\log(1/\epsilon)}
\int\frac{J^2}{|f|^2+\epsilon^2}\,dx\,dy\ \ge\ 16\pi .
```

For the identity, the trace-free part of the angular Ricci equation reads
```math
H^\circ=\frac c{2r}G^\circ,\qquad G_{ij}=\mathrm{tr}(U_iU_j).
```
Indeed $`Z_r=-\gamma/p`$ and $`\partial_i\log p=2w_i`$, so $`H^\circ=-(\gamma/p)(\nabla_h^2r)^\circ`$. The [angular formula](tests.md#1-the-angular-area-test) gives the result. Also
```math
G_{ij}=-\frac{\theta_i\psi_j+\psi_i\theta_j}{\sin^2(\theta-\psi)} .
```
To check this, write $`k_\theta,k_\psi`$ for the coordinate unit vectors on the two lines. With a quarter-turn $R$ in that frame let $`\beta=b(k_\theta,Rk_\theta)`$. Then $`b(k_\psi,Rk_\psi)=-\beta`$ and $`b(k_\theta,k_\psi)=\beta\sin(\psi-\theta)`$. In this null basis the diagonal entries of $`U_i`$ vanish, while differentiation of the null norms gives $`b(k_\theta,U_i k_\theta)=-\beta\theta_i`$ and $`b(k_\psi,U_i k_\psi)=\beta\psi_i`$. This yields the formula.

Consequently
```math
J^2=(H_{11}-H_{22})^2+4H_{12}^2=|H|^2-2\det H .
```
The weighted determinant integrates to zero. Indeed for any smooth weight $W$ on the plane, $`W(f)\det H\,dx\wedge dy`$ is the pullback under $f$ of the exact form $`d[(\int_0^{u_1}W(t,u_2)\,dt)\,du_2]`$. Integrate on the torus and choose $`W(u)=1/(|u|^2+\epsilon^2)`$.

## 2. The logarithmic bound

The estimate for the right side holds for **every smooth nonconstant periodic scalar** $Z$. First assume its critical set is finite. Around one maximum and one minimum choose disjoint small closed coordinate disks with strictly smaller, respectively larger, values on their boundary. For each sufficiently small constant vector $u$, the tilted function $`Z-u\cdot(x,y)`$ still has an interior extremum of the corresponding kind in each disk, using the linear coordinates separately in those disks. Hence $f=u$ has at least two preimages with nonnegative determinant. The determinant is positive for regular values.

Thus for some fixed $`\delta>0`$, writing $`t_+=\max(t,0)`$,
```math
\int W(f)(\det H)_+\,dx\,dy\ \ge\ 2\int_{|u|<\delta}W(u)\,du .
```
For clarity, the images of points of zero determinant have measure zero. Cover by squares of side $s$ and keep those meeting the singular set. Each such square maps into an $O(s^2)$ neighborhood of a segment of length $O(s)$ by Taylor expansion at a rank-deficient point. The total area is $O(s)$. On the positive determinant set use a countable cover by open sets of injectivity, subtract the earlier sets in order, and apply ordinary change of variables to each piece. This counts every positive preimage, proving the inequality.

Now $`|H|^2\ge2|\det H|`$ and the signed weighted integral is zero. Therefore
```math
\int W(f)|H|^2\,dx\,dy
\ \ge\ 4\int W(f)(\det H)_+\,dx\,dy
\ \ge\ 8\pi\log(1+\delta^2/\epsilon^2).
```

If $f$ has infinitely many zeros, the lower limit is actually infinite. To see this let $`v_\epsilon=\tfrac12\log(|f|^2+\epsilon^2)`$. Then $`|\nabla v_\epsilon|^2\le W(f)|H|^2`$. If the zero set has positive area, the variance of $`v_\epsilon`$ grows at least as fast as a positive constant times $`\log^2(1/\epsilon)`$. Compare the zero set with an open set on which $`|f|`$ stays bounded below. The torus Poincaré inequality, immediate by Fourier expansion, proves the assertion.

Otherwise center disjoint small disks at any finite number of zeros. For each disk choose an outer radius $R$ such that $f$ is nonzero at almost every point of that circle, possible by polar integration. On the inner circle of radius $`\epsilon`$, $`|f|\le C\epsilon`$ by smoothness. On almost every ray, Cauchy–Schwarz gives
```math
\int_\epsilon^R |\partial_s v_\epsilon|^2 s\,ds
\ \ge\ \frac{(v_\epsilon(R)-v_\epsilon(\epsilon))^2}{\log(R/\epsilon)}.
```
After division by $`\log(1/\epsilon)`$ the right side tends to one. Integrating over direction and using Fatou's inequality gives a lower limit of at least $`2\pi`$ per disk. Their number was arbitrary.

## 3. Interpretation

Since $`Z_w=-c^2/r`$, nonconstant $p$ gives nonconstant $Z$. Compactness bounds $`|f|/|\nabla p|`$ away from zero and infinity wherever defined, and similarly the coefficient relating $J$ to $`|\nabla\theta||\nabla\psi|`$. If
```math
|\nabla\theta||\nabla\psi|\le B(x,y)|\nabla p|
```
almost everywhere for **any** square-integrable $B$, the boxed integral stays bounded, a contradiction. This includes the case in which either one of the projective lines is a smooth function of $p$ alone. This test permits either line to wind and requires no bound on the size of the perturbation. As in [the periodic argument](rigid_base.md#3-the-local-alternative), if angular variation of $p$ is excluded on every torus, the whole metric has the translations.

The numerical coefficient $`16\pi`$ is sharp for the scalar estimate in section 2. On a square torus of period $`2\pi`$ take $`Z=\cos x+\cos y`$ plus a constant. Its four critical points have Hessian with both singular values one. Changing variables by $u=f$ near each gives $`|H|^2/|\det H|=2+O(|u|)`$ and a contribution $`4\pi\log(1/\epsilon)+O(1)`$ to the integral, with bounded contribution elsewhere. This example concerns scalar profiles only. We do not assert that the Einstein equations admit this profile.

Run `python3 -I -B metric/check_turn.py` for [the identities and a scalar example](check_turn.py) and [saved output](turn_results.txt). The lower bound and the impossibility proof are analytical.
