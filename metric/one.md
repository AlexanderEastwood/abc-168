# One symmetric torus forces symmetry throughout

For a [smooth orthogonal solution](near.md#1-precise-statement) on a connected base times a full flat angular torus, suppose the metric coefficients are independent of the angles **at a single base point**. Then they are independent of the angles everywhere. No derivatives at the chosen torus need be prescribed. There is no smallness or analyticity assumption.

This concerns all coefficients in the product chart, including the Lorentz block. The intrinsic metric of the torus alone is less information. The setting, equal angular scales, absence of cross terms, periodicity, positive couplings and Einstein equations remain hypotheses. In particular the [two-pulse experiment](both.md) can split the angular scales and the [twisting geometry](nut.md) has cross terms.

The [finite-order continuation result](near.md#5-a-finite-order-continuation-test-without-a-size-restriction) reduces the question to Taylor coefficients. We prove that all angular fluctuations vanish to every order at the given torus. The continuation argument is essential for excluding smooth fluctuations flat there.

## 1. Two components in null coordinates

Use the [angular averages](near.md#2-eliminate-all-terms-linear-in-angular-fluctuations) $a,b$ of the radius $A$ and base block $B$. Choose local null coordinates $u,v$ for $b$ centered at the specified point, with
```math
b=-2d\,du\,dv,\qquad
B=\begin{pmatrix} U&-d+T\\-d+T&W\end{pmatrix},\qquad A=a+\xi .
```
Here $d>0$, $d(0)=1$ and its first derivatives vanish at zero by separate changes of $u,v$. Each of $`U,W,T,\xi`$ has angular mean zero and vanishes at the center. A subscript $[h]$ denotes the homogeneous Taylor polynomial of base degree $h$, with smooth coefficients on the torus. Write $`O_h`$ for vanishing through degree $h-1$. Angular derivatives preserve this order. All series arguments below concern individual finite jets.

Let $j,k$ be the first nonzero orders of $U,W$ respectively, allowing infinity. Interchange $u,v$ so $`j\le k`$. Write $N=j+k$. We first show
```math
\xi,T=O_N,\qquad U_v,W_u=O_{N-1}.
```

Indeed the two purely angular constraints are the flux equation and the trace-free part of the [angular equation](tests.md#1-the-angular-area-test). With $`D=\log\sqrt{-\det B}`$ and $h=A^2(dx^2+dy^2)$ they state that $`D+\log(\sigma+\gamma/A^2)`$ has no angular variation and
```math
\mathrm{tf}\left(\nabla_h^2D+
\tfrac14\mathrm{tr}(B^{-1}\partial_i B\, B^{-1}\partial_j B)\right)=0.
```
At each successive order below $N$ the trace product contributes zero. With $T=0$ it vanishes identically if either $U$ or $W$ is dropped, by nilpotence of the single off-diagonal operator. Hence its remaining terms contain both components, including their possible angular derivatives. At the order being solved for, $T$ cannot enter the quadratic product. Also $`-\det B=(d-T)^2-UW`$. The trace-free flat Hessian thus annihilates the new coefficient of $T$. A periodic function with this property is constant, as seen on Fourier modes. Zero mean then kills that coefficient. Flux fixes the coefficient of $`\xi`$ since $`\gamma>0`$. This gives the first pair of estimates by induction.

The exact [mixed Ricci formula](near.md#2-eliminate-all-terms-linear-in-angular-fluctuations) with $`W=T=\xi=0`$ has only the component $`-\partial_i U_v/(2d)`$ in the $ui$ slot, and zero in the $vi$ slot. The exchanged formula holds with $`U=T=\xi=0`$. All cross products cost at most one base derivative. Removing the angular mean now gives the second pair. In particular, for finite orders,
```math
U_{[j]}=u^j f(x,y),\qquad W_{[k]}=v^k g(x,y),
```
with $f,g$ nonzero mean-zero functions. At degree $N$, when finite, the angular constraints above imply that $`\xi_{[N]}`$ is a multiple of $u^jv^k$ with angular coefficient. In fact this is the only monomial supplied by $UW$ and the trace product. Moreover,
```math
\xi_{[N]}=0\quad\Longrightarrow\quad
|\nabla f|\,|\nabla g|=0\quad\text{pointwise}.
```
In that case flux removes all angular variation of $D$ at degree $N$, and the trace-free symmetric product of the two angular gradients vanishes. Its squared norm with the symmetric product averaged over both orders is $`|\nabla f|^2|\nabla g|^2/2`$.

## 2. A component flat at the center

If $`j=\infty`$ we are done. If $`j\lt k=\infty`$, work to all finite orders with $`W=T=\xi=U_v=0`$. Make a base change from $v$ to a primitive of $d$ in $v$, retaining $u$. The base block now has the form $`-2du\,dv+Hdu^2`$ with $H$ equal to a base function plus the same $U(u,x,y)$. The [explicit Ricci equations](rigid_base.md#3-the-local-alternative) give $`a_{vv}=0`$, and subtraction of the angular mean gives $`U a_v^2=0`$. At an angle where the series of $U$ is nonzero, formal power series have no zero divisors, so $`a_v=0`$. The angular trace then makes the series of $a$ constant, since $`\Lambda a^2+\kappa\sigma+\kappa\gamma/(2a^2)=0`$ has isolated roots. The $uv$ equation and the fluctuating $uu$ equation now give $`\Delta U=0`$. Periodicity and zero mean contradict finite $j$.

## 3. Two finite orders require a critical radius

Assume both are finite. The exact [base equation](tests.md#2-the-two-base-light-directions) reads
```math
0=(K_B-L_B)B-\frac2A\nabla_B^2 A
   -\frac1{A^2}\sum_i B(\partial_i P_i+(\mathrm{tr}P_i)P_i),
\quad
P_i=\tfrac12 B^{-1}\partial_iB,\quad
L_B=\Lambda-\frac{\kappa\gamma}{2A^4}.
```
Write $`V=\nabla_b a`$. Subtract the angular average of the $uu$ equation and take the pure $u^{j-1}$ coefficient. The result is $j V^u(0) f/a(0)=0$. Indeed the first and last terms start at order $j$ in this slot. In the Christoffel variation the only surviving term at degree $j-1$ is from $`\partial_u U`$, since $`U_v=O_{N-1}`$. The term $`\xi_{uu}`$ could enter this degree only if $k=1$, and the degree-$`N`$ monomial then contains $v$. In the $vv$ equation the pure $v^{k-1}$ coefficient likewise gives $k V^v(0) g/a(0)=0$. Even when $`j\lt k`$, no pure $U$ term affects this slot, as one checks with $`W=T=\xi=0`$.

Thus $V(0)=0$. At the center the averaged base equation gives
```math
\nabla_b^2 a(0)=\phi b(0),\qquad
K_B(0)-L_B(0)=2\phi/a(0)
```
where the second equality is pointwise in the angles. Indeed the angular derivatives of $B$ vanish there and the mixed derivative $`\xi_{uv}`$ must be angle-independent for the second equality. To see the latter first use the angular Einstein equation. At the center its only potentially varying term is the multiple of $`\xi_{uv}`$ in $`\Box_B A^2`$. Therefore $`\xi_{uv}(0)=0`$ by zero mean. This also proves $`\xi_{[2]}=0`$ when $j=k=1$.

For use below, the $vv$ equation gives $`\nabla^2_b a(\partial_v,\partial_v)=O_k`$, and its counterpart is $`O_j`$ in the $uu$ slot. Indeed the first and last displayed terms in the $vv$ slot are $`O_k`$ and the Christoffel difference from $b$ in this slot is $`O_{k-1}`$, multiplying $`dA=O_1`$ in base directions. Average to remove the linear Hessian of $`\xi`$.

## 4. Low orders and the angular trace

Suppose first $`k\ge2`$. The fluctuating part of the angular trace has the following expansion. We display the equation with normalization $`-\tfrac12\Box_B A^2`$ for its base derivative term, using the [area formula](tests.md#1-the-angular-area-test).
```math
0=\frac{2a}{d}\xi_{uv}+
\frac{U a_v^2+W a_u^2}{d^2}
+O_N+O_{N+j-2}.
```
Indeed the purely angular terms fluctuate by $`O_N`$ by section 1. The linear correction from $U$ to $`-\tfrac12\Box_b a^2`$ is
```math
\frac{U}{d^2}\left(a_v^2+a(\nabla_b^2 a)_{vv}\right)
+\frac{U_v}{d^2}a a_v ,
```
by the divergence formula, and similarly for $W$. More explicitly, writing $`\rho=\sqrt{-\det B}`$, $p=A^2$, the exact negative half wave operator on $p$ is
```math
\frac1{2\rho}\left[
\partial_u\frac{Wp_u+(d-T)p_v}{\rho}+\partial_v\frac{Up_v+(d-T)p_u}{\rho}
\right].
```
The Hessian and $`U_v`$ terms are $`O_N`$ by sections 1 and 3. Products involving both components with at most one derivative of them multiply either $`O_1`$ first derivatives of $a$ or bounded second derivatives. Terms involving $T$ have the same bounds. Terms with derivatives of $`\xi`$ coupled to the components cost at most two derivatives, giving the last error.

If $k=2$ or $3$, the term of degree $`N-2\lt j+2`$ forces $`\xi_{[N]}=0`$ because it is mixed. Hence in all cases $`k\ge2`$ we have $`\xi=O_{j+3}`$ or better.

There is one extra step for $j=k=1$. We know $`\xi_{[2]}=0`$, hence $`|\nabla f|\,|\nabla g|=0`$. We show the pure $u^3$ coefficient of $`\xi`$ must also vanish. Write $w(x,y)$ for the pure $u^2$ coefficient of $W$. Then
```math
\partial_i w=-f\,\partial_i g/4 .
```
For detail, flux gives $`(T_{[2]})_i=-uv\,\partial_i(fg)/2`$ for an angular derivative. The mixed equation in the $vi$ slot at pure degree $u$ gives
```math
0=-\partial_i w-\tfrac12 f\,\partial_i g
    +\tfrac14\partial_i(fg)-\tfrac14g\,\partial_i f .
```
The first three terms come from $`\partial_C(P_i)^C{}_v`$ and the last from $`-\Gamma^u_{vv}(P_i)^v{}_u`$, using $`\Gamma^u_{vv}(0)=-g/2`$. The trace and radius terms have no linear part since $`\xi_{[2]}=0`$. At pure $u^3$ the angular trace product therefore vanishes, since its only possible term pairs $`\nabla f`$ with $`\nabla w`$. The angular constraints force the pure coefficient of $`\xi`$ to vanish. The same holds at pure $v^3$. This is sufficient below.

## 5. A Fourier mode that cannot persist

In the $uu$ base equation now take the pure $u^j$ coefficient after subtracting the angular mean. It gives
```math
\frac{(j+2)\phi}{a(0)} f-\frac{\Delta f}{2a(0)^2}=0 .
```
The first term includes $`2\phi f/a(0)`$ from curvature and $`j\phi f/a(0)`$ from the Christoffel variation since $`V^u=\phi u+O_2`$ and $`V^v=\phi v+O_2`$. The angular operator contributes its linear Laplacian. All nonlinear Christoffel differences of order at least $j$ multiply a base derivative of order at least one. The only other possible pure contribution, $`\partial_{uu}\xi`$ at $u^j$, has just been excluded.

Thus $`\phi\ne0`$ and $f$ is a nonconstant Laplacian eigenfunction on the flat torus. It is a finite Fourier sum. Its gradient is nonzero on a dense open set, so the gradient product test rules out $k=1,2,3$, since it would make $g$ constant.

For $`k\ge4`$ take the pure $u^{j+2}$ coefficient in the angular expansion. The two errors are higher order. Even when $k=4$, $`\xi_{[N]}`$ is proportional to $u^jv^4$, so $`\xi_{uv}`$ has no such pure coefficient. The $W$ term has no such pure coefficient either, since even when $k=j$ its leading monomial contains $v^k$ and $`a_u=-\phi v+O_2`$. As $`a_v=-\phi u+O_2`$, this leaves $`\phi^2 f=0`$, the final contradiction. All jets must therefore be symmetric, and [smooth continuation](near.md#5-a-finite-order-continuation-test-without-a-size-restriction) proves the claim.

A [counterexample with periodic cross terms](boost.md) has a torus on which even arbitrarily many prescribed orders of derivatives agree with a locally product solution. Its orthogonal chart fails to close around the torus.

## 6. A gap in a uniformly regular class

There is a consequence for finite-accuracy checks **if uniform bounds are given in advance**. Fix the coordinates, setting and constants on a connected product patch, and a compact set of base points inside the patch. Consider exact solutions as above with uniform bounds on the components of the metric and its inverse and on all their derivatives on each compact subpatch. There is some positive threshold, depending on these bounds, such that if the largest angular oscillation of any metric component on any single torus in that set is below the threshold, then the entire solution has the translations. Here the oscillation is maximum minus minimum on that torus. The threshold is existential and coordinate dependent.

Otherwise take a sequence without the translations and base points in the compact set with oscillations tending to zero. Pass to a subsequence with convergent points and locally smooth metric limit, by uniform bounds and diagonal compactness on a countable exhaustion. The inverse bounds prevent degeneracy, so the limit satisfies the same equations. The limiting torus is symmetric. The theorem makes the limiting metric warped throughout. On a small base disk the sequence is now sufficiently close to that fixed warped metric for [local rigidity](near.md) to make each sufficiently late member symmetric there. Applying the theorem to any torus inside this disk contradicts the choice of each member.

This is a uniform assertion over the whole bounded class. If coefficients have known uniform angular derivative bounds, sample oscillations on a mesh plus twice the product of the derivative bound and the mesh covering radius control the full oscillations. A uniform bound on each value error adds twice that bound. Actual use would also require a quantitative estimate of the threshold.

Run `python3 -I -B metric/check_one.py` for [independent Ricci checks](check_one.py) and [results](one_results.txt). They cover the low mixed order and pure coefficients. The induction, Fourier argument and smooth continuation are analytical.
