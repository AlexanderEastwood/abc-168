# Can the full setting fibers be two commuting symmetries?

In the [twisting model](nut.md) one symmetry moves along the setting fibers. Could **two** commuting symmetries span them everywhere, leaving all geometric variation to the two setting coordinates? There is a global obstruction, even when the orthogonal planes twist.

Consider the scalar-strain [Clifford sector](criterion.md) with positive couplings and any cosmological constant. Take the angular plane $`(x,y)\in\mathbb R^2`$ and two full translation coordinates $`t^1,t^2\in\mathbb R`$ along the fibers. The most general translation-invariant metric here is
```math
g=p(dx^2+dy^2)+b_{AB}(dt^A+A_i^A dx^i)(dt^B+A_j^B dx^j),
```
with smooth $p>0$, Lorentzian symmetric $b$, and arbitrary shifts, all depending on $x,y$. Write
```math
r=\sqrt{-\det b},\qquad S=b/r,\qquad \rho=\sqrt{x^2+y^2}.
```

**There is no solution without closed timelike curves if**
```math
r\|S\|^2=O(1+\log(2+\rho))
```
in a fixed matrix norm. In particular **smooth periodic coefficients on an angular torus are impossible under chronology**. The same obstruction applies on quotients covered by the stated geometry since any closed timelike curve on the cover projects to one below. There is no requirement of a common timelike translation, a rotation axis, a bound on $p$ or a bound on the shifts. The growth condition holds for bounded $S$ by the flux equation below.

This theorem does not exclude solutions on small angular patches or with incomplete translation orbits. The [expanding torus](mass.md) and its twisting extension vary along a fiber direction and are outside the hypotheses.

## 1. Reduction with the twists retained

All divergences, gradients and Laplacians below use the flat angular coordinates unless indicated. Set
```math
F^A=\partial_x A_y^A-\partial_y A_x^A,\quad
q=\frac rp bF,\quad
B_i=b^{-1}\partial_i b,\quad
M_i=S^{-1}\partial_i S,\quad
\lambda=\Lambda-\frac{\kappa\gamma}{2p^2}.
```
The setting equation gives $`r(\sigma+\gamma/p)=\mathrm{constant}`$, since the volume density is $rp$ and only angular divergence remains. In particular $r$ is bounded above.

Write $`E_i=\partial_i-A_i^A\partial_{t^A}`$. With indices $1,2$ for $x,y$ and $`\epsilon_{12}=1`$ the two needed Ricci blocks are
```math
\begin{aligned}
2r\,\mathrm{Ric}(\partial_{t^A},E_i)&=\epsilon_{ij}\partial_j q_A,\\
2p\,\mathrm{Ric}_{AB}
&=-\left[\Delta b+(\partial_i\log r)\partial_i b
     -(\partial_i b)b^{-1}(\partial_i b)\right]_{AB}
   +p^{-1}(bF)_A(bF)_B .
\end{aligned}
```
For example, in the frame $`(E_i,\partial_{t^A})`$ the only nonzero brackets are $`[E_i,E_j]=-\epsilon_{ij}F^A\partial_{t^A}`$. The vertical derivatives satisfy
```math
\nabla_A\partial_{t^B}=-\frac{\partial_i b_{AB}}{2p}E_i,\qquad
\nabla_A E_i=\nabla_{E_i}\partial_{t^A}
=\tfrac12(B_i)^B{}_A\partial_{t^B}+\frac{\epsilon_{ij}(bF)_A}{2p}E_j.
```
The remaining derivative $`\nabla_{E_i}E_j`$ has horizontal component given by the Christoffel symbols of $p(dx^2+dy^2)$ and vertical component $`-\epsilon_{ij}F^A\partial_{t^A}/2`$. Contracting curvature gives the displayed identities.

The mixed equation therefore says $q$ is constant. This is the familiar twist-constant step in [Heusler's circularity argument, equations 7–11](https://arxiv.org/pdf/gr-qc/9503053#page=5). In that argument an axis sets both constants to zero. Here neither constant is set to zero in advance. The vertical equation $`\mathrm{Ric}_{AB}=\lambda b_{AB}`$ gives
```math
\partial_i(r B_i)=-2rp\lambda I+\frac{p}{r^2}S^{-1}q q^\top .
```
As $`B_i=(\partial_i\log r)I+M_i`$ with $`\mathrm{tr} M_i=0`$, its trace-free part gives
```math
\partial_i(r M_i)=\frac{p}{r^2}\left(S^{-1}q q^\top-\tfrac12(q^\top S^{-1}q) I\right).
```
Multiply by $S$ and use $`M_i^2=\tfrac12\mathrm{tr}(M_i^2)I`$ separately for both indices. Thus
```math
\partial_i(r\partial_i S)=W S+\frac{p}{r^2} q q^\top
```
for a scalar $W$.

## 2. Chronology controls the direction of each column

Use a fixed Euclidean structure on the translation coordinates. The negative eigendirection of $S$ lifts to a smooth unit vector $k$ on the angular plane, since the plane is simply connected and the eigenvalues have opposite signs. Declare $k$ future timelike. A continuous angle of $k$ must be bounded. Otherwise its values include representatives of both signs of both coordinate axes.

Indeed take four angular points realizing those directions and join them by a closed piecewise smooth angular path. Lift each leg by giving it sufficiently large future vertical velocity along $k$ in the adapted frame. The lift is timelike by compactness of each leg. The resulting translation displacement can be canceled by dwelling at the four points with nonnegative durations along their respective $k$ vectors. Translation invariance makes the next leg equally available after every displacement. This gives a closed future timelike curve, with corners smoothable inside the timelike cone.

For every nonzero constant column $n$, the angle of $S n$ also has a bounded real lift. In fact replace the eigenvalues of $S$ by their signs to get the reflection $`R=I-2kk^\top`$. The angle of $R n$ lifts to twice the angle of $k$ plus a constant, and $`(Rn)^\top S n>0`$. The correction in angle is therefore always strictly between $`-\pi/2`$ and $`\pi/2`$.

## 3. A scalar equation for that angle

Choose $`n\ne0`$ with $`q^\top n=0`$. Both components of $u=S n$ solve $`\partial_i(r\partial_i u)=W u`$. Taking their antisymmetric product yields
```math
\mathrm{div}\big(r |u|^2 \nabla\alpha\big)=0,\qquad \alpha=\arg u .
```
The bounded lift from section 2 implies $`\alpha`$ is constant.

Here is the energy argument, including the modest logarithmic growth allowed above. If $`\mathrm{div}(a\nabla f)=0`$ with $a>0$ and $`a f^2=O(1+\log(2+\rho))`$, testing against $`\chi^2 f`$ gives
```math
\int a\chi^2|\nabla f|^2\le 4\int a f^2|\nabla\chi|^2 .
```
Take $`\chi=1`$ for $`\rho\le e`$, $`\chi=0`$ for $`\rho\ge R`$, and $`1-\log\log\rho/\log\log R`$ in between. The right side is $`O(1/\log\log R)`$ and $`\chi`$ tends to one on every compact set. Thus $f$ is constant. This proves the angle claim with $`a=r|u|^2`$.

## 4. Excluding the twist and the remaining case

If $`q\ne0`$, make a fixed orthogonal change so that $`q=(Q_0,0)^\top`$, $`n=(0,1)^\top`$. In
```math
S=\begin{pmatrix}d&b_0\\ b_0&c\end{pmatrix}
```
the second column has fixed direction. If $c$ is nowhere zero then $`b_0/c`$ is constant. A fixed shear replacing the first basis vector by itself minus $`(b_0/c)`$ times the second diagonalizes $S$ to $`\mathrm{diag}(-1/c,c)`$ and preserves the components of $q$. The lower diagonal equation for $`M_i`$ gives
```math
\mathrm{div}(r\nabla\log|c|)=\frac{p Q_0^2 c}{2r^2}.
```
If $c$ vanishes anywhere it vanishes identically. Then $`b_0=\pm1`$ is constant and the lower left equation gives
```math
\mathrm{div}(r\nabla d)=\frac{p Q_0^2}{r^2}.
```

Both are impossible. In either case write $`f=\log|c|`$ or $d$ respectively. We have $`r f^2=O(1+\log(2+\rho))`$ because $`|f|`$ is bounded by a constant times $`\|S\|`$ in the fixed basis. For the right side of constant strict sign, replace $f$ by $-f$ if necessary to give positive sign. Test against $`\chi^2(f-L)_+`$ for any fixed real $L$. The positive source only strengthens the energy inequality in section 3, and $`r(f-L)_+^2`$ satisfies the same growth bound since $r$ is bounded above. Thus $`(f-L)_+`$ is constant, impossible for $L$ below any one value of $f$.

Consequently $q=0$. Now the angle argument holds for **every** $n$. A linear map taking every line to itself is scalar, so $`S(x_0,y_0)^{-1}S(x,y)`$ is scalar. The fixed determinant and continuity imply $S$ is constant. Also $F=0$, so the shifts are locally removable. The metric is now $`p(dx^2+dy^2)+rS_{AB}\,dt^A dt^B`$. Either constant null direction of $S$ is geodesic, by the vertical derivative in section 1. The [geodesic criterion](criterion.md) forces $p$ constant, hence $r$ constant. This flat metric cannot solve the equations, since the two required mixed Ricci eigenvalues differ by $`\kappa(\sigma+\gamma/p)/p>0`$.

Run `python3 -I -B metric/check_fibers.py` for [independent coordinate checks](check_fibers.py) of the Ricci reductions, with [saved results](fibers_results.txt).
