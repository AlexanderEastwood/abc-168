# What if the average shift is allowed to move?

In the [expanding interval test](singular.md) drop the requirement that the first-order shifts have zero angular mean. Instead assume only that each **angular mean of the first-order shifts** is a finite sum of modes $e^{imz}$ in the diagonal coordinate, with real frequencies $m$. This includes all longitudinally independent shifts. There is no bound on the number of angular frequencies. Then the same conclusion holds. The first variation is angularly independent modulo changes of fiber coordinates, and the remaining mean shifts are constant.

There are two steps. First we rule out each nonzero longitudinal frequency of the means by a local argument that even applies when $`f<0`$. Then the expanding interval, or its quasianalytic continuation, rules out a singular constant-frequency mode.

## 1. The linear system for the angular means

Use the [first-order gauge](harmonic.md#1-statement-and-first-order-classification) throughout, and write the shifts as
```math
A_i^r=R_i(r,z),\qquad A_i^z=Z_i(r,z)+w_i(r,x,y)
```
at first order, with $w$ the mean-zero angular twist. Put
```math
G=Cr^2+2D,\qquad H=G/r^2,\qquad c=2D/G .
```
Suppress the angular index on the means. Define
```math
S=r^4\left[\partial_r(f Z/r^2)+\partial_z(R/(f r^2))\right].
```
Then
```math
\partial_z S=2H R,\qquad \partial_r S=-2H Z .
```
For a direct verification use $`\delta g_{ri}=-R/f,\ \delta g_{zi}=f Z`$ in the mixed Einstein residual. The variations with no shifts have zero angular-mean mixed components by simultaneous angular inversion. With the shifts, take the one-form
$`\alpha=(-R/f,f Z)/r^2`$ and raise both indices of the exterior derivative to obtain $`(d\alpha)^{rz}=-S/r^4`$. More explicitly the linearized mixed Ricci entries are
```math
\delta \mathrm{Ric}_{ri}=-\frac{R}{fr^2}(f+rf')+\frac{\partial_z S}{2r^2 f},
\qquad
\delta \mathrm{Ric}_{zi}=\frac{f Z}{r^2}(f+rf')+\frac{f\partial_r S}{2r^2}.
```
These follow by inserting the two metric entries above in the coordinate Ricci formula. The [checks](check_mean.py) differentiate the full four-dimensional metric. Subtract the variations of $`(\Lambda-D/r^4)g_{Ai}`$ and use $`f+rf'=\Lambda r^2+C+D/r^2`$ to obtain the two equations.

For frequency $`m\ne0`$, denote the amplitudes by the same letters. Thus
```math
R=\frac{im S}{2H},\qquad Z=-\frac{S'}{2H},\qquad
(f S'/G)'+\left(\frac{m^2}{fG}+\frac2{r^4}\right) S=0 .
```

## 2. A quadratic equation for the highest frequency

Assume there is a nonzero longitudinal frequency in the means and choose the largest positive one, using reality. Take the angular average of the [trace-free horizontal identity](criterion.md#1-the-vertical-shape-operators) at second order. At frequency $2m$ only the chosen means paired with themselves can contribute. In fact the vertical trace-free shapes vanish in the background and their first variations from the base metric involve angular derivatives. The horizontal trace-free Hessian term is built from
```math
E_i E_j \nu - (E_i\log\sqrt p)E_j\nu-(E_j\log\sqrt p)E_i\nu,
\qquad \nu=(C+2D/p)^{-1/2}
```
after symmetrizing and removing the trace, since the vertical part of $`\nabla_{E_i}E_j`$ is pure trace after symmetrization. A constant factor in $`\nu`$ cancels. Terms linear in the second variation are angular derivatives and integrate to zero. The first-order change of $p$ has no angular dependence. Hence terms with that change and a first-order shift also integrate to zero. Products involving $w$ have zero mean or zero longitudinal frequency. In particular we need no restriction on the longitudinal dependence of the first-order base and scale. Even on a short $z$ interval the finite exponentials are linearly independent.

Contract with either complex angular vector $`(1,\pm i)`$, which removes the trace. Use $R,Z,S$ for the same linear combinations of the two selected amplitudes. In this contraction put
```math
U=(-R'+imZ+f'R/f)/2,\qquad
V=(f Z'-imR/f)/2 .
```
Indeed the trace-free vertical shape comes from $`-b^{-1}\mathcal L_{R\partial_r+Z\partial_z}b/2`$, where $b$ is the diagonal Lorentz block. Its diagonal entries after trace removal are $U,-U$ and off-diagonals $fV,-V/f$. The horizontal Hessian contracted as above, divided by $`\nu`$, contributes
```math
\frac{3c^2-5c}{r^2}R^2+\frac c r(RR'+im Z R)
=-\frac{5c(1-c)}{r^2}R^2
```
because $`\nu'/\nu=c/r`$ and $R'+imZ=2cR/r$. Consequently
```math
\boxed{U^2-V^2-5c(1-c)R^2/r^2=0.}
```
There is no complex conjugation here.

## 3. Excluding both radial branches

The mode equation continues analytically along complex paths avoiding the finite set of poles and zeros of its leading coefficient, including zero. The boxed identity follows by continuation. Work in a sector near zero. The indicial equation is $-j(j-3)/2+2=0$. There is a convergent solution $`S_4=r^4(1+O(r))`$. For instance, multiply the equation by $r^4$ and write it in $`r\partial_r`$ with analytic coefficients, clearing polynomial denominators nonzero at zero. The recursion after the initial term uses a fixed finite number of lower coefficients with bounded multipliers after division by the indicial factor. This gives a geometric bound. Reduction of order gives the other solution $`S_4\int G/(f S_4^2)\,dr`$, whose leading power is $r^{-1}$ and whose first possible logarithm occurs at $r^4$.

If the latter branch is present, normalize its leading coefficient to one. Substitution gives
```math
S=r^{-1}-\frac{3\mu}{4D}-\frac C{2D}r+O(r^4(1+|\log r|)).
```
In particular the coefficients of $r^2,r^3$ both vanish. One can check the recursion by writing $`r^2 f/G=\sum a_j r^j`$. Through order three the coefficient of $r^{j-4}$ is $`2S_j+\sum_{i=-1}^j i(j-3)a_{j-i} S_i`$, for $`S=\sum S_i r^i`$ up to that order. The frequency term does not yet enter.

Thus $R=imr/(4D)+O(r^2)$, $`Z=1/(4D)+O(r^5(1+|\log r|))`$. We get $V=o(1)$ but $`U\to-im/(4D)`$, using $U=-R'+(c/r+f'/(2f))R$. The last term of the boxed identity tends to zero, a contradiction.

For the pure $`S_4`$ branch, $R=O(r^6)$ and $Z=-r^5/D+O(r^6)$. Now $U=O(r^5)$ while $V=5r^2/2+O(r^3)$, again impossible. Both complex angular contractions therefore vanish, contradicting a nonzero mode. There is no assumption that the background spacetime itself extends to zero.

## 4. The remaining integration constant

The means are now independent of $z$. The mixed equations imply $R=0$ and $`f^2 Z'=b_0`$ for a constant real angular vector $`b_0`$. The latter follows on expanding $`\partial_r S=-2HZ`$ and using $r^2 f''-2f=-2H$. Apply the [singular endpoint argument](singular.md#2-the-only-possible-singular-coefficient) with $w$ replaced by $w+Z$. This combined shift obeys the same linear equation. All nonzero output frequencies still have the even equations of that argument. In particular $Z$ is included in the square of the radial derivative and has zero angular curl. The quasianalytic argument is unchanged by a single additional zero mode. It applies also to the angular average of the trace-free equation below, since the average is an integral of the same products of the shift derivatives. Hence this last constraint continues from a short interval too.

The limit $`Y_0`$ of $f(w+Z)$ need not have zero angular mean. It is divergence-free, so its quarter-turn is a constant plus the gradient of a periodic function. In the [complete flow argument](singular.md#3-a-complete-flow-on-the-angular-torus) use the sum as a periodic vector field. The calculation involves only derivatives of its local potential, whose Laplacian is globally defined. Hence that Laplacian vanishes and $`Y_0`$ is constant.

Finally the **zero angular frequency** of the trace-free horizontal identity requires the trace-free part of the average of
```math
(f^2(w+Z)')\otimes(f^2(w+Z)')
```
to vanish. Here $R=0$, the horizontal Hessian contributes no mean trace-free part and the first-order vertical shapes have just the off-diagonal pair used above. At the endpoint this expression tends to $`f'(r_0)^2 Y_0\otimes Y_0`$. A rank-one square of a nonzero real vector cannot be proportional to the two-dimensional identity. Thus $`Y_0=0`$ and $`b_0=0`$. The [regular conclusion](singular.md#3-a-complete-flow-on-the-angular-torus) gives $w=0$ as well. A constant $Z$ can remain, for instance through a change of $z$ linear in $x,y$ locally. This need not be a single-valued coordinate change on the torus.

Run `python3 -I -B metric/check_mean.py` for [local checks](check_mean.py) and [saved results](mean_results.txt). The continuation and Fourier arguments are analytical.
