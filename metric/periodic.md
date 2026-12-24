# All smooth periodic shifts on the expanding branch

Let the longitudinal coordinate $z$ also be periodic. In the [expanding interval test](singular.md) remove **all** restrictions on the angular means and Fourier support of the first variation. Suppose the equations hold through order two on an open expanding interval reaching a positive simple zero of $f$. Then, up to changes of the coordinates along the setting fibers, **the first variation has no angular dependence**. We do not claim that it has no $z$ dependence.

Neither the variation nor the spacetime needs to extend through the endpoint. Thus this statement does not require a region where the periodically identified direction would be timelike. We still assume the same Clifford setting, equal angular strains, full angular torus, positive couplings, and the Einstein and setting equations. At $`\Lambda\ge0`$ one can always apply this result to the maximal expanding interval of the stated family. On a shorter interval there is also a sufficient regularity criterion in section 4.

## 1. What survives longitudinal averaging?

Use the [notation for angular means](mean.md#1-the-linear-system-for-the-angular-means). The first-order shifts in the stated gauge are
```math
A_i^r=R_i(r,z),\qquad A_i^z=Z_i(r,z)+w_i(r,x,y).
```
Let bars denote averages over the $z$ circle. The linear mixed equations give $`\bar R=0`$ and $`f^2\bar Z'=b`$ for a fixed real two-component vector $b$. These follow directly by averaging $`\partial_z S=2HR`$ and $`\partial_r S=-2HZ`$ with $S,H$ from the mean calculation.

At each **nonzero angular frequency**, average the even second-order equations in $z$. The same argument as in [the smooth periodic calculation](horizon.md#5-if-the-third-spatial-coordinate-is-periodic) applies, except that $b$ need not be zero. Products of two angularly constant terms never have this frequency. Products of $w$ and an angularly constant term involve just its $z$ average since $w$ is independent of $z$. The averaged base and scale modes paired with $w$ are odd under transverse reflection of the selected mode. Hence the [equations](singular.md#1-reduce-to-a-condition-on-the-first-variation) for $N$ hold with the combined shift
```math
w_* = w+\bar Z.
```
In particular the term from $`\bar Z'`$ is retained in the squares and mixed products. The flux and linear twist equation are unchanged. In using the even equations, the averaged $rz$ term in the second variation vanishes by reflection in $z$ and uniqueness of the homogeneous even problem.

By [the singular coefficient argument](singular.md#2-the-only-possible-singular-coefficient),
```math
f w_*\longrightarrow Y_0,\qquad f^2w_*'\longrightarrow -aY_0,\qquad a=f'(r_0)\ne0 .
```
The [gradient flow argument](singular.md#3-a-complete-flow-on-the-angular-torus) gives that $`Y_0`$ is constant in angle. It applies to a mean plus a periodic gradient because the potential enters only by its derivatives. Consequently $`-aY_0=b`$. To finish we must exclude cancellation of the angular stress of $b$ by arbitrary longitudinal waves.

## 2. The remaining constraint

Write $`\tau=\int dr/f`$ up to an additive constant, using a dot for $`\partial_\tau`$. The simple zero is at infinite $`\tau`$ in one direction, and $f$ is integrable there in $`|d\tau|`$ since $`f\,d\tau=dr`$. Use complex angular contraction in direction $(1,i)$, writing $R,Z,S,b$ for the contractions in this section. Remove the longitudinal mean from $R,Z,S$ and write the remaining flux as $`\psi=S-\bar S`$. Put
```math
G=Cr^2+2D,\qquad c=2D/G,\qquad \alpha=r^2/(2G).
```
The linear equations give, for these mean-free parts,
```math
R=\alpha\psi_z,\qquad Z=-\alpha\dot\psi/f,\qquad
\ddot\psi-\psi_{zz}=f\frac{G'}G\dot\psi-\frac{2fG}{r^4}\psi .
```
For instance substitute the first two expressions into
$`S=r^4[\partial_r(f Z/r^2)+\partial_z(R/(fr^2))]`$ after subtracting the mean. The primes on background functions still denote $`\partial_r`$.

All derivatives of $`\psi`$ in $z$ and their first time derivatives stay uniformly bounded near this end. Indeed use the energy
```math
E=\int (|\dot\psi|^2+|\psi_z|^2)\,dz
```
also for each $z$ derivative of $`\psi`$. Integration by parts in the wave equation gives $`|\dot E|\le C_1 f E`$ by the circle Poincaré inequality on mean-free functions. Gronwall and the one-dimensional supremum bound by the first derivative and the mean prove the assertion. Thus $`\ddot\psi=\psi_{zz}+O(f)`$ also after any fixed number of $z$ derivatives.

Use the [horizontal trace-free equation](mean.md#2-a-quadratic-equation-for-the-highest-frequency), now averaged in **both** the angles and $z$. In this section denote those averages by $`\langle\cdot\rangle`$ and the $z$ average alone by $`\langle\cdot\rangle_z`$. Put
```math
U=(-R'+Z_z+f'R/f)/2,\qquad V=(f Z'-R_z/f)/2 .
```
The averaged identity multiplied by $f^2$ becomes
```math
0=-\tfrac14\left\langle\big(f^2(w_{*,1}'+i w_{*,2}')\big)^2\right\rangle
  +\left\langle f^2(U^2-V^2)\right\rangle_z+O(f).
```
Here $`w_{*,i}`$ are real components. Indeed the two groups of first-order shifts have no averaged cross products. The omitted Hessian terms from $R,Z$ are
```math
f^2\left\langle \frac{3c^2-5c}{r^2}R^2+
\frac c r(RR'+Z R_z)\right\rangle_z=O(f)
```
by the energy bounds. The combined shift $`w_*`$ has zero radial component, so its corresponding Hessian contribution vanishes. All second-order angular derivatives average to zero, including those of the second-order shifts. This calculation uses squares without conjugation in the constraint, unlike the positive energy estimate.

## 3. Averaging in the variable that runs to infinity

Direct substitution and the wave equation give
```math
\begin{aligned}
f U&=\alpha\!\left[-\dot\psi_z+(f'/2-cf/r)\psi_z\right],\\
f V&=\alpha\!\left[-\psi_{zz}+(f'/2-f/r)\dot\psi+fG\psi/r^4\right].
\end{aligned}
```
As $`r\to r_0`$, replace $`\alpha,f'`$ by $`\alpha_0=\alpha(r_0),a`$ with error $O(f)$. Then
```math
\left\langle f^2(U^2-V^2)\right\rangle_z
=\alpha_0^2\frac{d}{d\tau}\left\langle
\psi_z\dot\psi_z-a\psi_z^2-\frac{a^2}{4}\psi\dot\psi
\right\rangle_z+O(f).
```
Indeed the derivative of the first product contributes $`\dot\psi_z^2-\psi_{zz}^2`$ after integration by parts, the middle term contributes $`-2a\psi_z\dot\psi_z`$ and the last gives $`a^2(\psi_z^2-\dot\psi^2)/4`$, up to the indicated error. All quantities inside the derivative are bounded.

Average the identity in section 2 over the interval in $`\tau`$ from any fixed interior point toward the infinite end, dividing by its length. The bounded primitive contributes zero in the limit, as do the integrable errors. The first term tends to $-b^2/4$ for the complex contraction of the real constant vector. Hence $b^2=0$. Both real components vanish and $`Y_0=0`$.

The [removable singularity and regular argument](singular.md#3-a-complete-flow-on-the-angular-torus) now applies to $`w_*`$. Its mean $`\bar Z`$ is constant and has no effect on the angular curl or derivatives, so $w=0$. This proves the assertion. In particular, singular longitudinal waves cannot hide an angular twist by canceling its limiting squared shift in the averaged constraint.

## 4. An optional short-interval condition

If only a subinterval is given, impose the [angular moment condition](singular.md#4-why-a-short-interval-can-suffice) with one combined moment sequence. Add to $`M_n`$ the sum
```math
\sum_{m\ne0}(1+|m|)^{n+6}\left(
 |\psi_m(r_*)|+|\dot\psi_m(r_*)|
\right)
```
for the longitudinal frequencies in both real components of the flux at the same reference radius. Require the ratio sum for this enlarged sequence to diverge. For example the same slightly subexponential decay in each family suffices.

The linear system for $`(\psi_m,\dot\psi_m/(1+|m|))`$ in $r$ has holomorphic coefficients on uniform complex disks over each compact regular interval, bounded by $`C_2(1+|m|)`$. Its real solutions there have uniform mode bounds by the energy estimate, using the positive lowest nonzero longitudinal frequency. The [same moment proof](singular.md#4-why-a-short-interval-can-suffice) extends both the angular identities on $`w_*`$ and the exact averaged equation in section 2 with the Hessian terms included. The constant longitudinal shift solves an analytic ODE off the endpoint. No continuation of any second-order metric coefficient is required. The preceding proof now applies.

Run `python3 -I -B metric/check_periodic.py` for [the local algebra tests](check_periodic.py) and [results](periodic_results.txt). The limiting estimates are analytical.
