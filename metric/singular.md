# Can a twist escape by blowing up at the horizon?

The [smooth horizon test](horizon.md) uses regularity in a chart reaching a simple zero of the background function. On the expanding side one can allow both variations to become arbitrarily singular as that zero is approached. In fact the equations themselves first rule out a divergent angular twist and then rule out a regular one.

Use the [warped background, Clifford setting and scalar-strain condition](harmonic.md#1-statement-and-first-order-classification). Let $f>0$ on an open interval with a simple zero $`r_0>0`$ at one endpoint. At $`\Lambda\ge0`$ the maximal expanding interval always has such an endpoint, since $r^2 f$ is strictly convex, starts negative and tends to positive infinity. Fix a full angular torus, and impose the field equations through second order in a parameter. Assume the **angular means of the first-order shifts** $`A_i^A`$ vanish. The first-order base and scale changes can have arbitrary angular means allowed by the linear equations. No condition on the second-order angular support or means is needed.

**The first variation is angularly independent up to a coordinate change along the setting fibers** in either situation below.

1. The equations hold all the way up to the open end at $`r_0`$. Neither the data nor their derivatives need extend to the endpoint.
2. The equations hold only on some open subinterval, but the first-order angular twist and its radial derivative have the [quasianalytic angular regularity described below](#4-why-a-short-interval-can-suffice) at a single radius there. This permits infinite angular support and includes analytic data.

Only local access to a $z$ interval at each radius is required. Here $r,z$ are diagonal coordinates on the open expanding side, so the metric itself is written in a chart that need not extend through the horizon. The conclusions use positive couplings including the quartic term.

See [the finite longitudinal test](mean.md) and [the periodic theorem](periodic.md) for extensions allowing nonzero first-order mean shifts.

## 1. Reduce to a condition on the first variation

Apply the [linear classification](harmonic.md#1-statement-and-first-order-classification) after removing longitudinal shifts by the angular inverse Laplacian. This leaves a mean-zero, divergence-free shift along $`\partial_z`$ given by a real angular one-form $w$ with
```math
(f^2 w')'=\frac f{r^2}\Delta w,\qquad B=\partial_x w_y-\partial_y w_x .
```
Here primes denote $r$ derivatives and $`\Delta`$ is the flat angular Laplacian. All nonzero first-order angular modes are in $w$. In a rotated frame for a single nonzero output frequency $(k,0)$, the corresponding first-order shift has just a $y$ component. Its products with angularly constant variations of the base or scale are odd under reflection of $y$. They cannot enter the even second-order equations. This parity argument only uses the reduced equations and coefficients at one frequency.

Consequently the even [quadratic equations](horizon.md#2-the-quadratic-constraint-at-the-horizon) apply. Use that section's notation $K=k^2$, $t,u,n$ and brackets for the chosen Fourier coefficient. Put $H=f^2 w'$. Define
```math
T=f^2t=\frac{[H_y^2-H_x^2]}{2K},\qquad
U=f^2u=\frac{Cr^2+2D}{4D}T .
```
Here $`H_i`$ is a component of a one-form, not a derivative. With $N=fn$, the two remaining equations read
```math
N'=P,\qquad 2N=Q-2rP,
```
```math
\begin{aligned}
P&=f(t'+u')+(f'/2-f/r)t+\frac{[H_yB]}{2ikr^2},\\
Q&=(2C+4D/r^2+K)u+Kt+rf t'+4rf u'+r^2(fu')'
   +\frac{[H_x^2]}{2f^2}-\frac{f[B^2]}{2r^2}.
\end{aligned}
```
In particular $(Q-2rP)'=2P$ is an identity on $w$ alone for each fixed nonzero frequency. Conversely wherever it holds we may use $N=(Q-2rP)/2$ in this pair of equations. This does not reconstruct the full second variation. Section 4 shows why the identity extends to the whole open interval in the second situation above.

## 2. The only possible singular coefficient

Set $Y=f w$. Then
```math
Y''-\frac{f''}{f}Y=\frac{\Delta Y}{r^2 f},\qquad
H=fY'-f'Y,\qquad H'=\Delta Y/r^2 .
```
Let $`s=|r-r_0|`$ and $`a=f'(r_0)\ne0`$. We first prove
```math
Y=Y_0+O(s(1+|\log s|)),\quad
Y'=O(1+|\log s|),\quad
H=-aY_0+O(s)
```
in every fixed angular $C^m$ norm, without a bound on the original variation near $`r_0`$.

For a scalar coefficient $y$ of $Y$ of spatial frequency $`\xi`$, write $`q=(1+|\xi|^2)/(r^2 f)`$ and $`E=|y'|^2+q|y|^2`$. The mode equation gives
```math
|E'|\le\left(\frac{|q'|}{q}
   +\frac{|f''/f+1/(r^2 f)|}{\sqrt q}\right)E
\le (s^{-1}+O(s^{-1/2}))E
```
near the simple zero, uniformly in $`\xi`$. On compact regular subintervals the same coefficient is uniformly bounded. Integration gives $`E\le C E_*/s`$, with $`E_*`$ its value at a fixed interior radius. Thus $`|y|\le C\sqrt{E_*}`$ and $`|y''|\le C(1+|\xi|^2)\sqrt{E_*}/s`$. Two integrations give the asserted bounds on $Y,Y'$ and the limit. Smoothness at the reference radius makes the mode bounds summable with any polynomial angular weight. The formula for $H$ gives its limit and its derivative is bounded by the last equation above. We also have $`H''=O(1+|\log s|)`$.

It follows for each fixed output frequency that $T,U$ have bounded first derivatives and at most logarithmic second derivatives. Moreover $B=O(s^{-1})$, $P=O(s^{-2})$ and hence $N=O(s^{-1})$. Multiply $2N=Q-2rP$ by $f^3$. Only the $r^2(fu')'$ term can give a nonzero limit, since
```math
f^3(fu')'=f^2 U''-3ff' U'+(4(f')^2-2ff'')U .
```
The result is $`4 r_0^2 a^2 U(r_0)=0`$. Therefore **at every nonzero output frequency**, with axes rotated to that frequency,
```math
[(Y_0)_y^2-(Y_0)_x^2]=0 .
```

## 3. A complete flow on the angular torus

Since $`Y_0`$ is divergence-free with zero mean, write $`Y_0=(-\partial_y b,\partial_x b)`$ for a smooth real periodic function $b$. This follows directly by Fourier inversion. The preceding identities say
```math
\partial_i\partial_j(2b_i b_j-\delta_{ij}|\nabla b|^2)=0 ,
```
where $`b_i=\partial_i b`$. Indeed the symbol is minus the squared output frequency times the difference of the two gradient squares in the rotated axes. The zero mode also vanishes by periodicity. Taking the inner divergence gives $`2b_i\Delta b`$. Thus
```math
\nabla b\cdot\nabla(\Delta b)=-(\Delta b)^2 .
```
Along any integral curve of $`\nabla b`$ the Laplacian satisfies $q'=-q^2$. The flow exists for all positive and negative times by smoothness and compactness. Nonzero initial values would give a pole in finite time. Hence $`\Delta b=0`$, so $`Y_0=0`$.

Now $`H(r_0)=0`$ and $`H'=O(s(1+|\log s|))`$. Integrating gives $`w'=H/f^2=O(1+|\log s|)`$, hence $w$ has a continuous limit with every angular derivative. It actually extends smoothly from this side. In the identity
```math
w'(r)=f(r)^{-2}\int_{r_0}^r f(t)\frac{\Delta w(t)}{t^2}\,dt
```
write $`f(t)=(t-r_0)g(t)`$ and substitute $`t=r_0+\tau(r-r_0)`$. The squared distance cancels, leaving a smooth kernel times $`\Delta w`$. Each successive radial derivative of $w$ follows by differentiating under the integral, with all angular orders available.

The [regular endpoint argument](horizon.md#2-the-quadratic-constraint-at-the-horizon) now applies. It uses only smoothness of $w$ and the two equations for $N$, since $P=O(f^2)$ and the second equation sets the finite limit of $N$ to zero. The [positive integral](horizon.md#3-a-positive-integral) forces $`B(r_0)=0`$, then $w=0$ by the linear equations. This proves the theorem in the first situation.

## 4. Why a short interval can suffice

Fix one interior radius $`r_*`$ in the given subinterval. Let $`\lambda_\xi=1+|\xi|`$ and $`m_\xi=|w_\xi(r_*)|+|w'_\xi(r_*)|`$ for the angular Fourier coefficients. One sufficient hypothesis is
```math
M_n=n!+\sum_{\xi}\lambda_\xi^{n+6} m_\xi,\qquad
\sum_{n\ge1} M_{n-1}/M_n=\infty .
```
The six extra powers are a convenient margin. This condition holds, for instance, if $`m_\xi\le C_0\exp(-c_0\lambda_\xi/\log(2+\lambda_\xi))`$ for some positive $`C_0,c_0`$. We allow the angularly constant parts of the metric to be merely smooth.

Extend the individual Fourier coefficients of $w$ by the linear ODE to the whole open interval. The compact-interval energy bound in section 2 gives smooth angular sums there. We claim that for each fixed nonzero output frequency the scalar function $R=(Q-2rP)'-2P$ satisfies on each compact regular interval
```math
|R^{(n)}|\le A^{n+1}M_n
```
for a fixed $A$ depending on the interval and output frequency. Indeed, the linear system for $`(w_\xi,w'_\xi/\lambda_\xi)`$ has analytic coefficients bounded by $`C\lambda_\xi`$ in uniform complex disks around that interval. At each real center its solution has norm $`O(m_\xi)`$ by the energy estimate. Along a segment of complex length $d$ in a disk the solution is bounded by $`C m_\xi e^{C\lambda_\xi d}`$ by integration. Cauchy's estimate with radius the smaller of the disk radius and $`n/\lambda_\xi`$ gives for $`n\ge1`$ the derivative bound
```math
C^{n+1}(n!+\lambda_\xi^n)m_\xi .
```
For $n=0$ use the real bound. This estimate for $w$ also controls any fixed number up to four of extra radial or angular derivatives upon summing, since $`(n+4)!\le C^{n+1} n!`$. All terms of $R$ involve at most four derivatives per factor and analytic prefactors. The sequence $`M_n`$ is log-convex by Cauchy–Schwarz, as it is a sum of moments including $`n!=\int_0^\infty t^n e^{-t}\,dt`$. Thus $`M_i M_j\le M_0 M_{i+j}`$. The product rule proves the claim.

For completeness here is the quasianalytic uniqueness step, following [the differential inequality of Bang as presented by Nazarov, Sodin and Volberg, sections 2 and 5.1](https://arxiv.org/pdf/math/0208233#page=5). Divide $R$ by $A$ and use $`N_n=A^n M_n`$. For this rescaled function $v$ set $`b=\max_{n\ge0}|v^{(n)}|/(e^n N_n)`$, taking $b=0$ when all derivatives vanish. The $n$-th entry is at most $e^{-n}$, so $b$ is continuous. In the band $`e^{-j}\lt b\lt e^{1-j}`$ only indices below $j$ can attain the maximum. Each of these entries has absolute slope at most $`e(N_j/N_{j-1})b`$ by log-convexity. Hence the locally Lipschitz function $`\log b`$ has absolute slope at most $`e N_j/N_{j-1}`$ almost everywhere in this band. Crossing the band takes length at least $`N_{j-1}/(e N_j)`$. The sum diverges, so $b$ cannot go from zero to any positive value on a compact interval. Since $R$ vanishes on the original open subinterval it vanishes throughout. Thus the first situation's proof applies to these continued identities. Neither the full metric nor its second variation was analytically continued.

To verify the stated decay example, put $`x=\lambda/\log(2+\lambda)`$. Then $`\lambda\le C x\log(2+x)`$ for $`\lambda\ge1`$, as is immediate for large $`\lambda`$ from $`x\ge\sqrt\lambda`$ and by a constant adjustment otherwise. Maximizing $`\lambda^n e^{-c_0 x/2}`$ gives at most $`(C n\log(2+n))^n`$ for $`n\ge1`$. Indeed for $`x\le n`$ this follows directly, and for $x>n$ use $`\log(2+x)\le (x/n)\log(2+n)`$ and maximize $`x^{2n} e^{-c_0 x/2}`$. The remaining $`\lambda^6 e^{-c_0 x/2}`$ is summable over the torus lattice. Hence $`\sum M_n^{-1/n}`$ diverges. Put $`a_j=M_{j-1}/M_j`$. By the arithmetic-geometric mean inequality on $`j a_j`$ and $`(n!)^{1/n}\ge n/e`$,
```math
(M_0/M_n)^{1/n}\le e n^{-2}\sum_{j=1}^n j a_j .
```
Summation shows $`\sum a_j`$ diverges as claimed.

This leaves open a short expanding interval with arbitrary smooth angular tails outside the stated regularity class. The argument depends on $f>0$ for the uniform oscillatory energy bound.

Run `python3 -I -B metric/check_singular.py` for [algebra checks](check_singular.py) and [saved output](singular_results.txt). The flow and regularity arguments above are analytical.
