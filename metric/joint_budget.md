# Growing the cover while shortening the fall

The [degree theorem](degree.md) compares each fixed budget in its short-time limit. What happens when we vary both together? In that two-mode experiment let $D$ count the allowed sheets, $T$ be the proper-time duration and $M$ the common amplitude bound. Write $`k_*(D)`$ for the winning last angular frequency in the table, and
```math
 \Delta=\min_c\max_{0\le t\le1}|t^2-ct|=3-2\sqrt2 .
```
Indeed the negative and positive extreme errors have sizes $c^2/4$ and $1-c$, balanced at $`c=2(\sqrt2-1)`$.

**Theorem.** For $`D\ge8`$ and $D T$ sufficiently small, the optimal deterministic worst-case error over the budget satisfies
```math
 E_{\rm opt}=(1+O(D T))\min\left(M,\frac{\varepsilon}{k_*(D)\Delta T^2}\right).
```
The two-time schedule at $`T(\sqrt2-1)`$ and $T$ for the table design attains this estimate. The lower bound allows continuous records. The analogous inverse amplification is $`(1+O(DT))/(k_*(D)\Delta T^2)`$. If $D^2T$ is sufficiently small, the table tuple remains strictly optimal, subject to the same saturation and zero-noise qualifications as in the degree theorem. Constants may depend on $M$.

## 1. Uniform control for the two earliest powers

First take $q=2,Q=3$ and $`\alpha\ge1`$. The [frequency bound](degree.md#2-why-it-is-enough-to-compare-powers-and-frequencies) gives $`\alpha\le C D`$. Put $`\lambda=1/\alpha`$ and multiply the cover coordinates $u,v,X,Y$ and proper time by $`\alpha`$, marking the new quantities with primes. Rescale the metric by $`\alpha^2`$ at the same time. The velocity components are unchanged in the new coordinates. Use $s'=e^{X'}u'$ and
```math
 \vartheta_1=\theta_1,\qquad \vartheta_2=\lambda\theta_2,\qquad
 \ell_j=k_j/\alpha=\sqrt{(j+1)^2-\lambda^2},\qquad j=1,2 .
```
Write $`f_j(Y')`$ for the sine and cosine profile encoded by $`\vartheta_j`$ at frequency $`\ell_j`$. In the [cover metric](pell.md#1-the-mass-term-in-the-mode-equation) the angular term and coefficient of $(du')^2$ are respectively
```math
 A=e^{X'}\sum_{j=1}^2 (s')^j(-f_j',(j+1)f_j),\qquad
 F=\frac{\lambda^2}{2}\left[\left(e^{X'}\sum_{j=1}^2 (s')^j f_j\right)^2-(v')^2\right].
```
These expressions follow by substitution and are smooth even at $`\lambda=0`$. The measured pair in the original units remains $`B^\top P`$, with $P$ the angular velocity and $B$ the angular gyroscope matrix. Indeed constant metric scaling leaves parallel transport unchanged, and the primed components of the rescaled unit gyroscopes are the original components. We are still recording the original mixed Ricci pair.

On a common small interval of primed time, all trajectory and frame derivatives used in the [precision proof](condition.md) are uniformly bounded, by smooth dependence on the compact sets $`0\le\lambda\le1`$, $`|\vartheta_i|\le M`$. The first variations in $`\vartheta_j`$ of the original readout begin with
```math
 (\tau')^j(\ell_j\,\delta b_j,-(j+1)\,\delta a_j),
```
where $`\delta a_j,\delta b_j`$ are the changes in the rescaled coefficients. The leading matrices and inverses are uniformly bounded because $`\ell_1\ge\sqrt3`$. In the two rescaled disks of variables
```math
 y_1=\alpha T\theta_1,\qquad y_2=\alpha T^2\theta_2
```
the same sampled linear map and continuous remainder estimate therefore hold with remainder Lipschitz constant $`O(\alpha T)`$. In particular the ratio of disk radii is $T$. The projection and contraction argument gives the upper bound with final factor $`\ell_2\alpha T^2=k_2T^2`$ and relative error $`O(\alpha T)`$. The two opposite sine inputs in the lower bound use earlier amplitudes of size $O(T)$ times the last amplitude, uniformly admissible. This proves the sharp fixed-design bounds uniformly here.

## 2. Excluding the remaining designs

For $`Q\ge4`$ the [uniform comparison](coupling.md#2-turning-a-finite-ordering-into-a-uniform-measurement-guarantee) uses $`k_Q<\alpha Q\le C D Q^2`$. In its pure last sine argument, with coefficient size $`d\le M`$, the bounds become
```math
 |A_X|+|P|\le C d D Q^2(2T)^{Q-1},\qquad
 |\alpha Q X|\le C d D^2 T Q^4(2T)^{Q-1}.
```
They are uniformly small for $D T$ sufficiently small, since the maxima in $Q$ are at four for small $T$. The speed and null-velocity bounds close as before. The largest readout for either sign is thus at most $C d D T^3$. For $Q=3$ but $`\alpha<1`$ the same argument with $`k_2<3`$ gives $C d T^2$.

Since $`k_*(D)`$ grows linearly in $D$, the winning two-time upper bound beats both corresponding lower bounds for large $D$ and small $D T$, except at saturation. The finitely many remaining budgets are already covered by the fixed-budget result. Among the earliest pairs with $`\alpha\ge1`$, maximizing $`k_2`$ gives the theorem's relative estimate uniformly by section 1.

## 3. Preserving the exact winner

For $`D\ge32`$, let $`d_0`$ be the winning denominator. Compare $`z=\sqrt{2J}\,u/d`$ in the [factorization argument](degree.md#3-all-larger-budgets). Competitors with $`u\sqrt J\ge2\sqrt{10}`$ have $`z/z_*\ge\sqrt{10}/3>1`$, since $`D/d_0<3/2`$. Every other competing tuple has $u=4,J=1$ with $`d\lt d_0`$, giving $`z/z_*\ge1+1/D`$.

The frequency $(z+5/z)/4$ decreases on $`(0,\sqrt5)`$. At $`z_*=4\sqrt2/d_0`$ increasing the argument by a factor $1+1/D$ reduces the frequency by a fraction
```math
 \frac{1}{D}\,\frac{5/(1+1/D)-z_*^2}{5+z_*^2}\ \ge\ \frac1{2D}.
```
This gap dominates the relative errors $O(DT)$ when $D^2T$ is sufficiently small. The same comparison of the linear error slopes and the trivial cap $M$ proves strict optimality in the informative regime.

Run `python3 -I -B metric/check_joint_budget.py` for [checks](check_joint_budget.py) and [results](joint_budget_results.txt).
