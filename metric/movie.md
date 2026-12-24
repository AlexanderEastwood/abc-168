# Watching one weak pulse train recovers every pairwise angle

In the [six-pulse example](angles.md) the outside reading at one instant agrees even if we repeat the experiment at every strength. Now keep the strength fixed and let the observer's clock run. **For any finite list of separated, calibrated pulses, measurements in an arbitrarily short early time interval determine all their relative angles.** A single sufficiently weak but nonzero preparation suffices. The result holds for the nonlinear Einstein evolution in the scalar sector defined below.

The two explicit six-pulse lists already separate in the first proper-time derivative. The general result can need more samples. Both the amplitude and the time separation matter for precision.

## 1. Measurement and guarantee

For a complementary question in a curved target, see the [measurement of sectional curvature](section.md). There the pulse directions remain orthogonal while their internal geometry changes.

Use the [commuting scalar sector](angles.md#1-where-the-arrows-live) with $d$ real components, unit directions $`n_i`$, $`N\ge2`$ and Gram matrix $`G_{ij}=n_i\cdot n_j`$. Write $`\alpha=\kappa\sigma>0`$. Prescribe $`\phi=\epsilon\sum_i p_i(r)n_i`$ on the outgoing null cone $U=0$, with area radius $r=V/2$. The nonzero real smooth $`p_i`$ have compact supports in disjoint ordered intervals inside $[a,b]$, $a>0$. Even sign-changing templates work. All shapes, their radial labels, the coupling and the positive strength are known.

Use a future radial observer at constant area radius $`R_*>b`$, with proper time $`\tau=0`$ at the cone and unit velocity $T$. The observable is $`\mathrm{Ric}(T,T)`$ along this observer. For a sufficiently short time after zero, choose any open time interval in that window. An open dense set of choices of

```math
m=\binom N2
```

proper times there works. Having fixed such times, there are $`c,C,\epsilon_0>0`$ such that for $`0<\epsilon<\epsilon_0`$ the vectors of **raw** readings satisfy

```math
c\epsilon^6\|G-\widetilde G\|_F
\le \|\mathcal R(G)-\mathcal R(\widetilde G)\|_2
\le C\epsilon^6\|G-\widetilde G\|_F .
```

The constants may depend on the templates, observer and chosen times. A shorter window can be poorly conditioned. There is no claim of a useful universal sensitivity. The theorem recovers the Gram matrix, leaving the overall rotation and reflection free. Section 5 gives a smaller sufficient sample count for long trains.

## 2. A regular evolution with the angles as parameters

Here are details ensuring that a weak-signal calculation can give an exact uniqueness result. Use $`g=-P\,dU\,dV+R^2d\omega^2`$, $`L=\log P`$, $`\mu=\epsilon^2`$ and

```math
\phi=\epsilon\sum_i F_i n_i,\qquad F_i=\Psi_i/R,\qquad
\langle c,e\rangle_G=c^\top G e .
```

Take a finite rectangle $`0\le U\le U_*\lt V_0<2a`$, $`V_0\le V\le V_*`$, with $`V_*`$ past the observer and some room to spare. On $`V=V_0`$ use empty flat data $`R=(V_0-U)/2`$, $P=1$, $`\Psi=0`$. This side is in the empty central region. On $U=0$ take

```math
R=x=V/2,\quad \Psi_i=\psi_i(x)=x p_i(x),\quad
L=\frac{\alpha\mu}{2}\int_0^x s\sum_i p_i'(s)^2ds .
```

The mixed equations are

```math
R_{UV}=-\frac{R_U R_V}{R}-\frac{P}{4R},\qquad
L_{UV}=-\frac{2R_{UV}}R-\alpha\mu\langle F_U,F_V\rangle_G,\qquad
\Psi_{UV}=\frac{R_{UV}}R\Psi .
```

These follow directly from the angular and $UV$ Ricci components and the scalar wave equation. For the scalar conventions compare [Luk and Oh, §2](https://arxiv.org/pdf/1402.2984#page=6). Substitution gives $`\partial_U(R Q_V)=0`$ for the constraint

```math
Q_V=R_{VV}-L_V R_V+\tfrac{\alpha\mu}2 R\langle F_V,F_V\rangle_G
```

and the exchanged identity for $`Q_U`$. These vanish on the respective initial sides. The construction therefore solves the remaining equations too. It matches the empty interior, since the data are exactly flat below the first pulse.

For estimates we may use the whole convex box of symmetric matrices with unit diagonal and off-diagonal entries in $[-1,1]$, even outside the physical positive semidefinite set. This is an auxiliary parameter extension. Disjointness still gives the prescribed $L$ on the cone. At $`\mu=0`$ the metric is flat and $`\Psi_i=\psi_i(V/2)`$ throughout the rectangle.

The system has the form $`Y_{UV}=B(Y,Y_U,Y_V;\mu,G)`$ with smooth right hand side wherever $R>0$. On a small subrectangle integrate twice from the given sides, adding the two side values and subtracting the common corner. The integral has Lipschitz constant in $C^1$ bounded by a fixed local constant times the sum of side lengths, using also the once-integrated formulas for the first derivatives. Thus it is a contraction near the flat solution on sufficiently small boxes. The fixed point depends smoothly on all finite parameters by differentiating the contraction. Higher spacetime derivatives follow by differentiating the mixed equations and integrating the resulting linear equations for pure derivatives from their corresponding sides. A finite grid and compact parameter box give a common small range of $`\mu`$, with $R$ bounded away from zero, $`R_V>0`$ and $`R_U<0`$. All later expansions hold with one parameter derivative in $G$ and any fixed finite number of time derivatives.

Along $`R=R_*`$, $`dV/dU=-R_U/R_V`$ and $`d\tau/dU=\sqrt{-P R_U/R_V}=1+O(\mu)`$. The implicit function theorem gives a common early proper-time interval and the same smooth dependence for evaluation on that worldline. In particular no time synchronization with the unobservable center is required after the cone crossing.

## 3. The leading exterior signal

Use $x=V/2$, $z=U/2$ and set $`E(x)=\int_0^x\sum_i\psi_i'(s)^2ds`$. At zeroth order $R=x-z$. The Hawking mass $M$ satisfies $`1-2M/R=-4R_U R_V/P`$ and $`M_V=-\alpha\mu R^2 R_U\langle F_V,F_V\rangle_G/P`$. To first order,

```math
M=\frac{\alpha\mu}{4}\left[E(x)-\frac{\sum_i\psi_i(x)^2}{x-z}\right]+O(\mu^2).
```

Indeed the derivative of the bracket in $x$ is $`\sum_i(\psi_i'-\psi_i/(x-z))^2`$ and the lower boundary is empty. This coefficient is independent of $G$ because the supports are separated.

The identity $`R_{UV}=-PM/(2R^2)`$ now gives the exterior derivative of $`\Psi`$ by integration in $V$. There $`\Psi_i=0`$ at order zero, and at order one in $`\mu`$ its $V$-derivative vanishes because the mixed source at that order is supported only in the original intervals. Thus on the observer

```math
T\phi=-\frac{\alpha\epsilon^3}{4 R_*}\sum_i n_i K_i(\tau/2)+O(\epsilon^5),
```

where the kernels are

```math
\begin{aligned}
K_i(z)&=\int\left(\frac{E(x)\psi_i(x)}{(x-z)^3}
-\frac{\psi_i(x)^3}{(x-z)^4}\right)dx\\
&=\int\frac{w_i(x)}{(x-z)^3}dx,\qquad
w_i=E\psi_i-\psi_i^2\psi_i'.
\end{aligned}
```

The second expression is integration by parts with no boundary term. Substitution of proper time changes only higher orders. Each $`w_i`$ is nonzero, since at a nonzero interior extremum of $`|\psi_i|`$ the derivative vanishes and $E>0$.

Consequently the normalized observable is

```math
Y(\tau,G)=\frac{16R_*^2}{\alpha^3\epsilon^6}\mathrm{Ric}(T,T)
=\sum_{i,j} G_{ij}K_i(\tau/2)K_j(\tau/2)+O_{C^1(G)}(\epsilon^2).
```

For the estimate on the entire parameter box use the coefficient expression $`\alpha\mu\langle TF,TF\rangle_G`$ before taking the expansion. Since $TF=0$ there at $`\mu=0`$, smooth dependence makes $TF$ equal to $`\mu`$ times a smooth function. This justifies division by $`\epsilon^6`$ and avoids choosing a differentiable factorization of singular Gram matrices.

## 4. Why the time record separates the angles

**The $m$ distinct products $`K_iK_j`$ with $`i\lt j`$ are linearly independent on every open early interval.** To see this, extend the kernels to complex $z$ away from the support intervals. Two integrations by parts give

```math
K_i(z)=\tfrac12\int\frac{w_i''(x)}{x-z}dx.
```

At a real $s$, the difference of the values at $s+iy$ and $s-iy$ tends as $`y\downarrow0`$ to $`i\pi w_i''(s)`$. This follows by substituting $x=s+yu$ in the difference and using $`\int_{\mathbb R}(1+u^2)^{-1}du=\pi`$. This jump is nonzero on an open subinterval because a nonzero compactly supported smooth function cannot be affine.

A linear relation among the products holds throughout the connected complement of all the intervals by analytic continuation. Take its jump on interval $i$. All other kernels are holomorphic across that interval. Thus $`\sum_{j\ne i} a_{ij}K_j`$ vanishes on a real open interval, with $`a_{ij}`$ the symmetric list of coefficients. This sum extends across interval $i$, so the identity theorem applies again. Its jump on each remaining interval forces the corresponding coefficient to vanish. Repeat for each $i$.

As a result the vectors of product evaluations span $`\mathbb R^m`$, and the analytic evaluation determinant is nonzero for an open dense set of $m$ times. Subtract the known diagonal term in the leading formula. The remaining linear map in the off-diagonal entries has a positive smallest singular value. On the entire convex box the error has Lipschitz constant $`O(\epsilon^2)`$ by section 2. Choose $`\epsilon_0`$ so this is below half that singular value, in the same norms. The triangle inequality gives both bounds in section 1. This last step is needed to tell arbitrarily close Gram matrices apart at **one fixed nonzero amplitude**.

## 5. Fewer samples when the number of components is small

One can replace $m$ by $`\min(m,2p+1)`$ for generic times, where $`s=\min(d,N)`$ and $p=N(s-1)-s(s-1)/2$. In particular $4N-5$ samples suffice for $d=3$, $`N\ge3`$, even when there are more unknown pairwise angles.

Here is the dimension argument. The set of rank-at-most-$`d`$ Gram matrices with unit diagonal is compact and semialgebraic. Its rank-$`s`$ stratum has dimension $p$ by counting $N$ unit vectors in $s$ dimensions and quotienting by the free orthogonal action on spanning lists. Lower rank strata have no higher dimension. The closure of the normalized differences of distinct Gram matrices is a compact semialgebraic subset of the unit sphere of dimension at most $2p$, by taking the image of the pairs and then the closure. Compare the [secant direction argument of Birbrair, Fernandes and Jelonek](https://arxiv.org/pdf/2001.00753#page=9).

Every such direction gives a nonzero analytic function of time by section 4. Hence [Amir et al., finite witness theorem A.2](https://arxiv.org/pdf/2306.06529#page=14) gives generic $2p+1$ evaluations avoiding simultaneous zero on the entire set. The theorem applies on an open interval to the analytic function of direction and time restricted to this semialgebraic set. Compactness makes the minimum norm of these evaluations strictly positive and the good tuples open. The same perturbation argument proves the finite-amplitude bounds, now on the physical Gram matrices.

## 6. What happens to the six-arrow pair?

For the [geometric train](angles.md#4-explicit-six-arrow-counterexample) put $`\zeta=1/q`$ and let $`v(t)=(1,t,\ldots,t^5)^\top`$. On a pulse dilated by $q^i$, $`\psi_i`$ scales by $q^i$ and the earlier pulses contribute $`E_*(\infty)(q^i-1)/(q-1)`$ to $E$, where the star refers to the original pulse. Thus with $`K=(K_i)`$,

```math
K(0)=c\,v(1)-l\,v(\zeta),\qquad
K'(0)=c_1 v(\zeta)-l_1 v(\zeta^2).
```

Here $`l=E_*(\infty)\int\psi_*(x)x^{-3}dx/(q-1)`$, $`c=K_0(0)+l`$ and $`l_1=3E_*(\infty)\int\psi_*(x)x^{-4}dx/(q-1)`$. Both $`c,l_1`$ are strictly positive for the nonnegative bump by the original positive mass integral. The exact value of $`c_1`$ drops out.

The Gram difference $W$ kills $`v(\zeta)`$. The derivative in $`\tau`$ of the leading normalized difference at zero is therefore $`-c l_1 v(1)^\top Wv(\zeta^2)`$. The mixed product is nonzero. For $`Z_\pm(t)=(1\pm i t^3)B(t)`$ it equals $`-2(1-\zeta^6)\Im(B(1)\overline{B(\zeta^2)})`$, since the axial parts cancel. Here $`B(t)=(t-\zeta)[1+i(t+\zeta)]/2`$, so the two complex factors have different directions. The remainder estimate with one time derivative proves separation for all sufficiently small positive amplitudes. This is a change in local tidal acceleration, not a direct measurement of an internal coordinate.

## 7. Reproduction

Run `python3 -I -B metric/check_movie.py`. For an explicit finite-smoothness test on $[1,2]$ the [script](check_movie.py) integrates Taylor coefficients as rational numbers, checks the two kernel expressions, certifies rank 15 of the first 15 product coefficient rows by reduction modulo two primes and checks the first derivative contrast. See the [output](movie_results.txt). The test concerns leading coefficients. The nonlinear error bound and generic time choices are analytic arguments.

The inverse problem here holds the gravitational law fixed and recovers directions of prepared matter waves. For a distinct inverse question, determining a spacetime through active measurements, see [Kurylev, Lassas, Oksanen and Uhlmann](https://arxiv.org/abs/1406.4776).
