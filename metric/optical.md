# Can a symmetric sharing cost detect rotation?

Send a signal around three stations, once in each direction. Average the two return times. The average necessarily loses which direction was faster. In a smooth stationary spacetime, however, it can still reveal **how strongly the paths bend**. The effect is cubic in the separation. Measuring the direction of the difference as well gives a more sensitive, quadratic test.

**In three spatial dimensions, the averages also determine stationary tidal forces.** With perfect data throughout a region one can test the vacuum Einstein equation there. Yet even exact readings on any finite set of stations can miss arbitrary changes to the tidal forces at those very stations. [Section 6](#6-a-gravity-test-from-the-averages-alone) gives a direct construction.

See the [static vacuum example and three-beam test](invisible.md), the [finite experiment with errors](finiteclock.md) and the [explicit vacuum test using averages](vacuumtest.md) for refinements.

The input is a family of clocks and propagation experiments. The arithmetic controls how many labels one wants to share. It supplies no clocks, signal law or identification of tensor costs with travel times.

## 1. What counts as a distance

Let $d(x,y)$ denote the earliest travel time from $x$ to $y$ in a stationary network, with directed delays. Assume it is finite, positive off the diagonal and satisfies the triangle inequality. Waits and processing can be made negligible. Define

```math
 S(x,y)=\frac{d(x,y)+d(y,x)}{2},\qquad
 L(x,y,z)=d(x,y)+d(y,z)+d(z,x).
```

The same leg time has a quantum test in the ideal channel model. At $x$ inject an arbitrary unknown state. Require the basis encoding $`|j\rangle\mapsto |j\rangle_x|j\rangle_y`$ on the two outputs, including coherent superpositions. This does not clone the input. Take a reference $R$ maximally entangled with the input on $`Q\ge2`$ levels. If the input cannot yet influence $y$, the unconditional state on $R,y$ is $`I_R/Q\otimes\rho_y`$ by absence of signaling. Even with later selection, the unnormalized common-label diagonal $`P_j`$ is at most $`\langle j|\rho_y|j\rangle/Q`$. For probability of success $p$ and accepted overlap $F$ with the ideal encoded reference state, positivity and Cauchy–Schwarz give

```math
 QpF\le \left(\sum_j\sqrt{P_j}\right)^2\le1 .
```

Hence crossing $pF>1/Q$ certifies causal influence under the stated independence of the injected input from all resources. Ideal maximally entangled links and instantaneous local operations reach $pF=1$ along a fastest path. Apply a controlled modular addition onto a fresh zero at $x$ and [teleport](https://doi.org/10.1103/PhysRevLett.70.1895) that register along the path, sending each correction by the allowed classical channel. If only an infimum exists use arbitrarily close paths. There is no need for intermediate sites to keep copies. See [encoding at all sites](encoding.md) for the harder target.

A classical pulse can probe the same delay. A triangle return consists of three **successive** fastest legs with the next leg triggered by arrival, or their separately measured sum in a common time coordinate. We assume this relay protocol. A prearranged return requiring no dependence on the intermediate arrivals would not measure $L$.

## 2. A clock at only one end of each trip

Each stationary clock at $x$ measures $`N_x`$ times the elapsed coordinate time, with unknown positive rate and arbitrary offset. Write $`\tau_x(y,z)=N_x L(x,y,z)`$ for its round-trip reading. The cyclic rotations of a trip have the same coordinate duration. For a fixed $`b=\log_2 Q>0`$ store just

```math
 W_x(y,z)=\frac b4[\tau_x(y,z)+\tau_x(z,y)]
 =N_x\frac b2[S(x,y)+S(y,z)+S(z,x)] .
```

This normalization is deliberate. $S$ is a metric, so each triple separately has a planar realization, allowing collinear triples. The right side divided by $`N_x`$ is exactly the [ATG diagonal cost](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L175-L204) for that triangle and label. There is no assumption that all stations embed simultaneously in one plane. The [phase-only sign experiment](overlap.md) gives $b=3k$ with $k$ the minimum number of retained directions. Two records always driven together need no direction in that test. For $k=0$ the tensor reading vanishes and carries no timing information. One may always time ordinary signals separately.

Assume readings for all distinct triples based at each of their three stations. Then

```math
 \frac{W_x(y,z)}{W_y(z,x)}=\frac{N_x}{N_y}.
```

Choose units of coordinate time by setting $`N_o=1`$ at one reference station. After dividing by $`bN_x`$, the [five-station inversion](costsphere.md#3-why-five-stations-suffice) recovers all of $S$ given at least five stations. It uses only the linear semiperimeter identity. Each trip uses one clock and its offset cancels.

Keeping the two directions separately gives strictly more information. On at least five stations, two directed delay tables with identical calibrated oriented triangle sums have the same $S$. Their difference $h$ is antisymmetric with zero triangle sums, so with $f(x)=h(o,x)$ one has

```math
 \boxed{h(x,y)=f(y)-f(x).}
```

Conversely this change leaves all return times invariant whenever the shifted delays remain admissible. For the related orientation test see [Sabau, Shibuya and Shimada, Propositions 2.9–2.10](https://publi.math.unideb.hu/paper/1852/download/#page=7). This is the ambiguity of local clock synchronization. A reversal $`d(x,y)\mapsto d(y,x)`$ always preserves $W$ but can change oriented sums.

## 3. The stationary geometry assumption

Now assume a smooth, connected space of stationary sites with known spatial coordinates. We have exact readings at all sites, or densely with continuous extension. Use units with light speed one. Assume the spacetime metric has the form

```math
 g=N(x)^2\left[-(dt-\beta)^2+a\right],\qquad
 N>0,\qquad |\beta|_a<1,
```

where $a$ is a Riemannian metric and $`\beta`$ is a spatial one-form, all independent of $t$. We assume free propagation along fastest future causal curves. A spatial path with velocity $v$ requires at least the time integral of

```math
 \mathcal F(x,v)=\sqrt{a_x(v,v)}+\beta_x(v).
```

Equality follows by lifting it to a null path, so $d$ is the directed distance of this Randers metric. The stationary clock rate really is $N$. These are the standard [stationary optical and magnetic descriptions of Gibbons, Herdeiro, Warnick and Werner](https://arxiv.org/pdf/0811.2877#page=9). For $`|\beta+df|_a<1`$ the change $t'=t+f(x)$ sends $`\beta`$ to $`\beta+df`$ and $d(x,y)$ to $d(x,y)+f(y)-f(x)$. See also [Minguzzi on clock synchronization and curvature](https://arxiv.org/pdf/gr-qc/0204063#page=3).

With all oriented returns, the finite table argument therefore recovers the entire stationary metric **up to synchronization**, in the chosen units. Indeed
```math
 \lim_{s\downarrow0}\frac{d(x,\gamma(s))}{s}=\mathcal F(x,\dot\gamma(0))
```
for a smooth curve starting at $x$. Locally one can sandwich the length by the frozen norm at $x$ times $`1\pm\epsilon`$ in a small ball. Leaving it costs a fixed positive amount, while a straight coordinate segment costs $O(s)$. Taking the even part in velocity gives $`\sqrt a`$, and the odd part gives $`\beta`$. The potential relating two tables is smooth locally by using a nearby fixed base point away from the diagonal, where the short directed distances are smooth. These local choices differ by constants. This conclusion uses interior data. [Boundary determination for a closed one-form](https://arxiv.org/abs/2010.11484) has different hypotheses.

## 4. What survived averaging?

From symmetric $S$ alone the first-order limit still determines $a$. Put $`\Omega=d\beta`$ and define the skew linear map $Y$ at $x$ by
```math
 a(Yu,h)=\Omega(h,u).
```
Here $d$ acting on a form denotes the exterior derivative. The return time has the following third-order expansion for an $a$-unit vector $v$, small $r>0$ and $`y=\exp_x^a(rv)`$.

```math
 \boxed{S(x,y)=r-\frac{r^3}{24}|Yv|_a^2+O(r^4).}
```

The reference length $r$ uses the recovered metric $a$, so curvature of the background Riemannian distance is already included. The coefficient need not be present if one forces both signals down exactly the same prescribed path.

### Derivation

Use $a$-normal coordinates at $x$ and the locally minimizing $`\mathcal F`$-arc from $x$ to $y$, parameterized at unit $a$-speed on $[0,s]$. Smooth, strictly convex Randers geometry gives a short minimizing arc in a normal neighborhood. The first variation of length plus the one-form integral gives $`\nabla_{\dot\gamma}\dot\gamma=Y\dot\gamma`$. Write $`u=\dot\gamma(0)`$. Taylor expansion at the origin gives

```math
 rv=su+\tfrac12s^2Yu+
 \tfrac16s^3\big((\nabla_u Y)u+Y^2u\big)+O(s^4).
```

The connection coefficients vanish there. Their first derivative contracted with three copies of $u$ vanishes as well, since radial lines are geodesics. Squaring, the skew derivative drops out and $`a(u,Y^2u)=-|Yu|^2`$. Thus
```math
 r^2=s^2-\tfrac1{12}s^4|Yu|^2+O(s^5),\qquad
 s=r+\tfrac1{24}r^3|Yv|^2+O(r^4).
```

Let $c(t)=trv$ be the radial segment, $`0\le t\le1`$. The displacement from it is
```math
 H(t)=\gamma(st)-c(t)=\tfrac12r^2(t^2-t)Yv+O(r^3)
```
also in first derivative. Vary the segment through $c+qH$ for $`0\le q\le1`$. The endpoints stay fixed, so the change in its one-form integral is
```math
 \int_\gamma\beta-\int_c\beta
 =\int_0^1\int_0^1\Omega_{c+qH}(H,c'+qH')\,dt\,dq
 =-\tfrac1{12}r^3|Yv|^2+O(r^4).
```

Adding the arc length yields $`d(x,y)=r+\int_c\beta-r^3|Yv|^2/24+O(r^4)`$. Reversing a path is equivalent to replacing $`\beta`$ by $`-\beta`$ in the forward problem. The radial integral cancels and the square survives, proving the formula.

### What the coefficient determines in three spatial dimensions

The data give the quadratic form $`v\mapsto |Yv|^2`$ by homogeneity and its matrix $`K=Y^*Y`$ by polarization. In an oriented orthonormal frame write $`Yv=B\times v`$. Then

```math
 BB^{\mathsf T}=\tfrac12\mathrm{tr}(K) I-K .
```

Thus the strength and axis of the field are fixed, including its zeros. Two smooth candidates agree up to one overall sign on each connected component where the field is nonzero. On a simply connected region where the field is nowhere zero, the two possibilities for the one-form are $`\beta+df`$ and $`-\beta+df`$. When the field vanishes everywhere, only a potential remains there under the same topological assumption. These conclusions use labelled stations. They do not require an orientation choice to recover the axis.

One small oriented triangle can resolve the sign in a nonzero component. In normal coordinates put $y=ru$, $z=rv$, with the origin at $x$. The signed reading satisfies
```math
 \frac{\tau_x(y,z)-\tau_x(z,y)}{N_x}
 = r^2\Omega_x(u,v)+O(r^3).
```
Indeed the directed difference on each leg equals twice the radial one-form integral up to $O(r^3)$, using the expansion at that leg's starting point. The three Riemannian segments enclose a triangle with leading oriented area bivector $`r^2 u\wedge v/2`$. Stokes' theorem gives the result. Choose $u,v$ with nonzero contraction. This curvature concerns the time connection, so the experiment by itself does not identify an electromagnetic field or a nonabelian gauge interaction.

## 5. A solvable example and a limit

In a small Euclidean disk centered at the origin set $N=1$, $`\beta=\omega(x\,dy-y\,dx)/2`$ with $`\omega>0`$ and disk radius less than $`2/\omega`$. For sufficiently close interior sites at separation $r$, put $`\theta=\arcsin(\omega r/2)`$. The unit-speed minimizing path bends along the short circular arc of radius $`1/\omega`$ through central angle $`2\theta`$. The arc has length $`2\theta/\omega`$. Relative to the chord the one-form integral subtracts $`\omega`$ times the circular segment's area $`(\theta-\sin\theta\cos\theta)/\omega^2`$. Thus

```math
 S(r)=\frac{\theta+\sin\theta\cos\theta}{\omega}
 =r-\omega^2r^3/24+O(r^5).
```

On a triangle the forward minus reverse time is exactly $`2\omega`$ times its oriented Euclidean area in this short-arc regime. Replacing $`\omega`$ by $`-\omega`$ flips that difference and leaves every symmetric cost unchanged.

**What if all clocks are omitted?** Coordinate propagation times depend only on $`a,\beta`$. With flat $a$ in three dimensions and $`\beta=0`$, both $N=1$ and $`N=e^{\kappa x^1}`$ have the same light travel times in these coordinates. The first spacetime is flat. The second has scalar curvature $`-6\kappa^2 e^{-2\kappa x^1}`$ in the convention of positive scalar curvature on the round sphere, by conformal rescaling of the flat metric. Proper return readings distinguish them through $N$. Deriving a dynamical law for $`N,a,\beta`$ would require additional input. The timing experiment reconstructs geometry within an assumed stationary model.

## 6. A gravity test from the averages alone

In three spatial dimensions, exact, dense **clock-weighted averages** $W$ can decide whether the metric satisfies the vacuum Einstein equation for any specified cosmological constant in this stationary model. The data need no indication of which circuit was faster. This tests a proposed equation. It does not select the equation.

Here is a direct observable. Put $`u=\log N`$ and $K(X,Z)=a(YX,YZ)$. Let $`T=\partial_t`$, and lift spatial vectors horizontally by $`X^h=X+\beta(X)T`$. In an $a$-orthonormal frame the tidal matrix measured by the stationary observer is

```math
 \boxed{\begin{aligned}
 \mathcal E(X,Z)&=g(R(X^h/N,T/N)T/N,Z^h/N)\\
 &=N^{-2}\left[\nabla_a^2 u-du\otimes du+
 |du|_a^2 a + K/4\right](X,Z).
 \end{aligned}}
```

We use $`R(X,Z)=[\nabla_X,\nabla_Z]-\nabla_{[X,Z]}`$. This matrix gives minus the relative acceleration per separation of momentarily comoving free particles. The tidal formula is classical. In [Costa and Natário, equations (69)–(70)](https://arxiv.org/pdf/1207.0465#page=26) take $h=N^2 a$, $`\Phi=u`$ and $`A=\beta`$. Then [their equation (120)](https://arxiv.org/pdf/1207.0465#page=36) gives the expression above. Indeed the lapse terms in the spatial coordinate frame are $`\nabla_h^2 u+du\otimes du=\nabla_a^2u-du\otimes du+|du|_a^2a`$. The rotation term is $`N^2\Omega_{ik}h^{kl}\Omega_{jl}/4=K_{ij}/4`$. Passing to physical unit vectors divides by $N^2$. The link to the experiment is that even the unsigned cubic timing coefficient suffices for $K$.

**Rotation alone can give a false impression of gravity.** Write flat spacetime in Cartesian coordinates rotating with angular frequency $w$ about the third axis. On $`w^2(x^2+y^2)<1`$, one has $N^2=1-w^2(x^2+y^2)$ and $`\beta=w(x\,dy-y\,dx)/N^2`$. At the origin $a=I$, $du=0$ and $`K/4=w^2\mathrm{diag}(1,1,0)`$. The lapse Hessian is its negative. The tidal matrix vanishes despite a nonzero cubic deficit.

**Why the full vacuum test works.** Compare any two candidate metrics with the same averages. At a point where $`K\ne0`$, on a sufficiently small ball the one-forms differ by a potential after possibly changing the sign of one of them. Where $K$ vanishes on an entire neighborhood, both one-forms are locally exact. In either case the metrics are locally isometric by $`t\mapsto\pm t+f(x)`$, preserving the stationary time axis up to reversal. These neighborhoods form a dense open set. The nonnegative scalar

```math
 \big\|\mathrm{Ric}_g-\Lambda g\big\|^2_{g+2U^\flat\otimes U^\flat},
 \qquad U=T/N ,
```

uses the positive definite metric obtained by reversing the sign on the time axis. It agrees throughout that dense set and hence everywhere by continuity. It is zero exactly where the vacuum equation holds. This avoids cancellations possible in an indefinite contraction. No global choice of rotation sign is required.

**No finite station set has this power without extra hypotheses.** Start in flat spacetime with $a=I$, $`\beta=0`$ and $N=1$. Pick any one sampled station $q$. For an arbitrary symmetric matrix $H$ choose a smooth cutoff $`\chi`$ equal to one near $q$ and supported away from every other station. Change just the lapse to

```math
 N(x)=\exp\!\left(\tfrac12\chi(x)(x-q)^{\mathsf T}H(x-q)\right).
```

All coordinate light travel times are unchanged. All sampled clock rates are still one, even at $q$. Thus every triangle reading, **including its orientation**, agrees exactly. Yet the tidal matrix at $q$ is now $H$. One can even prescribe the matrices independently at all the finitely many stations by using disjoint supports. These modified geometries are competing kinematic models with no imposed field equation.

Run **python3 -I -B metric/check_optical.py** for [the checks](check_optical.py) and [recorded values](optical_results.txt). No priority claim is made.
