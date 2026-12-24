# What survives a change of frame or a finite cover?

In the [constant-radius curl chart](early.md#1-what-is-counted), the boost is measurable by angular transport around the central torus even when transport depends on the path. This removes a possible coordinate ambiguity. It also gives a test on the couplings alone. **Any two different allowed curl powers force**
```math
S=Kp=\sqrt{(\kappa\sigma)^2-2\Lambda\kappa\gamma}\ \in\mathbb Q .
```
The test survives every finite Clifford cover and every boost direction. When $S$ is rational, boosts supporting unbounded orders exist densely on each fixed cover and form a set of measure zero. Requiring the specific middle recurrence in primitive spatial labels imposes more.

## 1. Measuring the boost

Use physical angular coordinates $`X=(X_1,X_2)`$, fixed setting, and the [curl construction](pell.md#1-the-mass-term-in-the-mode-equation) with $`\alpha X_1`$ replaced by $`\eta\cdot X`$. The angular Ricci plane has frame
```math
E_i=\partial_{X_i}+s\eta_i\partial_s+(A_i-t\eta_i)\partial_t,\qquad
(A_1,A_2)=(-D_2 C,D_1 C)/(2K),
```
where $`D_i=\partial_{X_i}+\eta_i(1+s\partial_s)`$. The curl $C$ vanishes at $s=0$ so the central torus is a leaf, and $`A_i(0,X)=0`$. The vertical part of $`[E_1,E_2]`$ is $`C\partial_t`$.

Follow the angular plane over a prescribed path of the torus, using the setting coordinates to specify its lift from a nearby point. This is an ordinary differential equation on the two vertical coordinates. The derivative of the return to a small fiber section along a loop of period vector $`\ell`$ has form
```math
\begin{pmatrix}e^{\eta\cdot\ell}&0\\ *&e^{-\eta\cdot\ell}\end{pmatrix}.
```
Indeed the first component obeys $`ds=s\eta\cdot dX`$ and the homogeneous part for $t$ is $`dt=-t\eta\cdot dX`$. The omitted term can be path dependent for a first-order curl. Neither commutation of the full maps nor a foliation off the torus is assumed.

A change of transverse coordinates conjugates the derivative. The logarithm of its spectral radius gives $`|\eta\cdot\ell|`$. Its square on the two generating loops and their concatenation determines the rank-one form $`\eta\otimes\eta`$ by polarization, hence the boost covector up to sign. The measured flat metric gives its length. Relabelling the period basis changes only the components of the form. The value $-K$ is the lower Ricci eigenvalue, and $p$ compares the angular metric with the pullback setting metric. This uses the setting and metric together.

## 2. A coupling obstruction independent of the cover

In axes adapted to the two Clifford circles, the period lattice of any connected finite cover has form $`\sqrt{2p}\pi M\mathbb Z^2`$ with $M$ an integer matrix of nonzero determinant. Its angular frequencies are $`\sqrt{2/p}\,v`$ with $`v\in M^{-\top}\mathbb Z^2`$, a rational lattice containing $`\mathbb Z^2`$. For a nonuniform mode,
```math
v\perp\eta,\qquad a q^2=2(S+|v|^2),\quad a=p|\eta|^2,\quad q=j+1 .
```
The second identity holds also for a uniform mode. Two distinct $q$ force both $a$ and $S$ rational by subtraction. The displayed formula for $S$ follows by squaring $`Kp=\kappa\sigma+\kappa\gamma/p`$ and using $`\Lambda p+\kappa\sigma+\kappa\gamma/(2p)=0`$. Thus at fixed positive $`\kappa,\sigma,\gamma`$, only countably many negative $`\Lambda`$ allow two powers, even if both the cover and the boost can be selected freely.

Conversely let $S$ be positive rational and fix a cover. Choose any primitive dual direction $w$ in the rational lattice and write $v=m w$, $`N=|w|^2`$, $c=S/N$. To approximate any target $`a_0>0`$ along the perpendicular boost direction, take large $q$ and $m$ the nearest integer to $`q\sqrt{a_0/(2N)}`$. Then
```math
a=2N(m^2+c)/q^2\longrightarrow a_0 .
```
For all large $m$, $m^2+c$ is not a rational square. Indeed write $c=u/d$ with positive integers $u,d$. If $m^2+c=z^2$ with $z$ rational and positive, then $dz$ is an integer since its square is integral, and $(dz-dm)(dz+dm)=ud$ allows only finitely many $m$. Hence $2N/a=q^2/(m^2+c)$ is rational nonsquare, and the constructed pair gives a seed for [unbounded orders](pell.md#4-which-fixed-rates-permit-unbounded-orders-of-curl).

The available directions are dense since the lattice contains the integer vectors. A nonuniform mode fixes the boost up to sign once $v,q$ and the physical parameters are fixed. Thus the set of boosts permitting unbounded orders is countable, dense and of planar measure zero. In particular a continuous change of boost on a connected interval, with fixed physical parameters and cover, cannot retain even one nonuniform mode at every point unless the boost is constant. This last conclusion uses countability of the set permitting one nonuniform mode, and remains valid for irrational $S$.

## 3. When can a cover display the exact middle recurrence?

The specific pairs $(q,m)=(3,2),(17,12)$ with $m$ measured in units of a primitive dual frequency force $a=2S$ and $N=2S$. Conversely those equalities give the entire [middle recurrence](ladder.md). If one may choose the cover as well as the boost, this can happen exactly when
```math
2S=\frac{u^2+v^2}{d^2},\qquad u,v\in\mathbb Z,\quad \gcd(u,v)=1,\quad d\ge1\text{ integral}.
```

Indeed write a primitive dual vector as $w=(u,v)/d$ with minimal positive denominator. If $`g=\gcd(u,v)>1`$, then $g$ is coprime to $d$. Take an integer $h$ with $`hg\equiv1\pmod d`$. Then $hw-w/g$ is integral, so $w/g$ belongs to the dual lattice, a contradiction. Conversely extend the primitive integer pair to an integer basis $((u,v),z)$ by Bézout. The lattice with basis $((u,v)/d,z)$ contains $`\mathbb Z^2`$ and has $w$ as a primitive vector. Its dual under the ordinary integer pairing is a finite-index sublattice of $`\mathbb Z^2`$, giving the required cover. For example $S=3/2$ passes the rationality test yet fails this stronger one, since $u^2+v^2=3d^2$ forces both entries divisible by three.

A change of cover and a mere relabelling of a fixed torus have different effects. If an initial torus has the exact middle sequence, passage to a further finite cover replaces its primitive $w$ by $w/e$ for a positive integer $e$. The new equation is $q^2-2(m/e)^2=1$. Since $(m/e)^2=(q^2-1)/2$ has reduced denominator dividing two, $m/e$ is an integer. Thus there are no new curl powers or physical frequencies at that fixed boost, though the label $m$ is multiplied by $e$. In contrast, optimizing over boosts again on a new cover can change the [earliest two powers](early.md#3-the-exact-interval-and-its-limits).

Run `python3 -I -B metric/check_transport.py` for [exact checks](check_transport.py) and [results](transport_results.txt).
