# Hidden waves at an irrational boost

For the [integrable wave family](boost.md), an irrational boost ratio excludes every nonzero smooth wave. Here we keep **the same irrational boost, torus, matter constants and compact central leaf** throughout an infinite family of exact solutions. The angular planes are allowed to fail integrability away from that leaf. The possible waves now include a sequence indexed by Pell's equation.

For every finite order $N$, two metrics in this one fixed model agree through order $N$ on the whole central torus and differ in every neighborhood of it. Their setting and gauge fields agree, and so do all joint scalar polynomial contractions of every finite order, including away from the torus. In fact the integrability failure here can be detected by a tensor formed from Ricci and its first derivative. Its Lorentzian norm squared can still be zero.

The result assumes the Einstein–Hopf equations with negative cosmological constant. The powers arise from the boundary conditions and the coupling choice. They make no selection claim for the A, B and C matrices.

For the [exact relation to the three arithmetic moves](ladder.md), see the recurrence for the positive powers and their spatial frequencies.

## 1. The mass term in the mode equation

Use the [constant-radius null wave equations](null.md#5-waves-in-the-constant-branch) with physical angular coordinates $X,Y$ and $K>0$. On the cover let
```math
g=-2du\,dv+(-Kv^2+H)du^2+2du(a\,dX+b\,dY)+dX^2+dY^2.
```
A direct construction, for a scalar $c(u,X,Y)$, is
```math
\Delta c=2Kc,\qquad (a,b)=\frac1{2K}(-c_Y,c_X),\qquad
H=\frac{c^2}{4K}+h,\qquad \Delta h=0.
```
The derivatives here hold $u$ fixed. Indeed $`b_X-a_Y=c`$, while
```math
\Delta(c^2/(4K))=c^2+|\nabla c|^2/(2K)=c^2+2K(a^2+b^2).
```
This accounts for the entire nonlinear source in the temporal equation. Conversely the equations in that gauge give exactly this description.

Choose a boost rate $`\alpha>0`$ along $X$ and periods $`L_X,L_Y`$. Use periodic coordinates $`s=e^{\alpha X}u`$, $`t=e^{-\alpha X}v`$, and put
```math
\eta=ds-\alpha s\,dX,\quad \zeta=dt+\alpha t\,dX,\quad
c=e^{\alpha X}C(s,X,Y),\quad h=e^{2\alpha X}B(s,X,Y).
```
Let $C,B$ be real, periodic in the two angular coordinates and smooth on a common connected $s$ interval containing zero in its interior. Define
```math
D=\partial_X+\alpha(1+s\partial_s),\qquad
(A_1,A_2)=(-C_Y,DC)/(2K).
```
Then
```math
g=-2\eta\zeta+(-Kt^2+C^2/(4K)+B)\eta^2+
  2\eta(A_1\,dX+A_2\,dY)+dX^2+dY^2.
```
All field equations hold if and only if
```math
(D^2+\partial_Y^2)C=2KC,\qquad
[(D+\alpha)^2+\partial_Y^2]B=0 .
```
This is a classification within the stated boost chart. We do not assume that every nonintegrable solution admits such a chart.

The $B$ equation has the [previous resonance condition](boost.md#2-why-a-rational-number-appears). For $C$, take a Fourier coefficient of frequency $`(k,l)=(2\pi n/L_X,2\pi m/L_Y)`$. Its possible exponents on either side of $s=0$ are
```math
-1-ik/\alpha\ \pm\ \sqrt{l^2+2K}/\alpha.
```
A smooth coefficient through zero must vanish unless $k=0$ and the positive-sign exponent is an integer $`j\ge0`$. As before, this follows by writing the equation in $`\log|s|`$ and matching derivatives through zero. In that case the coefficient is a single multiple of $s^j$. The allowed modes therefore satisfy
```math
\boxed{\ (j+1)^2\alpha^2-(2\pi m/L_Y)^2=2K.\ }
```
Every finite combination of allowed $C$ modes works, taking the full square of their sum in the metric.

## 2. One fixed model with unbounded orders

Set the radius to one and take the [zero-angle Clifford map](torus.md#2-an-exact-expanding-solution) with $`L_X=L_Y=\sqrt2\pi`$. Choose
```math
\kappa=1,\qquad \sigma=\gamma=1/4,\qquad
\Lambda=-3/8,\qquad K=1/2,\qquad \alpha=1 .
```
These satisfy the constant-radius condition. Now $`\alpha L_Y/(2\pi)=1/\sqrt2`$ is irrational, so $B=0$ is mandatory. Yet the $C$ condition becomes
```math
q^2-2m^2=1,\qquad q=j+1 .
```
Starting with $(q,m)=(3,2)$, replace the pair by $(3q+4m,2q+3m)$. This preserves the left side by multiplication by $`3+2\sqrt2`$, whose norm is one, and makes $q$ unbounded. The first three **positive** powers are $j=2,16,98$. The equation also allows a constant curl at $j=0$, $m=0$. We exclude it from the examples below because a nonzero constant term would prevent the central torus from being a leaf. For a [criterion that determines the boost](early.md), consider two distinct nonuniform powers.

Use the real wave
```math
C=s^j\cos(\sqrt2 m Y),\quad
A_1=\sqrt2 m s^j\sin(\sqrt2 mY),\quad
A_2=(j+1)s^j\cos(\sqrt2 mY).
```
Compare with $C=B=0$. For $j>N$ every metric derivative through order $N$ agrees along $s=0$, in particular on $s=t=0$. At the compact central torus the squared norm of $d(s+t)$ is $-2$. Hence $s+t$ is a time function on a small neighborhood by compactness. A timelike direction keeping $X,Y$ fixed is also available since the $(s,t)$ block is Lorentzian. Only the angular torus is assumed compact.

For the fate of clocks launched at opposite nodes, see [a finite fall with unbounded tides](escape.md).

## 3. How to tell the metrics apart

The larger Ricci eigenplane is the orthogonal complement of the setting fibers. Its frame dual to $dX,dY$ is
```math
E_X=\partial_X+s\partial_s+(A_1-t)\partial_t,\qquad
E_Y=\partial_Y+A_2\partial_t,\qquad
[E_X,E_Y]=C\partial_t .
```
Indeed the bracket coefficient is $`D A_2-\partial_Y A_1=C`$. The central torus is a leaf in every example. Even the linearized transport along its two cycles is unchanged, since $`A_i`$ vanish through first order. In these coordinates the two normal transport maps to first order are $`(\delta s,\delta t)\mapsto(e^{L_X}\delta s,e^{-L_X}\delta t)`$ and the identity. No assumption of a foliation away from this leaf is needed to compare these lifts of the two prescribed paths.

Projection of the displayed bracket to the smaller Ricci eigenplane is tensorial on pairs of angular vectors, since it discards all derivatives of their coefficients within that plane. It can be calculated from the spectral projector of Ricci and its first covariant derivative. For the product it vanishes identically. In the wave it is nonzero on a dense open set and always null when nonzero. Thus there is no isometry of any neighborhood of the central torus to the product.

The setting and both gauge connections are the same functions of $X,Y$ throughout. For scalar polynomial agreement, work locally on the cover, set $`u=u_0+\epsilon U`$ and $`v=v_0+V/\epsilon`$ about the event, and take $`\epsilon\to0`$. The metric converges in all fixed jets there to
```math
-2dU\,dV-KV^2dU^2+dX^2+dY^2.
```
Both mixed terms and the extra $du^2$ term drop out, while the setting and its connections are unchanged. Each scalar has its original value for all $`\epsilon>0`$, so it equals the limiting product value. This is the same [boost limit](null.md#5-waves-in-the-constant-branch) used for local null waves.

The inability to separate these examples extends to every fixed finite derivative order on the leaf, using different examples as the order grows. Within the stated chart the full infinite jet does determine both profiles, by the individual Fourier equations.

## 4. Which fixed rates permit unbounded orders of curl?

The condition has a complete elementary test. Put
```math
d=(2\pi/(\alpha L_Y))^2,\qquad b=2K/\alpha^2>0.
```
The curl exponents are unbounded **if and only if** $d$ is rational but is not a square of a rational number, and there exists at least one integer solution
```math
q^2-dm^2=b,\qquad q\ge1,\quad m\ge0 .
```
In particular a rational boost ratio allows only finitely many curl orders, despite allowing arbitrarily high harmonic orders. Two distinct curl orders already force $d$ and $b$ rational by subtraction. When $d=(A/B)^2$ the positive integer factors $(Bq-Am)(Bq+Am)=B^2 b$ give only finitely many possibilities.

For the remaining case write $d=A/B$ in lowest positive terms and $D=AB$, a nonsquare integer. There are integers $P>1,Q>0$ with $P^2-DQ^2=1$. For completeness, dividing the unit interval into $n$ pieces and comparing the fractional parts of $`0,\sqrt D,\ldots,n\sqrt D`$ gives $`1\le y\le n`$ and an integer $x$ with $`|x-y\sqrt D|\le1/n`$. These give infinitely many distinct positive pairs since $`\sqrt D`$ is irrational. Their norms $x^2-Dy^2$ are nonzero integers bounded in absolute value by $`2\sqrt D+1`$. Keep an infinite subsequence with the same norm $N$ and the same residues $x,y$ modulo $`|N|`$. Divide a larger $`x+y\sqrt D`$ by a smaller one in this subsequence. Multiplying by the conjugate of the denominator shows both quotient coefficients are integers by the residue conditions. Its norm is one and its value exceeds one, giving $P,Q$ as claimed.

Now
```math
(q,m)\longmapsto(Pq+AQm,\ BQq+Pm)
```
preserves $q^2-dm^2$ and strictly increases $q$. This proves the test. The equivalence concerns the curl spectrum and says nothing about which couplings or periods nature selects.

Run `python3 -I -B metric/check_pell.py` for [checks](check_pell.py) and [results](pell_results.txt).
