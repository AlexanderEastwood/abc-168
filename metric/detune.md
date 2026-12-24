# How quickly does an exact curl signal disappear when the boost changes?

Keep the [square wave example](pell.md#2-one-fixed-model-with-unbounded-orders) with $p=1$, $K=1/2$ fixed. Change either the length or the direction of the axial unit boost. Exact resonances can still occur arbitrarily close to it. Yet on a common transverse interval, if the outer signal is bounded then every fixed interior derivative of the curl tends to zero faster than any power of the change. The sharp exponents differ for changing strength and changing direction.

## 1. The measured component

Use [the same chart with a general boost vector](early.md#1-what-is-counted), a central leaf and no harmonic profile. At an event let $`E_1,E_2`$ be the angular Ricci frame dual to $`dX_1,dX_2`$. The vertical part of its bracket is $`W=C\partial_t`$. This tensor is null or zero. For a timelike observer in the setting fiber with unit velocity
```math
U=\frac{\partial_s+(1+F/2)\partial_t}{\sqrt2},
\qquad F=-Kt^2+C^2/(4K),
```
we have $g(U,U)=-1$ and $`g(W,U)=-C/\sqrt2`$. These identities use the vertical metric $`-2\,ds\,dt+F\,ds^2`$. Thus the scalar contractions of the wave tensors alone can miss a signal that an observer with a specified velocity can read.

Write $`\|C(s)\|_2`$ for the root mean square of this profile over the angular torus, at a fixed transverse chart position. This is a comparison using the stated frames and chart. It requires no simultaneity interpretation of a null coordinate. A constant relabelling $`s'=\lambda s`$, $`t'=t/\lambda`$ scales the corresponding profile by $`1/\lambda`$ and leaves the ratio of two norms unchanged.

## 2. A sharp bound

Take $R>0$ inside the domain and $`0\lt r<1`$. With the boost vector $`\eta`$ and $`a=|\eta|^2`$, the integer lower bound $Q$ for $q=j+1$ is as follows.

| Change from $`\eta=(1,0)`$ | $Q$ |
|---|---|
| Same direction, $`0\lt a<1`$ | $`\lceil 1/\sqrt{1-a}\rceil`$ |
| Same direction, $a>1$ | $`\lceil\sqrt{2/(a-1)}\rceil`$ |
| $a=1$, direction turned by $`\theta`$, $`\sin\theta\ne0`$ | $`\lceil\sqrt{1+8/\sin^2\theta}\rceil`$ |

For $`0\le s\le rR`$ we have
```math
\boxed{\ \|C(s)\|_2\le r^{Q-1}\|C(R)\|_2.\ }
```
Every row attains equality at $s=rR$ along an infinite sequence approaching the original boost. Each of these nearby boosts still allows arbitrarily high curl powers. At the original boost itself a single $q=3$ wave retains a fraction $r^2$.

Indeed each coefficient of angular frequency $`\sqrt2(u,v)`$ is a single power $s^{q-1}$, where $(u,v)$ is an integer pair perpendicular to $`\eta`$ and
```math
a q^2=1+2(u^2+v^2).
```
For the first two rows $u=0$. Below unit strength $q^2-2v^2$ is an integer at least 2. Above unit strength this integer is at most $-1$, since zero is impossible. For the third row $q$ is odd, and reduction modulo eight forces both $u,v$ even. The central leaf rules out $q=1$. Thus $`|u|=\sqrt{u^2+v^2}\,|\sin\theta|\ge2`$. This proves all three bounds on $q$. Orthogonality of the angular Fourier terms proves the norm inequality, including for smooth infinite sums.

For the derivative $`\partial_s^h\partial_X^\nu C`$ the same argument bounds its angular norm by
```math
R^{-h}|\eta|^{|\nu|}
\sup_{q\ge Q} q^{h+|\nu|} r^{q-1-h}\,\|C(R)\|_2 ,
```
once $Q>h$. For fixed $`r,h,\nu`$ the supremum is attained at $Q$ once $Q$ is large. This gives the stated rapid decay in root mean square at each fixed derivative order. Without a common outer amplitude bound this argument supplies only a relative estimate.

## 3. Attainment

Use $T$ from the [middle recurrence](ladder.md#1-the-same-integer-matrix). Choose a single real sinusoid with the indicated frequency.

* Below unit strength take $(q,v)=T^n(2,1)$, so $q^2-2v^2=2$, and $a=1-1/q^2$.
* Above unit strength take $(q,v)=T^n(1,1)$ with $`n\ge1`$, so $q^2-2v^2=-1$, and $a=1+2/q^2$.

Here and below $T^n$ acts on columns. In both cases $2/a$ is rational with an odd exponent of two because the denominators $q^2-1$ and $q^2+2$ in $2/a$ are odd in their respective rows. The [nonsquare criterion](pell.md#4-which-fixed-rates-permit-unbounded-orders-of-curl) therefore gives unbounded allowed powers.

For the turn let $(x,y)=T^n(1,0)$ with $`n\ge1`$. Take $q=3x$, $(u,v)=(2,3y)$ and $`\eta=(v,-u)/\sqrt{u^2+v^2}`$. These satisfy the equation and attain $Q=q$ as $`\theta`$ tends to zero. The primitive frequency direction is $(u,v)/2$ since $y$ is even. In that direction the coefficient of $m^2$ in the normalized Pell equation is $(q^2-1)/4$. It is an integer and cannot be a square since $q^2-(2z)^2=1$ has no solution with $q>1$. Thus the same criterion applies.

Run `python3 -I -B metric/check_detune.py` for [exact checks](check_detune.py) and [results](detune_results.txt).
