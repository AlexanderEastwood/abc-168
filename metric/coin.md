# When do independent detectors lose to a shared coin?

Two unknown qubits undergo the same proposed spinor transport. We score only the qubits, with no private notebook or reference. **A shared random choice can strictly improve the best independent performance, even with no communication.** This comparison allows entangled two-qubit inputs and no postselection.

Remove the endpoint unitaries, leaving the target $`L=\mathrm{diag}(1,q)`$ in each slot. Normalize $`L\otimes L`$ on the whole two-qubit state as in the [parallel experiment](parallelclock.md). Let $t=q^2$ be the total ratio of the smallest to largest singular value, and set $E=(1-t)/(1+t)$. For $`0\lt t<1`$ the following threshold is exact.

| Design | Best worst-case trace distance |
|---|---|
| Two independent channels, even different ones, $`t\ge1/2`$ | $E$, attained by identity and certain opposite phases |
| Two independent channels, $`t<1/2`$ | Strictly below $E$ |
| Shared random bit allowed, every $`0\lt t<1`$ | Strictly below $E$ |

The last two rows are strict comparisons with $E$. We do not evaluate their full optima. With a private classical label scored jointly, [no apparatus can beat](boostcost.md#4-joint-controls-and-a-protected-subspace) $E$.

## 1. A certificate for the independent lower bound

Write $`C_1\otimes C_2`$ for the device. Average each channel over diagonal phase changes, undoing each change on the output. The two averages use independent phases and preserve the product form. The target transforms covariantly, so convexity cannot increase the worst error. The averaged channel on slot $j$ has transition probabilities $`f_j`$ from strong to weak and $`d_j`$ from weak to strong. It multiplies the coherence by a complex number of modulus at most $`\sqrt{(1-f_j)(1-d_j)}`$ by complete positivity.

Suppose the error is at most $E$ and set $`d=(d_1+d_2)/2`$, $`f=(f_1+f_2)/2`$. Testing the all-weak input gives

```math
 1-E\le(1-d_1)(1-d_2)\le(1-d)^2,
 \qquad d\le1-\sqrt{1-E}\lt E .
```

Test $`\sqrt{1-x}|00\rangle+\sqrt{x}|11\rangle`$ at

```math
 x=\frac{1}{1+t}+\frac{dt}{1-t^2},\qquad
 c=1-(1-t^2)x=t(1-d),\qquad
 g=\frac{x(1-x)(1-t^2)}c .
```

Since $`d\lt E\le1-t`$, this is an interior input. The target gains strong population $g$. On the two extremal coordinates the matrix $`EI+\mathrm{actual}-\mathrm{target}`$ must be positive semidefinite. Define

```math
 A=E-g+xd^2,\quad B=E+g-x(2d-d^2),\qquad
 R^2=x(1-x)(t/c-1+d)^2.
```

The two diagonal entries are bounded above by $A-(1-x)(2f-f^2)$ and $B+(1-x)f^2$ respectively. This uses the arithmetic mean bound on each product of two transition probabilities or two survival probabilities. The off-diagonal modulus is at least $R$ since the total coherence multiplier has modulus at most $1-d$ and $`t/c\ge1`$. Also $`B\ge A`$ because

```math
 \frac gx=\frac{1-t-d}{1-d}\ge d,\qquad 2d-d^2\le E\le 1-t.
```

Thus the product of diagonal entries is at most $AB$, since the decrease from $A$ is at least the increase over $B$. Necessarily $`AB-R^2\ge0`$.

For $`1/2\le t<1`$ this is impossible if $d>0$. Here is a finite positivity certificate. Substitute

```math
 t=\frac{1+z}{2+z},\qquad d=\frac{1-t}{1+t}\frac{w}{1+w}
```

with $`z\ge0`$ and $w>0$. The polynomial

```math
 (1+w)^5(z+2)^3(2z+3)^5
 \frac{(R^2-AB)c(1+t)^2(1-t)^2}{d^2t}
```

has bidegree $(6,5)$ in $(z,w)$. All its coefficients except the zero constant are strictly positive, including $324$ on $w$. For the degree bound before interpolation put $`L_0=(1-t^2)(1-d)`$, $`X_0=1-t+dt`$, $`Y_0=1-t-d`$, $`H_0=(1-t)^2(1-d)`$. Then

```math
 \begin{aligned}
 L_0 A&=H_0-X_0Y_0+X_0d^2(1-d),\\
 L_0 B&=H_0+X_0Y_0-X_0(2d-d^2)(1-d),\\
 L_0^2 R^2&=tX_0Y_0d^2(2-d)^2 .
 \end{aligned}
```

The polynomial $`L_0^2(R^2-AB)`$ has degree at most three in $t$ since the quadratic terms in $`L_0 A`$ cancel. Its degree in $d$ is at most eight. At $d=1$ it vanishes, and at zero it has a double zero since $`L_0 A`$ has no constant or linear term there. Divide by $d^2(1-d)$ to get the fraction displayed in the certificate. The quotient has bidegree at most $(3,5)$. The substitution and clearing of denominators now give bidegree at most $(8,5)$, so the [rational check](check_coin.py) needs just nine by six interpolation points. It also verifies that the two highest rows vanish.

Hence $d=0$ and $x=1/(1+t)$. Then $A=0$ forces $f=0$ and the off-diagonal entry must vanish. Both coherence multipliers therefore have modulus one and their product is one. This makes both averaged channels diagonal unitaries. In fact the original channels are these same unitaries, since a unitary channel has rank-one Choi matrix and cannot be a nontrivial mixture of distinct channels. The phase averages can also be performed over four equally spaced angles including zero.

## 2. Which pairs of phases work?

The preceding proof leaves diagonal unitaries with opposite relative phases $`\theta,-\theta`$. Such a pair attains $E$ exactly when

```math
 \cos\theta\ge\frac{2\sqrt t}{1+t}=\sqrt{1-E^2}.
```

A useful check is the balanced superposition of the two middle basis states. The target leaves it unchanged, and the opposite phases give distance $`|\sin\theta|`$. At $t=1/2$ a cosine of $4/5$ gives distance $3/5$, exceeding $E=1/3$. For negative cosines the mixture argument below is also needed.

In particular **two identical independent channels must both be identity** for $`t\ge1/2`$ if they attain $E$.

It suffices to test pure inputs, also in the rest of this note. Indeed at fixed input normalization $`c=\langle (L\otimes L)^2\rangle`$ the difference of actual and target outputs is affine in the density matrix. Each extreme point of this slice is pure since on a support of rank at least two there is a nonzero Hermitian perturbation preserving trace and $c$, admissible with either sign at small amplitude. Thus convexity of trace distance proves the assertion.

The overlap between the two pure outputs is the average of $`1,\sqrt t\,e^{i\theta},\sqrt t\,e^{-i\theta},t`$ with input basis probabilities, divided by $`\sqrt c`$. Under the displayed condition the real part of each numerator entry with modulus $l$ is at least $(l^2+t)/(1+t)$. Therefore the real part of the overlap is at least

```math
 \frac{c+t}{(1+t)\sqrt c}\ge\frac{2\sqrt t}{1+t}=\sqrt{1-E^2}.
```

The extremal superposition at $`x_*=1/(1+t)`$ attains equality. If the condition fails, keep $c=t$ and mix a small positive mass of equal probabilities on the two middle states into this extremal probability vector. Realize the probabilities by a pure superposition. The numerator stays real positive and decreases, giving distance greater than $E$.

## 3. How to improve when the boost grows

For $`t<1/2`$ use ordinary [amplitude damping](boostcost.md#2-the-qubit-without-a-reference) with small probability $d>0$ toward the strong pole independently in both slots. We show that this improves on $E$.

At $d=0$ the worst pure inputs are exactly the extremal superpositions at $`x_*`$ with arbitrary relative phase. This follows from the strict inequality on the middle entries in Section 2 at $`\theta=0`$ and equality requiring $c=t$. By compactness all maximizers for small positive $d$ are close to these. Parametrize such a vector by the middle amplitudes $`u\in\mathbb C^2`$, strong amplitude $`\sqrt{1-x-\|u\|^2}`$ and weak amplitude $`\sqrt{x}`$. Both end phases can be removed by global and local phases since the channels and target are phase covariant.

The distance is the top eigenvalue of target minus actual because the target is pure and this traceless difference has at most one positive eigenvalue. Near the maximizers this eigenvalue is simple and analytic in the real coordinates and $d$. It is even under $`u\mapsto-u`$ by simultaneous phase flips. At $d=0$ the numerator of the overlap is exactly

```math
 \frac{c+t}{1+t}+
 \left(\sqrt t-\frac{2t}{1+t}\right)\|u\|^2 .
```

The middle coefficient is positive and the first term divided by $`\sqrt c`$ is minimized at $c=t$. Hence the distance has strictly negative definite Hessian in the middle amplitudes at the maximum. This remains true nearby. Evenness gives a stationary point at $u=0$ for each $x$ near $`x_*`$, so the maximizers remain at $u=0$.

Put $K=(1-t^2)/t$ and $`h=x-x_*`$. For $u=0$ the two extremal coordinates of target minus actual have diagonal entries $g-xd^2,-g+x(2d-d^2)$ and off-diagonal $`\sqrt{x(1-x)}(t/c-1+d)`$. The other two coordinates are nonpositive and decoupled. Since $g=E-Kh^2+O(h^3)$ and $t/c=1+Kh+O(h^2)$, the top eigenvalue is

```math
 E-Kh^2-x_*d^2+\frac{(Kh+d)^2}{2K}
 +O((|h|+d)^3).
```

Here $`x_*(1-x_*)/(2E)=1/(2K)`$. The second derivative in $h$ is strictly negative at the original optimum. The maximizing $h$ is $d/K+O(d^2)$ by differentiation, so the new worst error is

```math
 E+\frac{2t-1}{1-t^2}d^2+O(d^3).
```

For every fixed $`0\lt t<1/2`$ the sign is strictly favorable for sufficiently small $d$. At $t=1/2$ this second-order test alone would not decide the question. Section 1 includes the boundary.

## 4. A shared coin works for any nontrivial boost

Keep both inputs unchanged unless a common random bit tells **both** devices to reset to the strong pole. Write $p$ for the reset probability. The operation is a mixture of product channels. It never requires the devices to send signals.

At $p=0$ the same extremal superpositions are the only worst pure inputs. On each, the top eigenvector of target minus actual is $`|00\rangle`$ and the derivative of the top eigenvalue with respect to $p$ is $`-x_*`$. The top eigenvalue is simple with a uniform gap there. By continuity the derivative stays strictly negative in a neighborhood of this compact set for all sufficiently small $p$. Outside that neighborhood the original score has a strict margin by compactness. Thus a small positive $p$ beats $E$ everywhere.

**The improvement persists at first order in a short trip.** Write $`t=e^{-\epsilon}`$ and choose $`p=\alpha\epsilon`$. The reset channel here is the constant output $`P=|00\rangle\langle00|`$. To first order the target minus actual, divided by $`\epsilon`$, is

```math
 \{B,\rho\}-2\langle B\rangle\rho+\alpha(\rho-P),
 \qquad B=\mathrm{diag}(1/2,0,0,-1/2),
```

where braces denote the anticommutator. The remainder is $`O(\epsilon)`$ uniformly over pure states. At $`\alpha=0`$ the top eigenvalue is the standard deviation of $B$ by resolving $`B\psi`$ into components along and orthogonal to $`\psi`$. Its maximum $1/2$ occurs only on balanced extremal superpositions. There the top eigenvector is $`|00\rangle`$ and the derivative in $`\alpha`$ is $-1/2$. Applying the same compactness argument to this scaled problem proves a uniform improvement in the leading coefficient for a fixed small positive $`\alpha`$.

Consequently a product device cannot match the unrestricted joint optimum even to first order on a path with nonzero instantaneous boost. In the [free-fall model](spinclock.md), testing this demand at two distinct velocities at each event would force the conformal clock factor to be constant on a connected region. The crucial demand is that isolated devices perform as well as a device allowed to coordinate. The coin gives a reason to question that demand. The score also permits erasure, and imposing reversibility removes this particular construction. Nothing here implies a spacetime field equation.

The [exact checks](check_coin.py) verify the [sign certificate and local expansion](coin_results.txt). The strict improvements use compactness and smoothness as above.
