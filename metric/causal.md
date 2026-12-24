# Does unwrapping the angles repair causality?

**Evidence.** The causal arguments below are written proofs. The script samples supporting identities at 512 seeded rational jets. It cannot establish the global causal statements by sampling.

It removes closed causal loops. **It still leaves every two events with different null coordinate $u$ connected by timelike paths of arbitrarily long duration**, in the direction of increasing $u$. Events with the same $u$ have exactly the same chronological past and future. This holds for **every nonzero global wave** in the fixed model with constant curl excluded, including infinite sums and arbitrary phases. The zero wave on the cover admits a smooth time function with timelike gradient.

This is a serious limit on the global physical interpretation of the model. It also gives a measurement counterexample. A record of which events can be joined by a timelike signal, even supplemented by their maximum possible elapsed time understood as a supremum, is identical for all these nonzero waves when matching events by $(u,v,X,Y)$. Their [freely falling records](phase.md) can be different.

The assumption of a full continuation matters. There are smaller regions with a good time coordinate that keep a clock's entire singular fall. A [stronger requirement on prediction](diamond.md) rules out even those regions for a class of falling clocks.

## 1. The precise spacetime

Use the [fixed Einstein–Hopf model](pell.md#2-one-fixed-model-with-unbounded-orders), with no constant curl, on its prescribed full real chart. First unwrap both angles. In coordinates $`(u,v,X,Y)\in\mathbb R^4`$ put $`s=u\exp X`$, $Q=s C(s,Y)$, $`Q_x=s\partial_s Q`$. Then
```math
 g=-2\,du\,dv+\tfrac12(c^2-v^2)du^2+2du\,a\cdot dR+|dR|^2,\qquad
 R=(X,Y),\quad c=Q/u,\quad a=(-Q_Y,Q_x)/u .
```
At $u=0$ these formulas extend smoothly, since $Q$ starts at degree at least three. Take $`\partial_v`$ future null. Future timelike curves have $du>0$. A future causal tangent with $du=0$ must be a positive multiple of $`\partial_v`$. Thus no closed causal curve exists here.

The same phenomenon of identical chronological futures occurs for some waves of another type. See [Flores and Sánchez, Proposition 2.1](https://arxiv.org/pdf/gr-qc/0211086#page=4) and [Hubeny, Rangamani and Ross](https://arxiv.org/abs/hep-th/0307257). Their plane-fronted wave argument does not directly apply to this metric with its $v^2$ and transverse cross terms. We use both terms below.

## 2. A timelike path between any two ordered events

Fix endpoints with $`u_1\lt u_2`$. Strictly inside this interval reserve a closed subinterval of positive width on which $u$ has one strict sign. There use the increasing parameter
```math
 \xi=\mathrm{sign}(u)\log|u|.
```
Write $h=uv$. Travel with **fixed** $`s\ne0`$ of that same sign and fixed $Y$, so $`X=\log|s/u|`$. Substitution gives, for prime denoting $`d/d\xi`$ and $`\sigma=\mathrm{sign}(u)`$,
```math
 g(\dot\gamma,\dot\gamma)
 =V-\tfrac12(h-2)^2-2\sigma h',\qquad V=3+Q^2/2+2Q_Y .
```
The dot here is also in $`\xi`$. The constant $V$ can be arbitrarily negative. Indeed on $s>0$ take the [dominant slices](global_wave.md#2-why-the-missing-top-mode-can-be-replaced) of the Fourier series. With infinitely many modes the normalized profile on such slices approaches a single sine in the phase variable, uniformly with its first phase derivative. Concretely $`Q/A=\sin(kY+\theta)+o(1)`$ and $`Q_Y/(k A)=\cos(kY+\theta)+o(1)`$, with $`kA\to\infty`$. For a finite list the highest power gives these same estimates. On each side of a descending sine zero, at phases $`\pi\pm\pi/4`$, the signs are opposite. Between them the derivative is at most $-kA/2$ for large slices. Thus an actual zero has arbitrarily negative slope. Ascending zeros give the other sign. Since all powers in $Q$ are odd, $`s<0`$ gives the same conclusion. No regularity assumption on the zero set of $V$ is needed.

Having chosen the slice, prescribe any smooth transverse paths $R(u)$ on the two remaining intervals, joining the spatial endpoints to this middle piece. There it suffices for timelikeness to choose
```math
 \frac{dv}{du}>\frac{c^2}{4}+a\cdot\frac{dR}{du}
                +\frac12\left|\frac{dR}{du}\right|^2
```
since the omitted term $-v^2/4$ only helps. The right side is bounded on each such fixed path. Take a sufficiently large constant derivative, starting from the prescribed first $v$ and integrating backward from the prescribed last $v$ respectively. This produces two finite, possibly very large values of $h$ to join on the middle piece.

Set $`V=-k_0^2/2`$ and use $`h=2+\sigma k_0\tan\theta`$. Interpolate the principal angles at the two ends linearly in $`\xi`$. If the middle interval has length $l$, then $`|\theta'|<\pi/l`$ independently of the two endpoint heights. For $`k_0>8\pi/l`$,
```math
 g(\dot\gamma,\dot\gamma)
 =-\tfrac12 k_0^2\sec^2\theta\,(1+4\theta'/k_0)
 \le -k_0^2/4 .
```
The middle contributes at least $`k_0 l/2`$ proper time. Let $`k_0`$ grow along the slices. These piecewise smooth timelike curves prove the statement. Corners can also be rounded in arbitrarily small neighborhoods with arbitrarily small loss of length, by openness and convexity of the future timelike cones.

Thus $`I^\pm(p)=\{q:\ \pm(u_q-u_p)>0\}`$. The cover fails even weak distinction, meaning that distinct events can have both the same past and the same future. Indeed any continuous function increasing along every future timelike path would have to be constant on each $u$ level by taking limits from above and below. It could not increase strictly on the null lines generated by $`\partial_v`$.

## 3. What happens after identification?

On the original angularly periodic quotient the deck transformations include
```math
 (u,v,X,Y)\mapsto(e^{-L}u,e^L v,X+L,Y),\qquad L=\sqrt2\pi .
```
For any two events with positive $s$, a lift of the second can be chosen with $u$ larger than that of the first, and the reverse is also possible. The same holds for two negative $s$. Consequently **every point with $`s\ne0`$ lies on a closed timelike curve**, and each sign gives one mutually communicating class. There is no closed causal curve through $s=0$. Any lifted return there has $u=0$ throughout and hence $X,Y$ constant and $v$ strictly increasing, incompatible with the deck identifications. This conclusion about the two classes concerns nonzero waves. Even the zero wave on the full angularly periodic chart has [closed timelike curves](escape.md#1-finding-an-escaping-orbit) at large $`|uv|`$.

## 4. How much of a fall can be kept with a time function?

On the cover, whenever $`|a|\le B`$ on an open region, use
```math
 T=u+\epsilon\arctan v,\qquad d=\epsilon/(1+v^2).
```
The exact inverse gives
```math
 g^{-1}(dT,dT)=-2d+\big((v^2-c^2)/2+|a|^2\big)d^2<0
```
if $`0<\epsilon<2/(1+B^2)`$. This temporal function gives stable causality, see [Bernal and Sánchez](https://arxiv.org/pdf/gr-qc/0401112#page=2). In particular it works globally for the unwrapped zero wave.

For the [common-node falls with a barrier](barrier.md#2-a-sufficient-condition-in-one-direction), lift the launch to the cover. Along the fall $s$ is bounded. The coordinate $X$ is bounded above because it is continuous at launch and $`X=\log(s/u)`$ subsequently tends to minus infinity. Thus an open region $`|s|\lt S,\ X\lt X_0`$ with sufficiently large bounds contains the entire fall from launch. On it $`a=e^X(-C_Y,C+sC_s)`$ is bounded by periodicity and smoothness. This region retains the divergence at finite proper time. Restricting the paths allowed in an experiment matters, even on a spacetime with no periodic identifications.

Run **python3 -I -B metric/check_causal.py** for [algebraic checks](check_causal.py) and [output](causal_results.txt). The global statements use the path construction.
