# Thirteen sky directions remain necessary in smooth vacuum

In the [raw area experiment](rawarea.md), fix a sufficiently short common affine interval $[0,L]$, the amplitude annulus and the same bounds with room for the test profiles. Allow each direction to return the entire parallel-beam area curve with uniform adversarial error $`\eta`$. Even among metrics vacuum on an **open neighborhood of the observed cone including its vertex**, any deterministic adaptive strategy using at most twelve directions has worst-case launch error at least
```math
 c\,\eta^{r/(2r+3)} .
```
For $`r\ge 2`$ this makes **thirteen directions minimal** for the optimal rate $`\eta^{r/(r+4)}`$. For $r=1$ the exponents agree and this comparison leaves minimality open.

The distinction is between **length along the rays** and **thickness across the rays**. The length is fixed before the noise level is chosen. The open neighborhood, the thickness and the bounds on higher spacetime derivatives may depend on the example. We require no common solid cone out to a fixed coordinate time.

## 1. An affine vacuum strip

Take any of the smooth bounded profiles $W(t)$ in [the direction obstruction](rawarea.md#4-a-direction-obstruction-with-only-the-optical-trace-condition), extended a little beyond $L$ to $`L_+`$. In a unit energy direction $k=V+n$, let $S$ be its symmetric trace-free screen contraction $`W(t)(\,\cdot\,,k,\,\cdot\,,k)`$. Use orthonormal bases locally on the sphere. Write
```math
 D''=-S D,\qquad D(0)=0,\quad D'(0)=I,\qquad \gamma=D^T D .
```
In this note $D$ denotes a matrix of angular separation from a point source. The scalar called $D$ in rawarea is $`\det J`$. The observable instead uses $J$ with $J(0)=I,J'(0)=0$. For $`\|S\|\le M`$, the integral equations give $`\|D/t-I\|+\|J-I\|=O(Mt^2)`$ uniformly when $`ML_+^2`$ is small. Indeed the integral operator has norm at most $`Mt^2/2`$ on bounded functions and $`Mt^2/6`$ in the norm weighted by $1/t$. In particular all positive cuts are regular.

The auxiliary smooth Lorentzian metric constructed in rawarea induces $`\gamma`$ in affine parameter $t$. Apply [Chruściel, Theorem 1.2](https://arxiv.org/pdf/1209.1971#page=2) near the vertex. This gives a smooth metric, vacuum on the future side, inducing $`\Omega^2\gamma`$ with the same affine parameter. Normalize its constant scale at the vertex so that $`\Omega(0)=1`$. The actual parallel-frame separation matrix is $`O\Omega D`$ for an orthogonal $O$ tending to the identity. Both logarithmic derivatives are symmetric by the conserved Jacobi Wronskian, so $O'=0$. The vacuum trace equation then gives $`(\Omega'\det D)'=0`$. Smoothness and $`\det D\sim t^2`$ force $`\Omega=1`$, as in [the matrix argument](nullsky.md#why-the-vacuum-solution-realizes-the-whole-matrix). The initial radius here can shrink arbitrarily.

Choose a cut $`t=a>0`$ well within that radius. Use two future null hypersurfaces from this sphere. On the outgoing one prescribe $`\gamma`$ all the way to $`L_+`$ with parameter $v=t-a$. On the incoming one use a short piece of the actual vertex solution, with affine parameter $u$ from zero and initial inner product $-2$ with the outgoing generator. Use angular labels transported along each initial sheet. Take the corner torsion and both initial expansions from that same solution. The cut metrics match. The outgoing second form is $`\chi=\partial_v\gamma/2`$ and the incoming one is given by the corresponding derivative of the actual data. Indeed $`B=D'D^{-1}`$ is symmetric, $`\gamma^{-1}\chi=D^{-1}BD`$ and
```math
 B'=-S-B^2,\qquad
 \partial_v\mathrm{tr}B=-\mathrm{tr}(B^2)
 =-\tfrac12(\mathrm{tr}B)^2-\|\widehat B\|^2 .
```
This is the affine Raychaudhuri constraint. Thus taking the conformal class of $`\gamma`$ as free data recovers its full scale by uniqueness of the scalar generator equation with these corner values. The incoming constraint holds by vacuum.

These are precisely the regular initial data in [Luk, §§2.1–2.3, Definitions 1–2 and (8)–(11)](https://arxiv.org/pdf/1107.0898#page=6). The double-null lapse is one on both initial sheets, fixing the affine scales. Each fixed example is smooth on compact parameter ranges with positive definite angular metric, so all the required finite norms are available. [Theorem 2 in §2.5](https://arxiv.org/pdf/1107.0898#page=9) supplies a smooth vacuum solution on the entire outgoing length with some positive incoming width, after shortening that width if necessary. Local uniqueness in the same double-null gauge identifies a rectangle next to the corner with the vertex solution, since even the outgoing data agree for small positive $v$. Join the two domains **inside this overlap**, shrinking their widths as needed. This uses equality on an interior region. Merely matching tensors across a characteristic boundary would be insufficient.

We now have vacuum up to the entire observed cone from its future side. The orthogonal-factor argument with $`\Omega=1`$ recovers $D$ and hence $`-D''D^{-1}=S`$ along every generator. Continuity gives the vertex value. This already proves the needed realization for a one-sided vacuum experiment.

## 2. Opening the strip across the cone

Here are details to handle a genuinely open vacuum neighborhood. We use [Chruściel and Cong, Gluing variations, Theorem 6.4](https://arxiv.org/pdf/2302.06928#page=21) for smooth extension of **spacelike constraint data across a boundary**. Their [Propositions 6.5–6.6](https://arxiv.org/pdf/2302.06928#page=22) distinguish a punctured cone from a cone cut sufficiently close to its tip. We do not assume a uniform radius in either proposition. The following additional argument retains the vertex and the long generators simultaneously.

**A spacelike cap.** Choose $`L\lt L_*\lt L_+`$. In normal coordinates at the tip use normal time $s$, equal to $t$ on the cone, with timelike differential. In the overlap use $a+v+Cu$, with $C$ larger than the maximum of $`\partial_u s`$ in a small compact corner rectangle. Here coordinates are chosen so the shift vanishes at the corner, hence $`\partial_u s`$ stays positive after shrinking. Interpolate from $s$ to this expression by a smooth nondecreasing cutoff in $v$ from $b$ to $2b$ for small $`b>0`$. Both differentials are timelike and positive on future causal vectors. The extra derivative term is a nonnegative multiple of $dv$ since $`a+v+Cu\ge s`$ for $`u\ge0`$. Beyond the transition use
```math
 T=a+\phi(v)+Cu,\quad \phi(v)=v\ \ (v\le 2b),\quad
 \phi'>0,\quad \phi(L_*-a)<4b .
```
Such a smooth increasing function is obtained by rapidly decreasing its positive slope just after $2b$. This still has timelike differential since $du,dv$ are independent null covectors with the same orientation. Call the resulting time throughout $T$.

The level $`T_*=a+\phi(L_*-a)`$ cuts the cone at $`L_*`$ and bounds a spacelike disk $`\Sigma`$ inside. Indeed in the collar its $u$ is $O(b)$ since $`\partial_u T`$ is bounded below by a positive constant. Choose $b$ after the available width and overlap are known. At $v=0$ the level continues inward as the ordinary $`s=T_*`$ slice of the vertex solution. The corner lies away from the tip, where the incoming sheet cuts this slice transversely in a small deformation of the original sphere, so its inner disk closes the cap. The region $K$ between the cone and this cap is compact. Every future causal path from $K$ stays in $K$ up to the cap. This follows from the normal future cone near the tip and $`du\ge0`$ along future causal paths in the strip. No side boundary other than the cone occurs.

**A background for Cauchy stability.** Smoothly extend the one-sided metric locally across the regular boundary and use the already smooth continuation at the tip from the vertex theorem. A partition of unity works after shrinking since extensions agree on $K$ and the Lorentz condition is open. Use the timelike gradient flow normalized by $`dT/d\lambda=1`$ to label points by their endpoints on the cap slice. All such flows reach that slice by compactness and the future barrier. Existence and uniqueness of the flow give product coordinates near $K$ with spatial labels in a slightly enlarged disk. Embed this disk in a closed three-manifold and extend to a smooth background $`g_0`$ on a compact time slab from just before the vertex through the cap. One can interpolate a positive lapse and a positive definite spatial metric to product data with zero shift in these flow coordinates. Then $`\mathrm{Ric}(g_0)`$ vanishes to every order on $K$ by smoothness and interior vacuum.

Extend the induced Cauchy data of $`\Sigma`$ through its rim by Theorem 6.4 above, using a smooth collar to identify the extension with a neighborhood of the disk in that slice. On this enlarged disk at $`T_*`$ prescribe spacetime Cauchy data in wave-map gauge
```math
 Z^\alpha=g^{\mu\nu}\big(\Gamma^\alpha_{\mu\nu}(g)-\Gamma^\alpha_{\mu\nu}(g_0)\big)=0 .
```
Use the background lapse and shift, take the spatial time derivative from the second form, then solve the four gauge equations for the remaining time derivatives. These equations are invertible since the slice is spacelike. The data coincide with the background data on $`\Sigma`$, hence to all orders at its rim.

**A small perturbation on the full slab.** Cut these spacetime data back to background data outside a $`2\delta`$ collar of $`\Sigma`$, retaining them within distance $`\delta`$. Likewise cut $`\mathrm{Ric}(g_0)`$ to zero within distance $`\delta`$ of $K$, leaving it unchanged beyond $`2\delta`$, and call the result $`F_\delta`$. Use any auxiliary Riemannian distances and smooth cutoffs obtained by local mollification with derivatives $`O(\delta^{-j})`$ of order $j$. Both changes from the background are small in every fixed finite smooth norm by Taylor's theorem and infinite-order vanishing. Solve backwards
```math
 \mathrm{Ric}(g)-\tfrac12\mathcal L_Zg=F_\delta .
```
This is a quasilinear wave system with principal operator $`-g^{\mu\nu}\partial_\mu\partial_\nu/2`$. Standard smooth Cauchy stability for quasilinear waves gives existence on the whole fixed compact slab for sufficiently small $`\delta`$. Indeed the unperturbed solution is $`g_0`$ with source $`\mathrm{Ric}(g_0)`$, and one iterates local continuous dependence on finitely many time slices along that solution. More explicitly, reduce to first order with the first derivatives of the metric as additional variables. In a sufficiently small $`H^m`$ ball about the background variables, say $`m\ge5`$, the system is symmetrizable hyperbolic with uniformly spacelike slices. Commuting up to $m$ spatial derivatives, using the wave energy, integration by parts on closed slices and Sobolev product estimates gives
```math
 E(T)\le C\left(E(T_*)+\int_T^{T_*}
  (E(s)+\|F_\delta-\mathrm{Ric}(g_0)\|_{H^m}(s))\,ds\right)
```
for the $`H^m`$ norm $E$ of the first-order difference. Here the evolving metric supplies the principal operator and differences of coefficients multiplying derivatives of the smooth background are bounded by $CE$. Grönwall closes the smallness assumption and the local continuation criterion applies. Constants can depend on the whole fixed example.

Subtract the background equation, keeping **$`g_0`$ as principal metric** and treating the difference of coefficients times $`\partial^2g`$ as a lower order term linear in $`g-g_0`$ with smooth coefficients. On $K$ the difference system is homogeneous with zero data on $`\Sigma`$. Finite propagation for $`g_0`$ gives equality on the interior of $K$, hence on its closure. In particular $g$ has the same future barrier there. At the tip the shared null geodesics form the local future cone of both metrics. Along the smooth side choose a local defining function $u$ positive inside. With $T$ as parameter, smooth dependence of causal cones gives $`du/dT\ge -C|u|`$ near $u=0$, precluding outward crossing.

All future $g$-causal paths from a sufficiently small open neighborhood of the observed cone up to $`T_*`$ now stay in the source-free region and end in the enlarged patch of exact constraint data. Otherwise a sequence of offending paths approaching the cone would limit to one from $K$ violating the barrier, by compactness and bounded causal speeds in $T$. The constraint equations and $Z=0$ give vanishing normal derivative of $Z$ on that patch. The contracted Bianchi identity gives the homogeneous wave equation for $Z$ where $`F_\delta=0`$, as in [Lindblom et al., (11)–(16)](https://arxiv.org/pdf/gr-qc/0512093#page=4). Domain of dependence therefore gives $Z=0$ and full vacuum on this open neighborhood, including the tip. The margin $`L_*-L`$ keeps every observed point strictly before the final slice.

## 3. Consequence for area queries

Use the [two indistinguishable choices](rawarea.md#two-indistinguishable-choices) unchanged. A constant quartic profile vanishes at the first four directions. At most eight further real intensity derivatives on the nine-dimensional phase slice leave a non-phase perturbation direction. On every queried ray orthogonality kills the first determinant variation for the whole curve. A pulse of width $h$ and amplitude $`\epsilon h^r`$ with the first three moments zero leaves a uniform determinant discrepancy $`O(h^{2r+3})`$ by the estimates there. Both profiles are now realized in open vacuum for the same $L$. Taking $h$ proportional to $`\eta^{1/(2r+3)}`$ with a sufficiently small constant hides a launch separation $`\epsilon h^r`$. This concerns inference under a specified measurement and noise model. Vacuum dynamics were assumed throughout.

Run **python3 -I -B metric/check_conestrip.py** for [exact optical checks](check_conestrip.py) and [results](conestrip_results.txt). The spacetime existence and continuation arguments are analytical.
