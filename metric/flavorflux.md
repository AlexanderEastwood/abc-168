# Can copying a record fix the clock?

**The clue is the relative weight of two routes.** Imagine sending a label to a second laboratory. Is there a difference between making two copies before the trip and making them on arrival? Once we specify what passes between the labs, the answer can constrain the clock. Keeping a blank register in the accounting can remove the constraint entirely.

Start with the [single-field clock question](spinflux.md). Let $`h=e^{2\omega}g`$ with $g$ the proposed Lorentzian clock metric on a connected patch. The [pulse argument](conformalphase.md) supplies a real Einstein $h$ on its branch with nonzero Weyl curvature somewhere. The calculations below hold for any such conformal pair, even without an Einstein condition. We study test fields without backreaction.

## 1. What can be conserved when species mix?

Take $n$ massless Weyl species of the same chirality. A **flavor** is a vector of amplitudes in their $n$-dimensional internal space. Use the spin frames and Pauli convention of the single-field calculation. The column $`\psi`$ has $2n$ complex components. Specify the equation

```math
 \sum_\mu(\sigma_g^\mu\otimes I)
 \left(\nabla^h_\mu\psi+(I\otimes B_\mu)\psi\right)=0 ,
```

where $`\nabla^h`$ acts on the spin index in a local flavor basis, and $B$ is a smooth complex matrix one-form acting on flavor. It is unrelated to triangle move B. We allow all complex-linear terms of order zero since the four Pauli matrices including the identity form a complex basis. No unitarity of the mixing is assumed.

**Current theorem.** Require a real, smooth vector $`J(x,\psi)`$, zero in vacuum, with nonnegative time component, depending on the event and field value alone. It is conserved for every local solution precisely when

```math
 \boxed{
 J^\mu=\psi^\dagger(\sigma_g^\mu\otimes G)\psi,\qquad
 dG=3G\,d\omega+B^\dagger G+G B
 }
```

for some positive semidefinite Hermitian matrix field $G$. The time component is positive on every nonzero field exactly when $G$ is positive definite. We use this stronger condition from Section 2 onward.

**Proof.** In an adapted laboratory frame the principal matrices are the single-field ones repeated across flavors. The system is symmetric hyperbolic there. As in [Bär, Theorem 5.6](https://arxiv.org/pdf/1310.0738#page=23), on a small globally hyperbolic neighborhood arbitrary smooth data are permitted on a spacelike Cauchy surface. Varying the three spatial derivatives independently gives, in real coordinates $y$ on the field space,

```math
 d_yJ^i=(d_yJ^0)S_i,
```

where $`S_i`$ is the real form of $`\sigma_i\otimes I`$. The Hessian of $J^0$ commutes with all three real symmetric $`S_i`$ by symmetry of the Hessians of $J^i$. Their product is multiplication by $i$, so this Hessian is complex linear. Commuting with the diagonal and exchange Pauli matrices makes it block diagonal with **identical** blocks on the two spin components. Real symmetry makes each block Hermitian.

There is no nonlinear freedom left. The first diagonal block is independent of the entire second group of real coordinates because all mixed second derivatives vanish. The second block is likewise independent of the first group. Their equality for all values makes both constant in $y$. The minimum at zero removes the affine terms of $J^0$. Writing the common block as $2G$ and using the spatial derivative identities and the vacuum condition gives the claimed current.

The [conformal spinor identity, equations (8)–(10)](https://arxiv.org/pdf/1009.2064#page=6) gives the extra term $`3\sigma_g(d\omega)/2`$ relative to the compatible equation for $g$. In a frame normal for $g$, differentiating the current and using the equation and its adjoint therefore gives

```math
 \mathrm{div}_g J
 =\psi^\dagger\sum_\mu \sigma_g^\mu\otimes
 \left(\partial_\mu G-3G\partial_\mu\omega-B_\mu^\dagger G-G B_\mu\right)\psi .
```

Every field value is allowed. A Hermitian quadratic form vanishing on all vectors is zero, and the four Pauli matrices are independent. This proves both directions. Each such current is future causal or zero. Factoring $`G=R^\dagger R`$ writes the current as a sum of single-field future null or zero currents for the components of $`(I\otimes R)\psi`$.

## 2. What conservation requires of the connection

Let $`H=e^{-3\omega}G`$. Its equation is $`dH=B^\dagger H+HB`$. Thus if $T$ is flavor transport by $d+B$ along a path from $x$ to $y$, differentiation along the path gives

```math
 T^\dagger H_y T=H_x,\qquad
 T^\dagger G_y T=tG_x,\qquad
 t=\exp(3(\omega(y)-\omega(x))).
```

These maps are flavor transport alone. The spacetime spin action in [the moving laboratory test](spinclock.md) is separate.

A strictly positive current exists exactly when **all loop transports at one event preserve one common positive Hermitian form**. Necessity follows above. Conversely carry that form by inverse congruence to each event. Loop invariance makes it independent of the path, and smoothly varying paths in local charts give smoothness. In an $H$-orthonormal frame $B$ is anti-Hermitian. In a $G$-orthonormal frame it has the form

```math
 B=K-\tfrac32 d\omega\,I,\qquad K^\dagger=-K .
```

Taking the trace after multiplication of the current equation by $G^{-1}$ gives in any fixed local basis

```math
 d\log\det G=3n\,d\omega+2\,\mathrm{Re}\,\mathrm{tr}\,B.
```

Consequently a constant determinant calibration and $`\mathrm{Re}\,\mathrm{tr}\,B=0`$ in the same basis suffice to fix $`\omega`$ up to a constant. The determinant alone cannot certify a positive conserved current. For example, on a coordinate plane take $`B=\mathrm{diag}(1,-1)x^1 dx^2`$. A rectangle of signed area $`s\ne0`$ has transport $`\mathrm{diag}(e^{-s},e^s)`$. This has determinant one but no invariant positive form, as can be seen on either eigenvector.

Conversely an arbitrary anti-Hermitian $K$ and any smooth function $`\omega`$ give a valid solution with $G=I$ by the displayed formula for $B$. The scalar part cancels the conformal spinor term in the field equation. Conservation alone neither requires a nonzero gauge curvature nor specifies its dynamics.

## 3. Moving the copying operation

Now add a separate assumption about records. Use flavor spaces with the measured inner products $G$ as record spaces. Each slot may have its own mixing and calibration, but all share the same conformal pair. Let $`\Phi_x`$ be a completely positive trace-preserving map from $a$ slots to $b$ slots at event $x$. Use orthonormal bases for the measured inner products and the corresponding tensor products. The map could include an apparatus or discarded outputs.

Along one path let $`\mathcal T_k`$ act on $k$ slots by conjugation with the product of their raw flavor transports, with the appropriate input or output connections. It multiplies the trace of every positive input by $t^k$. This follows from $`T^\dagger T=tI`$ in the chosen bases. Importantly, raw transport need not itself be a quantum channel. Its absolute scale is an extra observable in this test.

For a trace-one input $`\rho`$, the discrepancy between copying before and after the trip satisfies

```math
 \boxed{
 \left\|\mathcal T_b(\Phi_x(\rho))-\Phi_y(\mathcal T_a(\rho))\right\|_1
 \ \ge\ |t^b-t^a|.
 }
```

Indeed the trace norm dominates the absolute trace. Equality is possible, for example with trivial unitary parts and identical channels in calibrated bases. The same bound holds with untouched auxiliary registers. One can eliminate a common unknown gain by dividing the discrepancy by the sum of the two output traces. The resulting relative discrepancy satisfies the sharp bound

```math
 \delta\ge\frac{|t^b-t^a|}{t^b+t^a}
 =\tanh\left(\tfrac32|b-a|\,|\omega(y)-\omega(x)|\right).
```

**One classical bit detects the obstruction.** Toss a fair coin to choose the order and keep its value in an untouched register. If the raw weights are counted together across the two routes, the fraction tagged “copy before” becomes $t^b/(t^a+t^b)$. Its absolute deviation from one half is precisely half the right-hand side of the relative bound. This is the [classical reference effect](boostcost.md) applied to the order of operations. It requires a common gain across both routes. If needed one can multiply both maps by the same positive attenuation small enough to make them trace-nonincreasing and regard these as frequencies among successful trials. If each route is separately normalized before comparing counts the bias disappears.

**Consequence.** If $`a\ne b`$, exact agreement even for a single preparation implies equal conformal factors at the endpoints. For a short trip of duration $s$ with initial velocity $u$, the relative lower bound is $`\tfrac32|b-a||d\omega(u)|s+O(s^2)`$. Agreement to $o(s)$ along four linearly independent timelike directions at every event forces $`\omega`$ constant. On the real Einstein branch this makes $g$ Einstein up to the undetermined overall scale.

For a linear intertwiner $C$ of the raw transports the same effect appears in its squared Hilbert-Schmidt norm. In calibrated bases each transport is $`\sqrt t`$ times a unitary. Thus $`T_{\rm out} C_x=C_y T_{\rm in}`$ gives $`\|C_y\|_F^2=t^{b-a}\|C_x\|_F^2`$. A constant nonzero calibration excludes any scale change for unequal slot counts.

Three limitations are important.

* **Normalize each transported state.** The induced maps are unitary conjugations and $t$ disappears. With $K=0$, $G=I$ and $`B=-3d\omega\, I/2`$, every fixed channel commutes with these normalized transports for arbitrary $`\omega`$.
* **Count the blank.** A basis label can be copied into an initially blank register by the permutation $`(i,j)\mapsto(i,j+i\bmod N)`$ on two $N$-state slots. Transport both slots, including the blank, and the comparison is two to two. The same example with $K=0$ gives exact raw agreement for arbitrary $`\omega`$. Preparing a fresh calibrated blank on arrival is a different experiment.
* **Specify what moves.** Tensoring flavor transports for individual records is an assumption. A tensor of many flavor labels treated as the internal index of just one Weyl multiplet would have one current calibration. A transported intensity can also include beam expansion and the spin connection. Current conservation does not identify any of these experiments with the raw flavor comparison.

## 4. What happens to gauge freedom if labels are copied?

For a common $N$-state record use the [basis-copying isometry](https://arxiv.org/pdf/0810.0812#page=1) $`C e_j=e_j\otimes e_j`$. On a superposition it gives a coherent sum of matching labels. It does not clone the unknown state. The corresponding channel is $`\Phi(\rho)=C\rho C^\dagger`$.

Use the same copying array in the local label frames at every event. Take the same unitary transport $U$ on all three legs for every path, either after normalization or after fixing the scale. In label bases, covariance of the channel is equivalent to

```math
 (U\otimes U)C=\lambda C U,\qquad |\lambda|=1 .
```

Indeed equality of the channels on each pure input forces equal output vectors up to phase. Testing sums of any two basis vectors makes the phases identical because the output columns are independent.

Write $`u_j=U e_j`$. The vector $`u_j\otimes u_j`$ has no entries off the matching-label diagonal. Therefore $`u_j`$ has exactly one nonzero coordinate. Unitarity gives a permutation and phases. Comparing the diagonal entries shows that every phase is $`\lambda`$. Thus only **a permutation times a common phase** is possible. Requiring the linear isometry itself to intertwine sets $`\lambda=1`$. For small contractible loops the permutation is the identity by continuity. Accordingly the local curvature is at most scalar for the channel, and zero for the linear isometry, by the second-order expansion of transport around small rectangles. In fact a frame change can set the connection to zero at the basepoint by prescribing its first derivatives there. Around a coordinate square of side $`\epsilon`$ starting there the transport is $`I-\epsilon^2(\partial_i B_j-\partial_j B_i)+O(\epsilon^3)`$ by integration on its four sides. In that frame the coefficient up to sign is the curvature.

There are less restrictive choices.

* After dephasing the input labels, the same channel covariance on basis states requires one nonzero coordinate per column, since the left side is pure and the right side is a mixture of matching labels. All independent column phases now work on every input. Locally arbitrary diagonal anti-Hermitian connections in a fixed label frame are allowed.
* For three separate unitary transports, write $`(V\otimes W)C=\lambda C U`$. The product of the two output columns must be supported on the matching-label diagonal. Both columns must therefore have the same single occupied coordinate as the input column of $U$. The permutations agree, but the phases only satisfy $`v_j w_j=\lambda u_j`$ in multiplicative notation. This tests a correlated transport law across three legs.
* Merely conserving the total current allows every $K$ in Section 2, including noncommuting connections. A single fixed copying basis is much more structure.

The three-index array of $C$ in label bases is the diagonal array of the [shared-record calculation](raymemory.md). The [ATG cost](cost.md) concerns sharing that array with the specified label dimension and geometry. It charges neither the above intensity comparison nor a law of time evolution. Its arithmetic costs for independent and jointly controlled labels supply no postulate requiring a common calibration between the routes. These are conditional restrictions on the apparatus and its transport, with no derivation of a preferred gauge group or of gravitational dynamics from record keeping alone.

Run [the exact checks](check_flavorflux.py) for the [results](flavorflux_results.txt). They test finite instances of the current, scaling, copying and holonomy calculations. The continuous arguments above are analytic.
