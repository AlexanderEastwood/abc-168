# Can a freely falling laboratory keep a spinor record?

**A second conditional clock test.** Suppose a laboratory sends a single unknown two-state record along its own worldline. Require the output ray to agree with transport by the chiral connection and require a deterministic quantum channel. On the real Einstein branch, if freely falling laboratories with two distinct velocities at each event can do this accurately to first order, the proposed clock metric must be the canonical metric up to an overall constant.

Only relative states need be tested. No absolute flux calibration is needed. The extra input is a specific rule connecting an unknown qubit to spacetime parallel transport. Ordinary quantum mechanics alone does not impose that rule.

## 1. Which two frames are compared?

Assume the [separated pulse result](conformalphase.md) on a connected patch where the Weyl tensor is nonzero somewhere. Then the canonical metric $h$ is real Einstein, and the connection $A$ is its chiral spin connection. A candidate clock metric with the same light cone has

```math
 h=e^{2\omega}g
```

for a real function $`\omega`$. Use signature $(-,+,+,+)$. The lab follows a timelike curve with $g$-proper time $s$ and unit tangent $u$. Its $h$-unit tangent is $`v=e^{-\omega}u`$. Choose coframes paired by this rescaling. Assume their spatial axes are known up to rotations.

Use spin frames adapted to $v$ at the two ends of a segment. Let $L$ be the spin transport by $A$ from the initial to the final lab frame, and $P$ the corresponding $h$-parallel transport of four-vectors. Use the convention identifying $`x=(x^0,\mathbf x)`$ with $`x^0 I+\mathbf x\cdot\boldsymbol\sigma`$, on which $L$ acts by $`X\mapsto LXL^\dagger`$. The determinant is minus the Lorentzian squared length. One can equivalently use the conjugate spinor convention with corresponding spatial axes. For background on this [spinor action on positive matrices](https://arxiv.org/pdf/quant-ph/0011111#page=2), note that the spatial Pauli matrices represent ordinary local spin here, distinct from the [internal sign problem](spinlift.md).

In the initial frame write

```math
 w=P^{-1}v_{\mathrm{end}}=(\cosh\eta,\mathbf b),\qquad
 |\mathbf b|=\sinh\eta,\qquad \eta\ge0.
```

Thus $`\eta`$ is the rapidity between the two lab velocities compared by this transport. Since $L$ has determinant one and $`L^{-1} I L^{-\dagger}`$ represents $w$,

```math
 L^\dagger L=\cosh\eta\,I-\mathbf b\cdot\boldsymbol\sigma,\qquad
 \frac{s_{\min}(L)}{s_{\max}(L)}=e^{-\eta}.
```

Independent rotations of the two lab triads leave that ratio unchanged. Our physical test demands the normalized target $`\rho\mapsto L\rho L^\dagger/\mathrm{tr}(L\rho L^\dagger)`$ in these endpoint frames. Multiplication of the spinor representation by a nonzero common scalar has no effect.

## 2. Four rays identify the boost without a brightness scale

Use pure input states $`\rho_i=(I+n_i\cdot\boldsymbol\sigma)/2`$ at the four vertices of a regular tetrahedron. Let $`F_{ij}=\mathrm{tr}(\rho_i\rho_j)`$ and $`F'_{ij}`$ denote the same overlap of the two normalized target outputs. Define $`p_i=\mathrm{tr}(L\rho_iL^\dagger)`$. This is a squared norm, not generally a probability. Then

```math
 p_i=\cosh\eta-\mathbf b\cdot n_i,\qquad
 1-F'_{ij}=\frac{1-F_{ij}}{p_i p_j}.
```

The second identity follows by taking the squared modulus of the determinant of the two normalized spinor columns before and after transport. It survives unknown individual column phases. The pair readings therefore determine $`d_{ij}=p_i p_j`$. For three distinct indices,

```math
 p_i=\sqrt{d_{ij}d_{ik}/d_{jk}},\qquad
 \cosh\eta=\tfrac14\sum_i p_i,\qquad
 \mathbf b=-\tfrac34\sum_i p_i n_i .
```

The last two formulas use the [tetrahedral frame identity](spinflux.md#3-four-local-readings-and-a-sharp-conditioning-bound). The [triangle schedule CCA](spinrays.md) can index these four preparations under the chosen encoding. These are ensemble readings, requiring repeated preparations. The formulas assume the projective transport model. Arbitrary mixed outputs of a noisy device need not fit it.

**A deterministic obstruction.** If a trace-preserving quantum channel on the unknown input produces exactly these target pure states, every Kraus matrix $K$ must take each input column into its target line or to zero. Then $L^{-1}K$ has at least three distinct eigenlines, forcing a scalar in two dimensions. Trace preservation gives $`L^\dagger L`$ proportional to the identity, hence $`\eta=0`$. Three rays suffice for this obstruction. The four-ray comparison gives a calibrated three-component result. A device given the input label could instead prepare each output directly, which would be a different test.

## 3. A short trip measures a gradient

Write $`a=\nabla^g_u u`$ for the lab's four-acceleration. The [conformal connection formula](https://arxiv.org/pdf/1107.1675#page=4) gives

```math
 \nabla^h_u v=e^{-\omega}
 \left(a+\mathrm{grad}_g\omega+u(\omega)u\right).
```

Indeed the change on $`\nabla_u u`$ is $`2u(\omega)u+\mathrm{grad}_g\omega`$ and differentiating the normalization subtracts one $`u(\omega)u`$. At the initial event the vector on the left is spatial in the $h$ frame. Its three components there are precisely those of the vector in parentheses in the $g$ frame. Call this three-vector $`A_u`$. Differentiating the inverse parallel transport gives, for a short future interval of $g$-duration $s$,

```math
 \mathbf b=sA_u+O(s^2),\qquad \eta=s|A_u|+O(s^2).
```

If the lab falls freely for $g$, then $a=0$ and $`A_u`$ consists of the three spatial derivatives of $`\omega`$ in its rest frame. For an accelerated lab a cancellation is possible. It is essential to specify which worldlines represent free fall.

For one unknown input, let the success probability be at least $`p(s)=1-\alpha s+o(s)`$ on all states and allow conditional worst trace distance error. By the [optimal filter comparison](boostcost.md), the smallest errors at the two levels of testing are

```math
 \begin{aligned}
 E_{\mathrm{solo}}(s)&=(6-4\sqrt2)\,(|A_u|-\alpha/2)_+\,s+o(s),\\
 E_{\mathrm{ref}}(s)&=\tfrac12(|A_u|-\alpha/2)_+\,s+o(s).
 \end{aligned}
```

In the second line even an untouched classical bit correlated with the input suffices. The subscript $+$ means the positive part. Exact conditional transport is possible with minimum success $`e^{-2\eta}`$. Thus first-order discards can mask a first-order boost. A guarantee of deterministic or $1-o(s)$ success prevents this loophole.

**Only four inputs.** Even without the full minimax test, deterministic $o(s)$ accuracy on the four fixed tetrahedral states forces $`A_u=0`$. For a pair the logarithmic slope of $`1-F'_{ij}`$ at zero is $`A_u\cdot(n_i+n_j)`$. In tetrahedral axes the six sums are $`\pm 2e_k/\sqrt3`$ for $k=1,2,3$. Some pair therefore has slope at least $`2|A_u|/3`$. Trace distance for this pair of pure states is $`\sqrt{1-F'_{ij}}`$, initially $`\sqrt{2/3}`$. It increases at rate at least $`\sqrt{2/3}|A_u|/3`$. A trace-preserving channel cannot increase trace distance since each output test pulls back to an input test. By the triangle inequality one of its two outputs must have error at least $`s\sqrt{2/3}|A_u|/6+o(s)`$. This lower bound does not claim optimality for the finite set.

**Only relative readings.** Even if the deterministic outputs $`\tau_i`$ are mixed, it suffices that their six overlaps $`\mathrm{tr}(\tau_i\tau_j)`$ agree with the model to $o(s)$. Indeed for their Bloch vectors $`m_i`$,

```math
 \sum_{i\lt j}\mathrm{tr}(\tau_i\tau_j)
 =2+\tfrac14\left|\sum_i m_i\right|^2+
 \tfrac14\sum_i(1-|m_i|^2).
```

For the target this sum is $2+O(s^2)$, since the unit vectors initially sum to zero and their common final rotation is irrelevant. Thus each purity deficit is $o(s)$. The squared trace distance for each pair equals one minus the overlap minus a quarter of the two purity deficits. It therefore agrees with the target through first order. The increasing pair above is still impossible unless $`A_u=0`$.

**Three unknown rays with discards.** For any three fixed distinct pure inputs, conditional trace-distance errors $o(s)$ already require $`\alpha\ge2|A_u|`$, given the success floor on all inputs. To prove it, pull the accepted map back by $L^{-1}$ on both sides of its output. Write the resulting Kraus operators as $`M_k=c_k I+H_k`$ with $`H_k`$ traceless. Since $L$ and its inverse are bounded, on each test projector $R$ the pulled-back output equals a bounded scalar times $R$ plus $o(s)$ in trace norm. In particular

```math
 \sum_k\|(I-R)H_k R\|_F^2=o(s).
```

Summing the three expressions gives a positive definite quadratic form on each traceless matrix by the three-eigenline argument. Thus $`\sum_k\|H_k\|_F^2=o(s)`$. The off-diagonal blocks of the same outputs now give $`(I-R)(\sum_k\bar c_k H_k)R=o(s)`$ for all three projectors. By the same injectivity, $`\sum_k\bar c_k H_k=o(s)`$. Expanding the map therefore gives

```math
 \mathcal E(\rho)=\left(\sum_k |c_k|^2\right)L\rho L^\dagger+o(s)
```

uniformly on states. Bounded success on the strong singular vector and the floor on the weak one force $`p(s)\le e^{-2\eta}+o(s)`$, as claimed. Conversely the universal filter bound attains $o(s)$ accuracy under this first-order condition. The proof assumes the actual three outputs are tested against their targets, whereas the preceding four-state argument for deterministic channels uses overlaps alone.

## 4. Two velocities and the clock

Suppose the first-order boost vanishes for freely falling labs at two distinct future unit velocities at the same event. Then $`d\omega`$ is proportional to both metric duals, so it vanishes there. For quantitative recovery let the second velocity be $`u'=\cosh\chi\,u+\sinh\chi\,e_1`$ with $`\chi>0`$. The corresponding spatial axis is $`e'_1=\sinh\chi\,u+\cosh\chi\,e_1`$. Consequently

```math
 u(\omega)=\frac{(A_{u'})_1-\cosh\chi\,(A_u)_1}{\sinh\chi}.
```

Here both labs are geodesic for $g$. Nearly equal velocities make this reconstruction poorly conditioned. One congruence alone can miss an arbitrary time dependence, for example comoving geodesics when the two metrics are in synchronous spatially homogeneous form up to a time-dependent lapse.

If the test holds at every event, $`\omega`$ is constant, so $g$ is Einstein with its scale still free. This uses a causal comparison and the operational assumption of a particular spin transport. It does not use a constraint on the absolute spinor amplitude.

## 5. Why a detector might evade the inference

The [split-trip comparison](routeclock.md) replaces the demand for first-order accuracy by optimality and consistency on every subinterval. The [massive particle example](movingprobe.md) works out how carrying momentum changes both the target and the recovery problem.

An apparatus may transform with the transported spinor. For example take the connection along the lab path in its instantaneous spin frame and keep only the anti-Hermitian part of the infinitesimal generator. A time-dependent rotation changes the generator by unitary conjugation and an anti-Hermitian frame derivative, so this prescription respects the choice of rotating spatial axes. It gives a unitary channel for **every** $`\omega`$. It changes the projective action whenever a boost is present. A rule transporting both the system and its comparison frame can likewise preserve all their mutual inner products.

The usual [current conservation test](spinflux.md) has another freedom in its scalar density or coupling. The two tests have different additional assumptions. Neither proves that nature must transport a standalone unknown qubit by the full projective parallel map relative to an independently falling detector. Curvature holonomy of a classical field, quantum state evolution and an endpoint detector calibration are distinct physical ingredients.

Run [the checks](check_spinclock.py) for the [results](spinclock_results.txt). The geometry and infinitesimal limits above are analytic arguments.
