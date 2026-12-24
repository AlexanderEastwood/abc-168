# Can the detector line up with a quantum reference?

Start with two perfectly correlated three-level systems. Each one by itself gives three equally likely answers. Let a movable reference interact **only with the first**, then ask whether that system lines up with a chosen direction on the reference.

* If the reference follows any prescribed classical motion and only drives unitary rotations, the answer is yes **one time in three**.
* Give the reference quantum kinetic energy and a specified coupling. The answer can be yes **every time**, with exactly the same symmetry. Each system still looks completely random by itself.
* There is a sharp minimum time for this alignment in the model, even with unlimited strength for the allowed controls.

This is a proposed simulator test. No runs are discarded. The comparison applies to classical orientations that drive unitary rotations without feedback. The reference describes **internal orientation**. These equations assume time and give no gravitational dynamics.

## 1. What the apparatus can do

Use the fine triplet of the [joint sector](README.md) and its conjugate partner from the [two-path experiment](interferometer.md). The arithmetic branch group acts trivially here. The fine part of the continuous symmetry is $U(3)$. The other factors act trivially on the active degrees of freedom. We give the formula for $d$ levels so the role of three can be checked.

Represent a pair ket by a complex matrix $X$ with $`\mathrm{tr}(X^\dagger X)=1`$, using the basis $`|i,\bar j\rangle`$. The symmetry sends $X$ to $`kXk^\dagger`$. The initial pair is $`s=I/\sqrt d`$. Give the orientation $`R\in U(d)`$ a wavefunction with normalized Haar measure and the left shift action. It starts in the constant state, independent of the pair.

All invariant pure states have the form

```math
(JX)(R)=R X R^\dagger .
```

Indeed, removing $R$ and $`R^\dagger`$ leaves a left-invariant function, constant almost everywhere. The map $J$ preserves inner products. It identifies the joint invariant sector with $d^2$ complex amplitudes. The matrix $X$ gives coordinates in the moving frame. The laboratory pair alone generally has a mixed state.

A Hamiltonian $V$ specified in the frame of the rotor acts on the first system as $`RVR^\dagger`$ and leaves the partner idle. It acts by $`X\mapsto VX`$ as an operator in these coordinates. A rank-$`r`$ test $E$ on the first system similarly measures the moving projector $`RER^\dagger`$, with probability

```math
p_E=\mathrm{tr}(E X X^\dagger).
```

All these joint operations respect the simultaneous symmetry. For $d=3$, $`E=|1\rangle\langle1|`$, the old rank-two flag gate can use the plane $`I_3-E`$ wholly inside the fine band, with zero action of that projector on the coarse band. A zero flag then indicates alignment on the fine inputs used here. Preparing the flag in the minus eigenstate of the bit flip instead implements the sign $`2E-I_3`$ and leaves the flag separable. Access to these planes and a timed coupling are design assumptions.

## 2. Letting the reference move

Put a bi-invariant kinetic energy on the rotor. Write $`\Delta>0`$ for the energy gap between its constant and traceless matrix modes and $`\tau=\Delta t/\hbar`$. On the invariant sector the dimensionless free Hamiltonian is

```math
H_0=I-P_s,\qquad P_s X=\frac{\mathrm{tr}X}{d}I.
```

To see this directly, take a trace-orthonormal Hermitian basis $`T_a`$ with $`\mathrm{tr}(T_aT_b)=\delta_{ab}`$. The negative sum of squared derivatives along $`R\mapsto R\exp(iu T_a)`$ acts on $JX$ by the double commutator

```math
\sum_a [T_a,[T_a,X]]=2dX-2\mathrm{tr}(X)I.
```

Here $`\sum_a T_a X T_a=\mathrm{tr}(X)I`$ by matrix completeness. Scaling the Laplacian by $`\Delta/(2d)`$ gives the stated Hamiltonian. Only these two energies occur on this sector. In particular a free wait acts as

```math
X\longmapsto P_sX+e^{-i\tau}(X-P_sX).
```

A pulse can put weight into the excited rotor modes. The waiting phase then affects what the first system does relative to the rotor. The external pulse source can supply energy. The control protocol and gap are additional inputs. [Poulin and Yard](https://arxiv.org/abs/quant-ph/0612126) study backreaction in a different reference, a spin gyroscope.

## 3. A direct experiment and its classical control

Take $d=3$. In the classical comparison, allow the reference to wander arbitrarily, even with temporally correlated noise. On each history the first system starts maximally mixed and undergoes local unitary rotations. The partner stays idle. Thus the first marginal is $`I_3/3`$ **on each history**, and every final rank-one direction read in that frame has probability $1/3$. This argument assumes the initial pair is independent of that classical history and there is no measurement feedback, filtering, reset or extra information carrier.

Here are three protocols in the kinetic model. Each starts afresh from $s$. The time column is in units of $`\hbar/\Delta`$.

| Operation before the test | Elapsed time | Probability of alignment |
|---|---:|---:|
| No pulse, free wait | any | $1/3$ |
| Apply the sign $`2E-I_3`$, then wait | $`\pi`$ | $25/27$ |
| Apply the phase $`\omega E+(I_3-E)`$, then wait, $`\omega=e^{2\pi i/3}`$ | $`2\pi/3`$ | $1$ |
| Leave the coupling $`V=I_3-E`$ on while the rotor moves | $`\pi\sqrt3/2`$ | $1$ |

The first two pulsed protocols idealize the pulse duration as zero. A phase pulse can compute the flag, phase the zero outcome and uncompute it coherently. For the sign protocol the alignment amplitude is $`(4e^{-i\tau}-1)/(3\sqrt3)`$. For the $`\omega`$ protocol the two unwanted diagonal entries vanish because $`2+\omega+\bar\omega(1-\omega)=0`$. The surviving matrix is a phase times $E$. We use $V$ in gap units below, so $`V=I_3-E`$ means a physical coupling strength $`\Delta`$.

The last protocol uses a **finite constant coupling**. On the span of $s$ and $E$, left multiplication by $E$ is the orthogonal projector onto the unit matrix vector $E$. Thus the total Hamiltonian there is $`2I-P_s-|E\rangle\langle E|`$. Up to a common phase the evolving matrix is

```math
X(\tau)=\cos(\tau/\sqrt3)s+i\sin(\tau/\sqrt3)E.
```

This two-dimensional calculation is the same as [Farhi and Gutmann's analog search, equations 4–12](https://arxiv.org/pdf/quant-ph/9612026#page=2), with a reversed sign and an energy offset. Here the direction is supplied in advance. The task is alignment with a moving reference.

**Two paths.** After the alignment protocol, split a fresh path qubit equally and apply $`2E-I_3`$ on just one arm. With a calibrated relative phase $`\phi`$, recombination gives

```math
p_+(\phi)=\tfrac12[1+(2p_E-1)\cos\phi].
```

The ideal aligned system gives full visibility. The passive classical model gives at most $1/3$ visibility, even with an extra random scalar path phase independent of the scan setting. An unknown phase can shift the fringes. Counting the alignment flag directly avoids that problem. A detector that can reset the first system into its own preferred direction could fake perfect alignment. The restrictions on the coupling matter.

**Preparation check.** Even if the classical label is correlated with imperfect input pairs, let $F$ be their average initial probability of the singlet $s$. The classical comparison obeys

```math
F\le\left(\sqrt{p_E/3}+\sqrt{2(1-p_E)/3}\right)^2.
```

Pull each final test back through its history. On $s$ the resulting local projector has probability $1/3$. Split the overlap with each pure input into the two orthogonal outcomes and use Cauchy–Schwarz. The right side is concave in the probability, so averaging gives the claim for mixtures too. A perfect alignment with $F>1/3$ excludes this enlarged passive model. Initial fidelity and final alignment require comparable ensembles on separate trials.

## 4. The fastest possible alignment

**Theorem.** Start at $s$. Allow the fixed drift $`H_0`$ and arbitrary piecewise continuous Hermitian controls acting by left multiplication, with finitely many instantaneous left unitary pulses allowed. There are no further active levels, measurements or ancillary memories during the evolution. For $`1\le r\lt d`$ put

```math
\alpha=\arccos\sqrt{r/d},\qquad v=\frac{\sqrt{r(d-r)}}{d}.
```

The greatest possible probability for a fixed rank-$`r`$ test at time $`\tau`$ is

```math
\boxed{\displaystyle p_{\max}(\tau)=\cos^2\big(\max\{0,\alpha-v\tau\}\big).}
```

For a single direction in the triplet the earliest perfect hit is $`\tau_*=(3/\sqrt2)\arccos(1/\sqrt3)\simeq 2.026533`$. The phase protocol above takes about $2.094395$. The finite constant protocol takes about $2.720699$. Their control resources differ.

**Proof of the bound.** Let $p$ be the sum of the largest $r$ squared singular values of $X$. This is the maximum of $`\mathrm{tr}(DXX^\dagger)`$ over rank-$`r`$ orthogonal projectors $D$. It dominates $`p_E`$ and is unchanged by left pulses. Away from pulses, after a common phase is dropped,

```math
\dot X=i\frac{\mathrm{tr}X}{d}I-iV X.
```

At a maximizing $D$, the control term makes zero contribution because $D$ commutes with $`XX^\dagger`$. Set $`a=\mathrm{tr}(DX)`$ and $`b=\mathrm{tr}((I-D)X)`$. The term involving $`a\bar a`$ drops out of the real part, leaving

```math
|\dot p|\le \frac{2}{d}|a||b|
\le \frac{2}{d}\sqrt{rp(d-r)(1-p)} .
```

The last step uses the Frobenius norms of $DX$ and $(I-D)X$. The argument also covers ties. The maximum is absolutely continuous on each compact smooth segment, and at any time when it is differentiable each active projector gives its derivative by touching from below. Thus $`\arccos\sqrt p`$ decreases at speed at most $v$ almost everywhere before the first hit of one. Integrate on closed intervals before the hit from $p(0)=r/d$ and use continuity at the hit.

**Attainment.** Set $D=E$ and $B=I-E$. Apply $E-iB$ at time zero. Then use

```math
V=\frac{rE+(d-r)B}{d}.
```

Until the hit, the solution up to common phase is

```math
X=u E-iw B,\qquad
u=\frac{\cos(\alpha-v\tau)}{\sqrt r},\qquad
w=\frac{\sin(\alpha-v\tau)}{\sqrt{d-r}}.
```

Substitution gives $`\dot u=(d-r)w/d`$ and $`\dot w=-ru/d`$, as required. For a later requested endpoint simply wait at $s$ before starting. The claim concerns the time of the readout. It does not require the aligned state to stay put after the protocol ends.

[Malvetti](https://arxiv.org/abs/2401.07024) develops the general singular-value approach to fast local control. [Malvetti and Van Damme, section 4](https://arxiv.org/pdf/2405.20034#page=8) solve a related qutrit problem with a product coupling $`A\otimes B`$ and evenly spaced local spectra. Our interaction is a projector onto a maximally entangled state up to sign and a scalar, with control on one side. We make no priority claim.

## 5. What is still random?

Tracing over the rotor averages $`RXX^\dagger R^\dagger`$ over all orientations. The result is always $`I_d/d`$. The same holds for the partner. Alignment is a correlation between the first system and the rotor. It can be perfect without selecting an absolute direction. The conditional wavefunction at fixed orientation has changed, so the rotor can no longer be modeled as a passive random choice of lab rotations.

The [memory and control calculation](storage.md) determines exactly how much quantum information can survive the loss of different registers. Its [two-probability entanglement test](storage.md#3-where-does-the-original-entanglement-go) checks for entanglement of the active system and rotor separately from the alignment count. The [checks](check_rotor.py) verify the kinetic spectrum, pulse identities and sharp trajectory, including direct propagation by the full matrix equation. See [output](rotor_results.txt).
