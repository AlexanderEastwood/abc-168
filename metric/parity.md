# Four readings for handedness, on one timelike trajectory

How much easier is it to tell whether two orientations have the same handedness than to recover their entire relative orientation? In the calibrated two-wave experiment the sharp counts agree.

| Task | Directions fixed in advance | Adaptive directions |
|---|---:|---:|
| Tell the sign of $`\det C`$ | 6 | 4 |
| Recover $`C\in O(3)`$ | 6 | 4 |

Here a reading is the Ricci tensor contracted twice with a chosen unit timelike direction, in a specified calibrated frame. The counts apply to the limiting experiment and to **uniformly stable** recovery at sufficiently small finite parameters. The [fixed lower bound](event.md#3-why-five-linear-readings-cannot-suffice) even allows arbitrary fixed linear combinations. The adaptive lower bound for the sign uses the directional restriction on the first two readings. The third can be any linear combination. With adaptation, one test body can take the four readings at strictly successive events. Only its first three readings are used to select its next maneuver.

These are ideal classical measurements in the supplied gravity model. A Ricci contraction can itself require multiple instruments to estimate. We assume test motion without backreaction, with known controls and no extra measurements of the trajectory. The result is a count of scalar outputs.

## 1. A lower bound even if only the sign matters

Subtract the known offsets in each limiting measurement. A directional contraction anywhere in the [controlled two-wave overlap](collision.md#2-a-controlled-limit-through-the-collision) takes the form

```math
a^\top C b,\qquad a,b\in\mathbb R^3.
```

Indeed the transverse free wave is a sum of two known vector waves acted on by the two orthogonal factors. Its directional derivative has the same form. Its squared length has a single cross term, with the known factor absorbed into $a$. The limiting metric is independent of the orientations. Conditional on previous answers, this argument also applies at different controlled events.

**Lemma.** Given arbitrary $`a_i,b_i`$ for $i=1,2$ and any real linear functional $L$ on three-by-three matrices, there are $`C_+,C_-`$ in opposite components of $O(3)$ with

```math
a_i^\top C_+ b_i=a_i^\top C_- b_i=0,\qquad L(C_+)=L(C_-).
```

Normalize all four vectors and choose line signs so the pair angles $`\alpha,\beta`$ for the $a$ and $b$ vectors respectively are acute. First assume both pairs are independent and the angles unequal. By transposing and swapping the roles of the vectors if needed, assume $`\alpha<\beta`$.

Let $z$ be a unit normal to the $a$ plane. Let $A$ travel along a half circle in $`a_1^\perp`$ from $z$ to $-z$. Put $`P=A-(A\cdot a_2)a_2`$. Since $`|A\cdot a_2|\le\sin\alpha`$, we have $`|P|\ge\cos\alpha>\cos\beta`$. Set

```math
B=\frac{\cos\beta}{|P|^2}P
  +\sqrt{1-\frac{\cos^2\beta}{|P|^2}}\,\frac{a_2\times P}{|P|}.
```

This is a continuous choice of a unit vector perpendicular to $`a_2`$ with $`A\cdot B=\cos\beta`$. The oriented isometry sending $`(b_1,b_2)`$ to $(A,B)$ defines a continuous path $C$ in $SO(3)$ satisfying both zero conditions. At the two endpoints $A$ and $B$ both reverse. Thus $C$ sends the common unit normal $`n=(b_1\times b_2)/\sin\beta`$ to the same vector $d$ at both endpoints. This vector is perpendicular to $z$ because $`Cb_1=\pm z`$ there. The average of the endpoint matrices is $`dn^\top`$.

Now reflect the entire path by left multiplication with $`I-2zz^\top`$. Both zero conditions are preserved. This other path has negative determinant, and its two endpoints have **exactly the same average** as the first pair. By continuity, $L$ attains the value $`L(dn^\top)`$ somewhere on each path. This proves the claim. Zero vectors, equal angles, dependent pairs and right angles follow by approximating the four vectors by generic ones, keeping $L$ fixed and taking a subsequence of the two resulting matrices by compactness.

In an adaptive experiment take the branch where the first two centered answers are zero. Along this branch the two choices of vectors and the third functional are fixed. The lemma produces opposite signs with the same three answers. No continuity of the decision rules is required. A protocol specified only on attainable answers may first be extended arbitrarily, since the resulting common answers are attainable.

### Robustness of the obstruction

Suppose every allowed reading, conditional on the controls already chosen, is within $`\varepsilon`$ of the corresponding limiting affine reading uniformly over $C$ and over the allowed controls. Then errors of size at most $`\varepsilon`$ in each finite-model reading suffice to make the entire three-answer transcript identical for opposite signs. Feed the algorithm the common limiting answers just constructed, including known offsets. Each can be produced from either finite experiment within the error allowance. Even parameter-dependent decisions cannot remove this obstruction.

Thus no positive tolerance in normalized units can work uniformly as $`\varepsilon\to0`$. This covers bounded families of timelike directions, compact observation neighborhoods in the controlled limit, and test trajectories with bounded scaled durations and boosts in parallel frames. Geodesic transport and position estimates on such paths are uniform by the trajectory equations below. This conclusion does not exclude an ill-conditioned exact sign determination at some fixed finite scale, unbounded boosts, or a different measurement law.

## 2. A single body can collect the four answers causally

The [adaptive reconstruction](adaptive.md) uses three initial contractions and a fourth chosen from a finite menu. Its same-event analysis refers to access to a stored tensor. Here one can actually move the measurement events apart. Fix an interior observation event in the calibrated overlap and the finitely many velocities of the successful design, all in one orthonormal frame. As in the [observer construction](observers.md), the body first follows the reference geodesic with its parallel frame until that event. It then accelerates to the first prescribed direction before the first reading.

Work first in the flat scaled limit. Let $`v_i`$ be the chosen future unit velocities, and write $`\tau`$ for scaled proper time. Interpolate any two successive velocities $v,w$ during time $`\delta>0`$ by

```math
J=(1-f)v+fw,\quad f=3s^2-2s^3,\quad
V=\frac{J}{\sqrt{-\eta(J,J)}},\qquad s=\tau/\delta.
```

Here $`\eta`$ is the Minkowski metric, and the local clock restarts at each transition. The reverse triangle inequality gives $`\sqrt{-\eta(J,J)}\ge1`$. Each trajectory is future timelike. The first three readings precede a coasting interval of length $`\delta`$ for processing the data onboard, then the chosen final transition. The test body may stay in the third velocity during processing. Total elapsed scaled proper time is $`5\delta`$ including the initial acceleration. All velocities in this prescription are known once the menu member is selected.

Let $M$ be the maximum Euclidean norm of the prescribed four-vectors over the finite menu, so $`|V|_{\rm Euclidean}\le M`$. All observation events in this limiting motion are within Euclidean distance $`5M\delta`$ of the initial event. The proper acceleration in scaled units is bounded by

```math
\frac{3 M(1+M^2)}{\delta}.
```

Indeed the Euclidean norm of $`dJ/d\tau`$ is at most $`3M/\delta`$, and differentiating the normalizing factor gives the extra factor $1+M^2$. In the finite metric use a parallel frame $`e_a`$ along the accelerated curve, prescribing the controls in that frame by

```math
\dot X^\mu=V^a e_a^\mu,\qquad
\dot e_a^\mu=-\widetilde\Gamma^\mu_{\rho\sigma}\dot X^\rho e_a^\sigma.
```

The frame remains orthonormal. Proper acceleration is given by $`\dot V`$ in the parallel frame, so the same bound holds exactly. A frame parallel along the path need not have the four-velocity as its time axis.

For each menu choice fix the whole path temporarily. As $`\delta\to0`$ the limiting four readings converge in $C^1(O(3))$ to the same-event four readings by smoothness of the limiting waves, since the paths in flat space are independent of $C$. Choose a small **fixed** $`\delta`$ first. The [controlled convergence](collision.md#2-a-controlled-limit-through-the-collision) and continuous dependence for the displayed trajectory equations then bring the exact moving readings arbitrarily close to those limiting moving readings, including one orientation derivative, as $`\ell,A^{-1}\to0`$. Only a finite number of piecewise smooth control paths is involved. In particular the first three readings are common to all menu choices.

The same menu rule now works with the margins in the [stability proof](adaptive.md#3-one-further-direction-chosen-stably). Choose both perturbations small enough to retain the safe balls and at least half the original lower distance bound there. Noise below a fixed positive threshold in normalized units still determines a safe fourth maneuver. Any two orientations consistent with all four measurements then differ by at most a constant times the error. Since different determinant components have Frobenius distance at least two, sufficiently accurate readings recover the sign as well.

In physical units the onboard waiting time is $`A\ell\delta`$ and the acceleration bound is divided by $`A\ell`$. Thus any prescribed finite processing latency and any positive upper acceleration limit can be accommodated by increasing $`A\ell`$. There is a cost. The raw Ricci signals scale down as $A^{-2}$, so this conclusion gives no uniform tolerance in raw physical units.

The [sampling-line test](lines.md) counts the actual changes of course needed for handedness under further radial assumptions.

## 3. Reproduction

Run `python3 -I -B metric/check_parity.py`. The [script](check_parity.py) verifies rational examples of both paths, the common average, and the timelike control and acceleration bound. See the [recorded output](parity_results.txt). The general obstruction and persistence arguments are mathematical proofs above.
