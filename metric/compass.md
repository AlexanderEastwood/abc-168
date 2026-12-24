# Which reference direction does the apparatus supply?

The [scalar measurement](scalar.md) and the [wavefront limit](edge.md) require no observer's compass. The **preparation** still carries information about direction. In those tests the fast and slow axes of the shear were aligned with the rectangular periods. Remove this alignment and a whole worldline of perfect local measurements can fail. A single geometrical axis obtained from a trip around the universe restores the comparison.

## 1. A counterexample with unknown polarization

Replace the initial shear matrix $`D=\mathrm{diag}(1,-1)`$ by the constant matrix
```math
D_\varphi=R_\varphi^\top D R_\varphi
```
in [the same data](remote.md#1-the-experiment). Any polarization $`\varphi`$ is allowed on the rectangular torus. The tensor coefficients are periodic. The angular trace and determinant of the expansion are unchanged, and the momentum constraint uses only that trace and angular translation invariance. Thus the constraints still hold.

On the common cover, pulling back by a rotation $`R_\alpha`$ of the two angular coordinates takes
```math
(\theta,\varphi)\ \mapsto\ (\theta+\alpha,\varphi+\alpha).
```
This holds for the setting, metric, velocity and expansion, hence also for the subsequent solutions by uniqueness. The gauge bundles and connections pull back with the setting. In particular a base observer at $x=y=0$ has identical local observations in corresponding frames throughout the common regular evolution. The argument works for **every** local tensor and all their derivatives, and for probes confined to corresponding simply connected neighborhoods. It leaves room for experiments that compare globally identified points or paths around a cycle.

For a compact example take $`D_0=5`$, $M=2$ with windings $5$ and $3+4i$. Set the polarization equal to the setting angle in each world. The rotation between them does not preserve the rectangular lattice. The [subgroup invariant](torus.md#5-counting-the-unseen-alternatives) already distinguishes their initial maps up to arbitrary relabelling. Yet both give the same local response. A local test taking the fast and slow axes as its reference measures $`\theta-\varphi`$. The alignment assumption in the original tests is substantive.

## 2. Restoring the comparison with one global axis

Before the shear arrives, suppose the observer knows the undirected shortest angular period in a parallel frame. Use it as the first direction of the initially orthonormal pair in the [Jacobi construction](edge.md#1-the-observers-construction), with either perpendicular choice for the second. In those indices $L$ is proportional to $`D_\theta`$ up to coordinate sign choices. Hence
```math
\frac{(L_{11}-L_{22})^2}
{(L_{11}-L_{22})^2+4L_{12}^2}=\cos^2 2\theta
```
at **every** reading with $`L\ne0`$. This is exact with arbitrary unknown $`\varphi`$. For $`\theta-\varphi=\pi/4\bmod\pi/2`$ the latitude stays fixed by reflection in the shear axes on the cover. The wavefront proof in rotated coordinates excludes persistent vanishing of $L$ immediately after arrival in any other case. In this exception $S$ tends in direction to $`D_\varphi`$, so use one minus the same ratio for $S$ in the limit. These formulas recover the compact class even in this exceptional case.

## 3. When a light signal can mark that axis

For illustration take the homogeneous pre-pulse region with $`\mu=0`$. Use a comoving observer and emit null rays in the angular plane at fixed $z$. This plane can be identified from mixed Ricci. Translation momenta are conserved, so the rays follow straight lines in the angular coordinates. Between radii $`a_1,a_2`$ the coordinate distance they cover is
```math
\int_{a_1}^{a_2}\frac{da}{a\sqrt{f(a)}}=
\frac{\mathrm{arcosh}(a_2/a_h)-\mathrm{arcosh}(a_1/a_h)}
{\sqrt{\kappa\sigma}},\qquad a_h^2=\frac{\gamma}{2\sigma}.
```
This follows from the [homogeneous metric](torus.md#2-an-exact-expanding-solution) and the null condition. The first return of a simultaneous fan of such rays is along the shortest lattice direction, because a ray returns precisely when its displacement is a lattice vector. Its coordinate length is $`\sqrt2\pi D_0`$. The direction is unique up to sign for $`M\ge2`$. This particular preparation works if the homogeneous observation window permits that much travel. For example choose a finite pre-contact interval after initialization long enough for this travel in the homogeneous solution. On the cover place the front at $d$ beyond that interval in conformal time and take the third circle sufficiently long for a unique first arrival. Smooth solutions for sufficiently weak nonzero pulses stay regular up to that fixed time and a little beyond arrival by continuous dependence near the homogeneous solution. This follows by iterating the [reduced integral equation](remote.md#3-the-travelling-response) on finitely many short time intervals. Before contact the observations at this $z$ are exactly homogeneous by domain of dependence. It is an additional physical resource. The relevant travel condition for the background interval is that its budget reach the indicated length.

## 4. Why no shorter preparation suffices in a causal diamond

For background on cosmic topology and survey depth see [Gomero, Rebouças and Tavakol](https://arxiv.org/pdf/gr-qc/0105002#page=7). Here the test starts and finishes on a single worldline. Assume ideal classical test signals, including the option of a continuous fan of marked null rays. The region is homogeneous before first contact. No independent orientation or object already tied to the angular lattice is provided.

There is also a lower bound for any classical preparation confined to the causal diamond of this observer between the two pre-contact events, with no prior information from outside. Write $`\Delta`$ for the displayed travel budget. From the metric, every future causal path satisfies
```math
|d(x,y)|\le\frac{da}{a\sqrt{f(a)}}.
```
If $`\Delta<\sqrt2\pi D_0`$, every such path from the first event to the second has zero angular winding, since its angular length is smaller than the shortest nonzero lattice vector. Lift a path through each intermediate diamond event, starting at the same angular origin. Its angular displacement at that event has norm at most the lesser of the elapsed and remaining budgets. This is at most $`\Delta/2`$, strictly below half the shortest lattice length. Hence all lifts agree in angle there. The diamond lifts injectively to the cover in the angular directions, even if the third coordinate is kept periodic. Conversely causal paths in that lifted diamond project to the original one. Rotations on the angular cover therefore preserve the local observations up to the same simultaneous change of setting and polarization as before. In particular, if the period admits at least two inequivalent settings, the two rotated preparations cannot be distinguished by these observations. The direction of the rectangular lattice relative to the local setting cannot be certified uniformly below the bound. At equality the returning ray supplies one. This statement concerns a comoving pre-contact diamond and excludes prior references, quantum states with externally specified topology dependence and later campaigns that can wind around the torus.

Run `python3 -I -B metric/check_compass.py` for the [rotation and light-travel checks](check_compass.py) and [recorded output](compass_results.txt).
