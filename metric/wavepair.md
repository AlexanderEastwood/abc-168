# Two waves that work separately

Imagine two knobs on a wave maker. With either knob alone the proposed theories all give the very same wave. Can we turn both knobs a little and at least add their **first effects**? For a suitable relative polarization and an entire family of alternatives the answer is no, if spacetime is required to stay real in the specified way.

This is a local test of a smooth response to small changes. It never adds two exact metrics or requires waves to pass through each other without interacting. The [full argument for arbitrary analytic densities](waverigidity.md) uses more wave profiles. Here two suffice in a restricted family.

## 1. The family and the experiment

For the [family left by the frozen wave bound](wavebound.md), the derivative $`P=f_X`$ of the normalized action satisfies

```math
 \mathrm{tr}P-\sigma_2(P)+c\det P=0,\qquad \Delta=4c-3.
```

Here $`\sigma_2`$ sums the principal minors of order two. Use the [metric prescription of Krasnov and Mitsou](https://arxiv.org/pdf/2012.05706#page=12), including its volume. Take a de Sitter event with real orthonormal coframe $e^0,e^1,e^2,e^3$. Use the [two individual Robinson–Trautman experiments](commonwave.md) with profile $h=u^2/4$. Keep the first wave as given. For the second, rotate by $`\pi`$ around the first spatial axis and then by angle $`\theta`$ around the third. These transformations are induced by background isometries fixing the event. They reverse the direction of travel and change the polarization.

Write $V$ for the first variation of $`U=3X/\mathrm{tr}X-I`$. Each of the two variations vanishes at the event. Their derivatives there are

```math
 DV_+=2(e^0-e^3)\otimes M,\quad
 DV_-=2(e^0+e^3)\otimes e^{2i\theta}\overline M,\qquad
 M=vv^{\mathsf T},\quad v=(1,i,0)^{\mathsf T}.
```

Indeed the first rotation replaces $v$ by its conjugate and the second multiplies that conjugate by $`e^{i\theta}`$. All angles are real. The complex entries encode the chiral curvature of real waves.

## 2. A mixed reading

Suppose an actual real solution family through de Sitter has the first-order data of $`V=a V_++b V_-`$ at the event, with real $a,b$. We only need its value and first spacetime derivatives there. For $`C_1=\mathrm{tr}(V^2)`$ and the unit spatial vector $z$ dual to $e^3$, we obtain

```math
 \begin{aligned}
 \nabla^2 C_1(z,z)&=2\,\mathrm{tr}[(-2aM+2b e^{2i\theta}\overline M)^2]\\
 &=-64ab e^{2i\theta}.
 \end{aligned}
```

Here $M^2=0$ and $`\mathrm{tr}(M\overline M)=4`$. The [reality equation at the event](metricreality.md#2-why-a-real-metric-imposes-the-test), from [equation (5.66)](https://arxiv.org/pdf/2012.05706#page=29), requires

```math
 \boxed{(4c-3)\,ab\sin(2\theta)=0.}
```

One can also use the difference with the transverse direction $x$, where the derivative vanishes, eliminating the scalar potential. Higher-order interactions cannot cancel the coefficient because the background $U$ vanishes throughout and $V$ vanishes at the event. No exact isotropic point in the perturbed geometries is required.

Take $a=b=1$ and $`\theta=\pi/4`$. The imaginary reading is $-64$. Thus the separately attainable responses cannot be combined even infinitesimally for **any** $`c\ne3/4`$. A zero reading, for example at $`\theta=0`$, is inconclusive. The sign depends on handedness. The magnitude does not.

## 3. What follows

* For $c=3/4$ the [Einstein construction](tangents.md) supplies an exact local two-parameter family preserving both individual waves on the axes. In particular it realizes the mixed first variation.
* For other $c$, the set of derivatives of exact local real solutions through de Sitter is not a vector space. The sum solves the linearized equations because each summand does. The obstruction concerns whether it can be the derivative of actual solutions. A formal linearized mode count misses this distinction.
* In these models a smooth map from freely adjustable real data, lifting both wave experiments through the **same** initial point, would allow addition of velocities. A singular space of admissible data might not. We have not proved nature must give us freely adjustable controls or the specified real metric.

The individual solutions and the [real anisotropic examples](onshell.md) bear on the inference following equation (5.66) in the cited paper. These special solutions do not establish a regular theory with freely propagating local degrees of freedom. This local test also differs from [global quadratic constraints on compact initial surfaces](https://arxiv.org/abs/1903.11982).

This is not a double-slit visibility formula. The phase here is a physical rotation of a curvature pattern. No particle path, measurement collapse or assumed loss of information enters the obstruction. The earlier [measurement proposal](metricreality.md#4-measuring-the-size-with-real-control-matrices) is one possible way to discuss reading such curvature in an idealized model.

Run [the exact check](check_wavepair.py) for the [results](wavepair_results.txt). It tests polarizations, directions, the mixed derivative and individual null readings.
