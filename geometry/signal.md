# A two-path test of the extra phase

**An ideal experiment can distinguish the two comparison laws.** In a specific moving geometry, send an internal state down either of two equal-duration paths and recombine them. With the original rule both bands return a bright output with probability one. With the [extra phase](local.md) of unit strength, the probabilities are **1/2 for the coarse band** and **3/4 for the fine band**. The field in this example fails the vacuum Yang–Mills equation in a measurable way.

These are predictions for a designed simulator with calibrated parameters. No experiment has been performed. The background, control preparation, comparison law and probe trajectories are added to the arithmetic model.

## 1. A solution of the dynamics

Use the [internal metric action](README.md#4-putting-the-geometry-in-motion) on prescribed flat spacetime. In the adapted frame take

```math
g=\mathrm{diag}(e^{3r-s/2},e^{3r+s/2},e^{-2r},e^{-2r},e^{-2r}),
\qquad r=at,\qquad s=s_0+bx.
```

The split is fixed while the internal metric $`h=(g^{-1})^\dagger g^{-1}`$ varies. Its determinant stays one and its upper block has entries $`e^{-6r\pm s}`$. The scalar functions defined in the phase rule are therefore $r$ itself and $`f=-2\cosh(s)/3`$.

This solves the **full** setting equations locally. The matrix one-form $`\theta=g^{-1}dg`$ is constant, diagonal and Hermitian. The off-diagonal and anti-Hermitian parts vanish. For an arbitrary compactly supported variation $`\delta g=g\epsilon`$, one has $`\delta\theta=d\epsilon+[\theta,\epsilon]`$. The trace contraction of the bracket with $`\theta^\mu`$ vanishes by commutation. Integration by parts kills the other term because $`\partial_\mu\theta^\mu=0`$. This proves stationarity without restricting variations to the diagonal family. The linear profiles are local idealizations with no claim of finite total energy on all of space.

The additional phase is a law for transporting test states with negligible backreaction. It is absent from the setting action. In this frame the original transport gives $A=0$. The new law gives

```math
A_c=-\frac23 iD c a\cosh(s)\,dt,\qquad
D=\mathrm{diag}(3,3,-2,-2,-2).
```

The generator is central in the block group. Constant simultaneous internal rotations preserve the construction and the two scalar signals. The two bands acquire opposite phases with multiplicities two and three, preserving the joint determinant.

## 2. A controlled comparison

Take paths $`x_\pm(t)=\pm v\min(t,T-t)`$ on $`0\le t\le T`$, at the same other spatial coordinates. Choose units with light speed one and $`0\lt v<1`$. Both paths are timelike with equal proper time, common endpoints and mirrored turns. Assume balanced arms with other phase differences calibrated out. The difference of the two integrals of $`f\,dr`$ is

```math
I=-\frac43 aT\sinh(s_0)\frac{\cosh z-1}{z},
\qquad z=bvT/2 .
```

Indeed subtracting $`\cosh(s_0+b x_+)`$ and $`\cosh(s_0-b x_+)`$ gives $`2\sinh(s_0)\sinh(b x_+)`$. Integrating on the outgoing half and doubling yields the formula. Set

```math
s_0=z=\log 2,\qquad aT=\frac{2\pi\log 2}{3}.
```

Now $`I=-\pi/6`$. Parallel transport uses the negative of the connection integral, so the relative phases are $`\theta_2=c\pi/2`$ and $`\theta_3=-c\pi/3`$. They satisfy $`2\theta_2+3\theta_3=0`$. For a separate run in either band the bright-port probability at imposed relative phase $`\phi`$ is

```math
p_j(\phi)=\tfrac12[1+\cos(\phi+\theta_j)] .
```

| Coupling $c$ | Coarse at $`\phi=0`$ | Fine at $`\phi=0`$ | Coarse at $`\phi=\pi/2`$ |
|---:|---:|---:|---:|
| 0 | 1 | 1 | 1/2 |
| 1 | 1/2 | 3/4 | 0 |
| −1 | 1/2 | 3/4 | 1 |

The last measurement distinguishes the sign. In each band alone the internal state only picks up a phase. Visibility remains one when scanning $`\phi`$, and no which-path information is left in that internal state. A fringe shift and loss of fringes are different observations. Here relative phases carry information **about the detector law**. For a field that can actually mark the individual paths in a joint register, see the [independent dynamical connection](../ambient/README.md#4-an-information-test-in-the-same-curved-field).

## 3. A separate field-equation test

This field has only one nonzero independent curvature component,

```math
F_{tx}=\tfrac23 iD c a b\sinh(s).
```

With signature $(-+++)$ the vacuum equation for the time component would require

```math
0=D_\mu F^{\mu t}=\partial_x F_{tx}
=\tfrac23 iD c a b^2\cosh(s).
```

For $`abc\ne0`$ the right side never vanishes. This uses the covariant derivative of the connection, whose commutator term vanishes here. Small nearby loops could test the change in electric curvature with position. A source would change the equation. Failure of the vacuum equation does not exclude an interpretation with an effective current.

The old trace-square sum happens to vanish in this experiment because the two-form has only one plane. This makes it a useful independent test. A field can pass that algebraic test and fail the dynamical one. Reproducing transport alone does not identify the law of motion of a field.

The same diagonal setting family also admits [two pulses that each obey the vacuum equation](current.md#4-two-pulses-that-agree-separately-and-disagree-when-combined). Their overlap tests the comparison law in a different way.

Run **python3 geometry/check_signal.py**. The [checks](signal_results.txt) use exact rational coefficients for the tuned phases, then integrate the two paths independently and compare the predicted outputs and the spatial derivative numerically.
