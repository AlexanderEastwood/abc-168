# Can real gravitational waves select Einstein gravity?

**Yes, under a specific continuation requirement.** In the holomorphic chiral pure-connection theories defined below, one prescribed pattern of two perpendicular standing waves selects the Einstein action if the pattern can be continued to every order with a real Lorentzian light cone. The same conclusion follows from a suitably converging sequence of exact solutions. The [Einstein construction](onepattern.md#4-an-actual-einstein-family-on-the-torus) shows that the requirement can actually be met.

**What if we prescribe just one linearly polarized standing wave?** The [one-wave theorem](polarized/README.md) gives a different finite-order rule on the full periodic box. The first changed term of weight $W$ permits a real cone through order $2W-2$ and prevents it at $2W-1$. The two-direction result below has its own hypotheses and also addresses a sequence of exact solutions.

**Some real waves are insufficient.** The [single travelling wave](../../metric/commonwave.md) is shared by the candidates. Also, a theory can agree with Einstein up to any preassigned finite order and depart later. We give [explicit examples](limits.md).

This is a conditional mathematical result in an AI-assisted research note. The argument has not been independently peer reviewed. It neither derives the assumptions from nature nor establishes historical priority.

## What changes when the waves cross?

Start with de Sitter space in a periodic box. For the first wave, moving along the first axis changes the transverse stretching pattern. Set up the second wave the same way along the second axis. Both share one amplitude and one time profile. Two components suffice. The single linearly polarized wave in the linked theorem has a different polarization pattern from either component here. Only the starting variation is prescribed. Every nonlinear correction may adjust freely.

The pattern tests two things at once. Its curvature explores an open range of the two numbers that characterize a traceless symmetric matrix up to rotation. And although the metric perturbation is real, one chiral part of its curvature carries a single sign of temporal frequency. A change to the action introduces a higher frequency. Even an unknown complex factor in the volume cannot absorb it.

The previous [single-axis calculation](../standing/README.md) uses a different polarization pattern. Its determinant model passed the quadratic test and failed at cubic order. For the present pattern that model is excluded already at quadratic order.

## Exactly what is selected?

Let $F$ be the curvature of one complex three-component chiral connection. Use the normalized, rotation-invariant holomorphic densities $f(X)$, homogeneous of degree one and real on real input, with nonzero quadratic response at isotropy. Write

```math
 X_{ij}=\frac{F_i\wedge F_j}{-2i\nu},\qquad U=\frac{3X}{\operatorname{tr}X}-I,\qquad
 d_A(f_X F)=0 .
```

The [precise hypotheses](cone.md#1-statement) fix the real de Sitter background, orientation, chirality and branch. The light cone is required to be real on an open spacetime region. The result fixes a density near the isotropic point up to a nonzero overall factor and the addition of a trace term. With our normalization it is

```math
 \boxed{f_E(X)=2\operatorname{tr}X-\frac23(\operatorname{tr}\sqrt X)^2.}
```

| Required continuation of the two-axis pattern | Consequence |
| --- | --- |
| Through amplitude degree $N$ | Necessary and sufficient that the normalized density agree with Einstein through Taylor degree $N+1$. |
| Through every amplitude degree, possibly with different corrections at each truncation | The analytic action agrees with Einstein on a neighborhood. |
| Exact solutions approaching the specified wave with [derivative control](cone.md#6-exact-families-and-sequences) | The same local uniqueness, without requiring an analytic amplitude expansion. |
| Through degree two with the extra [one-parameter polynomial hypothesis](cone.md#5-converse-and-a-quadratic-test-for-a-smaller-family) | The parameter must be $c=3/4$, which fixes the Einstein member of that family. |

The first three rows concern the action with a real conformal class. A separate [holomorphic scale theorem](onepattern.md) determines the volume prescription as well if it is required to have the stated algebraic form. The arguments leave open general nonholomorphic actions, derivative-dependent rules for physical clocks, additional fields and singular solution branches. No value of Newton's constant follows.

## Read or reproduce

1. [The pattern and the exact periodic Einstein solution](onepattern.md) give the coframe, curvature variation, Fourier argument and initial constraints.
2. [The proof with only a real light cone](cone.md) establishes the finite-order equivalence, eliminates the unknown phase and gives an explicit nonzero determinant for each timelike frequency.
3. [Counterexamples and limits](limits.md) show how restricting the waves or relaxing the assumptions changes the conclusion.

From the repository root, with Python and SymPy 1.14.0 installed, run

```sh
python -I rank/selection/check.py
```

Compare the [recorded output](checks.txt) with your run. The scripts check [wave and initial data](onepattern.py), [curvature and polynomial identities](cone.py) and [counterexamples](limits.py). The all-orders argument, regularity and analytic existence are written proofs. The calculations use no private files.

## Relation to earlier work

* Krasnov derived the square-root action and its Einstein interpretation. [Pure connection action for general relativity](https://arxiv.org/pdf/1103.4498#page=2)
* A related argument uses Lorentzian reality and scattering unitarity to constrain additional chiral graviton amplitudes. The present criterion uses classical solutions near de Sitter without an S-matrix assumption. [GR uniqueness and deformations, page 16](https://arxiv.org/pdf/1410.8006#page=16)
* Krasnov and Mitsou studied preservation of metric reality and constraint counts in a polynomial family. Their scalar and mixed reality conditions are useful to distinguish from the conformal-class requirement here. [Deformations of GR, Geometrodynamics and Reality Conditions, sections 5.3 and 5.9](https://arxiv.org/pdf/2012.05706v2#page=21)
* Earlier notes here used [arbitrary combinations of eight wave families](../../metric/waverigidity.md) or [separated incoming pulses](../../metric/conformalphase.md). The present proof uses one fixed pattern on an open region. It trades freedom to vary the waves for knowledge of their spacetime dependence.

A focused search of primary papers and arXiv full text on Lorentzian reality, chiral deformations and wave interactions did not identify the same two-axis finite-order equivalence. A search can miss related results in different variables or terminology. Independent scrutiny should start with the conformal reduction, the frequency-separation step and the exact torus construction.
