# Three derivatives are necessary and sufficient for a uniform rank bound

**[Bianchi I rank-26 preprint](../paper/Bianchi-I-rank-26.pdf)** by Alexander Eastwood · [Zenodo, version 1](https://zenodo.org/records/25620692) · [DOI 10.5281/zenodo.25620692](https://doi.org/10.5281/zenodo.25620692)

[Worked example](../paper/Bianchi-I-rank-26.md#a-worked-example) · [BibTeX](../paper/Bianchi-I-rank-26.bib) · [LaTeX](../paper/Bianchi-I-rank-26.tex) · [Reproduce the calculation](covariant519/README.md) · [Prior work and search limits](covariant519/PRIOR-WORK.md)

The paper starts from the covariant equations. It gives an explicit perturbation that passes through the second derivative on every eigendirection and fails the third. The accompanying programs compare two symbolic derivations of all 364 entries of the reduced matrix. The [short calculation](axial_example.py) added after publication checks a reciprocal family directly and shows how the third derivative approaches zero near isotropy.

**[The exact cutoff for one polarized standing wave](selection/polarized/README.md)** · This separate working note allows higher periodic corrections in all three spatial directions. It counts powers of wave amplitude on de Sitter space. The [prior-work comparison](selection/polarized/prior-work.md) explains the distinction from the archived linearized result.

**[A two-direction test for the Einstein action](selection/README.md)** · One periodic pattern detects the first Taylor coefficient at which a normalized analytic chiral theory differs from Einstein gravity. This conditional result uses reality on an open spacetime region. The [proof](selection/cone.md) allows the spacetime volume to vary.

**[Beyond the linearized test at isotropy](standing/README.md)** · For a single spatial standing wave with fixed linear polarization, every nonzero real temporal profile extends through second order in amplitude and fails at third order in the determinant theory. The [Einstein control](standing/einstein.md) passes both orders. This follow-up uses the isotropic background and is separate from the archived paper.

**Computer-assisted theorem for the [specified linearized system](ranks-review.md).** At any positive diagonal Bianchi I event let $m=\det X$, $\det E=m^2$ and $d_i=E_iX_i/m$. Suppose the three $d_i$ are not all equal. For every real spatial wave vector $k\ne0$, the cumulative complex rank reaches 26 by the third time derivative of metric reality and stays there. The remaining kernel is exactly the ten-dimensional span of [the transported generators](transport.md).

Here “eventually” means adding derivative rows at **one event**. It does not mean waiting for the universe to evolve. There are 36 columns for the doubled Fourier mode. Start with 14 canonical equations, then add six reality rows at each order, beginning with order zero. The theorem asks how many independent tests this generates.

**The second derivative is now classified in every direction.** For the same anisotropic events and nonzero waves, [off the principal axes](sharp.md) the rank through order two is 26 whenever the wave is not an eigenvector. On an eigenvector it is [25 if the transverse entries differ](axialcondition.md#exact-rank-at-the-second-derivative) and [24 if they agree](principal.md). Compare directions in the normalized frame. With repeated entries, every vector in the repeated eigenspace is an eigenvector.

The [full sequence on an eigenvector](axisprofile.md) also identifies a possible exceptional first-derivative frequency. In the normalized example with $X=I$ and three distinct entries of the electric diagonal, the waves $k=(0,n,0)$ with $n=7,8,9$ give ranks 24, 23 and 24 respectively at that step. All three give 25 at the next step.

## What follows for fields and families?

* On $\mathbb R^3$, a square-integrable disturbance cannot concentrate on isolated frequency directions or planes. The [sharp field test](fields.md) takes one derivative for three distinct diagonal entries, two for exactly two distinct entries. A torus can need all three. [Small residuals](residual.md) require a separate estimate and can be misleading.
* For [formal or jointly analytic families on a three-torus](formal.md) through a positive anisotropic background, a choice of time, spatial coordinates and internal frame makes the fields homogeneous to every parameter order. Joint analyticity gives actual homogeneity for small parameters on a shorter time interval. The [covariant calculation](covariant.md) states the equations and signs used in that argument. This result depends on the equations throughout an interval and gauge freedom. A separate argument below removes the family assumption.
* For [individual smooth solutions](smooth.md) sufficiently close in a strong norm on the entire torus and a time interval, the same normalization makes the fields homogeneous on an interior interval. The proof uses a [uniform estimate with loss](effective.md) at nearby homogeneous centers. A [local classification](normal.md) leaves ten real constants on a marked torus. They describe whole homogeneous solutions. The ten generator columns at nonzero frequency have a different meaning.

**How well conditioned is the smooth proof?** A [high-frequency input](loss.md) forces the linear residual estimate for the gauge-fixed operator to lose at least three spatial derivatives. A [four-variable polynomial estimate](four.md) gives a smaller upper bound than the first construction. The gap is large. The [sharp loss on five rays](rayloss.md) is either two or three, according to the direction and background. This conditioning question differs from the number of time derivatives of reality in the rank test.

**A different axis requires five.** On the [reciprocal family](blockloss.md) the exact loss in the spatial estimate is five for waves on the middle axis. Even requiring the canonical and gauge equations exactly leaves the same loss. Imposing the successive reality rows in advance reduces it to three, three and one. The third time derivative still suffices for rank 26.

**All eigenvector waves.** The [uniform axial estimate](axialcondition.md) gives a sharp loss of five when the normalized entry along the wave is one, two when the transverse entries coincide, and three otherwise. It also resolves the crossover between these powers on compact anisotropic sets. For [bounded offsets from one exceptional axis](oblique.md), the exact transition is now known. The [fixed cone proof](cone.md) shows that the loss stays at two from one transverse step up to a small fixed fraction of the axial frequency for this background. For this background the [global directional theorem](directions.md) now covers every direction, including sequences that approach the axes with frequency.

**The period lattice changes the answer.** At normalized entries $(1/2,1,2)$ the sharp loss is five on the aligned integer torus. On a [different torus of equal volume](lattices.md) it falls to $5/2$, the smallest possible over all full-rank period lattices. Both extremes occur even for [different orientations of the same cubic torus](rotation.md). For [almost every rotation](typical.md), any loss strictly above $5/2$ works but $5/2$ itself fails. The [best limiting constant](extremes.md) is shared by every lattice, even on [slowly widening shells](windows.md). Two off-axis directions have [whole intervals of limiting coefficients](rayjets.md). These statements hold for the linear estimate at that background. Uniform sharp estimates for varying backgrounds remain open.

## How soon is 26 reached?

In the normalized frame, count the distinct eigenspaces of $\operatorname{diag}(d)$ onto which the frequency has a nonzero projection. When two entries coincide, a rotation in their plane aligns that part of the frequency with a single coordinate. A proper signed permutation then puts each case in the indicated form.

| Eigenspaces hit | First order with rank 26 | Proof |
|---|---|---|
| One | Exactly 3 | [Unequal transverse entries](axial.md) and [symmetry axis](principal.md) |
| Two | Exactly 2 | [Plane calculation](plane.md) and the vanishing first-order factor in [Lemma 1](full.md) |
| Three, scalar $P\ne0$ | Exactly 1 | [Complementary minors](full.md) |
| Three, scalar $P=0$ | Exactly 2 | [Thirteen determinant identities](sharp.md) |

Order one is generic for three distinct entries. **Three is the sharp uniform bound.** The third derivative is needed exactly when the frequency belongs to one eigenspace. A wave inside a plane with equal entries counts as a single eigenvector. The earlier [bound of 73](full.md) remains an independent argument for eventual rank. The [order-two certificate](sharp.md) bypasses the multiplicity of the determinant zero.

The allowed [multiplier perturbations](multipliers.md) give exactly the same conditions on initial field data. The conjugate electric equation forces the reality multiplier perturbation to vanish. The other sources lie in the transported generator span. A [uniform estimate](spatial.md) reconstructs generator parameters for a whole spatial field, with a low-frequency qualification on noncompact space.

The [frame identities](rechart.md) justify normalization. The [gauge bound](transport.md) caps every rank at 26. The first-order determinant identity holds also when entries coincide or components vanish. Thus the plane and axis cases cannot already be complete at order one. The [axisymmetric calculation](transverse.md) independently splits the repeated-eigenvalue cases.

## Attempts to break the result

Each row reads from left to right as constraints accumulate. All numbers below are exact.

| Normalized $d$ | $k$ | Canonical | Reality | First | Second | Third |
|---|---|---:|---:|---:|---:|---:|
| $(1/2,1,2)$ | $(6,10,9)$ | 14 | 20 | 25 | 26 | 26 |
| $(1/2,1,2)$ | $(1,0,0)$ | 14 | 20 | 24 | 25 | 26 |
| $(1/2,1/2,4)$ | $(0,0,1)$ | 14 | 20 | 22 | 24 | 26 |
| $(2/3,2/3,9/4)$ | $(\sqrt{19},0,0)$ | 14 | 20 | 23 | 25 | 26 |
| $(1,1,1)$ | $(6,10,9)$ | 14 | 20 | 22 | 22 | 22 |
| $(2/3,2/3,9/4)$ | $(0,0,0)$ | 8 | 14 | 19 | 19 | 19 |

- The first row disproves immediate saturation even when all three components are nonzero. A [different example](contact.md) disproves the claim that every zero of $P$ is simple. Its rank still reaches 26 at order two.
- [Algebraic tests](countertests.py) make particular minors vanish, including two simultaneous zeros on an axis. The fourth row shows an exceptional first-derivative rank of 23. [Output](countertests_results.txt)
- The last two rows show why the hypotheses matter. At [isotropy](isotropy.md) the nonzero-frequency rank stays 22. For a [homogeneous mode](ranks-review.md) it stays 19. [Example checks](contact_results.txt)

## Reproduce the calculation

From this directory in a Python environment with assertions enabled, run

```sh
python -m pip install -r requirements.txt
python -B check.py
```

Tested with Python 3.12, SymPy 1.14 and python-flint 0.9. [The runner](check.py) replays 39 scripts in three parallel streams and compares their recorded outputs. [One implementation](ranks.py) uses cofactor Jacobians. [The other](independent.py) uses cross products and Taylor convolution. [The symbolic comparison](symbolic.py) matches all 1,152 entries through order two for symbolic diagonal entries and frequency. [The rational comparison](crosscheck.py) checks every entry through order one at 25 rational inputs, including a point where the original pivot fails. [Results](crosscheck_results.txt)

The universal claim rests on the symbolic identities and the arguments in these notes. Sampling is a check for implementation errors. Both implementations share the interpretation of the equations. This AI-assisted work has had a separate AI critique. It awaits specialist review. It establishes no nonlinear degree count, stability result, physical selection principle or derivation of gravity from the A/B/C matrices.
