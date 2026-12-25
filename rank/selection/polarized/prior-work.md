# What is already known about the one-wave test?

**Assessment on 24 December 2026, Pacific time.** The search found direct precedents for several ingredients. We did not find an earlier proof of the [same sharp threshold](README.md#1-statement-and-conventions) for a single prescribed polarized curvature variation, all higher periodic corrections in three spatial dimensions and reality of the conformal cone alone. This is a candidate contribution. The search cannot establish priority.

## The algebraic overlap

For the prescribed first variation $V$, the longitudinal row and column vanish, so $\det V=0$. This cancellation has a helicity counterpart. The transverse tensor contraction in [Soda, Kodama and Nozawa, Eq. (3.17)](https://arxiv.org/pdf/1106.3228#page=9) vanishes on a degenerate momentum triangle with all three lengths nonzero. A vanishing transverse contraction can coexist with a nonzero longitudinal response of the derivative of the action.

There is a closer overlap with [Pavlo Hinkulov, *Quantitative rigidity from near-simplicity in chiral pure-connection gravity*, version 8, Proposition 14](https://doi.org/10.5281/zenodo.25395065). Take the representative $f-2\operatorname{tr}X$, so its derivative is $M=f_X-2I$ and its value at $I$ is $-6=3g_2$. In the [notation of this note](README.md#2-which-part-of-the-field-equation-changes-first), the normalized response is

```math
 \widehat W=\frac{MXM^T}{(\operatorname{tr}\sqrt X)^2}
 =\frac49(I+T)^2 .
```

Write $\operatorname{dev}$ for the traceless part. The quadratic Taylor identity in Proposition 14 extends from real symmetric traceless directions to complex ones by polynomial continuation. Along $I+tV$, its degree-two coefficient is

```math
 [\operatorname{dev}\widehat W]_{t^2}
 =\frac{g_2(4g_3-3g_2)}{36}\operatorname{dev}(V^2)
 =-\frac{2}{9}\lambda j Z .
```

Here $g_2=-2$, $g_3=-3/2+6\lambda$ and $\operatorname{dev}(V^2)=jZ/6$. Since $T$ starts at second order, this already yields $\operatorname{dev}T_2=-\lambda jZ/4$. The comparison is algebraic. Proposition 14 does not address solving the closure equation, repairing the metric or obstructing a subsequent order.

The [scattering comparison](README.md#8-what-the-earlier-results-cover) identifies both weight-two parameters in earlier work. In the [effective coordinates](sampling.md#1-a-polynomial-for-the-highest-harmonic), the normalized four-point contact combination is $72\mu+3\lambda=72d_0+18d_1^2$. Its vanishing differs from the condition $d_0=0$ in general. A contact term alone cannot give the single-wave test.

## Which reality problem?

- [Bengtsson, Eqs. (14)–(16)](https://arxiv.org/pdf/gr-qc/9506007#page=5) and [Herfray, Krasnov and Shtanov, Eqs. (35)–(37)](https://arxiv.org/pdf/1510.05820#page=15) distinguish a real conformal geometry from the choice of scale.
- [Krasnov and Mitsou](https://arxiv.org/pdf/2012.05706#page=27) study constraint preservation, including a scalar reality condition. The strong conclusion following their [Eq. (5.66)](https://arxiv.org/pdf/2012.05706#page=29) concerns a polynomial family. It gives no amplitude-by-amplitude existence threshold for this prescribed wave.
- [Alexander and Hell, `5](https://arxiv.org/pdf/2612.29765#page=22) consider tensor perturbations depending on one spatial coordinate on de Sitter space. An imaginary polarization mixing term arises in the quadratic action for their quartic deformation. Our question concerns nonlinear continuation with higher harmonics free to adjust.
- [Krasnov, discussion of the scattering matrix](https://arxiv.org/pdf/1410.8006#page=16) argues for Einstein gravity under Lorentzian reality and unitarity. The general idea of selecting gravity by a reality requirement therefore has a clear precedent.
- [Khavkine, Theorem 4](https://arxiv.org/pdf/1303.2406#page=17) gives a broader framework for obstructions to extending linearized solutions. Remark 2 explains why a separate argument is required to prove nonvanishing. The [Taub charge in Altaş and Tekin, Eq. (28)](https://arxiv.org/pdf/1903.11982#page=6) integrates a quadratic constraint on a spatial slice. Here we average only in the transverse directions and retain a nonzero longitudinal harmonic.
- The [rank-26 preprint from this project](https://doi.org/10.5281/zenodo.25620692) studies successive time derivatives of a linear perturbation on anisotropic backgrounds. Here the background is isotropic and the expansion parameter is wave amplitude.

## Which earlier results would settle the question?

An earlier theorem in equivalent variables would be relevant even if it used different terminology. The key steps to compare are existence through $2W-2$, exclusion at $2W-1$ for **every** admissible completion, and separation of all mixed polynomials of the first changed weight $W=a+2b$. A proof assuming a fixed volume, symmetry of higher corrections or a scattering matrix would require a further argument to cover the hypotheses here.

The search used arXiv full text and citation trails, INSPIRE, OpenAlex, DataCite and Zenodo. For example, a forward citation screen for [Krasnov and Mitsou on INSPIRE](https://inspirehep.net/literature/1835754) and [OpenAlex](https://openalex.org/W3111565117) retrieved 12 distinct records in the union of the two indexes. Search terms combined pure connection, chiral modified gravity, Lorentzian reality, self-dual gravity, tensor modes, standing waves, collinear gravitons, nonlinear continuation, linearization stability, amplitudes and near-simplicity. Index coverage, very recent work, unpublished arguments and results phrased in other variables remain limitations.
