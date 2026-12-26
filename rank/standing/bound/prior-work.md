# Earlier results and the scope of the estimate

25 December 2026 · [Two-sided bound and Lean proof](README.md)

**What changed.** Our [earlier note](https://github.com/AlexanderEastwood/abc-168/blob/aaa9d3a92528443ec8fd3ba93c0ca07fa2cb0cc8/rank/standing/cubic_witness.md#why-one-test-fails-on-every-slice) established that the two projected terms cannot vanish together. Continuity on a circle already gives a positive minimum at each fixed positive $p$. The added result is a global two-sided bound with explicit constants and matching powers for the minimum over phase at both ends of the range.

**Priority remains open.** We found no equivalent estimate for this normalized pair in the material checked. The general difficulty of preserving a real metric in chiral deformations and the mathematical tools used here have substantial prior literature.

## Gravity

| Source | What it establishes and where the comparison ends |
| --- | --- |
| [Krasnov and Mitsou, CQG 38, 085009 (2021)](https://doi.org/10.1088/1361-6382/abe756), [Eqs. (4.29), (5.19), (5.65)–(5.66)](https://arxiv.org/pdf/2012.05706v2#page=28) | The source of the determinant model and reality prescription. Preserving metric reality gives a tertiary constraint for nonzero discriminant. The authors infer loss of local degrees of freedom and maximal symmetry. Their count does not locate the first failed **amplitude** order of a prescribed linear mode, or bound its residual. A tertiary constraint and a cubic amplitude coefficient count different things. |
| [Alexander and Hell, preprint (December 2026), §5, Eqs. (5.1)–(5.5)](https://arxiv.org/pdf/2612.29765v1#page=23) | A close wave comparison. Tensor perturbations along one spatial axis on de Sitter space give imaginary polarization mixing in the **quadratic action** of a quartic deformation. Both the deformation and the test differ from cubic continuation of the determinant equations. |
| [Hinkulov, preprint v8 (December 2026), Proposition 14 and §10](https://doi.org/10.5281/zenodo.25395065) | The paper gives quantitative bounds relating a simplicity defect to the response of the action on real definite matrices. Proposition 14 links the local anisotropic response to a graviton scattering coupling. Section 10 explicitly leaves nonlinear Lorentzian evolution open. Here the norm concerns two Fourier combinations after imposing evolution and constraints. |
| [Shaw, preprint (November 2026), pp. 31–37](https://arxiv.org/pdf/2611.26325v1#page=31) | Measures constraint violations and the imaginary part of the metric in numerical tests of chiral Einstein gravity. This is a useful comparison for devising a control. An observed discretization error in GR and a necessary inequality for a formal coefficient in a different theory have different meanings. |
| [Khavkine, Theorem 4 and Remark 2](https://arxiv.org/pdf/1303.2406#page=17), [Altaş and Tekin, Eq. (28)](https://arxiv.org/pdf/1903.11982#page=6), [De Vuyst et al., §2](https://arxiv.org/pdf/2411.19931#page=14) | There is established theory for obstructions to integrating linearized solutions. Nonvanishing requires a separate argument. The familiar quadratic Taub test integrates over a slice. The standing-wave test retains the nonzero spatial frequency $3k$ and uses a pair of cubic coefficients even when the quadratic equations can be solved. |

## Mathematics

**Sums of squares on exactly this domain.** The lower bound says that $50(1+p^2)^2(A^2+B^2)-16p^{20}$ is a nonnegative polynomial on $s^2+c^2=1$ for positive $p$. Nonnegativity extends to negative $p$ by $(p,s,c)\mapsto(-p,-s,c)$ and to zero by continuity. Scheiderer and Wenzel prove that every nonnegative real polynomial on this cylinder is a sum of squares modulo the circle equation. Their theorem presupposes nonnegativity. It neither selects the numerical bound nor constructs this short certificate. [Polynomials nonnegative on the cylinder, Theorem 2](https://arxiv.org/pdf/1607.08705#page=1)

**Why some power law is expected.** The minimum over the unit circle is attained. Its graph is semialgebraic by quantifier elimination. Once positivity is known for $p>0$, the growth dichotomy gives a leading rational power near zero and, after substituting $1/p$, near infinity. Identifying the powers and giving a bound that works across both regimes are additional steps. [Kim, Phạm and Tuyen, §2 and Lemma 2.2](https://arxiv.org/pdf/1611.07108#page=5) A related effective Łojasiewicz inequality gives general power bounds on compact domains from zero-set inclusion. [Basu and Mohammad-Nezhad, Theorem 1](https://arxiv.org/pdf/2211.10034#page=3)

**Fixed parameter versus fixed offset.** Write $\theta=p+\delta$. Then $4f=(8p^2+3)\cos\theta-20p\sin\theta-3\cos(3\theta)$. For fixed $p$ this is a trigonometric polynomial in phase. Classical Fejér–Riesz factorization applies to nonnegative univariate trigonometric polynomials, with exact algorithms available under coefficient restrictions. [Magron et al., pp. 1–2](https://arxiv.org/pdf/2202.06544#page=1) The derivative in the wave test changes $p$ at fixed $\delta$, so it differentiates the coefficients too. For $\delta=0$, algorithms already isolate roots and multiplicities for rational polynomials in $p,\sin p,\cos p$. [Chen et al., pp. 1–3](https://arxiv.org/pdf/2301.05847#page=1)

**Separation from double zeros.** Nguyen and Zeitouni use a deterministic lower-threshold alternative for a function and its derivative to establish stability of roots under perturbation. On a compact positive interval the scalar wave estimate supplies such thresholds. Their lemma assumes them. [Lemma 6.1 and Corollary 6.2](https://arxiv.org/pdf/1912.12051#page=10)

## Search coverage and limits

English web and arXiv full-text searches included `"chiral modified gravity" "reality conditions"`, `"standing wave" "chiral modified gravity" Lorentzian "reality" determinant Fourier`, `"third harmonic" "pure connection" nonlinear Plebanski gravity cubic "reality" perturbations`, `"non-metric gravity" gravitational waves Plebanski cosmological tensor perturbations reality conditions Krasnov Shtanov` and `"linearization instability" higher order nonlinear obstructions compact de Sitter perturbations Einstein gravitational waves Taub charges`.

A forward citation screen of the 2021 source returned [9 INSPIRE records](https://inspirehep.net/api/literature?q=refersto%3Arecid%3A1835754&size=100) and [10 OpenAlex records](https://api.openalex.org/works?filter=cites:W3111565117&per_page=100&select=doi,title,publication_year), with overlap. Titles were screened and selected primary passages checked. These are live indexes. Recent deposits, unindexed theses, non-English sources and equivalent estimates in other variables may be missed. The search targeted the gravity application and did not establish independent novelty of a trigonometric inequality or a sum-of-squares method.

Selected exact queries from the web search follow.

~~~text
"(2p^2+3s^2)c" "5ps"
"2p^2+3r^2" "5pr" wave
"8p^2+3" "20p" "cos" "sin" "cos(3" standing wave
"2(p-sc)^2" "8s^4" wave inequality phase cos sin
"2x^2 cot" "5x" "sin(2x)" inequality monotonicity
"cylinder" "sum of squares" circle compact curve polynomial positivity Scheiderer Powers Marshall
Saugata Basu Mohammad Nezhad improved effective Lojasiewicz inequality semialgebraic arxiv
~~~

Selected exact queries from arXiv full-text retrieval follow.

~~~text
"standing wave" "third harmonic" "reality conditions" chiral modified gravity Krasnov deformation
"2p^2" "3s^2" "5ps" "cubic" standing wave harmonic coefficient reality condition wave derivative de Sitter
"quantitative" "phase-uniform" lower bound "standing wave" trigonometric polynomials no double root function derivative
"trigonometric polynomials" "near double roots" derivative small stable interval deterministic sign change f f prime
"non-negativity" "mixed trigonometric" polynomial inequalities algorithm unbounded open intervals phase parameter
~~~

The cited passages were checked in the papers. This was a targeted search of ranked results. Formula punctuation, changed notation and alternate normalizations hinder exact matching. It excludes a systematic MathSciNet or zbMATH review, unindexed proceedings, private notes and any guarantee of completeness.
