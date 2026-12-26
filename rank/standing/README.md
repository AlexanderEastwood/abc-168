# A standing wave that stops at cubic order

**Can a wave allowed by the linearized equations be the start of a real solution?** For every temporal phase of the aligned standing wave below, both theories allow the first nonlinear correction. At the next order the determinant theory forces a term that is incompatible with a real spatial metric. Einstein gravity still admits a solution through that order.

**[How large is the mismatch?](bound/README.md)** With the spatial constraints imposed, the smallest combined size of two specified cubic terms has order $p^{10}$ near zero and $p^8$ at large $p$ in our normalization. [Lean proves the scalar bound](bound/WaveBound.lean). A [counterexample](bound/README.md#an-attempt-to-break-the-argument) shows why the spatial hypotheses matter.

| Power of the amplitude | Chiral determinant theory | Einstein gravity |
| --- | --- | --- |
| First | Real linearized wave | Same first-order metric |
| Second | Periodic correction exists, including a spatial mean | Periodic correction exists, including a spatial mean |
| Third | Impossible for this first variation | Periodic correction exists in all ten metric equations |

**Status.** AI-assisted research note with exact symbolic checks. It has not been peer reviewed. This result is separate from the [archived rank-26 preprint](https://doi.org/10.5281/zenodo.25620692). That paper counts *time derivatives* in a linearized problem about anisotropic backgrounds. Here the background is isotropic and we count *powers of the wave amplitude*.

**Beyond the determinant model.** The [one-wave continuation theorem](../selection/polarized/README.md) prescribes the first curvature variation and allows the higher corrections to depend on all three spatial coordinates. It recovers the cubic cutoff in that setting and gives [an order-seven example](../selection/polarized/direct.md) for the determinant squared.

## Precise statement

Take the flat slicing of unit-radius de Sitter spacetime with periodic spatial coordinates. On a compact interval of conformal time $\eta<0$ with nonempty interior, put $a=-1/\eta$. Give $z$ period $2\pi/k$ with $k>0$. Write $p=-k\eta$ and choose any constant real phase $\delta$. The prescribed relative coframe variation in spatial order $(x,y,z)$ is

```math
T=tP,\quad P=\mathrm{diag}(1,-1,0),\qquad
t=\frac{2(\sin(p+\delta)-p\cos(p+\delta))}{k^3}\cos(kz).
```

The original test has $\delta=0$. Varying $\delta$ and rescaling the amplitude covers every nonzero real combination of the temporal solutions $\sin p-p\cos p$ and $\cos p+p\sin p$. Their Wronskian in $p$ is $-p^2$. We keep one spatial factor and one linear polarization throughout.

The wave alternately stretches the two transverse axes. It is a superposition of two equal waves moving in opposite directions. We ask for smooth periodic coefficients in a real amplitude expansion $U=U_0+\epsilon U_1+\epsilon^2 U_2+\epsilon^3 U_3+\cdots$. Passing order $m$ means that all equations vanish through degree $m$, including constraints on the spatial average.

* **Determinant model.** Use the nondegenerate Lorentzian branch of [Krasnov and Mitsou, Eq. (5.19)](https://arxiv.org/pdf/2012.05706v2#page=21) with $\det\psi=-1$, a real four-form, vanishing auxiliary multipliers $\chi,\chi_{ij}$, and the connection and auxiliary-field first variations in the [quadratic construction](quadratic.md). Fix this first variation exactly, with no added first-order modes. An extension through degree two exists on every such interval. There is no extension through degree three, even with arbitrary smooth periodic higher-order data.
* **Einstein control.** With $`\mathrm{Ric}(g)=3g`$, the same first-order metric admits a real extension through degree three. The [component calculation](einstein.md) gives the integrals for the corrections. It also shows the false obstruction one would get by suppressing the spatial mean. A [second Einstein check](einstein.md#a-second-control-in-the-chiral-variables) passes in the same Fourier and time derivative calculation used to test the determinant theory.

To compare the first variations, the determinant calculation gives $Y=I-2\epsilon tP+O(\epsilon^2)$ for the normalized densitized inverse spatial metric. Its trace variation is zero. Thus $a^2\sqrt{\det Y}\,Y^{-1}$ has variation $2a^2tP$, precisely the variation of the Einstein metric. The lapse and shift variations vanish in both descriptions. The determinant auxiliary variation $\psi_1=-2h$ is nonzero. A coordinate change has zero action on the constant background $\psi_0=-I$ and internal rotations commute with it.

## Where the obstruction appears

At second order the counterpropagating waves balance the mean momentum source. The spatially uniform part of the metric can change. At third order the original wave interacts with the quadratic response. The resulting metric reality equation contains a third spatial harmonic. Its coefficient is fixed by the first variation once the quadratic constraints hold.

For $p=-k\eta>0$, the [spatial calculation](cubic.md) gives this coefficient in a necessary equation for the imaginary part of the metric,

```math
-\frac{8p^6}{k^9}f(p),\qquad
f(p)=(2p^2+3r^2)c-5pr,\qquad (c,r)=(\cos(p+\delta),\sin(p+\delta)).
```

It must vanish for a real solution. Choose any $p>0$ with $p+\delta$ an integer multiple of $\pi$. Then $r=0$ and $f(p)=\pm 2p^2$. For the original phase at $p=\pi$ the coefficient is $16\pi^8/k^9$. The explicit function is analytic and cannot vanish throughout any open interval. This reasoning requires no analyticity of the unknown corrections.

The [full matrix calculation](cubic_witness.md) goes further. It leaves 180 complex entries free across both sectors, including the zero mode and the fourth harmonic at second order. Two combinations of metric reality and its first three time derivatives require $f(p)=f'(p)=0$ at the same slice. Every positive zero of $f$ is simple. **The inconsistency can therefore be detected on any slice** when the time derivatives are included. The calculation at the original frequency supplies an additional check.

### Comparing the two calculations

The spatial calculation takes an imaginary part and a sine coefficient. The matrix calculation takes a difference of conjugate sectors and the positive complex Fourier coefficient. These factors cancel because $2i\sin(3kz)$ has coefficient one at $+3k$. It also rescales the first variation by $k^3$, multiplying cubic quantities by $k^9$, and uses ordinary Taylor coefficients in time.

More explicitly, set $b=a/a_0$ with $a_0$ the value on the chosen slice. In the matrix calculation $\partial_{\mathrm{time}}=b^3L$ and the unnormalized metric carries $b^4$. At the center $b=1$, the first two time derivatives acting on it give $L+4$ and $(L+7)(L+4)$. Hence

```math
\frac{(L+7)(L+4)}2-4(L+4)+\frac{9p^2+4}2
=\frac{L^2+3L+9p^2}2.
```

This is half the spatial calculation's wave operator at the third harmonic. The matrix result is consequently $-4p^6 f(p)$, giving $8\pi^8$ at $p=\pi$ for $\delta=0$. The two normalizations agree.

## Reproduce the checks

From the repository root in a Python environment with SymPy 1.14.0, run

```sh
python -I rank/standing/check.py
```

The runner executes five scripts in separate Python processes. The [recorded output](checks.txt) lists the checks. The scripts use symbolic coefficients throughout. None imports a rank matrix.

| Calculation | Argument | Source |
| --- | --- | --- |
| Construct periodic quadratic data and check covariant equations | [Quadratic](quadratic.md) | [quadratic.py](quadratic.py) |
| Derive Ricci components and test both orders | [Einstein control](einstein.md) | [einstein.py](einstein.py) |
| Eliminate the cubic fields by a differential identity | [Spatial calculation](cubic.md) | [cubic.py](cubic.py) |
| Eliminate general corrections by Fourier coefficients and time derivatives | [Full matrices](cubic_witness.md) | [cubic_witness.py](cubic_witness.py) |
| Check Einstein gravity in the same two-sector calculation | [Chiral control](einstein.md#a-second-control-in-the-chiral-variables) | [einstein_chiral.py](einstein_chiral.py) |

The determinant computations share the same field-equation reduction. The gauge argument, Fourier support and interpretation of the covariant equations require mathematical review. The result assumes integer powers of the amplitude. It leaves open travelling waves, additional first-order modes or polarizations, convergence of the Einstein expansion, and what happens under different reality conditions. For $\delta=0$, both $f$ and $f'$ tend to zero as $p$ tends to zero. No positive constant independent of $p$ works down to zero. The [two-sided estimate](bound/README.md) tracks the dependence on $p$. It makes no claim of priority or observational evidence.
