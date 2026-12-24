# What a detector of finite size can rule out

[Matching the curvature and its first derivatives at finitely many points](current.md) can cost arbitrarily little **total detector wave energy** in this ideal continuum model. A nonzero signal averaged over a fixed volume has a different cost. Under the original comparison law it gives a lower bound on that energy with an explicit constant.

These statements concern the setting action on a fixed spacetime. They impose no relation between detector wave energy and the energy of a real gauge field or the gravitational mass of an apparatus. The distinction between point samples and volume averages matters because the model has no short-distance cutoff.

## 1. Keeping exact readings while shrinking the energy

Work on a flat three-torus of period $`2\pi`$ on the initial time slice. In local target coordinates let $Z$ give the setting through $`g=\exp Z`$. The [interpolation construction](current.md#a-finite-set-of-measurements) produces analytic initial data as sums of position terms $`Z_p`$ and velocity terms $`V_p`$, one pair per point. Each $`Z_p(p)=0`$ and the terms belonging to any other point vanish to the needed orders at $p$.

For each point multiply both terms by

```math
\rho_{m,p}(x)=\prod_{i=1}^3 \left(\frac{1+\cos(x_i-p_i)}2\right)^m,\qquad m=1,2,\ldots
```

This factor equals one and has zero gradient at $p$. The second derivative of the product with $`Z_p`$ is unchanged there because $`Z_p(p)=0`$. The first derivative of the product with $`V_p`$ is unchanged too. The wave equation therefore supplies the same second time derivative, and the measured $F,DF$ at all samples stay **exactly** fixed.

Let $d$ be distance from $p$. For some positive constants $C,b$ independent of $m$, one has $`\rho_{m,p}\le C e^{-b m d^2}`$ and $`|\nabla\rho_{m,p}|\le C m d e^{-b m d^2}`$. This follows by bounding each cosine on a half-period and differentiating the powers, reducing $b$ if necessary. As $`Z_p=O(d)`$, the weighted position tends uniformly to zero. Its gradient and the weighted initial velocity are bounded by $C'(1+md^2)e^{-b m d^2}$. For large $m$ the smooth target metric is bounded in this chart. Squaring and integrating in three spatial dimensions gives

```math
E_m=O(m^{-3/2})
```

for any fixed finite sample set. The substitution $`y=\sqrt m(x-p)`$ supplies the power. For every finite $m$ there is a short-time analytic solution on the compact spatial slice. This statement gives no common lower bound on its lifetime. Higher derivatives away from the samples may become large.

## 2. A sharp pointwise estimate and a volume test

At an event use a spacetime orthonormal frame with time axis given by the observer. Put $`X_\mu=(H_\mu,Y_\mu)`$ in the [adapted frame conventions](README.md), with $`|X_\mu|^2=\|H_\mu\|_F^2+\|Y_\mu\|_F^2`$. Here $`\|\cdot\|_F`$ is the Frobenius matrix norm. The setting energy density measured in this frame is

```math
e=\tfrac12\sum_{\mu=0}^3 |X_\mu|^2 .
```

All terms have positive signs, including the time derivative. If $L$ is Hermitian, diagonalize it. The entries of its commutator with $M$ become $`(\lambda_i-\lambda_j)M_{ij}`$ and $`|\lambda_i-\lambda_j|\le\sqrt2\|L\|_F`$. Orthogonal block projection cannot increase the norm. It follows for the original comparison, with no sum over the two indicated directions, that

```math
\|F_{\mu\nu}\|_F
\le\sqrt 2\,|X_\mu||X_\nu|
\le\sqrt 2\, e.
```

The second step uses the arithmetic-geometric mean inequality. The constant is sharp at a point, as the next section demonstrates. For a sampling region $U$ of positive spatial volume write $`E_U=\int_U e\,d^3x`$. Then

```math
\left\langle\|F_{\mu\nu}\|_F\right\rangle_U
\le \frac{\sqrt2\, E_U}{\mathrm{Vol}(U)} .
```

This uses the mean of the norm, which is invariant under pointwise changes of the internal frame. It does not require identifying field directions at different places. A reading held over a time interval also gives the corresponding bound after time averaging. Changing the spatial resolution with $m$ would change this test.

## 3. Exact example

In the first two slots let $`B=\mathrm{diag}(1,-1)`$ and $C$ exchange the two basis vectors. Extend both by zero on the remaining slots. On the initial slice take

```math
g=\exp(B\,w),\qquad w=\sin x_1\,\rho_{m,0}(x),\qquad
g^{-1}\partial_t g=C\,\rho_{m,0}(x).
```

These are analytic position and tangent data. The spatial derivatives in the adapted frame are $`B\partial_i w`$. At the origin $`H_0=C`$ and $`H_1=B`$, with no other tangent. The connection curvature there is $-[C,B]$, of squared norm 8. The energy density is two. This saturates the bound for every $m$.

The mean energy is the torus average of $`|\nabla w|^2+\rho_{m,0}^2`$. It has a closed finite expression. Write $`u=(1+\cos x)/2`$ on one circle, $`a_n=\langle u^n\rangle=\binom{2n}{n}/4^n`$, $`a=a_{2m}`$, and set

```math
s=4(a_{2m+1}-a_{2m+2}),\quad b=m^2(a_{2m-1}-a),\quad
d=(2m+2)^2 a_{2m+2}-2(2m+2)(2m+1)a_{2m+1}+(2m+1)^2 a .
```

Here $s$ is the mean square of $`\sin x\,u^m`$, $b$ that of the derivative of $u^m$, and $d$ that of the derivative of $`\sin x\,u^m`$. Separating the three axes gives mean energy $a^3+d a^2+2 s a b$.

| Localization parameter $m$ | Squared curvature norm at the origin | Mean setting energy |
|---:|---:|---:|
| 1 | 8 | 0.1025390625 |
| 16 | 8 | 0.0021701479 |
| 256 | 8 | 0.0000348149 |
| 1,024 | 8 | 0.0000043578 |

## 4. What the added phase changes

The [modified comparison](local.md) has curvature $`F_c=F+ciD\,df\wedge dr`$. If the two eigenvalues of the upper block $M$ of $h$ are $`m_1\ge m_2>0`$, let $`s=\tfrac12\log(m_1/m_2)`$, so $`f=-2\cosh(s)/3`$. In the frame that diagonalizes $M$, write $W$ for the first two columns of $g^{-1}$ in that choice of reference basis, and $U=W M^{-1/2}$. Then $`U^\dagger U=I`$, $`M=W^\dagger W`$ and $`\delta M=-2W^\dagger H W`$. Writing $a,b$ for the diagonal entries of $`U^\dagger H U`$ gives

```math
df=\tfrac23\sinh(s)(a-b),\qquad dr=(a+b)/6.
```

At a repeated eigenvalue $df=0$ directly by the smooth formula for $f$. On the traceless Hermitian tangents the two linear functionals are orthogonal. Their squared norms are $`8\sinh^2(s)/9`$ and $1/30$, respectively. For the second, remove the scalar part from the rank-two projector and divide by six. Since $`\|D\|_F=\sqrt{30}`$, the area bound for these two covectors gives

```math
\|(F_c)_{\mu\nu}\|_F
\le \sqrt2\left(1+\tfrac23 |c|\sinh s\right)e .
```

This is a sufficient upper bound. For a volume test replace $s$ by its maximum in the sampled region. A bound on the anisotropy now matters. In the [diagonal solution](signal.md), shifting $s$ by a large constant costs zero extra gradient energy, while the phase curvature grows as $`\sinh s`$ for fixed nonparallel derivatives. There is therefore no bound of this form with a uniform constant independent of the starting metric when $`c\ne0`$.

**Interpretation.** To test this model, it would help to measure an average over a known region, the energy available in the setting waves, and the accessible range of internal metrics. A point measurement alone cannot impose the same cost. This is an inference within the model, without a calibration to physical units.

Run **python3 geometry/check_energy.py**. The [checks](energy_results.txt) compare the mean energies with independent Laurent-polynomial sums at small $m$, check the sharp example, and verify the squared phase coefficient using exact fractions.
