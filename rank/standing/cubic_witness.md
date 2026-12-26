# A full matrix test at cubic order

**Claim.** For the specified aligned standing wave on the toroidal flat slicing of de Sitter spacetime, the determinant equations have no smooth real formal extension through third order in amplitude. On every slice the metric reality equations and their first three time derivatives are incompatible with the initial spatial constraints for the prescribed seed. The test admits arbitrary second-order spatial data, including homogeneous shear and waves at other frequencies. It concerns this particular tangent direction. It gives no classification of other directions.

## Setup and scope of the reduction

Use spatial rows, internal columns and the positive nondegenerate branch of [the rank calculation, sections 2–3](https://doi.org/10.5281/zenodo.25620692). Write $s=+1,-1$ for the two conjugate sectors and set

```math
A_s=s i X_s,\qquad b_s=-B_s,\qquad E_s=B_s\psi_s^{-1},\qquad g_s=E_s b_s^T.
```

The wedge equations imply a common skew shift and $g_+=g_-$. Symmetry of $\psi_s$ gives $g_s=g_s^T$. The determinant constraint gives $\det E_s=\det b_s$, so $\det E_s$ is the common positive square root of $\det g_s$ near the background. Set the shift and temporal connections to zero and the four-form coefficient to $f=\det E_s$.

## A temporary gauge for formal coefficients

Only a finite list of time derivatives at a chosen slice is needed. Work over the real amplitude series modulo $\epsilon^4$, with complex fields and their conjugates. After the background change of coordinates below, let $N=f/\det E$ and write $W=-[\mathbf s]_\times$. Our first variation is fixed in the stated representative. Thus $N=1+O(\epsilon^2)$ and $\mathbf s,A_0=O(\epsilon^2)$. The common real lapse and shift follow from the wedge equations above. All denominators have nonzero constant term.

Use a coordinate pullback equal to the identity on the slice. In the old coordinates give the new time lines velocity $\alpha\partial_t+\beta^a\partial_a$. The spatial pullbacks of the connection and the two-form defining $E$ do not change on the slice. Before an internal rotation, the new temporal quantities there are

```math
 N'=\alpha N,\qquad \mathbf s'=\alpha\mathbf s+\boldsymbol\beta,\qquad
 A'_0=\alpha A_0+\beta^a A_a .
```

Indeed the volume coefficient scales by $\alpha$ and the extra temporal curvature is $-[\boldsymbol\beta]_\times B$. Choose $\alpha=1/N=1+O(\epsilon^2)$ and $\boldsymbol\beta=-\alpha\mathbf s=O(\epsilon^2)$. An internal rotation initialized at the identity has a free Lie algebra velocity to cancel the temporal connection. Use its conjugate in the second sector.

For each next time order $j=1,2$ compose in the current coordinates, centered at the slice, with a displacement $t^{j+1}(a(y),b(y))/(j+1)!$. Its effect on spatial pullbacks and evaluation points starts at degree $j+1$ in time. Only its velocity changes degree $j$, with the same triangular map as above. An internal rotation with generator of degree $j+1$ fixes the last residual. The coefficients can be chosen smooth and periodic and start at amplitude two throughout. This recursion works modulo $\epsilon^4$ because it uses only products, derivatives and inverses with invertible background values. It preserves the first variation and the initial spatial data.

These gauge conditions through time degree two determine the spatial evolution through time degree three. Metric reality through degree three is separately necessary by the mixed wedge equation on the original solution, also after the change of chart. Equivalently one can continue the recursion one further step. This is a [temporary chart argument](../smooth.md#1-normalize-each-solution-then-test-one-slice) for necessary conditions. It assumes no exact family realizing the truncated series.

## Frequency and first variation

Fix a slice $\eta_0<0$, $a_0=-1/\eta_0$, and use spatial coordinates scaled by $a_0$ and background time $dt/d\eta=a_0^3/a(\eta)^2$. At the slice $X_s=E_s=I$ at order zero. Set $p=k/a_0=-k\eta_0>0$, $c=\cos(p+\delta)$, $r=\sin(p+\delta)$ with any fixed real phase $\delta$, $`P=\mathrm{diag}(1,-1,0)`$, $Kv=e_3\times v$ and $Q=KP$. Multiply the seed amplitude by $k^3$ to suppress a common factor. This is an invertible reparametrization for $k>0$. The coframe perturbation before multiplication is

```math
T=\frac{2(r-pc)}{k^3}\cos(kz)P.
```

In the scaled coordinates and with amplitude rescaled, the linear Fourier coefficients at $n=\pm1$ are

```math
X_{s,1,n}=(r-pc-p^2r)P+snp(r-pc)Q,
\qquad
E_{s,1,n}=(-r+pc-p^3c)P+snp^3rQ .
```

There are no other first-order harmonics. In the identities below $c$ denotes a cosine, independent of any Hamiltonian parameter.

## How the identities are built

For a matrix field $Y$, put $(L_sY)_n=snp K Y_n$ on modes parallel to the third axis. Let $`J(U,V)=\mathrm{cof}(U+V)-\mathrm{cof}\,U-\mathrm{cof}\,V`$. Dropping sector indices, the spatial curvature and temporal equations read

```math
b=\mathrm{cof}\,X+L_s X,\qquad
\dot X=\mathrm{cof}\, E,\qquad
\dot E=L_s(\mathrm{cof}\, b)+J(X,\mathrm{cof}\, b).
```

These follow from $`\dot A_s=si\,\mathrm{cof}\, E_s`$ and $`\dot E_s=-si\,\mathrm{curl}_{A_s}(\mathrm{cof}\, B_s)`$. Products are convolutions in amplitude, Fourier mode and ordinary time Taylor coefficient. For time degree $j+1$, divide the degree $j$ right side by $j+1$. Spatial frequency stays fixed during this recursion. The scale factor evolves through the background coefficients.

The calculation uses just three initial spatial equations in each sector at amplitude two. With brackets denoting the specified amplitude and Fourier coefficient, these are

```math
\begin{aligned}
G_{s,n}&=snp(E_{s,2,n})_{33}
 +\left[\sum_a(X_{s,a}\times E_{s,a})_3\right]_{2,n}=0,\\
V_{s,n}&=\left[(g_{s,21}-g_{s,12})/2\right]_{2,n}=0,\\
H_{s,n}&=\left[\det E_s-\det b_s\right]_{2,n}=0.
\end{aligned}
```

Here $X_{s,a},E_{s,a}$ are rows. The coefficient of a product always includes all lower-order terms, including the products of two first-order amplitudes in these constraints. Let $R_{n,j}$ denote the ordinary time Taylor coefficient $j$ of

```math
\left[\frac{(g_+-g_-)_{12}+(g_+-g_-)_{21}}{2}\right]_{3,n}.
```

All $R_{n,j}$ vanish for a solution. The calculation gives the following identities modulo the displayed spatial equations. The first two suffice for the conclusion.

```math
R_{3,2}-4R_{3,1}+\frac{9p^2+4}{2}R_{3,0}
=-4p^6(2p^2c-5pr+3cr^2)=:F_3 .
```

```math
3R_{3,3}-18R_{3,2}+\frac{60+9p^2}{2}R_{3,1}
 -(8+27p^2)R_{3,0}=-p F_3'(p).
```

The prime on the right acts on the whole expression, including the sine and cosine. For a separate check on the fundamental harmonic we obtain

```math
\begin{aligned}
&\frac{cp^3+4cp+8r}{2}R_{1,0}
 +\frac{-8cp+p^2r+12r}{2}R_{1,1}
 +(cp-12r)R_{1,2}+3rR_{1,3}=F_1,\\
&F_1=8p^7(-c^4p^2+2c^3pr-6c^2p^2r^2-c^2r^2
 -10cpr^3+3p^2r^4+12r^4).
\end{aligned}
```

[The verification script](cubic_witness.py) gives the spatial multipliers for the first and last identities. It combines $G_{+,n}-G_{-,n}$, $V_{+,n}-V_{-,n}$ and $H_{+,n}+H_{-,n}$ in two calls per identity to the function **combination**. For the middle identity, it takes the time coefficients through degree three directly from the evolution. In each sector at $n=2,4$, it subtracts multiples of $H,G,V$ in that order to remove the entries $E_{11},E_{33},E_{21}$ at amplitude two. The pivots are $1,snp,1/2$, all nonzero. The resulting polynomial contains no unknown correction. This calculation uses only the initial constraints. It verifies polynomial identities before imposing $c^2+r^2=1$ by retaining that factor on the first two terms of $F_3$. Run `python -I cubic_witness.py` with SymPy 1.14.

**Why arbitrary extra modes are covered.** At cubic amplitude the possible products have positive degrees $3$, $2+1$ or $1+1+1$, with any number of background factors. The background is homogeneous. At output $+3k$ the only degree-two inputs are $+2k,+4k$. At output $+k$ they are $0,+2k$. Transverse momenta cannot contribute because the seed has none. Differentiation preserves these selection rules. The script assigns all nine entries of each of $X,E$ independent symbols in both sectors, for all three quadratic and both cubic inputs. These 180 independent complex entries include all real data after imposing conjugation. The combinations eliminate them identically. No gauge assumption about the free modes is used.

## Why one test fails on every slice

The first identity alone excludes a solution on any open time interval. Its right side is analytic in $p$ and has magnitude $8p^8$ whenever $p+\delta$ is an integer multiple of $\pi$. Only the explicit forcing must be analytic for this argument.

For a pointwise test put $u(p)=(2p^2+3r^2)c-5pr$, so $F_3=-4p^6u$. Use $dc/dp=-r$ and $dr/dp=c$ at fixed phase. Then

```math
u'(p)=-pc+r(1-2p^2-9r^2).
```

At any zero of $u$ neither $r$ nor $c$ vanishes since $p>0$. Put $y=pc/r$. The equation forces $y>0$. Multiplication by $c/r^2$ gives $3c^2=y(5-2y)$, so

```math
9r^2=3(1-y)(3-2y),\qquad
\frac{u'(p)}r=1-y-2p^2-9r^2 .
```

If $y\ge 1$ the right side is strictly negative. If $0\lt y\lt 1$, the first identity gives $9r^2>1-y$, again making the derivative ratio negative. Every zero is simple. The matrix elimination never divides by a wave amplitude or trigonometric factor. The only frequency-dependent pivot is $snp$ at $n=2,4$. This includes times when the wave position or its velocity vanishes.

At a single slice, reality through time degree three would force both $F_3$ and $-pF_3'$ to vanish by the two identities at the third harmonic. Since $p>0$, this would require a multiple zero of $u$. This contradiction uses the prescribed first variation, both evolution equations and just the displayed subset of the quadratic spatial conditions. No minimality of time degree three is asserted.

**[Quantitative version](bound/README.md).** The phase minimum of the norm of these two forced terms admits matching upper and lower power bounds. The estimate uses this same fixed-offset derivative and the spatial constraints above.

## Checking the time normalization

Here is another way to find the left side of the second identity. Recenter the first identity at a nearby slice with $b=a/a_0$. The coordinate and time dilations contribute a factor $b^{-4-3j}$ to a metric Taylor coefficient of degree $j$. At the original center $db/dt=1$ and the recentered frequency has derivative $-p$. Thus the derivative of the recentered coefficient is

```math
(j+1)R_{n,j+1}-(4+3j)R_{n,j}.
```

Applying this rule to the first combination gives precisely the second. The program verifies it directly, so this derivation by recentering is optional. The separate fundamental calculation includes the free homogeneous response.
