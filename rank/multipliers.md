# Perturbing the multipliers leaves every cumulative rank unchanged

[Symbolic checks](multipliers.py) · [Recorded output](multipliers_results.txt) · [Equations](ranks-review.md)

**Statement.** Keep the positive diagonal solution, unit background densitized lapse and other background multipliers zero. Allow arbitrary smooth first variations of the real densitized lapse and shift and of the complex temporal gauge potential. Include the conjugate-field equations for the reality multiplier in the polynomial action. At each spatial Fourier mode, the allowed initial field perturbations through any finite order of metric reality are exactly the ones for fixed multipliers. In particular the [rank theorem](README.md) applies with the same derivative orders.

The rank refers to the 36 field columns at the initial event. Appending multiplier variables and additional equations would give a different matrix. We compare the conditions on the fields after eliminating the multipliers.

## Which tensor has to be real?

Use the polynomial canonical action in [Krasnov and Mitsou, v2, Eq. (6.1)](https://arxiv.org/pdf/2012.05706v2#page=29). Choose $(\lambda_0,\lambda_1,\lambda_2,\lambda_3)=(1,0,0,1)$ in [Eqs. (4.20), (4.21) and (4.24)](https://arxiv.org/pdf/2012.05706v2#page=12). This is [the determinant case (4.29)](https://arxiv.org/pdf/2012.05706v2#page=13). Then

```math
 (\lambda_E,\lambda_S,\lambda_B)=(0,-1,0),\qquad
 \widehat H=\det E+\det B,\qquad \widetilde q=-EB^{\mathsf T}.
```

For spatial rows the full vector constraint in [Eq. (5.45)](https://arxiv.org/pdf/2012.05706v2#page=24) is

```math
 \mathcal D_\alpha=\epsilon_{\alpha\beta\gamma}
 (EB^{\mathsf T})_{\beta\gamma}-A_\alpha^i\mathcal G_i .
```

Consequently the skew part of $EB^{\mathsf T}$ vanishes on the Gauss and vector constraints. At a constrained background its linearized skew part is a combination of their linearizations. This is true at every frequency. In particular for $U=\delta X$, $V=\delta E$ the variation of the product includes the spatial derivatives,

```math
 S=VB^{\mathsf T}+E\big(i\,\operatorname{curl}U-J(X)U\big)^{\mathsf T}.
```

The six symmetric reality rows in the doubled system are therefore the correct restriction of metric reality to canonical data. The factor $-1/2$ from symmetrization of $-S$ is immaterial. [Canonical propagation](propagation.py) justifies the same restriction at later orders.

## Why the reality multiplier gives no extra control

Take a real symmetric multiplier $\Xi$ contracted with $\operatorname{Im}\widetilde q$. Stationarity of the complex action under both real and imaginary variations of $E$ implies its equation from varying $\overline E$ separately. The kinetic and holomorphic constraint terms have no $\overline E$ dependence. The multiplier term is algebraic in $\overline E$ because $\overline B$ depends on $\overline A$ alone. Its derivative is a nonzero constant times

```math
 \Xi\,\overline B=0 .
```

Here $B=-\operatorname{cof}X$ on the diagonal background and $\det B=-(\det X)^2\ne0$. Thus $\Xi=0$ there and the linearized conjugate electric equation is $(\delta\Xi)\overline B=0$, forcing $\delta\Xi=0$ pointwise. This uses no spatial boundary inversion. It implements the decoupling discussed after [Eq. (5.47)](https://arxiv.org/pdf/2012.05706v2#page=24) and in [Section 5.7, Eq. (5.52)](https://arxiv.org/pdf/2012.05706v2#page=25). Introducing an unrestricted Hamiltonian forcing from metric reality would omit an equation of this action.

## The other multiplier perturbations act in the transported span

Let $z$ denote the paired Fourier variation, $W$ its fixed-multiplier evolution matrix and $G$ the [ten generator columns](gauge.py). First variations of the other multipliers add their background Hamiltonian vector fields as sources. We assume the local Fourier calculation, or periodic spatial conditions with no boundary terms. With $h,g$ the single-sector canonical rows at $k,-k$ and $J_0$ the standard symplectic matrix, these sources are combinations of the columns of $\operatorname{diag}(J_0g^{\mathsf T},J_0h^{\mathsf T})$. The transposed rows take the opposite frequency by spatial integration. More explicitly,

* The Gauss rows use $\mathcal G/i$. The two complexified temporal gauge amplitudes give the first six columns of $G$.
* The shift term uses $\mathcal D/i$. For a cyclic triple $(\alpha,\beta,\gamma)$ its vector contribution after removing Gauss is $-i$ times the difference of the corresponding sector columns for $S_{\beta\gamma}-S_{\gamma\beta}$. Conjugation reverses $-i$. The $-A_\alpha^i\mathcal G_i$ term adds only Gauss columns.
* The real densitized lapse multiplies the Hamiltonian with the same sign in both sectors. Its source is the sum of the two lapse columns.

The [symbolic test](multipliers.py) also compares these combinations with the infinitesimal internal rotations, spatial Lie derivatives and lapse sources, including gradients of the smearings. Thus $z'=Wz+Gf$ for a ten-component amplitude $f$. No extra source arises from varying the generator columns against multiplier perturbations since that product would be second order.

Write $C$ for the canonical rows and $R$ for the metric reality rows. The [transport identities](transport.md) give

```math
 WG-G'=GM,\qquad CG=RG=0.
```

Solve $c'=Mc+f$ with $c(t_0)=0$. Then $z_0=z-Gc$ satisfies $z_0'=Wz_0$ and has the same initial data as $z$. The residuals $Cz=Cz_0$ and $Rz=Rz_0$ agree identically in time, so every defined derivative agrees too. Conversely, adding $Gc$ to a fixed-multiplier solution gives the requested forced solution. This proof does not require independence of the generator columns and also works at zero frequency.

The conclusion concerns variations of multipliers about this background in the stated canonical theory. It does not assert equivalence for changing the background itself, changing the action or changing the reality prescription. No nonlinear degree count follows.
