# From modewise ranks to estimates for a spatial field

[Multiplier columns](multipliers.md) · [Endpoint checks](spatial.py) · [Results](spatial_results.txt)

**Claim.** Fix a positive anisotropic diagonal event as in the [rank theorem](README.md). On a flat three-torus the mean-zero part of any $H^s$ field perturbation passing the canonical and cumulative metric tests through order three is a combination of the ten generator columns, with a unique mean-zero choice of $H^{s+1}$ parameters. The norm of this choice is bounded by a constant depending on the background and the fixed lattice times the $H^s$ norm of the mean-zero field perturbation. The zero mode still needs the [homogeneous analysis](ranks-review.md). On $\mathbb R^3$ there is a corresponding estimate with a low-frequency qualification for the shift.

Use the original spatial coordinates at one event, so a normalization of the wave vector need not preserve the Fourier lattice. All spatial tests have constant coefficients. Derivative tests of order exceeding the regularity of the data are understood as equations of distributions. This is a statement about initial data and does not assume well-posedness of a field evolution.

## A uniform two-sided estimate

Put $C_B=\operatorname{cof}B$, $H_E=\operatorname{cof}E$ and $[u]_\times w=u\times w$. The physical source matrix $A(k)$ has ten inputs, the two internal rotation triples $\theta_\pm$, shift $v$ and lapse $n$. For $\sigma=\pm1$ its output $(U_\sigma,V_\sigma)$ is

```math
\begin{aligned}
 U_\sigma &=-X[\theta_\sigma]_\times-\sigma k\theta_\sigma^{\mathsf T}
          + i k v^{\mathsf T}X+n H_E,\\
 V_\sigma &=-E[\theta_\sigma]_\times
          + i((k^{\mathsf T}v)I-vk^{\mathsf T})E
          + n(E'+\sigma [k]_\times C_B).
\end{aligned}
```

Here $E'$ is the background canonical time derivative. These are the [verified generator formulas](multipliers.py). They are related to the ten columns in the rank theorem by an invertible parameter change.

For $\rho=|k|>0$ write $\omega=k/\rho$ and introduce scaled inputs $\eta_\pm=(1+\rho)\theta_\pm$, $w=\rho v$ and $b=(1+\rho)n$. The resulting matrix on $(\eta_+,\eta_-,w,b)$ is continuous in $\omega$ on the unit sphere and in $r=\rho/(1+\rho)$ on the **closed** interval $[0,1]$. For $0\lt r\lt 1$ it is injective by [generator independence](transport.md). Check both endpoints.

* At $r=1$ the difference of the two electric outputs is $2b[\omega]_\times C_B$. Since $B$ is invertible and $\omega\ne0$, zero output forces $b=0$. The electric sum gives $((\omega^{\mathsf T}w)I-w\omega^{\mathsf T})E=0$. Cancel $E$ and take the trace, giving $\omega^{\mathsf T}w=0$, then $w=0$. The connection outputs now force $\omega\eta_\pm^{\mathsf T}=0$, hence $\eta_\pm=0$.
* At $r=0$ let $Q=-EB^{\mathsf T}$ and let $P=Q'$ along the homogeneous solution. Both are positive definite by the [diagonal formulas](transport.md). The first sector's variation of the homogeneous $Q$ at the endpoint equals
```math
 i\big(2(\omega^{\mathsf T}w)Q-w\omega^{\mathsf T}Q-Q\omega w^{\mathsf T}\big)+bP .
```
For zero output, contracting with $\omega$ twice gives $b=0$. Tracing against $Q^{-1}$ gives $4i\,\omega^{\mathsf T}w=0$. Applying the remaining matrix to $\omega$ forces $w=0$. The electric rotation columns are then injective since $E$ is invertible. This endpoint is a rescaled limit, distinct from setting the frequency equal to zero in the original matrix.

By compactness the smallest singular value stays positive and the largest stays finite. Equivalently, with $p=(\theta_+,\theta_-,v,n)$ and constants independent of nonzero $k$,

```math
 \|A(k)p\|^2 \asymp
 (1+|k|)^2\big(\|\theta_+\|^2+\|\theta_-\|^2+|n|^2\big)
 + |k|^2\|v\|^2 .
```

## Reconstruction

For each nonzero frequency the rank theorem puts the tested data $z(k)$ in the range of $A(k)$. The unique parameters are $(A^*A)^{-1}A^*z(k)$. Complex conjugation together with reversal of frequency exchanges the two sectors and the two internal triples. The formula for $A$ and uniqueness therefore give real shift and lapse in physical space for paired data.

Multiply the estimate by $(1+|k|^2)^s$ and sum over the nonzero torus lattice. Its positive minimum frequency gives the claimed $H^{s+1}$ estimate by Parseval. Conversely any such parameters yield data in the tested kernel by gauge transport. On $\mathbb R^3$ integrate instead. This gives $H^{s+1}$ rotation and lapse parameters and $\nabla v\in H^s$. The shift is a distribution since $1/|k|$ is locally square integrable in three dimensions and the field amplitude is locally square integrable in frequency. A full $H^{s+1}$ bound on the shift near zero frequency does not follow. No conclusion is made here about boundary conditions on allowable gauge transformations, global spacetime quotients or nonlinear degrees of freedom.

## The low-frequency loss is necessary

On $\mathbb R^3$ take only a shift, with real even Fourier transform $\widehat v(k)=\mathbf{1}_{0\lt |k|\lt 1}|k|^{-2}e_1$. This is locally integrable. The transform $|k|\widehat v$ is square integrable, since its squared norm contributes a constant times $dr$ in spherical coordinates. The shift itself contributes $r^{-2}dr$ near zero and fails to be square integrable. The corresponding field $A(k)p$ has bounded frequency support and lies in $H^s$ for every real $s$. By injectivity at every nonzero frequency, no other shift in $H^{s+1}$ produces the same field, even allowing changes of the other generator parameters.
