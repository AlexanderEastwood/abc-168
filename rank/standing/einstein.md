# Einstein control for the aligned standing wave

**Both the quadratic and cubic tests pass in Einstein gravity.** The wave carries zero net spatial momentum. In the gauge below, the quadratic source still forces a spatially homogeneous change in the metric. Suppressing this change would give a false obstruction. At third order, two forced harmonics suffice.

This construction gives a real, periodic metric with every component of $\operatorname{Ric}(g)-3g$ of order $O(\varepsilon^4)$ on any fixed compact interval of negative conformal time. The order counts powers of amplitude. This tests one seed in the Einstein theory with cosmological constant 3. The determinant theory requires its own test.

## A metric realizing the first variation

Use coordinates $(\eta,z,x,y)$ on the interval times a three-torus, with $k>0$ and $z$ of period $2\pi/k$. Put $a=-1/\eta$ and use primes for conformal time derivatives. Choose

```math
ds^2=a^2\left[-e^{2n}d\eta^2+e^{2(n+d)}dz^2
                  +e^{2w}dx^2+e^{-2w}dy^2\right].
```

Here $n,d,w$ depend on $\eta,z$. The transverse area density is $a^2$. This ansatz suffices because the check retains all ten field equations, including those for off-diagonal components. No claim about representing every nearby metric is needed.

Put $C_j=\cos(jkz)$, $p=-k\eta$ for this display, and choose any fixed phase $\delta$. Write

```math
u=q C_1,\qquad
q=\frac{2(\sin(p+\delta)-p\cos(p+\delta))}{k^3},
\qquad q''+2a q'+k^2q=0 .
```

At first order set $w=\varepsilon u$ and set $n,d$ to zero. In spatial order $(x,y,z)$ the relative coframe variation is $u\,\operatorname{diag}(1,-1,0)$. The relative metric variation is twice this. This factor matters for the quadratic source.

## Exact component reduction

Let $E_{\mu\nu}=R_{\mu\nu}-3g_{\mu\nu}$. Normalize the diagonal rows by writing

```math
(A,B,X,Y)=
(E_{\eta\eta},e^{-2d}E_{zz},e^{2n-2w}E_{xx},e^{2n+2w}E_{yy}).
```

The Christoffel formula gives

```math
\begin{aligned}
(X+Y)/2 &= a d'-3a^2(e^{2n}-1),\\
(X-Y)/2 &= w''+(2a+d')w'-e^{-2d}(w_{zz}-d_z w_z),\\
(A+B)/2 &= a(2n'+d')-(w')^2-e^{-2d}w_z^2,\\
E_{\eta z}/2 &= a n_z-w'w_z=:F.
\end{aligned}
```

The other five off-diagonal rows vanish identically. Setting the first three right sides to zero determines $d',w'',n'$ in that order. After making these substitutions and differentiating as necessary, one obtains

```math
F'=a(1-3e^{2n})F,\qquad
A=-B=\frac{e^{-2d}}{a}(F_z-d_zF).
```

Thus $F=0$ on one slice suffices for the momentum equation and the remaining base equation throughout the interval. The [symbolic check](einstein.py) also substitutes the perturbation into all ten original component rows with their nonzero multipliers, independently of this propagation argument.

## Quadratic response and integrated constraints

Write

```math
n=\varepsilon^2 L,\quad L=n_0+n_2 C_2,\qquad
d=\varepsilon^2 H,\quad H=d_0+d_2 C_2 .
```

For the moment take $w=\varepsilon u$. The quadratic momentum equation is $aL_z=u'u_z$. Its right side is $-kqq'\sin(2kz)/2$ and integrates to zero over a period. The momentum equations in the two transverse directions vanish pointwise. Solving the longitudinal equation and the transverse sum gives

```math
n_2=\frac{qq'}{4a},\qquad d_j'=6a n_j\quad(j=0,2).
```

The spatial mean and second harmonic of the base sum require

```math
n_0'+3a n_0=\frac{(q')^2+k^2q^2}{4a},
\qquad
n_2'+3a n_2=\frac{(q')^2-k^2q^2}{4a}.
```

The second identity follows by differentiating $n_2$ and using the first-order wave equation. The first determines the mean. For instance, choose $n_0,d_0,d_2$ zero at a reference time $\eta_*$ and take

```math
n_0(\eta)=a(\eta)^{-3}
   \int_{\eta_*}^{\eta}\frac{a(s)^2}{4}
          \left(q'(s)^2+k^2q(s)^2\right)\,ds,\qquad
d_j(\eta)=\int_{\eta_*}^{\eta}6a(s)n_j(s)\,ds .
```

The transverse difference has zero quadratic source. As a negative control, setting the two homogeneous coefficients $n_0,d_0$ identically to zero would leave the quadratic spatial mean of $A+B$ equal to $-((q')^2+k^2q^2)$. It cannot vanish for this nontrivial wave. The solution above cancels it.

## Cubic forcing

Keep $n,d$ unchanged through third order and take

```math
w=\varepsilon u+\varepsilon^3 R,\qquad R=r_1 C_1+r_3 C_3 .
```

The base, momentum and transverse sum equations have no cubic term because they are even in $w$. The transverse difference requires

```math
R''+2aR'-R_{zz}=-6aL u'-2H u_{zz}-H_z u_z=S_1 C_1+S_3 C_3,
```

where

```math
\begin{aligned}
S_1 &= 2k^2d_0 q-6a q'(n_0+n_2/2),\\
S_3 &= 2k^2d_2 q-3a q'n_2 .
\end{aligned}
```

In particular the two spatial derivative terms involving $d_2$ cancel at the fundamental frequency. For $j=1,3$ put $p=jk$. The forced equation $r_j''+2a r_j'+p^2 r_j=S_j$ has a regular solution with zero initial position and velocity. A homogeneous pair and its Wronskian are

```math
f_p(\eta)=\cos(p\eta)+p\eta\sin(p\eta),\qquad
g_p(\eta)=\sin(p\eta)-p\eta\cos(p\eta),\qquad
f_p g_p'-f_p' g_p=p^3\eta^2 .
```

Consequently one can use

```math
r_j(\eta)=\int_{\eta_*}^{\eta}
 \frac{g_p(\eta)f_p(s)-f_p(\eta)g_p(s)}{p^3s^2}\,S_j(s)\,ds .
```

All integrands are smooth on the chosen interval. This gives pointwise cancellation through cubic order without any time averaging or time-periodicity assumption. The calculation does not establish convergence of an amplitude expansion.

## A second control in the chiral variables

The Ricci calculation proves existence on the interval. A separate [chiral check](einstein_chiral.py) tests the Fourier products, initial data and time derivative conventions used by the [full determinant calculation](cubic_witness.md). It uses the same convolution and cofactor functions, the same two sectors and the same time normalization. This check is conditional on the Einstein equations below and is limited to finite time derivatives.

### Einstein evolution

Use the Einstein specialization of [Krasnov and Mitsou, Eqs. (4.24) and (5.19)](https://arxiv.org/pdf/2012.05706v2#page=21). With the sign of the background chosen here take $H=3+\operatorname{tr}\psi$. Its derivative is $I$. In sector $s=\pm1$ use $A_s=si X_s$, $b_s=-B_s$, $E_s=B_s\psi_s^{-1}$. There is an important difference in the meaning of the electric field. The densitized inverse spatial metric is $E_s E_s^T$ in Einstein gravity. In determinant gravity it is $E_s b_s^T$.

Suppress $s$ on the fields. With $f=\det E$ and zero shift and temporal connection, write $\Sigma=F\psi^{-1}$ in row notation. Its temporal matrix is $-si\operatorname{cof}E$. This solves the same-sector wedge condition since $si\operatorname{sym}(\Sigma_0^T E)=f I$. The mixed equation follows from equality of the two metric matrices on the positive branch. In particular this equality fixes the common volume by $\det(E E^T)=(\det E)^2$.

Put $U=-\psi=E^{-1}b$ and let $(L_s X)_h=shp K X_h$ at harmonic $h$, with $p=k/a_0$ as in the full determinant calculation. Let $J$ denote the bilinear cofactor there. The temporal curvature equals $\Sigma_0\psi$ and the spatial closure evolves by the covariant curl of $\Sigma_0$. Thus

```math
 b=\operatorname{cof}X+L_sX,\qquad
 \dot X=(\operatorname{cof}E)\,U,\qquad
 \dot E=L_s(\operatorname{cof}E)+J(X,\operatorname{cof}E).
```

This requires Gauss, symmetry of $U$, $\operatorname{tr}U=3$ and metric reality. Copying the determinant scalar equation or its electric first variation would test a different theory.

### Initial slice and outcome

Choose each test slice in turn as the reference slice of the Ricci construction. Set the integration constants there to zero as above. In coordinates scaled to $a_0=1$, the background conformal derivative of the scale factor is one. Use $\theta=kz$ in the original spatial coordinate, so its normalized spatial derivative is $p$. Allow the first-order profile and its normalized conformal derivative at the slice to be arbitrary real numbers $q,v$. The seed after the same amplitude scaling as in the determinant check has $q=2(\sin(p+\delta)-p\cos(p+\delta))$ and $v=-2p^2\sin(p+\delta)$. Use

```math
 w=\epsilon q\cos\theta,\qquad w'=\epsilon v\cos\theta,\qquad
 n=\frac{\epsilon^2 qv}{4}\cos(2\theta),\qquad d=0,\qquad
 n'+d'=\frac{(w')^2+w_z^2}{2}+3n .
```

Here primes and spatial subscripts in the initial data use the scaled coordinates and the formulas hold through amplitude three. The diagonal spatial coframe has entries $l=(e^w,e^{-w},e^n)$ on the slice. Use $E=\operatorname{cof}(\operatorname{diag}l)$ and the following initial $X_s$,

```math
\begin{pmatrix}
 e^{w-n}(1+w') & -si e^{w-n} w_z & 0\\
 -si e^{-w-n} w_z & e^{-w-n}(1-w') & 0\\
 0&0&1+n'+d'
\end{pmatrix}.
```

The off-diagonal entries of $A_s$ are the spatial spin connection from the two transverse scale factors. Its diagonal is $si$ times the conformal derivatives of the full spatial scale factors divided by the lapse. The initial spatial fields are unchanged by fixing the temporal gauge. At the normalized slice $d=0$, so the Ricci lapse $e^n$ agrees with the determinant of the coframe $e^{n+d}$. Away from that slice these need not agree. The subsequent time derivatives use the fixed densitized lapse of the chiral evolution. At either first harmonic the normalized metric variation is $-qP$ in the densitized inverse metric, as in the determinant calculation.

The program checks 40 blocks in each sector. Each time degree from zero through three includes ten amplitude and harmonic pairs, given by $0$ at degree zero, $\pm1$ at degree one, $0,\pm2$ at degree two and $\pm1,\pm3$ at degree three. It checks the constraints, conjugate pairing across opposite frequencies and equality of all metric entries. In particular the third harmonic of the metric difference and its first three time derivatives vanish identically. The choice of reference slice can vary for this control. The Ricci construction above supplies a single solution through cubic amplitude on the full interval. The chiral control tests shared operations. The determinant scalar constraint, its evolution and the elimination of free corrections require their own checks.

## Reproduction

Run the following in this directory with Python and SymPy 1.14.

```sh
python -I einstein.py
python -I einstein_chiral.py
```

The first script forms the Levi-Civita connection from the metric, computes the full Ricci tensor, verifies the exact reduction, checks the seed and Green function basis, and tests every independent component through the stated order. It uses a formal Laurent variable $Z=e^{ikz}$ with $\partial_z=ikZ\partial_Z$ so equality includes every Fourier coefficient and the spatial mean. It also checks the residual from deliberately suppressing the mean.

The second script runs the independent Einstein time evolution using the Fourier products in the full matrix check.
