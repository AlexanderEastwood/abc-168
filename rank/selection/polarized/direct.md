# Direct degree-seven check for the determinant squared

**Both curvature projections give 52160** for the unit coefficient of
$(\operatorname{tr}X)(\det U)^2$ at $p=1$ and $\delta=\pi/2-1$.
[The script](direct.py) uses only Python's standard library, with integer
arithmetic and exact rational coefficients. Run it from this directory.

```sh
python -I direct.py | diff -u direct.txt -
```

The [recorded run](direct.txt) covers two choices of real Einstein initial
data. No prior verification code, scalar obstruction, longitudinal harmonic,
action-response coefficients, or metric-repair formulas are inputs.

This is a check of the [single-wave obstruction](README.md#6-the-surviving-harmonic) at weight four. Here $\mathcal B=I+T$ is the response matrix called `W` in the program. The weight is $W=4$. The code keeps real rational arrays by removing explicit factors of $i$ from Fourier differentiation, the electric curvature and the connection. In particular the method `dz()` multiplies a Fourier coefficient by the signed integer frequency, so a physical second spatial derivative has an extra minus sign.

## Method

Use $h=\eta+1$, so $p=1-h$, $s=\cos h$, $c=\sin h$. Keep all harmonics of
$t^n$ from $-n$ to $+n$ in steps of two. The initial data have this support,
and differentiation and products preserve the bound. The metric has coframe
factors $a(e^v,e^w,e^{-w},e^l)$ in time, $x,y,z$ order. With $q=w'$ and
primes denoting $\partial_\eta$, the evolution used to generate the reference is

```math
A=3a(e^{2v}-1),\quad B=e^{2(v-l)},\quad
l'=\frac{A+(q^2+B w_z^2)/a}{2},\quad v'=l'-A,
\qquad q'=-(2a+A)q+B(w_{zz}+(v_z-l_z)w_z).
```

Start at $h=0$ with $w=2t\cos z$, $q=-w$, $l=0$, $v=-w^2/2$.
The alternate run adds $t^2\cos 2z$ times $(1,1/3,2)$ to $(w,q,l)$
and solves $v_z=q w_z$ with mean $4t^2$. The script checks the momentum
condition, the prescribed linear mode, and the full Einstein curvature
conditions through $t^7h^4$ from metric jets through $h^6$.

Compute $X$ from the wedge products of the reference curvature, with
$\nu_0=a^4\,d\eta\wedge dx\wedge dy\wedge dz$. Differentiate the trace
square root by its binomial series through power eight and differentiate
the determinant by cofactors. Check the gradient in all six symmetric
directions by separately propagating first variations through matrix
products and the determinant permutation sum.

Form $\mathcal B=(I-f_X/2)3\sqrt X/\operatorname{tr}\sqrt X$. Assemble the
$12\times12$ closure matrix on basis one-forms at $t=h=0$ and solve
$d_{\Gamma+\alpha}(\mathcal B\Sigma)=0$ coefficient by coefficient through $t^7h^3$.
For the metric correction at order six use the magnetic curvature trace,
the opposite-chirality $xx$ entry and the magnetic $12-21$ difference.
Set the initial longitudinal correction and the initial lapse correction's
mean to zero. Recompute the connection, $F$, $X$, the full action gradient,
and $\mathcal B$ using these repaired fields.

| Verified identity after repair | Amplitude through | Time through |
| --- | ---: | ---: |
| $F=-R\Sigma$ and $F_i\wedge\overline{F_j}=0$ | 6 | 2 |
| $d_A(f_XF)=0$ | 6 | 1 |
| $\mathcal B_{\rm repaired}=\mathcal B_{\rm reference}$ | 7 | 2 |
| $d_A(\mathcal B_{\rm repaired}\Sigma)=0$ | 7 | 1 |

As an independent check after both curvature readouts, the program verifies

```math
 \mathcal B=I-3D\left(U^2-\tfrac13\operatorname{tr}(U^2)I\right)R+O(t^8).
```

Indeed the derivative of $(\operatorname{tr}X)D^2$ is $6D(U^2-JI/3)-5D^2I$ by the traceless cofactor identity, and the last term begins at order eight. This check detects errors shared by both gradient paths and supplies no data to the solver. We also check that twice the derivative of $\operatorname{tr}\sqrt X$ times $\sqrt X$ gives the identity.

## Two readouts

Let $\beta$ denote the opposite-chirality block of the repaired curvature.
The corresponding symmetric $xy$ entry for the Levi-Civita connection
vanishes, as checked explicitly. At degree seven and $h=0$ the coefficients
of $2a^2(\operatorname{sym}\beta)_{12}$ at $+7,-7$ are $-52160,+52160$.
Taking the imaginary part in position space, extracting $+7$, and dividing
by $i$ gives $52160$. As a second readout the script computes directly

```math
[t^7e^{7iz}]\frac{F_1\wedge\overline{F_2}+F_2\wedge\overline{F_1}}{4i\nu_0}
=52160 \qquad (h=0).
```

The agreement follows by expanding about $F_0=-\Sigma_0$ since the opposite
block starts at degree seven. Both data sets give this value even though
the seventh-order connection correction changes and the mixed wedge's
$+5$ harmonic changes from $-384064$ to $182336$.

This checks the coefficient for two diagonal reference jets with a real order-six repair. In degree seven the mixed wedge is nonzero. The curvature no longer satisfies the assumed chiral relation $F=-R\Sigma$, so closure of $\mathcal B\Sigma$ is only a conditional equation. The direct stationarity check stops at order six. Excluding every higher-order continuation requires the separate [gauge, phase and free-data arguments](README.md).
