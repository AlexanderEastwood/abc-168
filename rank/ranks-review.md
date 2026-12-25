# The equations whose rank is being measured

[Result and scope](README.md) · [Cofactor implementation](ranks.py) · [Vector implementation](independent.py)

## Conventions

We take the determinant Hamiltonian in [Krasnov and Mitsou, Eq. (6.1)](https://arxiv.org/pdf/2012.05706v2#page=29) with unit densitized lapse and zero shift, temporal gauge potential and reality multipliers. The diagonal integration has a precedent in [Herfray, Krasnov and Shtanov, Eq. (69)](https://arxiv.org/pdf/1510.05820v2#page=21). The Fourier rank result here concerns the following transcription. Its interpretation in the full theory requires a separate review.

Spatial indices label rows. Put $X=A/i$ for the connection, unrelated to any curvature wedge matrix denoted by $X$ elsewhere. Let $J(F)$ be the derivative of the cofactor map at $F$. Write $B=i\,\operatorname{curl}X-\operatorname{cof}X$ and $L=i\,\operatorname{curl}-J(X)$. The Hamiltonian density $\det E+\det B$ gives

```math
 X'=\operatorname{cof}E,\qquad E'=-L\operatorname{cof}B .
```

Here curl acts on each spatial column and is formally symmetric for the integrated bilinear pairing. Take a positive diagonal background with $\det E=(\det X)^2$. At the event normalize $X=I$ and $E=\operatorname{diag}(d_i)$ by [a fixed change of coordinates](rechart.md). This preserves time derivative ranks since the constant transformation intertwines the evolution and scales time by a nonzero constant. Use the evolving background when differentiating.

## The doubled mode

For $U=\delta X$ and $V=\delta E$ write $L_k=-[k]_\times\otimes I_3-J(X)$ in row order. The factor $i$ in the chiral equation and the Fourier derivative $i k$ give the minus sign. Conjugation of the field equation reverses the first factor at fixed Fourier label, so the second system uses $-k$. Equivalently, pair the mode at $k$ with the conjugate of the mode at $-k$. After complexification these are independent blocks of 18 unknowns each. For each sector use its signed $k$ in

```math
 \delta B=L_kU,\qquad U'=J(E)V,\qquad
 V'=J(\operatorname{cof}B)U-L_k J(B)L_kU .
```

Set $S=VB^T+E(\delta B)^T$. The seven canonical rows in one sector are the following expressions, where the cross products use the row vectors and the colon denotes the entrywise bilinear pairing.

```math
\begin{aligned}
 G&=\sum_{i=1}^3\left(X_{i,:}\times V_{i,:}+U_{i,:}\times E_{i,:}+k_i V_{i,:}\right),\\
 D_{ij}&=S_{ij}-S_{ji}\quad(i\lt j),\\
 H&=\operatorname{cof}E:V+\operatorname{cof}B:\delta B .
\end{aligned}
```

The two sectors contribute 14 rows. Append the six upper triangle entries of the difference of $S+S^T$ between the sectors, imposing linearized metric reality. Then append their successive derivatives evaluated on the linearized evolution, at the same event. With evolution matrix $W$ and reality matrix $R_0$, the next row block is $R_{j+1}=\partial_tR_j+R_j W$. The scripts can divide by $j!$ without changing rank. The [canonical propagation identity](propagation.py) shows why it suffices to impose the initial canonical rows.

## What happens at zero frequency

In this paragraph put $u=\det X$, $P=XX^T$ and $q=-EB^T=uEX^{-1}$. For the homogeneous mode Gauss is equivalent to symmetry of $q$ since $X^TE=E^TX$. The vector condition gives the same symmetry. The Hamiltonian implies $\det q=u^4=(\det P)^2$. Conversely, given a local symmetric pair $P,q$ obeying this relation choose $X$ with $XX^T=P$ on the chosen branch and put $E=qX/u$. Choices of $X$ have three free infinitesimal rotation parameters. The canonical solution space per sector has dimension $6+6-1+3=14$, giving rank eight after doubling.

On these data the equations give

```math
 P'=2u^3q^{-1},\qquad
 q'=u^3\left(P^{-1}+\operatorname{tr}(q^{-1}P^{-1})q\right).
```

Reality fixes six imaginary entries of $q$. Thus $u$ is real on the local positive branch and $\det P$ is fixed by $q$. The first derivative fixes the other five imaginary components of $P$ since

```math
 P^{-1}=u^{-3}\left(q'-\tfrac14\operatorname{tr}(q^{-1}q')q\right).
```

These coordinates are regular near the positive background. The evolution preserves real $P,q$. Hence the homogeneous cumulative ranks are 8, 14 and then 19 at every higher order.
