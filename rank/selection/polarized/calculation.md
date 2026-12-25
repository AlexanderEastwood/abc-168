# Constructing the repair and computing the obstruction

These calculations support the [standing-wave theorem](README.md). The first two sections construct one particular continuation. The last two compute the response of the general equations in the projections used for necessity.

## 1. Reference geometry

Use the [diagonal Einstein family](../limits.md#exact-polarized-solution-germs) with lapse perturbation $v_0$, longitudinal correction $d$ and transverse stretch $w$. Its metric is

```math
 a^2[-e^{2v_0}d\eta^2+e^{2(v_0+d)}dz^2+e^{2w}dx^2+e^{-2w}dy^2],
 \qquad w=tu+O(t^2),\quad v_0,d=O(t^2).
```

Here $a=1/p$, $p=-\eta$, $u=q\cos z$, $q=2(s-pc)$ and primes denote $\partial_\eta$.

**Lemma 3 (periodic Einstein lift).** For the displayed metric there is a short-time analytic Einstein family with the prescribed linear wave and smooth periodic coefficients at every order. Here is the construction. Write $V_w=w'$ and $B_w=w_z$. Substituting into $\operatorname{Ric}=3g$ gives the evolution system

```math
 \begin{aligned}
 d'&=3a(e^{2v_0}-1),&
 v_0'&=(V_w^2+e^{-2d}B_w^2)/(2a)-d'/2,\\
 w'&=V_w,& B_w'&=\partial_z V_w,\\
 V_w'&=e^{-2d}(\partial_z B_w-d_z B_w)-(2a+d')V_w .
 \end{aligned}
```

To see sufficiency, let $E_{\mu\nu}=\operatorname{Ric}_{\mu\nu}-3g_{\mu\nu}$ and $C_0=a(v_0)_z-V_w B_w$. With $B_w=w_z$ the [exact component reduction](../../standing/einstein.md#exact-component-reduction) gives $E_{xx}=E_{yy}=0$, $E_{\eta z}=2C_0$ and all other off-diagonal entries zero after evolution. The remaining relations are

```math
 C_0'=a(1-3e^{2v_0})C_0,\qquad
 E_{\eta\eta}=-e^{-2d} E_{zz}=\frac{e^{-2d}}a(\partial_z C_0-d_z C_0).
```

At any fixed negative time set $w=tq\cos z$, $V_w=tq'\cos z$, $B_w=w_z$, $d=0$ and $v_0=t^2 qq'\cos(2z)/(4a)$. They give $C_0=0$ exactly and both constraints propagate. After substituting for $d'$, the evolution is in Cauchy–Kowalevski form with $t$ an additional tangential parameter. Analyticity of the coefficients and initial data, uniqueness and compactness of the spatial circle give a common short interval with real periodic solutions. The prescribed first variation follows from $q''+2aq'+q=0$. For a purely formal construction on any fixed compact interval of negative time, each order solves a linear system with time-dependent coefficients and finitely many forced Fourier modes. The resulting ordinary differential equations are regular there. The Einstein chiral Levi-Civita connection gives the required chiral solution because Einstein curvature has zero opposite block with trace $-3$ in the same block, and $T=0$.

In the spatial matrices below use spatial rows and internal columns. Write $K$ for cross product by the third unit vector and $L=a\operatorname{diag}(e^w,e^{-w},e^{v_0+d})$. The magnetic and electric matrices of $\Sigma$ are $E=\operatorname{cof}L$ and $D_0=-ia e^{v_0}L$. The magnetic curvature matrix is $B=\operatorname{cof}A+K\partial_z A$ for spatial connection matrix $A$. Let $C$ have rows $F_{\eta j}$. For the real construction $F=N\Sigma$ with $N=-R(U)$ is equivalent near the background to

```math
 N=E^{-1}B=N^T,\qquad \operatorname{tr}N=-3,\qquad C=D_0N,\qquad
 U=3N^2/\operatorname{tr}(N^2)-I .
```

Indeed $X$ is proportional to $N^2$ and the square root branch gives $R(U)=-N$. Closure of $\Sigma$ gives the nonzero Levi-Civita entries

```math
 \begin{aligned}
 \Gamma_{11}&=ie^{w-v_0}(a+w'),&\Gamma_{22}&=ie^{-w-v_0}(a-w'),\\
 \Gamma_{12}&=e^{w-v_0-d}w_z,&\Gamma_{21}&=e^{-w-v_0-d}w_z,\\
 \Gamma_{33}&=ie^d(a+v_0'+d'),&\Gamma_\eta&=ie^{-d}(v_0)_z e_3 .
 \end{aligned}
```

Substitution into the curvature gives $V=4p^3(c\cos z\,P-is\sin z\,Q)$ at first order and

```math
 N_{33}=-e^{-2v_0}\big(1-(w'/a)^2+e^{-2d}(w_z/a)^2\big).
```

The [Einstein momentum condition](../../standing/einstein.md#exact-component-reduction) gives $a[t^2]\,(v_0)_z=u'u_z$, hence the $\cos 2z$ coefficient of $[t^2]v_0$ is $qq'/(4a)$. Thus the positive frequency-two coefficient of $[t^2]N_{33}$ is

```math
 \frac{qq'}{4a}+\frac{p^2}{4}((q')^2+q^2)=p^3(p-sc),\qquad q'=-2ps .
```

Since $N=-I-tV/2+t^2(-Y/2+V^2/8-jI/24)+O(t^3)$, this gives the Einstein value $-2p^3(p-sc)-j_*/12$ for $\rho_*$. There are no higher harmonics at this order.

## 2. Repair at order r

For this construction take $b=-jG_D(j,-j\rho/2)/4$ on the Einstein family. It is real, depends only on $\eta,z$ and is smooth and periodic in $z$. For $W=2$ it equals $-\lambda j/4$ independently of $\rho$. Write $A-\Gamma=t^r\alpha+O(t^{r+1})$. The closure equation has the unique solution at this order

```math
 \alpha_{\rm sp}=i(-3ab-b')Z+b_z K,\qquad \alpha_\eta=2i b_z e_3 .
```

Add $t^r v$ to $v_0$ and $t^r h$ to $d$, leaving $w$ unchanged, with

```math
 v=-2b-b'/a,\qquad h'=3av-b_{zz}/a-v'.
```

Integrate $h$ with real periodic initial data. Take the Levi-Civita connection of this new metric and add $t^r\alpha$. Relative to the original Einstein solution the total connection changes in degree $r$ are, with $W_0=\operatorname{diag}(1,1,0)$ and $E_3=I-W_0$,

```math
 \Delta A=i[-avW_0+(ah+v'+h')E_3]+\alpha_{\rm sp},\qquad
 \Delta A_\eta=i v_z e_3+\alpha_\eta.
```

To check the curvature use $\Delta E=a^2(v+h)W_0$, $\Delta D_0=-ia^2(vI+(v+h)E_3)$ and

```math
 \begin{aligned}
 \Delta B&=ia(I\operatorname{tr}\Delta A-\Delta A^T)+K\partial_z\Delta A,\\
 \Delta C&=\Delta A'-i(v+2b)_{zz} E_3+a(v+2b)_z K,\\
 \Delta N&=(\Delta B+\Delta E)/a^2 .
 \end{aligned}
```

Inserting $h'$ simplifies this to

```math
 \begin{aligned}
 \Delta A&=-iab W_0+i(ah-b'-b_{zz}/a)E_3+b_zK,\\
 \Delta N&=-b Z,\\
 \Delta C&=ia^2\big((v+b)W_0+(2v+h-2b)E_3\big).
 \end{aligned}
```

In particular the $K$ coefficient of $\Delta C$ is $b_z'+a(v+2b)_z=0$. The 33 entry is $i(a^2h+3a^2v+ab')=ia^2(2v+h-2b)$. Thus $\Delta N$ is symmetric and traceless, $\Delta C=-\Delta D_0-ia^2\Delta N$ and $\Delta N_{33}=2b$. Closure together with Bianchi gives stationarity. For $r=2$ the change in $\rho$ is $-4b=\lambda j$. At larger $r$ the quadratic data are unaltered. In particular for $G=D^2$ the new source $b=j^2\rho/4$ is generally nonzero at order six, even though the repair succeeds.

## 3. Curvature response

For the general family let $\Gamma$ now be Levi-Civita for the complex metric $\gamma$. Use the two chiral bases of its coframe, both rescaled by the same phase relative to the real coframe. Let $\omega$ denote the Lorentz connection. In an orthonormal frame the projection $\Gamma_i=-i\omega_{0i}-\omega_{jk}$ for cyclic $ijk$ preserves brackets, so its curvature is $-iR_{0i}-R_{jk}$ in lowered curvature indices. With bivector order $01,02,03,23,31,12$, write the Riemann blocks as $E_R,H_R,H_R^T,L_R$. The coefficient of opposite chirality is

```math
 \beta_\Gamma=(-E_R-L_R+i(H_R^T-H_R))/2 .
```

The same-chirality trace is $\sigma=(\operatorname{tr}E_R-\operatorname{tr}L_R)/2$ since $\operatorname{tr}H_R=0$ by the algebraic Bianchi identity. In particular the scalar curvature is $-4\sigma$ and $\operatorname{Ric}_{00}=\operatorname{tr}E_R$. With $\mathsf P=(\operatorname{Ric}-\operatorname{Scal}\,\gamma/6)/2$ these give the time and spatial trace terms of [Lemma 2](README.md#3-fixing-the-first-metric-up-to-a-constant-spatial-tensor). The spatial Ricci tensor is $-E_R-L_R+I\operatorname{tr}L_R$. Thus $\mathcal J_{12}=(\operatorname{sym}\beta_\Gamma)_{12}$, $\mathcal J_{11}-\mathcal J_{22}=(\beta_\Gamma)_{11}-(\beta_\Gamma)_{22}$ and $\mathcal J_{0i}=i((\beta_\Gamma)_{jk}-(\beta_\Gamma)_{kj})/2$. These identities are complex linear. If $\Delta F=F(A)-F(\Gamma)$ for the same metric, then $\beta_\Gamma=-\Delta\beta$ since the opposite block of $F(A)$ vanishes. This use of $\Delta$ differs from the comparison of two solutions in Section 2.

For explicit computation write $D_m T$ for the frame derivative on both internal indices, including the commutator with $[\Gamma_m]_\times$. In an orthonormal frame with $\epsilon_0=-1$, $\epsilon_1=\epsilon_2=\epsilon_3=1$, the connection correction through degree $r+1$ is

```math
 (A-\Gamma)_{i\ell}=
 \sum_{j,m}\Sigma_{j,\ell m}\epsilon_m(D_m T)_{ij}+O(t^{r+2}).
```

This follows by substitution into $[A-\Gamma]_\times\wedge\Sigma=-(D T)\wedge\Sigma+O(t^{r+2})$ on the symmetric traceless terms. The omitted product of the correction with $T$ starts at $2r$, and the trace of $T$ starts at $r+2$. The map has twelve inputs and twelve rows, so its zero kernel in [Lemma 2](README.md#3-fixing-the-first-metric-up-to-a-constant-spatial-tensor) proves invertibility. Take $\Delta F=d_\Gamma(A-\Gamma)+O(t^{r+2})$.

For clarity the degree-$r$ correction for a general complex $b$ in coordinate rows is

```math
 \begin{aligned}
 \alpha_\eta&=(-i b_x,-i b_y,2i b_z),\\
 \alpha_{\rm sp}&=\begin{pmatrix}
 iM&-b_z&-2b_y\\
 b_z&iM&2b_x\\
 -b_y&b_x&-2iM
 \end{pmatrix},\qquad M=-3ab-b'.
 \end{aligned}
```

Let $\Delta B,\Delta C$ be the spatial dual and temporal entries of $\Delta F$. At the background $2a^2\Delta\beta^T=\Delta B-i\Delta C$. Denote the degree-$r$ coefficient on the right by $O$. For a mode whose transverse component lies along $x$, keep $\partial_y=0$ in the background operator. The cofactor derivative gives $\Delta B_r=ia(I\operatorname{tr}\alpha_{\rm sp}-\alpha_{\rm sp}^T)+\operatorname{curl}\alpha_{\rm sp}$ with columnwise curl. The temporal row is $\partial_\eta\alpha_j-\partial_j\alpha_\eta+\alpha_\eta\times ia e_j$. Directly,

```math
 O_{11}-O_{22}=2b_{xx},\qquad
 O_{13}+O_{31}=-2b_{xz},\qquad
 O_{13}-O_{31}=-6b_{xz}.
```

The coordinate Schouten components therefore satisfy

```math
 \mathcal J_{r,11}-\mathcal J_{r,22}=-b_{xx},\quad
 \mathcal J_{r,13}=b_{xz}/2,\quad
 \mathcal J_{r,02}=3i b_{xz}/2 .
```

The imaginary parts of these three equations give exactly the transverse test in the main note. The real and imaginary parts of a field must be formed using opposite Fourier modes in the same rotated axes.

## 4. The xy row

For the top frequency, the [degree bound](README.md#6-the-surviving-harmonic) removes the homogeneous first spatial strain $H$ from this calculation. Set $H=0$ here. The coframe phases enter the response only at order $2r$ or later. For the diagonal first variation the product of the real $x,y$ coframe factors is $a^2+O(t^2)$. The spatial and temporal form conversion factors give

```math
 -2\mathcal J_{xy}=
 \left[\operatorname{sym}\big((I+tuP)\Delta B-i(I-tuP)\Delta C\big)\right]_{12}+O(t^{r+2}) .
```

After transverse averaging, write the transverse traceless block of $T_{r+1}$ as $f_1P+i g_1Q$. Its axial remainder has equal transverse diagonals by rotation about $z$ and the mixed terms change sign under a half turn, so neither can enter the symmetric $12$ response on the background. The first spatial connection variation is $u_z Q+i(au+u')P$, with no temporal variation. In the degree-$r+1$ correction the relevant spatial part from closure is $iM_1P+N_1Q$, with no additional temporal part in this sector, where

```math
 \begin{aligned}
 M_1&=3bu'-ub'-f_1'-g_{1,z}-3a(bu+f_1),\\
 N_1&=3bu_z-ub_z+f_{1,z}+g_1'+3ag_1 .
 \end{aligned}
```

Apply $d_\Gamma$ including its first variation on $\alpha$. Equivalently use $B=\operatorname{cof}A+K\partial_z A$ and $C=A'-(L_0)_zE_3-L_0 A K$ on the retained terms with $A_\eta=L_0e_3$. Substitution into the preceding symmetric entry gives

```math
 [t^{r+1}]\,(-2\langle\mathcal J_{xy}\rangle)
 =i\left(6(b_z u'-b'u_z-2ab u_z)-g_1''-g_{1,zz}-2f_{1,z}'-4a(f_{1,z}+g_1')-6a^2g_1\right).
```

The phase identity takes the imaginary part of this expression. Thus the necessary condition uses the real part of the expression in parentheses, even when the lower harmonics of its inputs are complex.
