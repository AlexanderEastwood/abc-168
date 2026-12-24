# A real wave shared by all the candidate actions

Here is an exact gravitational wave that cannot distinguish the actions in the [local connection test](nullscore.md#1-inputs-and-statement). On this solution the normalized curvature matrix differs from the identity by a **nonzero matrix whose square vanishes** wherever the wave is present. All three eigenvalues stay equal. The full matrix carries a wave profile that the eigenvalues miss.

We use a known Einstein wave to construct a common solution. The proof checks the stationary equations of each candidate directly. It also checks the real metric, including the choice of volume, for every member of the polynomial family left by the [short-wave test](wavebound.md). This is local near de Sitter space. We make no assumption about globally regular waves or an initial value problem for general data.

## 1. A local Robinson–Trautman wave

Use [Bičák and Podolský, equation (18)](https://arxiv.org/pdf/gr-qc/9907048#page=10) with cosmological constant three, flat wave fronts, $`\zeta=(x+iy)/\sqrt{2}`$ and their $P=e^H$. Below, $t$ denotes a real **amplitude**, and $u$ is the retarded time. Let $h$ be any real polynomial of degree at most three with $h(0)=0$. Set

```math
 H=t\,h(u)(x^2-y^2),\qquad K=r^2+2r\,\partial_u H,\qquad
 g=-2\,du\,dr+K\,du^2+r^2 e^{-2H}(dx^2+dy^2).
```

Work near $p=(u,r,x,y)=(0,1,0,0)$ with $r>0$. The transverse Laplacian of $H$ is zero as required for this subclass. One can also check the curvature directly. With $`R^a{}_{bcd}=\partial_c\Gamma^a_{db}-\partial_d\Gamma^a_{cb}+\Gamma^a_{ce}\Gamma^e_{db}-\Gamma^a_{de}\Gamma^e_{cb}`$,

```math
 \mathrm{Ric}(g)=3g,\qquad
 C_{abcd}=R_{abcd}-g_{ac}g_{bd}+g_{ad}g_{bc}.
```

Here $C$ denotes the Weyl tensor. Its only possibly nonzero entries, up to index symmetries, are

```math
 \begin{aligned}
 C_{uxux}=-C_{uyuy}&=-2rt h'\left[1+2t h(x^2-y^2)\right],\\
 C_{uxuy}&=8rt^2 h h'xy .
 \end{aligned}
```

The [symbolic check](check_commonwave.py) derives these expressions from the metric, keeping the profile, its derivatives and the exponential as formal variables with their exact differentiation rules. At $t=0$ the metric has constant curvature one. For the special profile $h(u)=u^2/4$ at $`t\ne0`$ the Weyl tensor vanishes on $u=0$ but its derivative across that hypersurface is nonzero.

## 2. The matrix seen by the chiral connection

Choose a real orthonormal coframe of signature $(-,+,+,+)$ by

```math
 du=e^0-e^3,\qquad dr-\tfrac12 K\,du=(e^0+e^3)/2,\qquad
 e^1=r e^{-H}dx,\quad e^2=r e^{-H}dy .
```

Write $`\nu=e^0\wedge e^1\wedge e^2\wedge e^3`$. For cyclic spatial indices use the Levi-Civita connection forms $`\omega^{ab}`$ with both indices raised and put

```math
 \Sigma_i=-i e^0\wedge e^i+e^j\wedge e^k,\qquad
 A^i=-\omega^{jk}+i\omega^{0i},\qquad
 F^i=dA^i+A^j\wedge A^k=-R^{jk}+i R^{0i}.
```

The $i$ multiplying a form is the imaginary unit. Here $R^{ab}$ are curvature two-forms. The torsion-free structure equations give $`d_A\Sigma=0`$. Define $`a=e^{2H} C_{uxux}/r^2`$, $`b=e^{2H} C_{uxuy}/r^2`$ and let $`v=(1,i,0)^{\mathsf T}`$. Then

```math
 F=N\Sigma,\qquad N=-I+W,\qquad W=(a-i b)vv^{\mathsf T}.
```

For example the wave terms in $R^{23}$ and $R^{01}$ are respectively $`du\wedge(b e^1-a e^2)`$ and $`-du\wedge(a e^1+b e^2)`$. Thus the wave term in $F^1$ is $`(a-ib)(\Sigma_1+i\Sigma_2)`$. The one in $F^2$ is $i$ times this and that in $F^3$ is zero. This also gives the type N property directly. The nonzero chiral Weyl block has rank one and square zero since $`v^{\mathsf T}v=0`$ for the bilinear pairing.

Using the sign convention of the [real solution calculation](onshell.md#1-an-expanding-family-for-every-density), take

```math
 X_{ij}=\frac{F_i\wedge F_j}{-2i\nu},\qquad
 X=N^2=I-2W,\qquad U=\frac{3X}{\mathrm{tr}X}-I=-2W .
```

In particular $`\det X=1`$ and $`\mathrm{tr}X=3`$. A change of the common volume factor leaves $U$ unchanged. Define $`U_1=\partial_t U|_{t=0}`$. On the entire patch, in the displayed coframe,

```math
 \boxed{U_1=\frac{4h'(u)}{r}\,vv^{\mathsf T}.}
```

Thus $h=u,u^2/2,u^3/6$ independently set the value, first derivative and second derivative of the scalar coefficient with respect to $u$ at $p$, each with factor four. The first two derivatives here are ordinary coordinate derivatives with $r,x,y$ fixed. Covariant derivatives also involve the frame connection. When all lower derivatives of the coefficient vanish at $p$, the highest derivative under consideration agrees there with the covariant one. In particular the cubic profile gives $`D^2U_1(p)=4\,du\otimes du\otimes vv^{\mathsf T}`$.

A rotation of the transverse plane fixing $p$ is an isometry of the $t=0$ background. Rotate the solution and compare in the original background frame. The coefficient $4h'(u)/r$ stays fixed while $`vv^{\mathsf T}`$ acquires a phase $`e^{-2i\theta}`$ for the active rotation sending $v$ to $`e^{-i\theta}v`$. Thus each pure profile permits any phase using real rotated fields. One rotation applies a common phase to the whole profile.

**Special profile for the crossing test.** Take $h=u^2/4$. At $p$ one has $a=b=0$, $`da=-t\,du`$, $db=0$, hence

```math
 \boxed{U(p)=0,\qquad DU(p)=2t\,(e^0-e^3)\otimes vv^{\mathsf T}.}
```

The connection term in $DU$ vanishes at $p$. The chosen coframe at $p$ is independent of $t$, so the derivative with respect to amplitude at zero gives the same formula with $t$ replaced by one.

## 3. Why all the stationary equations agree here

Take any of the normalized analytic homogeneous rotation-invariant densities $f$ in the [local theorem](nullscore.md#1-inputs-and-statement). Its matrix derivative $`P=f_X`$ has $P(I)=0$ and $DP(I)$ equal to the identity on traceless symmetric matrices. Use its holomorphic extension for sufficiently small $`|t|`$ on a fixed neighborhood of $p$. Then

```math
 P(I+U)=U
```

**exactly** on this wave. Indeed a rotation by $`\theta`$ around axis three sends $v$ to $`e^{-i\theta}v`$ and $U$ to $`e^{-2i\theta}U`$. By equivariance, the term of degree $m$ in the Taylor series of $P(I+U)$ must transform as $`e^{-2im\theta}`$. The entries of a rotated two-index matrix contain only angular frequencies from $-2$ to $2$, since each rotation matrix has frequencies $`0,\pm1`$. All terms with $`m\ge2`$ therefore vanish. This argument also applies to any rotated wave.

Euler homogeneity even gives $`f(X)=\mathrm{tr}(PX)=0`$ in this normalization. The field equation requires more than this equality. Using $W^2=0$,

```math
 (P-2I)N=2I,\qquad (P-2I)F=2\Sigma,\qquad
 d_A(PF)=2d_A\Sigma+2d_AF=0 .
```

The last term vanishes by the connection Bianchi identity. This proves stationarity for arbitrary compact connection variations. Subtracting a trace term and rescaling the action leave the interior equation unchanged.

## 4. The reconstructed metric is real

For the remaining polynomial family let $`\Phi(P)=\mathrm{tr}P-\sigma_2(P)+c\det P`$, where $`\sigma_2`$ is the second elementary symmetric function. Use the normalization in [Krasnov and Mitsou, equations (4.15)–(4.20)](https://arxiv.org/pdf/2012.05706#page=12) as in the [reality test](metricreality.md#2-why-a-real-metric-imposes-the-test). Here $P^2=0$, $`\mathrm{tr}P=0`$, $`\Phi(P)=0`$ and

```math
 \psi=(P-2I)^{-1}=N/2,\qquad B=(P-2I)F=2\Sigma,\qquad
 \psi+\psi^2=-I/4.
```

The inverse Hamiltonian derivative in these variables is

```math
 M^{-1}=(1-c)I+(3-4c)(\psi+\psi^2)=I/4.
```

Thus $`F=\psi B`$, $`d_AB=0`$ and $`iB_i\wedge B_j/2=M_{ij}\nu`$. In [equation (3.16)](https://arxiv.org/pdf/2012.05706#page=8) the three forms span the chiral subspace of $g$, and their prescribed volume is

```math
 \frac i6\sum_{ij}(M^{-1})_{ij}B_i\wedge B_j=\nu .
```

The real Lorentzian metric reconstructed on the branch through de Sitter is exactly $g$ for **every** real $c$. For a general analytic candidate before the polynomial restriction, the [local graph normalization](onshell.md#2-a-real-metric-and-the-phase-of-the-symbol) likewise gives derivative $(P-2I)X(P-2I)=4I$ on the wave. The choice of how to reconstruct a metric remains an input.

An individual wave of this type therefore survives even very different choices of the dynamical law. Its existence alone does not show that nearby waves in different directions can be varied independently. See the [two-wave test](wavepair.md) and the [general rigidity argument](waverigidity.md).

Run [the check](check_commonwave.py) for the [results](commonwave_results.txt). The metric identities are symbolic. The matrix examples in the script are finite checks of the general argument above.
