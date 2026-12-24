# A metric cannot make every unchanged free pulse self-gravitating

**The detector has to be allowed to respond.** Suppose one first solves the flat wave equation for a setting and then assigns a spacetime geometry, leaving that entire scalar wave unchanged. Even a rule that knows the whole wave, including its future, cannot do this for all small inputs under the differentiability assumption below. The obstruction is local in spacetime and needs no bound on memory, no rotation symmetry of the rule and no assumption at spatial infinity.

There is a simple reason to suspect trouble. A free spherical wave can be exactly zero on both sides of a pulse. In the coupled equations its energy curves spacetime and scatters part of the wave. The [cone calculation](echo.md) shows this directly in spherical symmetry. The harder question is whether an asymmetric gravitational response at first order can cancel the effect. We rule this out as well.

## 1. Precise claim

Use a fixed open spacetime cylinder in four-dimensional Minkowski space with metric $`\eta`$ of signature $(-+++)$. Work in its interior, shrinking it as needed. Inputs $f$ are real solutions of $`\Box_\eta f=0`$ from arbitrary smooth compactly supported Cauchy data, restricted to this region. On any finite-dimensional span of inputs the rule must work near zero. Suppose it assigns Lorentz metrics $g$ with $`g(0)=\eta`$ and

```math
g(\epsilon f)=\eta+\epsilon h[f]+o(\epsilon)
```

on compact subsets in $C^3$, with one real-linear first variation $h$ on the test waves. The remainder can depend on the direction. We impose no locality, covariance, analyticity or second derivative in input amplitude. The rule may use fixed background structures or data outside the cylinder.

**Theorem.** For fixed $`\alpha>0`$ no such rule satisfies

```math
\mathrm{Ric}[g(\epsilon f)]=\alpha\epsilon^2\,df\otimes df
```

for every test input and all sufficiently small amplitudes. This includes [one diagonal geodesic](echo.md#1-what-physics-enters) of the setting model, with $`\alpha=\kappa\sigma`$. The scalar must be the prescribed function $`\epsilon f`$ in the common coordinates. Even without separately imposing the scalar equation, contracted Bianchi gives $`(\Box_g f)\,df=0`$ for nonzero amplitude. The wave equation follows everywhere by continuity, since $f$ is locally constant in the interior of the zero-gradient set.

The claim concerns the **full spacetime equations**. It leaves open formulas which solve only the initial constraints and then evolve the fields together. It also leaves open restricted input classes, additional stress, singular dependence on the amplitude or changes to the gravitational law. It is different from the [positive mass test](tail.md), which can work with constraints alone.

## 2. A first-order metric response has zero linearized curvature

Indices in the linear calculation use $`\eta`$. Set

```math
\tau=\mathrm{tr}_\eta h,\qquad H=h-\tfrac14\tau\eta,\qquad
B_\nu=\partial^\mu h_{\mu\nu}-\tfrac12\partial_\nu\tau.
```

The first variations give $`\mathrm{Ric}'[h]=0`$ and

```math
0=-\Box'[h[f]]f=H[f]:\partial^2 f+B[f]\cdot df .
```

Here and below primes on field equations denote variation about flat space.

### Locality forced by the scalar equation

Polarize the last equality on two free inputs. At any point where the first and second derivatives of one vanish, vary the first derivative and trace-free Hessian of the other arbitrarily. Those data can be realized by linear and quadratic wave polynomials. Cut off their Cauchy data outside a sufficiently large ball to retain them on the desired patch by finite propagation. The Lorentzian pairings on covectors and on trace-free symmetric tensors are nondegenerate. Thus $H$ and $B$ at that point vanish on the kernel of the first and second derivative evaluation.

Both are therefore linear combinations of these derivatives at the same point. The coefficients can vary with position and have the regularity of $H,B$ by testing a fixed polynomial basis locally. Since

```math
d\tau=4(\mathrm{div} H-B),
```

the linearized Riemann tensor $W$ depends only on derivatives of the input through order four, even if the trace itself is nonlocal. Write $C$ for the map from the trace-free Hessian to $H$ with gradient zero. Polarization shows that $C$ is skew-adjoint for the trace-free tensor pairing.

### The fourth derivatives cancel

At a point use a real null covector $`k\ne0`$ and put $`P(k)=C(k\otimes k)`$. A covector in a tensor argument is raised with $`\eta`$. The highest-order part of $`d(\mathrm{div}H-B)=0`$ gives

```math
P(k)(k,\cdot)=c(k)k.
```

One can extract each such leading coefficient by using local waves $`\exp(iN k\cdot x)`$, first testing the real and imaginary parts separately. The fourth-order part comes from $H$ alone because $B$ has order at most two.

Let $`Q(k)=P(k)-c(k)\eta`$. Then $Q(k)$ kills $k$. For nearby null $l$, skew-adjointness gives $Q(k)(l,l)+Q(l)(k,k)=0$, equivalently

```math
[Q(k)+Q(l)](l-k,l-k)=0.
```

Approach $k$ on the null cone along any tangent direction in $`k^\perp`$. The coefficient $c$ is smooth locally by dividing one nonzero component. The limit after division by the squared curve parameter gives $Q(k)$ zero on $`k^\perp\times k^\perp`$ by polarization. Consequently $`Q(k)=k\otimes a+a\otimes k`$ for some $a$ with $`a\cdot k=0`$. This follows by extending a basis of the hyperplane by one vector, and then using $Q(k)k=0$. Its trace vanishes, so the trace-free condition on $P$ forces $c=0$.

The leading trace contribution from $`d\tau`$ is now zero. The remaining metric symbol is a symmetrized gradient, which contributes zero to linearized curvature by antisymmetrizing two derivatives. This removes degree four on null waves.

### Three derivatives are insufficient

On each local plane wave remove the exponential factor from $W$. The result is a polynomial in $iN$ of degree at most three, with coefficient of degree $d$ homogeneous of degree $d$ in $k$ on null covectors. At the highest remaining degree the algebraic and differential Bianchi identities and $`\mathrm{Ric}'=0`$ give a trace-free curvature tensor $`W_d`$ satisfying

```math
k\wedge W_d=0,\qquad k^\mu (W_d)_{\mu\nu\rho\sigma}=0
```

on the first index pair. Coefficient derivatives have lower degree. Use $k=(1,n)$ with $`|n|=1`$. The electric and magnetic matrices

```math
E_{ij}=(W_d)_{0i0j},\qquad M_{ij}=\tfrac12\varepsilon_i{}^{pq}(W_d)_{pq0j}
```

are real symmetric and trace-free by the curvature identities. The displayed equations give $`n^i E_{ij}=0`$ and $`M=n\times E`$ column by column. They also determine all other components by the wedge equation and pair symmetry. Thus $Z=E+iM$ is symmetric and $`n\times Z=-iZ`$.

Parametrize the unit sphere by a complex coordinate $z$ with $`d_0=1+z\bar z`$. Then

```math
n=(z+\bar z,-i(z-\bar z),1-z\bar z)/d_0,\qquad
m=(1-z^2,i(1+z^2),-2z).
```

Direct substitution gives $`n\times m=-im`$. That eigenspace is one-dimensional, so symmetry gives $`Z=w\,m m^\top`$. Evaluating twice on $`e_\pm=(1,\pm i,0)`$ gives

```math
Z(e_+,e_+)=z^4 Z(e_-,e_-).
```

After multiplication by $`d_0^d`$ both contractions are polynomials of degree at most $d$ separately in $`z,\bar z`$. For $`d<4`$ this identity forces both to be zero, since $`z,\bar z`$ are independent polynomial variables after complexifying the two real coordinates. As $`m^\top e_-=2`$, $Z=0$. Hence $`W_d=0`$.

Repeat down to degree zero. All compatible derivatives of a free solution are spanned order by order by null powers. Indeed a homogeneous polynomial vanishing on all null covectors is divisible by $k^2$, by division in $`k_0`$ and testing both roots $`\pm|\mathbf k|`$. Such trace terms annihilate free-wave derivatives. Therefore $W=0$ on every input. For context on constructing spin-two fields with **four** derivatives of a scalar see [Andersson, Bäckdahl and Joudioux, §6](https://arxiv.org/pdf/1303.4377#page=27). The degree exclusion above uses only the displayed identities.

## 3. Removing the first response

On a smaller convex cylinder, zero linearized curvature gives $`h=\mathcal L_X\eta`$. Indeed the linearized Christoffel symbols are closed in the first derivative index. Integrate once and then use lower-index symmetry to integrate again, obtaining $`\Gamma'{}^\rho_{\mu\nu}=\partial_\mu\partial_\nu X^\rho`$. The remaining constant metric variation is absorbed by an affine vector field. Thus $X$ is $C^4$. For each fixed small nonzero amplitude the pulled-back metric below is $C^3$, even though only the $C^2$ estimates need to be uniform.

For a single chosen $f$, pull the metric and scalar back together by the time $`-\epsilon`$ flow of this $X$. The metric is now $`\eta+p_\epsilon`$, $`p_\epsilon=o(\epsilon)`$ in $C^2$. The scalar is

```math
\epsilon f+\epsilon^2 l+\epsilon^3 j+o(\epsilon^3),\qquad
l=-Xf,\qquad j=X(Xf)/2
```

in $C^2$. Both corrections vanish on every open set on which $f=0$. Put $`K_\epsilon=p_\epsilon/\epsilon^2`$, which can be unbounded. Taylor expansion of the **equations** gives

```math
\mathrm{Ric}'[K_\epsilon]=\alpha\,df\otimes df+o(1),\qquad
\Box_\eta j+\Box'[K_\epsilon]f=o(1).
```

Indeed the quadratic metric remainder is $`O(\|p_\epsilon\|_{C^2}^2)=o(\epsilon^2)`$. In the scalar equation the coefficient at order two first gives $`\Box_\eta l=0`$. The cross term involving $l$ is then $`o(\epsilon^3)`$, and the quadratic metric remainder is multiplied by the leading scalar amplitude. All these error statements hold uniformly on compact subsets. No convergence of $`K_\epsilon`$ is needed.

## 4. A pulse with an impossible endpoint condition

Choose a radial free solution, in local Minkowski coordinates $U=t-r$, $V=t+r$,

```math
f=\frac{F(V)-F(U)}{r}
```

with $F$ a smooth positive bump on $(a,b)$, zero elsewhere, $`0\lt a\lt b`$. This is regular at $r=0$ and has compact Cauchy data. Take $`U_0=-2b`$ and follow the ray from the center $`V=U_0`$ past $V=b$, say to $3b/2$. Translation and small enough $b$ fit this experiment inside the cylinder. There are open zero neighborhoods before and after the pulse on this ray.

Average $`K_\epsilon`$ and $j$ by spatial rotations about the center. Both linear equations of section 3 persist with the same leading terms, since $f$ is radial and the errors remain uniformly small. In what follows use the averaged quantities. Denote the linear variation of the Hawking mass by $`\delta m`$, which is invariant under radial coordinate changes because the background mass vanishes.

For clarity, the following radial identities hold even away from solutions. In double null form $`g=-P\,dU\,dV+R^2d\omega^2`$, direct differentiation gives

```math
\begin{aligned}
R_{UV}&=\frac{P}{4R}\mathrm{Ric}_{\theta\theta}-\frac{Pm}{2R^2},\\
m_V&=\tfrac12 R_V\mathrm{Ric}_{\theta\theta}-\frac{R^2 R_U}{P}\mathrm{Ric}_{VV},\\
(R\phi)_{UV}&=R_{UV}\phi-\tfrac14 PR\,\Box_g\phi .
\end{aligned}
```

Here $`\mathrm{Ric}_{\theta\theta}=1+4(R_U R_V+R R_{UV})/P`$ and $`\mathrm{Ric}_{VV}=-2(R_{VV}-P_V R_V/P)/R`$. Linearizing the mass identity at $R=r=(V-U)/2$, $P=1$ gives, in any radial gauge,

```math
(\delta m)_V=\tfrac14\mathrm{Ric}'_{\theta\theta}+\tfrac12 r^2\mathrm{Ric}'_{VV}
=\tfrac{\alpha}{2}r^2 f_V^2+r^2 o(1).
```

The error in the angular component carries $r^2$ by Cartesian regularity. The formula is gauge invariant at first order since the background mass and Ricci tensor are both zero. For each fixed $`\epsilon`$, regularity gives $`\delta m=0`$ at the center. Integrating from there gives uniform convergence on the ray to

```math
m_2(V)=\frac{\alpha}{2}\int_{U_0}^V r(s)^2 f_V(U_0,s)^2ds,\qquad r(s)=(s-U_0)/2 .
```

On a rectangle around the pulse away from the center impose the linear double-null gauge $`(K_\epsilon)_{UU}=(K_\epsilon)_{VV}=0`$ by adding $`\mathcal L_Y\eta`$. This just integrates $`\partial_U Y^V=(K_\epsilon)_{UU}`$ and $`\partial_V Y^U=(K_\epsilon)_{VV}`$ for the pre-change components. Replace $j$ by $j+Yf$. Covariance of the linear equations makes both errors unchanged, even if $Y$ is large. The corrected $j$ still vanishes on the two open zero patches.

Denote the radius variation in this gauge by $`\delta R`$. Linearizing the other two identities gives

```math
\partial_U\partial_V(rj+\delta R f)
=\left(\frac{\mathrm{Ric}'_{\theta\theta}}{4r}-\frac{\delta m}{2r^2}\right)f
-\frac r4(\Box_\eta j+\Box'[K_\epsilon]f).
```

Integrate in $V$ from $a/2$ to $3b/2$ along $`U_0`$. The left side integrates to zero exactly because both endpoints are in open zero regions. The right side converges to

```math
-\int_a^b \frac{m_2(V)f(U_0,V)}{2r(V)^2}\,dV<0 .
```

The pulse rises from zero, so its derivative has accumulated positive mass while the pulse is still positive. This contradiction proves the claim.

The restriction comes from requiring the wave to remain *exactly the prescribed free function*. Allowing the wave to change in response to the geometry removes the zero endpoint condition. The [exterior curvature experiment](echo.md) computes a signal from precisely such a change.

## 5. Checks

Run `python3 -I -B metric/check_feedback.py`. The [script](check_feedback.py) tests the helicity equations on 81 rational directions modulo 1009. Full column rank in degrees zero through three independently certifies exclusion there, since a nonzero minor after reduction was nonzero before reduction. Degree four is a control. The script also samples the skew-symbol implication, checks the radial identities off shell and evaluates a nonzero cubic integral exactly for a piecewise polynomial pulse with finite differentiability. See the [recorded results](feedback_results.txt). The smooth theorem and the limiting argument rely on the proof above.
