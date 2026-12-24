# An angle without assigned axes or a pulse calibration

In the [remote torus experiment](remote.md), a local observer can use **only the spacetime metric, Ricci tensor and its first covariant derivative**. No external frame, gauge reading, pulse shape, strength, scale, distance, clock calibration for the launch or values of the action constants enter the angle formula. The observer also recovers the two effective action constants $`\kappa\sigma`$ and $`\gamma/\sigma`$ in the local system of units.

Take the same positive-coupling Einstein–Hopf equations with zero cosmological constant, the same torus data and shear preparation, and a fixed observation after the pulse as in that experiment. The result uses its small-$`\delta`$ regime. For a given [compact period factor](torus.md#5-counting-the-unseen-alternatives) $`D_0`$ the measured scalar identifies the exact class up to relabelling for sufficiently small finite $`\delta`$. The required smallness depends on the preparation and period. This is an asymptotic guarantee. The reading by itself does not certify that threshold or identify a general spacetime as a member of this family.

## 1. Recovering a scale from gravity

Write $R$ for scalar curvature and $`\lambda_0\le\lambda_1\le\lambda_2\le\lambda_3`$ for the eigenvalues of the **mixed** Ricci tensor. These are intrinsic scalars. See [Coley, Hervik and Pelavas on curvature operators](https://arxiv.org/pdf/0901.0791#page=5) and [Krongos and Torre on matter reconstruction](https://arxiv.org/pdf/1503.06311#page=9) for context.

Use $r=a^{-2}$, $`H=\sqrt f/a>0`$, $b=e^{2A}(-dt^2+dZ^2)$ and the [remote notation](remote.md#3-the-travelling-response) for $`h,P,\chi,c,F,G,\tau,\zeta`$. In the pulse interior of the past light cone at $`(\tau_*,0)`$, $`\tau_*>2`$, one has
```math
G_\tau=\tfrac14\tau_*\int p(u)\,du
>\left|G_\zeta\right|=\tfrac14\left|\int u p(u)\,du\right|.
```
Thus $`d\chi`$ is timelike for sufficiently small $`\delta`$, every nonzero bounded pulse amplitude $`\epsilon_0`$ and every admissible compact angle. Indeed
```math
d_{t,Z}\chi=-c\epsilon_0\delta^2\cos 2\theta
 \left[(G_\tau,G_\zeta)+O(\delta)\right].
```
The relative error is uniform near a diagonal angle. Both derivatives vanish there exactly by [reflection symmetry](angle.md#2-why-the-remote-signal-turns-on). The smooth error after division by $`\epsilon_0\delta^2`$ is $`O(\delta)`$ also in its angular derivative, so one can factor off the simple zero of the cosine. Compact angles never meet those diagonals.

Let $`\ell^2=\gamma/\sigma`$, $`K=\gamma/(\kappa\sigma^2)`$ and $`\bar Q=\ell^2 Q`$. The eigenvalues $`m_i`$ of $`g^{-1}\bar Q`$ are one small negative value, zero and two positive values near $`u=\ell^2r`$. The angular plane is exactly the top spectral pair of mixed Ricci. Indeed the [Ricci law](inverse.md#1-exact-algebraic-inverse) gives
```math
K(\lambda_i-\lambda_j)=(m_i-m_j)(1+m_k+m_l)
```
for complementary $k,l$, with positive second factor here. In particular $`m_1=0`$. Also $`1+KR-2m_i>0`$ at the limiting data and hence nearby. It follows that the following scalar equation determines the actual $K$ locally,
```math
f(k)=\sum_{i=0}^3
\frac{1+kR-\sqrt{(1+kR)^2-4k(\lambda_i-\lambda_1)}}{2}
-kR=0.
```
Choose the positive root nearest $`-8\lambda_1/R^2`$. At the limit this estimate equals $K$ exactly, since $`R=2\kappa\sigma r`$ and $`\lambda_1=-\kappa\gamma r^2/2`$. With the observed eigenvalues held fixed at their limiting values, each upper term has derivative $u-u^2$ with respect to $`\log k`$ at $K$. This follows by differentiating $`m_i(1+kR-m_i)=k(\lambda_i-\lambda_1)`$. Each lower term is identically zero there. Thus $`K f'(K)=-2u^2\ne0`$. The implicit function theorem isolates this root in a fixed neighborhood, giving the stated choice for sufficiently small $`\delta`$.

The summands give $`m_i`$, hence $`\bar Q`$. To take its covariant derivative hold $K$ constant. Equivalently use the [positive square root inverse](inverse.md#rank-loss-and-the-low-energy-inverse) at this regular point. The positive branch is smooth here even at the isotropic limit. The trace equation for its scalar shift has positive derivative and all square-root arguments are strictly positive. No bound on the initial energy is needed near this branch.

## 2. Recovering a reference metric and the two effective constants

Let $`\Pi`$ be the spectral projector onto the top pair. Use $`h=g|_{\mathrm{im}\Pi}`$ and $`\bar P=\bar Q|_{\mathrm{im}\Pi}`$. Put $`T=\nabla R`$. This vector is in the base plane, since $R$ depends only on $t,Z$. It is timelike and $`T\chi\ne0`$ for sufficiently small $`\delta`$, since the trace law and the expansion of $h$ give
```math
R=\kappa\sigma(2r-4r\delta H\tau+O(\delta^2)),\qquad
T=4\kappa\sigma r H\,\partial_t+O(\delta).
```
The expansion for $R$ holds with one scaled derivative by smoothness of the reduced evolution.

On the angular plane put $`A_T=(\mathcal L_T\bar Q)|_{\mathrm{im}\Pi}`$, $`J=\bar P^{-1} A_T`$. Only first derivatives of Ricci enter. For angular $v,w$ the Lie derivative is
```math
A_T(v,w)=(\nabla_T\bar Q)(v,w)
 -\bar Q((\nabla_v\Pi)T,w)-\bar Q(v,(\nabla_w\Pi)T).
```
Indeed $`\Pi T=0`$ identically and $`\bar Q`$ has no mixed components. The spectral separation makes $`\Pi`$ a smooth function of mixed Ricci.

To evaluate these intrinsic objects use the translated coordinates temporarily. Put $`D=\mathrm{diag}(1,-1)`$, $`D_\theta=R_\theta^\top D R_\theta`$ and $`z=\cos 2\chi`$. There $`\bar P=\ell^2(I+zD_\theta)`$ and $`A_T=\ell^2(Tz)D_\theta`$ since $T$ commutes with the angular translations. Thus
```math
J^{-1}=\frac{D_\theta+zI}{Tz},\qquad
\det J=-4(T\chi)^2.
```
Two useful exact consequences are
```math
\boxed{\ell^2=\frac{-4\bar Q(T,T)}{\det J},\qquad
\kappa\sigma=\ell^2/K},\qquad
C=\bar P-\tfrac12\mathrm{tr}(J^{-1})A_T=\ell^2 I .
```
The tensor $C$ recovers the original round angular reference up to scale. The couplings follow up to the rescaling $`(\sigma,\gamma,\kappa)\mapsto(s\sigma,s\gamma,\kappa/s)`$ which leaves the classical equations unchanged. All these conclusions presume this particular matter model.

## 3. Reading the angle

For a two-dimensional endomorphism put $`\mathrm{tf}(M)=M-\tfrac12\mathrm{tr}(M)I`$. Form
```math
S=\mathrm{tf}(C^{-1}h),\qquad
L=\mathrm{tf}(J^{-1}),\qquad
\boxed{U=\frac{(\mathrm{tr}(SL))^2}
{\mathrm{tr}(S^2)\mathrm{tr}(L^2)}
=\cos^2(2\theta)+O(\delta^4).}
```
In the translated frame $`L=D_\theta/(Tz)`$ exactly. Both $S,L$ are self-adjoint in $C$. The exact $U$ measures the angle of the two trace-free matrices without assigning axes to the observer.

To bound the error, $`h_{xy}=0`$ for $`\theta=0`$ by reflection, so $`h_{xy}=O(|\epsilon_0|\delta^5)`$ in general by the [metric difference estimate](gap.md#1-using-a-directional-ricci-measurement). Meanwhile $`h_{xx}-h_{yy}=4a^2\epsilon_0\delta F+O(|\epsilon_0|\delta^2)`$ with $F>0$. The remainder has the amplitude factor by the isotropic zero-pulse solution and smooth parameter dependence. Hence $S$ is proportional to $`D+O(\delta^4)`$ and the trace formula follows from $`\tfrac12\mathrm{tr}(D D_\theta)=\cos2\theta`$. The constants are uniform in angle and bounded nonzero amplitude for a fixed pulse shape, observation and background.

By the [arithmetic separation](gap.md#3-arithmetic-precision-cost) different compact classes have $`\cos^2(2\theta)`$ separated by at least $`2/D_0`$. Once the combined error is less than $`1/D_0`$, the nearest admissible value identifies the exact class. Reflection leaves these scalars unchanged, as it should when comparing systems up to relabelling. The divisions by small signals make high precision essential. In particular $Tz$ is of order $`|\epsilon_0|\delta^2|\cos2\theta|`$ and the shear of order $`|\epsilon_0|\delta`$.

## 4. A finite inverse for continuous angles with known pulse shape and scale

If the shape, scale, time, background and constants are given but amplitude and angle are unknown, two scalar numbers suffice even on the continuous family away from the diagonal. Combine $U$ with
```math
V=\frac{(\lambda_3-\lambda_2)^2}{4R^2\delta^2 F^2}
=\epsilon_0^2+O(\delta).
```
Indeed $h^{-1}P$ has eigenvalue gap $`4r|\epsilon_0|\delta F+O(|\epsilon_0|\delta^2)`$, and the angular Ricci gap is that gap times $`\kappa(\sigma+\gamma|d\chi|_b^2)`$. The square removes any ordering issue.

Both outputs, as functions of the preparations, extend smoothly across the unused parameter values. For $U$ take $L$ proportional to $`D_\theta`$ and divide $S$ by $`\epsilon_0\delta`$ in the evaluation above. For $V$ the squared gap is a polynomial in angular trace and determinant. All estimates persist with any fixed finite number of parameter derivatives by the [scaled integral equation](remote.md#3-the-travelling-response). They are even in $`\epsilon_0`$ by a quarter turn of the two spatial axes combined with a target symmetry, locally on the cover. They are even in $`\theta`$ and periodic with period $`\pi/2`$ by reflection and target symmetry. Thus the errors are $`O(\delta)`$ also in first derivatives with respect to $`(\epsilon_0^2,\cos^2 2\theta)`$. For example, the angular derivative vanishes at both ends of $`[0,\pi/4]`$ and its derivative is $`O(\delta)`$, controlling division by $`\sin4\theta`$ there. The same argument works at zero amplitude. On the bounded parameter rectangle the map $(V,U)$ differs from the identity by a function of Lipschitz constant below one for small enough $`\delta`$. This proves exact joint injectivity at finite scale. The extensions through zero amplitude or an undefined angular reading are only for this estimate.

The [wavefront alternative](edge.md) needs a history instead of a snapshot. The [unknown shear counterexample](edge.md#4-a-reference-that-cannot-be-removed) limits both versions. The shear is aligned with the winding coordinates in the original preparation.

Run `python3 -I -B metric/check_scalar.py` for the [algebra checks](check_scalar.py) and [recorded results](scalar_results.txt). The uniform small-scale estimates use the analytic arguments above.
