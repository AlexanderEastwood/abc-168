# The returning ray focuses before the clock does

The [returning light ray](flash.md) and the clock share two events. Consider a narrow bundle of neighboring light rays and an infinitesimal cloud of nearby free falls, both starting at emission. **The light ray first focuses just before reception, and the clock first focuses just after reception.** Their offsets agree to leading order when measured in the fixed logarithmic coordinate $t$ of [the cutoff](cutoff.md#1-the-expansion).

There is also a comparison without that coordinate. Use an affine parameter $`\lambda`$ along the ray, normalized by $-g(K,V)=1$ at emission with $K$ the affine tangent and $V$ the clock four-velocity. Write $`\lambda_{\rm rec}-\lambda_{\rm foc}`$ for the ray's affine span from its first conjugate point to reception. Keep $T$ for the clock duration from emission to reception and $F$ for the received-to-emitted frequency ratio. In the late-launch limit,
```math
 \boxed{\displaystyle F\frac{\lambda_{\rm rec}-\lambda_{\rm foc}}{T}
                  \longrightarrow\frac32 .}
```
The numerator uses an affine parameter. The light ray carries no proper-time clock. Inferring this interval would require additional information about the ray. This statement concerns the specified geometry and a particular branch of light rays.

## 1. Local uniqueness of the return

Take the hypotheses of [the critical path argument](fold.md). For a sufficiently late launch, in some fixed narrow tube about the clock and for spans $L$ in a fixed small interval about $`L_*`$, the only null geodesic from emission back to the clock staying in that tube is the one at $`L=L_{\max}`$, up to reparametrization. The assertion concerns the moving coordinates of that proof, with the tube radius independent of how late the launch is.

Any such future ray has strictly increasing $t$. Indeed a zero time derivative forces a vertical null tangent. Vertical lines are null geodesics by the displayed metric in [the basic argument](diameter.md#2-why-shorter-segments-fit), so uniqueness would give constant $t$. The estimates in [the tube proof](cutoff.md#4-positive-peak-gives-a-globally-hyperbolic-region), now with unextended endpoints, give derivative norm $`O(\epsilon+\rho)`$ for a path in a tube of radius $`\rho`$. The ray is a stationary path of the terminal height functional. The [weighted Euler equations](fold.md#4-the-critical-null-path) give this also in reverse, since the affine scaling must satisfy the height equation and thus equals its integrating factor up to a constant.

Use [the reduced height](fold.md#1-the-reduced-arrival-height) $`\Psi(d)`$, initially allowing $L$ to vary independently near $`L_*`$. The same implicit function theorem applies uniformly there. A stationary ray hitting the clock must have $`\Psi=\Psi'=0`$ since the critical complementary path at fixed projection $d$ is unique. Taylor expansion gives
```math
 \Psi(d)=a_0+a_1 d+a_2 d^2/2-D_Ld^3+O(d^4),\qquad
 \begin{aligned}
 a_0&=-A_L\epsilon^2+O(\epsilon^4),&\quad a_1&=O(\epsilon^2),\\
 a_2&=B_L\sigma+O(\epsilon),& D_L&\longrightarrow D .
 \end{aligned}
```
The limit in the last entry is as $`\epsilon\to0,L\to L_*`$. Indeed the minimizing complement at zero has size $`O(\epsilon^2)`$. The mixed Hessian has size $`O(\sqrt\epsilon)`$, so eliminating the complement changes the second derivative by $`O(\epsilon)`$ using the bounded inverse of the complementary Hessian. At the limiting point this mixed derivative vanishes, so the pure cubic coefficient is unchanged. All Taylor bounds follow from the smooth lift and may also be differentiated in $d$ with the corresponding loss of one power.

The combination $`\Psi-d\Psi'/2`$ eliminates $`a_2`$, giving
```math
 0=-A_L\epsilon^2+D_L d^3/2+O(\epsilon^4+\epsilon^2|d|+|d|^4).
```
Shrink the length interval and tube so $`A_L,D_L`$ are bounded below by positive constants and the error is small compared with $`\epsilon^2+|d|^3`$. Thus $d>0$ and $d$ is comparable with $`\epsilon^{2/3}`$. The derivative equation gives $`\sigma=O(\epsilon^{2/3})`$, so $`L\to L_*`$. Consequently $`d/\epsilon^{2/3}\to(2A/D)^{1/3}=v_*`$ and $`\sigma/\epsilon^{2/3}\to3Dv_*/B=S`$. These are exactly the scaled parameters on which the [implicit function theorem](fold.md#1-the-reduced-arrival-height) gives uniqueness. This also explains why no other close branch at a different scale was missed.

## 2. The arrival Hessian detects the ray's own conjugate points

From now on fix this ray and put $`L=L_{\max}`$. For each prefix $[0,s]$ of the ray hold both transverse endpoints fixed at their actual values. Hold the initial height fixed and use the weighted terminal height $`b(s)H_z(s)`$. The ray is stationary on every prefix. Let $`Q_s`$ denote its Hessian on endpoint-zero transverse variations, without a factor of one half.

A nonzero vector in the kernel of $`Q_s`$ is equivalent to a nonzero Jacobi field of the null geodesic vanishing at both endpoints. Here kernel means that the bilinear form pairs the vector to zero with every variation. We include a direct justification.

Use $`H'=\mathcal L(t,z,z',H)`$ and $`p'/p=-\mathcal L_H`$ from [the ray calculation](flash.md#1-direction-of-the-ray-at-the-two-events). Stationarity has the differential form
```math
 \frac{d}{dt}\mathcal L_{z'}=\mathcal L_z+\mathcal L_H\mathcal L_{z'}.
```
This follows by integration by parts using $p$. Together with the lift it is a smooth ordinary differential system solved for $z'',H'$ since $`\mathcal L_{z'z'}`$ is the identity. The initial transverse velocity is free.

The Hessian kernel equation is precisely its linearization with transverse variation zero at both ends and initial height variation zero. Indeed in differentiating the weak Euler equation, the derivative of the multiplying factor times the Euler residual vanishes at the ray. The linearized equation is classical even for an initially $H^1$ variation. The linearized lift gives an $H^1$ height variation. The second derivative of the transverse variation is then an $L^2$ function by the linearized equation, and iteration gives smoothness. The final height variation vanishes automatically by stationarity.

Differentiating solutions in initial transverse velocity gives all solutions of this linearized system with fixed initial event. Each nonlinear solution is a reparametrized null geodesic by the weighted Euler equations. Restore affine parameters on a common unit interval by normalizing the affine duration of each segment to one. The varied final event has zero derivative, producing a Jacobi field vanishing at both ends. Nonzero transverse variation at fixed $t$ precludes an identically zero field.

Conversely, a Jacobi field vanishing at both ends is orthogonal to the affine tangent since that inner product is affine with zero endpoint values. Its initial covariant derivative is therefore tangent to the null cone of initial velocities and realized by a variation through null initial vectors. Reparametrize the nearby rays by $t$ up to the common final $t=s$, using a slight continuation if needed. The endpoint variation is still zero since the original variation there was zero. A vanishing transverse variation throughout would force the height variation to vanish too. The original field would then be purely tangential, hence zero since an affine tangential Jacobi field vanishing twice is zero.

This proves the equivalence, with no assumption of global hyperbolicity.

## 3. The first zero and the two gaps

For $s$ near $`L_*`$, transport variations to $[0,1]$ and split them using the first radial function
```math
 \varphi_s(t)=b(t)^{-1/2}\sin(\pi t/s)
```
and the same weighted orthogonal complement as in [the reduced problem](fold.md#1-the-reduced-arrival-height). Write $q(s)$ for the minimum of $`Q_s`$ on variations with first-mode coefficient one. The complementary Hessian is uniformly coercive by continuity from the limiting orbit. Completing the square by this minimization shows that $`Q_s`$ is positive definite for $q(s)>0$, has a one-dimensional kernel at $q(s)=0$, and has exactly one negative direction and zero kernel for $`q(s)<0`$. Here one negative direction means that the largest dimension of a negative definite subspace is one.

At the limiting orbit the Hessian is the [weighted quadratic form](cutoff.md#3-the-one-direction-with-small-quadratic-cost) with constant potential after conjugation, and the first function is orthogonal to the complement also for that form. Thus the limiting minimum equals
```math
 q_*(s)=\frac{s}{2}\left(\frac{\pi^2}{s^2}-\Omega^2\right),
 \qquad q_*'(L_*)=-\Omega^2 .
```
The convergence of $q$ holds with one derivative in $s$. In fact the [endpoint derivative estimates](flash.md#1-direction-of-the-ray-at-the-two-events) show convergence of the ray states and velocities to the limiting ones. Continue the ray a fixed short interval past its endpoint. The smooth ordinary differential system of section 2 gives convergence with all fixed orders of derivatives on a common compact interval. After rescaling, the lift, its Hessian and the bounded inverse on the complement then vary smoothly with these initial data and $s$.

At $s=L$ the minimum is exactly the second derivative of $`\Psi`$ at the critical projection. Indeed differentiating the complementary stationarity equation shows that the derivative of its minimizing path with respect to $d$ has first coefficient one and Hessian pairing zero with every complementary direction. The first derivative of the full functional vanishes, so there is no contribution from second derivatives of the path. By the [scaled cubic maximum](fold.md#1-the-reduced-arrival-height),
```math
 q(L)=-SB\epsilon^{2/3}+o(\epsilon^{2/3}).
```
Thus $q$ crosses zero once nearby, at $`s_{\rm ray}\lt L`$. No earlier prefix has a kernel. This holds just to the left by positivity. It holds for all shorter prefixes by extending a variation by zero to any longer positive prefix. The extended quadratic value is a strictly positive factor times the old value, since the first variation of height at the join vanishes and the derivative of the remaining height flow in the initial height is strictly positive by the scalar variational equation.

By the mean value theorem and [the clock focus formula](cutoff.md#7-the-first-focusing-event-always-comes-too-late),
```math
 L-s_{\rm ray}\ \sim\ \frac{SB}{\Omega^2}\epsilon^{2/3}
                  \ \sim\ L_{\rm foc}-L.
```
These are coordinate spans along different paths. The middle reception event is common to both. No equality of the physical positions of their respective conjugate points is implied.

## 4. An affine comparison

Put $`R=\exp(-C L_*)`$. With unit emitted frequency the [endpoint energy formula](flash.md#2-frequency-and-angles) gives
```math
 p(0)\sim\frac{2}{v_*^2\Omega^2}\epsilon^{-1/3},
 \qquad p(L)/p(0)\longrightarrow 1/R .
```
Since $`p=dt/d\lambda`$ and its logarithmic derivative is bounded, $p$ is uniformly asymptotic to $p(L)$ on the shrinking interval from the first focus through reception. Therefore
```math
 \lambda_{\rm rec}-\lambda_{\rm foc}
 \sim R\frac{SBv_*^2}{2}\epsilon=3RA\epsilon .
```
The equality uses $`SBv_*^2=6A`$. As $`F\to1/R`$ and $`T\sim2A\epsilon`$, the ratio at the start follows.

## 5. Numerical cross-check on the lowest pure wave

For an independent check of both limits, the [shooting calculation](check_rayfocus.py) integrates the nodal geodesic and Jacobi equations. Use $q=3$ and local initial data $`x=x_*`$, $W=0$, $`e=\epsilon`$, $`c=\sqrt{C^2-\epsilon^2/2}`$. This varies the local launch instead of following one normal clock from the torus. The data satisfy the same smallness bounds in the [critical path argument](fold.md#1-the-reduced-arrival-height), with both scaled offsets zero.

Take $`d=\epsilon^{2/3}`$ and write $`z=(x_{\rm ray}-x)/d`$, $p=z'$, $h=H/d^2$ in the moving height coordinates. These scaled differences reduce cancellation. The equations use the exact null lift for $h$ and the radial null equation $`x_{\rm ray}''=-q j_{\rm ray}-c_{\rm ray}(x_{\rm ray}'+j_{\rm ray}-1)`$ for $p$. This follows from the weighted Euler equation in section 2. For the unknown initial $v=p(0)$ and duration $L$, require $z(L)=h(L)=0$. The initial guess uses the leading critical amplitude and span.

For the Newton correction, $`J=\partial_v z`$ satisfies
```math
 J''+c_{\rm ray}J'+\left[q(q+c_{\rm ray})j_{\rm ray}
         +\tfrac12(x'_{\rm ray}+j_{\rm ray}-1)^2\right]J=0,\qquad
 J(0)=0,\quad J'(0)=1.
```
Indeed the endpoint variation of the uncentered null height $`2+2c_{\rm ray}`$ equals $`(x'_{\rm ray}+j_{\rm ray}-1)\delta x_{\rm ray}`$ by integration by parts, leaving only the velocity boundary term. This also gives $`\partial_v h=pJ`$ in centered variables. Use the nearby zero of $J$ and the nearby zero of the coupled clock determinant from [the focusing comparison](cutoff.md#7-the-first-focusing-event-always-comes-too-late) to compute the gaps. The [recorded results](rayfocus_results.txt) compare the frequency gain with the two dimensionless ratios, in that order.

The numerical part uses classical fourth-order Runge–Kutta integration with 600 and 1200 steps per interval. The differences between the two estimates are below $0.00002$ in the three reported quantities. This is a convergence check with no certified error bound. The proofs above identify the relevant first zeros and establish the limiting values.

## 6. Three returns with an oscillating clock

To test [the three-return formula](flash.md#4-three-consecutive-returns), begin with
```math
 x-x_*=0.04\sqrt\epsilon,\qquad
 W=-0.05\sqrt\epsilon,\qquad
 c=\sqrt{3/2-j(x)-(W^2+\epsilon^2)/2}.
```
These local offsets excite the leading oscillation. Shoot the next two rays from the clock states at reception, retaining the actual position, velocity and proper-time rate. Each gain comes directly from the endpoint momenta. No derivative of the return map or assumed expansion for the gain enters the integration.

Small differences matter twice here. The shooting equation uses the remainder $`\exp(s)-1-s`$ with $s=qdz$. For $`|s|<0.01`$ the code evaluates the remainder divided by $s^2$ by its Taylor polynomial through degree six to reduce subtraction error. The final formula also subtracts nearly equal reciprocal gains and divides by a shrinking squared angle. For the four reported initial rates the 600 and 1200 step results differ by less than $0.00002$. The 1200 step value at $`\epsilon=10^{-8}`$ is about $1.250013$. Agreement at these scales gives a numerical check on this example. Further decreases in the launch rate can amplify integration and roundoff errors.

Run **python3 -I -B metric/check_rayfocus.py** for the [algebraic checks](check_rayfocus.py) and [results](rayfocus_results.txt). The variational and conjugacy claims use the proofs above.
