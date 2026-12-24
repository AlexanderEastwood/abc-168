# At least one escaping orbit is unstable

Take any [nonzero global Pell wave without constant curl](degenerate.md). Even allowing infinitely many modes and arbitrary phases, at least one of the singular null orbits is isolated and unstable in the reduced null dynamics. This concerns the fixed point in $(x,Y)$, with origins along the same orbit identified. It does not require a perturbation of the wave. The instability can be proved even when linearization alone gives no growing direction.

We compare trajectories in logarithmic time $`\xi=\log u`$ with zero Killing momentum, in the full continuation of the fixed Einstein–Hopf metric. Section 3 realizes every odd departure order starting at three. Leaving a small neighborhood also does not decide whether an observer later encounters a singularity.

## 1. A factorization and a negative index

Use the notation of [the winding proof](degenerate.md#1-the-vector-to-be-wound). Set
```math
 z=(x,Y),\quad B=(1+Q_Y,-Q_x),\quad
 r=\sqrt{V/2},\qquad G=\nabla V/2+rB=H/2.
```
In the [reduced equations](stability.md#2-the-full-equations-near-the-orbit) set the squared speed normalization to zero for a null curve and impose zero Killing momentum. Thus the proper-time term $e^2$ is omitted in the constraint. Put $v=z'$ and take the positive root $`c=\sqrt{(V-|v|^2)/2}`$. Then
```math
 z'=v,\qquad
 v'=G(z)+(c-r)B-cv-QRv,\qquad R(a,b)=(-b,a).
```
Indeed the two acceleration components there give this expression by $`\Delta Q=Q`$. The position and velocity system is regular where $`V>|v|^2`$. To reconstruct a null curve choose a positive affine rate $e$ with $e'=-ce$, $`u=\exp\xi`$, $`X=x-\xi`$ and the second cover coordinate $2(c+1)/u$. The constraint with $v=z'$ gives $`2c'=|v|^2-B\cdot v`$ by differentiation, so the time equation is respected. This construction also follows by substituting a zero squared speed in the original normalization before imposing the Killing integral.

At a zero of $G$ write $A=DG$. Since $`\nabla r=-B/2`$ there,
```math
 A=\tfrac12 D^2V-\tfrac12 BB^\top+r DB,\qquad
 \mathrm{tr}A=(Q^2-1)/2,\qquad A_{12}-A_{21}=rQ.
```
Here $`\Delta V=|\nabla Q|^2+Q^2+2Q_Y`$ and $`\mathrm{div}B=0`$. Put $`w=\lambda(\lambda+r)`$. Direct expansion gives the characteristic polynomial of the four-dimensional system,
```math
 \boxed{\displaystyle
 \det(w I+\lambda Q R-A)=w^2+\frac{1+Q^2}{2}w+\det A.}
```

The winding region [constructed for all profiles](degenerate.md) has **strictly negative** total boundary winding for $G$. Indeed each circular dominance argument winds positively for the conjugate representation $F$ there, as does the sector argument with increasing angle on the outer edge. Throughout this region $`|Q|\le S/\sqrt8<1`$, so the trace above is strictly negative. Thus every zero has rank at least one.

We need an isolated negative index even if there are infinitely many zeros. The fields are analytic on this compact region. For instance absolute Fourier convergence at larger $x$ gives analytic convergence on a complex neighborhood since $`k_n\lt q_n`$. At each rank-one zero, solve one equation by the implicit function theorem. The remaining scalar analytic equation in one variable either vanishes identically locally or has an isolated zero. Thus the compact zero set consists of finitely many isolated points and finitely many smooth closed curves. Indeed every point has a neighborhood meeting only its own component, and these neighborhoods admit a finite subcover. Non-isolated components are compact one-dimensional manifolds without boundary.

Each such curve contributes zero total winding. Take a unit normal along it and two small displacements by opposite signed distances, which exist uniformly by local invertibility and compactness. The two values of $G$ are asymptotic to those signed distances times $A$ applied to the normal, which never vanishes since the kernel is the tangent. Thus their windings in the same parametrization agree, and the two boundary orientations are opposite.

It follows by excision that some isolated zero has negative index. In the nonsingular case $`\det A<0`$. In the rank-one case use a common linear change of basis for position and force, writing the components of $G$ as $`F_1(a,b),F_2(a,b)`$ centered at the zero, with $A$ diagonal in this basis and entries $`0,\beta`$ where $`\beta<0`$. The consistent changes in domain and range preserve the index. Solve $`F_2(a,g(a))=0`$, $g(0)=g'(0)=0$. Then
```math
 F_1(a,g(a))=\kappa a^k+O(a^{k+1}),\qquad k\ge3\text{ odd},\quad \kappa>0.
```
Indeed use $`(a,F_2)`$ as local coordinates, reversing orientation. On a small rectangle in these coordinates one may deform the first output to its value at $`F_2=0`$ without creating a boundary zero. Its first nonzero Taylor term exists by isolation. An even term gives zero index, while an odd term gives the sign of its coefficient before orientation reversal. This proves the claimed alternatives. In both cases the chosen index is $-1$.

## 2. Growth in the two cases

If $`\det A<0`$, the quadratic in $w$ has roots of opposite signs. Thus exactly one exponent $`\lambda`$ is positive, and the other three have strictly negative real parts. There are solutions departing from the fixed point and asymptotic to it in backward time. This follows for example by the [exponentially weighted integral argument](escape.md#4-why-massive-observers-can-fall-into-it) after reversing time and taking a nonzero vector on the one-dimensional decaying subspace.

If $`\det A=0`$, the four exponents comprise zero, $-r$, and the two roots of
```math
 \lambda^2+r\lambda+(1+Q^2)/2=0,
```
both with negative real part. We prove actual instability directly in this case.

Keep the diagonal position coordinates above, and use their derivatives $p=a',h=b'$ for velocity. Write $U=(b,p,h)$ so that
```math
 a'=p,\qquad U'=\Psi(a,U),\qquad
 M=\partial_U\Psi(0,0)=
 \begin{pmatrix}
 0&0&1\\
 0&-d_{11}&-d_{12}\\
 \beta&-d_{21}&-d_{22}
 \end{pmatrix},
```
where $d$ represents $rI+QR$ at the equilibrium in the chosen basis. Since $`\partial_a\Psi(0,0)=0`$, the eigenvalues of $M$ are precisely the three decaying exponents. Thus $`\det(-M)=-\beta d_{11}>0`$, so $`d_{11}>0`$.

Solve $`\Psi(a,U_0(a))=0`$ analytically. Then $`U_0=O(a^2)`$ and its third component is zero. Write $`p_0`$ for its second component. The last row gives $`b_0=g(a)+O(|p_0|)`$ since the $b$ derivative is nonzero. The second row now gives
```math
 p_0(a)=(\kappa/d_{11})a^k+O(a^{k+1}).
```
In fact changing $b$ by $`O(|p_0|)`$ changes $`F_1`$ by $`O(|a p_0|)`$ because $`\partial_bF_1(0,0)=0`$ and $`b_0,g=O(a^2)`$. The velocity term in that row is $`-d_{11}p_0+O(|a p_0|)`$.

Let $`w=U-U_0(a)`$, reusing the earlier polynomial variable. The equations become
```math
 a'=p_0(a)+w_2,\qquad w'=Mw+O((|a|+|w|)|w|+|a|^{k+1}),
```
using $`U_0'=O(a)`$ for the derivative in $a$. Choose a quadratic norm with strictly decaying linear flow for $M$. One such squared norm is $`\int_0^\infty|\exp(Mt)w|^2dt`$, whose derivative along $w'=Mw$ is $`-|w|^2`$. Therefore, for sufficiently large fixed $K$ and sufficiently small $`a_*>0`$, the region
```math
 0\lt a\le a_*,\qquad \|w\|\le K a^{k+1}
```
is forward invariant until exit at $`a_*`$. Indeed on the curved boundary the norm derivative is at most $`-\eta K a^{k+1}+C a^{k+1}<0`$ for fixed $`\eta,C>0`$ by first restricting to a small neighborhood and then choosing $K$. Meanwhile $a'$ is positive throughout, between two positive multiples of $a^k$ after shrinking $`a_*`$.

In particular data $`a=\epsilon>0`$, $`U=U_0(\epsilon)`$ start arbitrarily close and depart to $`a_*`$ in logarithmic time of order $`\epsilon^{1-k}`$ by integration. This is Lyapunov instability in the reduced null system even in the degenerate case. The argument does not infer instability of an arbitrary timelike launch.

Run **python3 -I -B metric/check_saddle.py** for [rational checks](check_saddle.py) and [output](saddle_results.txt).

## 3. Every odd departure order occurs

Use a signed nodal profile
```math
 Q=-\sum_{i=1}^{k+2} b_i e^{q_i x}\sin(k_iY)/k_i,\qquad
 J(x)=\sum_{i=1}^{k+2} b_i e^{q_i x}
```
for any odd $`k\ge3`$. The $`k_i`$ are the angular frequencies. On $Y=0$, reflection makes the second force zero and the first force is
```math
 F_1(x,0)=-J'(x)+\sqrt{1.5-J(x)}(1-J(x)).
```
Choose $J(0)=1/2$ and impose $`F_1(x,0)=x^k+O(x^{k+1})`$. At order $`n=0,\ldots,k`$ the coefficient of $J^{(n+1)}(0)$ is $-1/n!$, and all other terms depend only on earlier derivatives. Hence these conditions uniquely prescribe rational moments $J^{(m)}(0)$ through $m=k+1$. Solve $`\sum b_i q_i^m=J^{(m)}(0)`$ using the invertible Vandermonde matrix on the first $k+2$ weights.

This orbit has $r=1,Q=0$ and zero off-diagonal entries of $A$ by reflection. Its first diagonal entry vanishes and its second equals $-1/2$ by the trace. The implicit transverse graph is exactly $Y=0$. Thus the index is $-1$ and section 2 applies with order $k$ and $`\kappa=1`$. The local dynamics argument at this orbit does not require a bound on $S$. For the cubic case the moments are $1/2,1/2,-5/8,1,-8$ and even $`S(0)<0.675`$ by the exact check below. The construction specifies one orbit and does not preclude other nondegenerate ones in the same wave.
