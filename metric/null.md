# When one null foliation forces the warped geometry

For the same pair of indistinguishable [Clifford settings](torus.md), how far can we relax spacetime symmetry? Here **no Killing fields are assumed**. Suppose that there is a family of lightlike hypersurfaces whose null generators keep both setting coordinates fixed. At zero cosmological constant the familiar warped solution is then locally forced. A positive quartic coupling is essential to the argument. For negative cosmological constant another branch supports waves.

The assumption on light rays is substantive. The [twisting compact solution](nut.md) violates it at every point in its expanding region, even though all angular settings give matching gauge transports. The theorem concerns geometry **within** the Einstein–Hopf equations.

[Removing hypersurface orthogonality](geodesic.md) allows the twisting alternative. There is a [curvature test](criterion.md) for the resulting classification on open sets.

## 1. Precise statement

Use positive $`\kappa,\sigma,\gamma`$ and allow the term $`\Lambda g`$ in the [trace-reversed Einstein equation](silent.md#1-field-equations). The setting is $`\Phi_\theta`$ of [the torus example](torus.md#2-an-exact-expanding-solution) for independent coordinates $x,y$ and $Q=dx^2+dy^2$. Assume $g^{-1}$ on $dx,dy$ is $R^{-2}I$, $R>0$. This is exactly the scalar strain condition forced by two constant Clifford angles distinct modulo $`\pi/2`$ solving the setting equations together. Indeed in the rotated angular coordinates the two diagonal strains must coincide from the normal component of the setting equation. The quartic part is proportional to the identity by the [two-dimensional cofactor identity](torus.md#what-the-dynamical-equations-add). Two angles distinct modulo $`\pi/2`$ therefore force both trace-free components to vanish. The common strain is positive since the ambient index is one. It allows every rotation provided the tangential equations hold.

Suppose locally there is a function $u$ with nonzero null differential such that $`\nabla u`$ lies in $`\ker Q`$. Equivalently one null line in that kernel has a hypersurface-orthogonal representative. On a connected neighborhood there are two possibilities.

* $R$ is nonconstant. Then the metric is locally a warped product of a Lorentzian surface and $R^2Q$, with $R$ on the surface only. On a dense open set it takes the form
```math
g=-2dU\,dR+F(R)dU^2+R^2Q,\qquad
F(R)=\kappa\sigma+\frac{\mu}R-\frac{\kappa\gamma}{2R^2}+\frac{\Lambda R^2}3
```
for a single constant $`\mu`$. The statement of warping extends through critical points even when $R$ cannot serve as a coordinate.
* $R$ is constant. Then $`\Lambda=-\kappa\sigma/R^2-\kappa\gamma/(2R^4)<0`$. Section 5 gives all local metrics in this branch in the adapted coordinates, including nonintegrable positive strain planes.

For related families without the quartic term see [Giacomini and Ortaggio, sections 4.3–4.4](https://arxiv.org/pdf/1907.02563#page=10). Their Robinson–Trautman and Kundt solutions illustrate why the $`\gamma=0`$ limit should be treated separately.

## 2. The affine coordinate

Take $`\partial_v=-\nabla u`$, keeping $u,x,y$ fixed along its integral curves. These are geodesics with affine parameter since the gradient is null. The assumptions give
```math
g=-2du\,dv+Hdu^2+2W_i du\,dx^i+R^2Q,\qquad (x^1,x^2)=(x,y).
```
In particular $`g^{vi}=R^{-2}W_i`$, $g^{ui}=0$ and the volume density is $R^2$. Write $`C=\sigma+\gamma/R^2`$. The setting equation in the two tangential directions is
```math
\partial_v(CW_i)+\partial_i C=0 .
```
Indeed $Qg^{-1}Q=R^{-2}Q$ and the tangential flux reduces to $C$ times the raised coordinate differential. The transverse Laplacian of the setting itself points along the position vector, so the other projected components already vanish.

The Ricci tensor required by Einstein is
```math
\mathrm{Ric}
=(\Lambda-\kappa\gamma/(2R^4))(g-R^2 Q)
+(\Lambda R^2+\kappa\sigma+\kappa\gamma/(2R^2))Q .
```
The $vv,vi$ components vanish. Using $`\Gamma^\lambda_{\lambda a}=2R_a/R`$ in the Ricci formula gives
```math
0=-2R_{vv}/R,\qquad
0=-W_{i,vv}/2+W_i(R_{vv}/R+R_v^2/R^2)-\partial_i(R_v/R).
```

## 3. The expanding or contracting case

Where $`R_v\ne0`$, shift $v$ by a function of $u,x,y$ to write $R=A(u,x,y)v$. The second equation gives $`W_i=e_i v^2+f_i/v`$ with $v$-independent coefficients. The tangential equations are therefore
```math
2\sigma e_i v-(\sigma f_i+2\gamma A_i/A^3)v^{-2}
-3\gamma f_i A^{-2} v^{-4}=0,
\qquad A_i=\partial_i A .
```
They force $`e_i=f_i=A_i=0`$. Change coordinates to $dU=du/A(u)$ and $R=A(u)v$, absorbing any extra $dU^2$ coefficient into $F$. In the new chart $W=0$. The angular Ricci components give
```math
F+R F_R=\Lambda R^2+\kappa\sigma+\kappa\gamma/(2R^2).
```
This gives the claimed expression with a possible integration function $`\mu(U,x,y)`$. But $`\mathrm{Ric}_{Ui}=-F_{Ri}/2`$ forces $`\mu_i=0`$, then $`\mathrm{Ric}_{UU}+F\mathrm{Ric}_{UR}=-F_U/R`$ forces $`\mu_U=0`$. Conversely $`\mathrm{Ric}_{UR}=-F_{RR}/2-F_R/R`$ gives the remaining equation by differentiation of the angular one.

## 4. When $`R_v`$ vanishes on an open set

Now $R=R(u,x,y)$. Let $r=R^{-2}$, $z=C^{-1/2}$ and $h=R^2 Q$ on each transverse patch. The tangential equations give $`W_{i,v}=2\partial_i\log z`$. Writing $D$ for the connection of $h$ and $`K_h`$ for its Gaussian curvature, the angular equations reduce to
```math
\begin{aligned}
\mathrm{Ric}_{ij}
&=K_h h_{ij}-D_{(i}W_{j),v}-\tfrac12 W_{i,v}W_{j,v}\\
&=K_h h_{ij}-2(D^2z)_{ij}/z
=(\Lambda+\kappa\sigma r+\kappa\gamma r^2/2)h_{ij}.
\end{aligned}
```
Here parentheses mean the average over the two orders. The first equality follows directly by inserting the metric of section 2 with $`R_v=0`$. In particular no derivatives in $u$ remain.

We show that $z$ cannot vary transversely. Work at fixed $u$ with Euclidean derivatives in $x,y$. Put
```math
w=-(z^{-1}+\sigma z)/\gamma,\qquad
dw/dz=r=(z^{-2}-\sigma)/\gamma,\qquad h=e^{2\phi}Q,\quad \phi=-\tfrac12\log r .
```
Subscripts $w$ now denote ordinary derivatives as functions of $w$. The trace-free part of the Hessian equation is precisely that the Euclidean Hessian of $w$ is pure trace. Indeed $`z_{ww}=2\phi_w z_w`$ cancels the quadratic gradient terms in $D^2 z$. Thus $`\mathrm{Hess}_{\rm flat} w=A I`$ with $A$ constant on the transverse patch by equality of mixed third derivatives. Consequently $`|\nabla_{\rm flat}w|^2=P=2Aw+B`$ with constant $B$.

In the remaining scalar equation, $`K_h=-r(2A\phi_w+P\phi_{ww})`$ and $`D^2z=(A+P\phi_w)h`$. Hence
```math
-r(2A\phi_w+P\phi_{ww})-2(A+P\phi_w)/z
=\Lambda+\kappa\sigma r+\kappa\gamma r^2/2 .
```
If $z$ varies, this is an identity of rational functions on an interval. Compare at the formal limit $`z\to0`$. We have $`\phi_w=\gamma z/(1-\sigma z^2)^2`$, $`\phi_{ww}=O(z^2)`$, $P=O(z^{-1})$. Thus the left side is $O(z^{-1})$, whereas the right has a nonzero pole $`\kappa/(2\gamma z^4)`$. This is impossible. Therefore $R$ depends on $u$ alone, and the scalar equation says $`\Lambda+\kappa\sigma r+\kappa\gamma r^2/2=0`$. There is at most one positive root, so $R$ is constant and $`\Lambda<0`$.

### No gluing of the two branches

Write $`D_R=|\nabla R|_g^2`$ and $b=g-R^2 Q$. In both computations above,
```math
\nabla^2 R=
-\frac{\kappa\sigma+\Lambda R^2+\kappa\gamma/(2R^2)+D_R}{2R}\, b
+R D_R Q .
```
In section 3 the two coefficients are $`-F_R/2`$ and $-RF$, since $`D_R=-F`$. In the constant case both vanish. The identity holds everywhere by continuity from the dense union of those two open sets. At a point of the constant branch the values $`R=R_0,dR=0`$ solve this equation identically with constant $`R_0`$. Along any smooth curve the equation is a smooth first-order system for $R,dR$ with $g,Q$ fixed. Uniqueness propagates those constant values. Thus if $R$ is nonconstant, the charts of section 3 are dense.

In that situation $`\mu=R[-D_R-\kappa\sigma+\kappa\gamma/(2R^2)-\Lambda R^2/3]`$ has zero differential on a dense set, hence everywhere. For the warping assertion, take $`E_i=R^2g^{-1}dx^i`$. In the dense charts $`E_i=\partial_i`$ at fixed $U,R$, so $`[E_1,E_2]=0`$, $`E_iR=0`$ and $`\mathcal L_{E_i}g=0`$. These identities extend by continuity. Flowing the fields from a level surface of $(x,y)$ gives the claimed local warped product at every point, since $`dx^i(E_j)=\delta^i_j`$ and their span is orthogonal to that level surface.

## 5. Waves in the constant branch

Set $X=Rx$, $Y=Ry$ and $`K=\kappa(\sigma/R^2+\gamma/R^4)>0`$. In these coordinates the $uv$ equation gives $`H=-Kv^2+P v+H_0`$, with $`P,H_0`$ independent of $v$. Shift $v$ to remove $P$. The metric now reads
```math
g=-2du\,dv+(-Kv^2+H_0)du^2+2du(a\,dX+b\,dY)+dX^2+dY^2 .
```
Here $a,b$ are independent of $v$ by the tangential equations. Put $A=(a,b)$, $`c=b_X-a_Y`$ and use the Euclidean Laplacian. The two mixed equations and the $uu$ equation give exactly
```math
2K A=(-c_Y,c_X),\qquad
\Delta H_0=2K |A|^2+c^2 .
```
Indeed the mixed residuals are $`K A+(c_Y,-c_X)/2`$, forcing zero divergence. Before setting that divergence to zero, the temporal residual is
```math
K|A|^2+Kv\,\mathrm{div}A+\partial_u\mathrm{div}A
 +(c^2-\Delta H_0)/2 .
```
This class of nonexpanding waves is related to [gyratons on direct-product backgrounds](https://arxiv.org/abs/0905.2476). These equations here come from the scalar-strain setting with no imposed extra matter.

Taking the curl gives $`\Delta c=2Kc`$. A local example is $a=0$, $`b=f(u)\exp(\sqrt{2K}X)`$, $`H_0=b^2/2`$ plus any transverse harmonic function. The positive strain plane is spanned by $`\partial_X+a\partial_v,\partial_Y+b\partial_v`$, whose bracket is $`c\partial_v`$. Thus it can fail to integrate even though the null direction $`\partial_v`$ has orthogonal hypersurfaces. The constant branch has no such twist on a flat transverse torus with globally periodic coefficients in this gauge. Integrating $`c\Delta c=2Kc^2`$ forces $c=0$, hence $A=0$ and $`H_0`$ is constant on each torus.

All metric and gauge scalar polynomial contractions, even with covariant derivatives, agree at fixed $R$ with those of the solution $`A=0,H_0=0`$. Indeed the boost $`u\mapsto u_0+\lambda(u-u_0)`$, $`v\mapsto v/\lambda`$ fixes the point at $`u=u_0,v=0`$ and removes $`A,H_0`$ in the limit. To include a point $`v_0\ne0`$, use $`v\mapsto v_0+(v-v_0)/\lambda`$ instead. The limit has $`-K(v-v_0)^2du^2`$ in place of $-Kv^2du^2$, the same product by translation. This argument uses the metric coefficients and their derivatives at the point only, just as in [the null-wave scalar test](silent.md#4-why-scalar-contractions-miss-the-function). The Clifford setting and block connections are pulled back from $X,Y$ and unaffected by the boost.

Run `python3 -I -B metric/check_null.py` for [algebraic checks](check_null.py) and [recorded results](null_results.txt). The branch separation and the argument at critical points are analytical.
