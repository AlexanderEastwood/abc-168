# One family of null geodesics and the twisting alternative

The [untwisted calculation](null.md) assumes lightlike hypersurfaces whose null generators keep both setting coordinates fixed. What if these light rays need not be orthogonal to hypersurfaces? **They can twist. On every open patch with nonzero twist, the geometry is forced into the flat-base NUT family.** This conclusion uses a positive quartic coupling. No spacetime symmetries are assumed.

With $`\Lambda\ge0`$, the gravitational equations therefore produce local Killing fields even when only one of the two null directions in $`\ker Q`$ is geodesic. There is no smooth junction of open twisting and open untwisted regions in this case. We also give a coordinate argument across points where the twist degenerates.

The [curvature criterion](criterion.md) supplies an alternative to selecting a null direction in advance.

## 1. Affine coordinates

Keep the positive couplings, Clifford maps and scalar strain condition of [the null foliation theorem](null.md#1-precise-statement), writing $Q=dx^2+dy^2$ and $p=R^2>0$. Choose a smooth null line in $`\ker Q`$ whose integral curves are unparametrized geodesics. Locally normalize an affine tangent $k$, and use its affine parameter $v$ together with three coordinates $u,x,y$ constant along it. Since $`\mathcal L_k g(k,\cdot)=0`$, the coefficients of $`g(k,\cdot)`$ are independent of $v$. Its $du$ coefficient cannot vanish, as $`\ker Q`$ is Lorentzian. Rescale the affine parameter separately on each ray so that
```math
-g(k,\cdot)=\eta=du+A_i dx^i,\qquad
g=-2\eta\,dv+H\eta^2+2W_i\eta\,dx^i+pQ ,
\qquad (x^1,x^2)=(x,y).
```
Indeed the common kernel of $`\eta,dv`$ has metric $pI$ in the transverse coordinates, by the inverse strain condition. Define
```math
D_i=\partial_i-A_i\partial_u,\quad j_i=\partial_u A_i,\quad
2n=D_1A_2-D_2A_1,\quad J(a,b)=(b,-a).
```
Thus $`[\partial_u,D_i]=-j_i\partial_u`$, $`[D_1,D_2]=-2n\partial_u`$ and $`\eta\wedge d\eta=2n\,du\wedge dx\wedge dy`$. The functions $`A_i,n,j_i`$ are independent of $v$. We study a patch with $`n\ne0`$.

The Ricci equation in the $vv$ slot reads
```math
0=\frac{2n^2}{p^2}-\frac{p_{vv}}p+\frac{p_v^2}{2p^2}.
```
Differentiating after multiplication by $p^2$ gives $`p_{vvv}=0`$. Thus $p=a v^2+2b v+c$ with $ac-b^2=n^2$ and $a>0$. Use the new affine parameter $`\sqrt a(v+b/a)`$ and a new ray label $U$ with $`U_u=1/\sqrt a`$ at fixed $x,y$. In the new chart the null one-form is $`\eta/\sqrt a`$, and the twist coefficient is $`n/\sqrt a`$ by the wedge identity. Renaming the coordinates and coefficients we have
```math
p=v^2+n^2 .
```
So far $n$ can vary from ray to ray.

## 2. The two radial equations for the shift

Write a prime for $`\partial_v`$, and $`Dn=(D_1n,D_2n)`$. The volume density is $p$ and $`p\,g^{-1}dx^i=D_i+W_i\partial_v`$. As in the [flux reduction](null.md#2-the-affine-coordinate), put $`C=\sigma+\gamma/p`$. The tangential setting equations become
```math
(CW)'=Cj-DC .
```
Here $W,j$ denote the two-component columns. Integrating at fixed $u,x,y$ gives
```math
CW=\sigma jv+\frac\gamma n(j+Dn/n)\arctan(v/n)
+\frac{\gamma\,v}{np}Dn+B
```
with $B$ independent of $v$.

The Einstein equation in the $`(\partial_v,D_i)`$ slots gives the second equation
```math
\begin{aligned}
0={}&-\tfrac12 W''-\frac{2n}p JW'
+\frac{(v^2-n^2)W+2nv JW}{p^2}\\
&+\frac{-vj+nJj}{p}+
\frac{2nv\,Dn-(v^2-n^2)J Dn}{p^2}.
\end{aligned}
```
For reproducibility the curvature formulas here can be computed in the ordered frame $`(\partial_u,\partial_v,D_1,D_2)`$. Write $`[e_a,e_b]=c^d_{ab}e_d`$, using just the brackets in section 1. With $`\nabla_{e_a}e_b=\Gamma^d_{ab} e_d`$, use
```math
2g_{ld}\Gamma^d_{ab}=e_a g_{bl}+e_b g_{al}-e_l g_{ab}
+c^d_{ab}g_{dl}-c^d_{bl}g_{da}-c^d_{al}g_{db},
```
```math
\mathrm{Ric}_{bc}=e_a\Gamma^a_{cb}-e_c\Gamma^a_{ab}
+\Gamma^d_{cb}\Gamma^a_{ad}-\Gamma^d_{ab}\Gamma^a_{cd}
-c^d_{ac}\Gamma^a_{db}.
```
The independent [coordinate checks](check_geodesic.py) use jets of the original metric instead.

### Why the shift must vanish

All coefficients of the second equation are rational in $v$ on a fixed ray. The only possible nonrational term after substitution is proportional to $`\arctan(v/n)`$. Its vector coefficient equals the homogeneous operator in that equation applied to $A/C$ for the constant column $`A=\gamma(j+Dn/n)/n`$. If $`A\ne0`$ this coefficient is nonzero since its asymptote at infinity is $`A/(\sigma v^2)+O(v^{-3})`$. This would make $`\arctan(v/n)`$ rational on an interval, impossible since its derivative has simple complex poles with nonzero residues whereas derivatives of rational functions have zero residues. Thus $Dn=-nj$.

It remains to consider the rational expression
```math
W=\frac{(\sigma p-\gamma)jv+pB}{\sigma p+\gamma}.
```
The two simple roots of $`\sigma p+\gamma`$ lie away from $p=0$ because $`\sigma,\gamma>0`$. A pole of $W$ there would give a third-order pole in $W''$ which nothing else in the second equation can cancel. Hence the numerator must vanish at both roots. Subtract those two conditions to get $j=0$, and then $B=0$. Consequently $W=0$ and $Dn=0$. From the commutator on $n$ we get $`\partial_u n=0`$ too. These rational identities use no analyticity of the solution in the other coordinates.

## 3. The remaining geometry

Now $n$ is constant and $`A_i`$ depend only on $x,y$. A shift of $u$ by a transverse function gives $`\eta=du+2n x\,dy`$ locally. Still allowing $H$ to depend on all coordinates, the transverse and $`(\partial_u,D_i)`$ equations reduce to
```math
v(pH)'-pH=\Lambda p^2+\kappa\sigma p+\kappa\gamma/2,\qquad
-\tfrac12 D H'+(n/p)J D H=0 .
```
The first gives $H=F$ as in [the twisting solution](nut.md#1-the-metric-and-the-field), with $`\mu`$ initially a function of $u,x,y$. Smoothness fixes the same coefficient on both sides of any $v=0$ in the chart, by matching the first derivative of $pH$. The other equation gives
```math
[(v^2-n^2)I+2nv J]D\mu=0.
```
The determinant is $p^2$, hence $`D\mu=0`$ and by the same commutator $`\mu`$ is constant. Conversely these metrics solve all the equations by the direct [Ricci calculation](nut.md). That identity is algebraic and holds also for signed $v,n$ wherever $p>0$, including outside the expanding region used for the compact example. This identification extends the comparison with [Giacomini and Ortaggio, section 4.2](https://arxiv.org/pdf/1907.02563#page=9), whose flat-base sigma-model solution does not have the quartic term.

## 4. Transitions when $`\Lambda\ge0`$

Consider a connected neighborhood with the given geodesic null line. On the interior of the zero-twist set, Frobenius gives a null foliation and [the untwisted theorem](null.md) applies. For $`\Lambda\ge0`$ that theorem excludes the constant branch. On the dense union of the nonzero-twist set and the interior of its complement, we therefore have either the geometry of section 3 or the warped geometry.

Set
```math
E_i=p\,g^{-1}dx^i,\qquad Z=[E_1,E_2],\qquad
K_1=E_1+y Z,\qquad K_2=E_2-x Z .
```
All three $`Z,K_1,K_2`$ are Killing fields. Also $`[E_i,Z]=0`$ and $`E_i p=Zp=0`$. Indeed these are ordinary translations and $Z=0$ on the warped patches. In section 3, $`E_1=\partial_x`$, $`E_2=\partial_y-2nx\partial_u`$ and $`Z=-2n\partial_u`$, so the identities follow directly there. Continuity extends all the identities. In particular if $Z$ vanishes on any open set it vanishes everywhere by uniqueness of Killing fields along geodesics. No open twisting and open untwisted regions can coexist.

If $Z$ is nontrivial, section 3 applies on a dense open set. Here is an extension of the local form to every point with $`Z\ne0`$, without requiring the original line to have nonzero twist at that point. Use an oriented area form on $`\ker Q`$ extended by zero on its orthogonal plane, and let $`\alpha`$ be its contraction with $Z$. The identities
```math
dp=\lambda\alpha,\qquad
n_0^2=\frac p{1+\lambda^2},\qquad
d\lambda=\frac{\alpha}{2n_0^2},\qquad d(n_0^2)=0
```
hold wherever $`Z\ne0`$. Indeed the proportionality holds on the dense patches where $`\alpha=\pm2n\,dv`$ and $`\lambda=\pm v/n`$ with matching signs. It extends by continuity and defines a smooth $`\lambda`$ since $`\alpha\ne0`$. The other formulas then extend the same way.

Choose the positive $`n_0`$ and put $`v=-n_0\lambda`$, so $`dv=-\alpha/(2n_0)\ne0`$. Take $`\partial_u=-Z/(2n_0)`$, keeping $v,x,y$ fixed. Then $`E_i=\partial_i-A_i\partial_u`$ with $`A_i`$ independent of $u$, and their bracket gives $`\partial_x A_2-\partial_y A_1=2n_0`$. A shift of $u$ depending on $x,y,v$ puts $`A_1=0,A_2=2n_0 x`$. Therefore
```math
g=f\eta^2+2b\eta\,dv+c\,dv^2+pQ,\qquad \eta=du+2n_0 x\,dy ,
```
with coefficients depending only on $v$, by the three Killing fields. We have $b^2-fc=1$ by the normalization of $dv$ via the area form. A further shift of $u$ by a function of $v$ sets $c=0$ and $b=-1$. Explicitly replace the old $du$ by the new $du$ plus $`t\,dv`$, with $t=(-1-b)/f$ when $`f\ne0`$. At a zero of $f$ choose the orientation so that $b=-1$ there and use the smooth equivalent $t=c/(1-b)$. The argument of section 3 now applies. At zeros of the Killing field itself this coordinate construction is not asserted. For a nontrivial $Z$ these zeros have empty interior and the Killing identities still hold there.

Run `python3 -I -B metric/check_geodesic.py` for the [tests](check_geodesic.py) and [results](geodesic_results.txt).
