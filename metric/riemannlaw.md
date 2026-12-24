# When the law may see the entire curvature tensor

**Giving the competing law all twenty curvature components still leaves a uniqueness result.** Let the metric equation contain no fourth derivatives of the metric on arbitrary histories. Allow third derivatives, orientation dependence, nonlinear curvature dependence and coupling to arbitrary first derivatives of the detector. In this class, keeping every original local Einstein–detector solution forces the same local field equations, provided the action has any local dynamics at all.

There are two strong inputs. We **assume** the original solutions as tests, and we restrict both the variables and the derivative orders available to the new law. This does not derive gravity from the matrices. Removing the fourth-derivative restriction already admits [extra solutions](dynamics_test.md#5-exact-counterexamples-with-active-gauge-fields).

[Section 8](#8-requiring-only-a-test-on-small-disturbances) asks what survives if the derivative test applies only to small disturbances. Testing the derivative order of an equation is stronger here than testing its solutions. [A separate example](riccimodes.md) makes this distinction explicit.

## 1. Scope and result

Keep the four-dimensional [model and hypotheses](dynamics_test.md#1-precise-classification). The settings form a map $q$, $X=dq$ and the original scalar Lagrangian is $`L_0`$. Now the replacement is any smooth oriented natural scalar
```math
 P(\mathcal R,g,q,X)
```
defined for all algebraic Riemann tensors $`\mathcal R`$ and the indicated values of the Lorentzian metric, setting and first derivative. No background spacetime structures are allowed. The curvature is that of the Levi-Civita connection. Require the coefficient of the fourth metric derivatives in the metric Euler equation to vanish identically, **before using any equations**.

**Theorem.** Every original local analytic solution is stationary for the new action under compactly supported variations if and only if
```math
 \boxed{P\,dV_g=cL_0\,dV_g+c_E\,\mathsf{Eu}+c_P\,\mathsf{Po}+q^*\omega .}
```
Here $`c,c_E,c_P`$ are constants, $`\omega`$ is a closed target four-form, and $`\mathsf{Eu},\mathsf{Po}`$ are the Euler and first Pontryagin curvature forms, up to fixed nonzero conventional factors. For $c=0$ there is no local equation. For $`c\ne0`$ there is no difference of local equations. Global action values can differ.

The purely metric background is classical. In four dimensions there is a special **cubic** which gives third-order metric equations. See [Crisostomi, Noui, Charmousis and Langlois, section II](https://arxiv.org/pdf/1710.04531#page=5) and [Navarro and Navarro, sections 5.2–5.3](https://arxiv.org/pdf/2612.24992#page=16) on Lovelock's cubic and its tensor. With dynamical settings the metric variation need not be divergence-free by itself. Also the curvature coefficients can depend on the gradients of the settings. We give a direct argument treating these issues. It uses the [Ricci result](riccilaw.md) to finish the classification.

## 2. What the fourth-derivative test alone permits

Freeze $g,q,X$ at an event. Regard $`\mathcal R`$ as a symmetric matrix on antisymmetric index pairs. For two-forms $`\alpha,\beta`$ define
```math
 \Omega(\alpha,\beta)=(\alpha\wedge\beta)/dV_g .
```
Denote its matrix by $J$. We will also use the ordinary metric pairing $D$ on two-forms. In the ordered covector pairs $(01,02,03,23,31,12)$ in an oriented orthonormal frame,
```math
 J=\begin{pmatrix}0&I\\I&0\end{pmatrix},\qquad
 D=\begin{pmatrix}-I&0\\0&I\end{pmatrix}.
```
The algebraic curvature space is the hyperplane $`\mathrm{tr}(J\mathcal R)=0`$. It is spanned by $`S_\alpha=\alpha\alpha^\top`$ for simple $`\alpha=u\wedge v`$. Indeed a quadratic form on two-forms vanishing on all simple ones has zero entries on diagonal and overlapping index pairs by testing coordinate wedges and sums with a common factor. Testing wedges of sums of coordinate covectors then makes the three remaining cross coefficients equal in this basis, giving just a multiple of $J$.

For a covector $k$ and a symmetric metric variation $h$, write $`\mathcal S(k,h)`$ for the principal symbol of the variation of curvature, replacing differentiations by multiplication by $k$. By the coordinate formula for the Riemann tensor,
```math
 \mathcal S(k,uu^\top)=-S_{k\wedge u}/2 .
```
A sign change in curvature convention has no effect on the tests. The fourth-derivative symbol of the metric equation is the Hessian of $P$ in $`\mathcal R`$ applied to two copies of this symbol. Thus
```math
 P_{\mathcal R\mathcal R}[S_\alpha,S_\beta]=0
 \quad\text{when }\alpha,\beta\text{ are simple and }\Omega(\alpha,\beta)=0 .
```
Indeed the two covector planes then have a common line. This tests all algebraic curvature values since at an event with first metric derivatives zero the map from second derivatives onto curvature is surjective by the spanning argument. Conversely the displayed condition kills the fourth symbol by polarization, which suffices because the fourth partial derivatives are symmetric.

Differentiate the condition in curvature as often as needed. For $`r\ge2`$ evaluate the $r$-th curvature derivative on $`S_{\alpha_1},\ldots,S_{\alpha_r}`$, with $`\alpha_i=u_i\wedge v_i`$. As a polynomial in the $2r$ covectors this has degree two in each covector. It is divisible by **every** determinant $`\Omega(\alpha_i,\alpha_j)`$ for $`i\lt j`$. For clarity, each determinant of four independent columns of variables is irreducible. A factorization would separate the columns into two nonempty groups by multihomogeneity of degree one in each. Specializing two columns from different groups to be equal would make the product zero while neither factor vanishes identically. Vanishing of a polynomial on dependent columns implies divisibility by solving the determinant equation for one matrix entry on a nonzero cofactor chart, then clearing denominators and using irreducibility. The different determinants are relatively prime as polynomials. Their product has degree $r-1$ in each covector.

For $r=4$ this forces zero. For $r=3$ there is only a scalar left after division. For $r=2$ the remaining polynomial is linear in each of the four covectors and alternating within each pair, giving a symmetric bilinear form on two-forms. Taking Taylor coefficients at zero curvature proves
```math
 P=U+B(\mathcal R)+\mathrm{tr}(J\mathcal R A\mathcal R)
                 +f\,\mathrm{tr}((J\mathcal R)^3).
```
Here $B$ is linear on algebraic curvatures, $A$ a symmetric bilinear form on two-forms, and $U,B,A,f$ can depend smoothly and naturally on $g,q,X$. To check the formula, polarize each trace on the simple squares. The quadratic polarization is $`\Omega(\alpha,\beta) A(\alpha,\beta)`$, while the cubic gives the product of three pairings. These coefficients are unique by spanning and polynomial division, so extraction is a linear operation on the Taylor coefficients in an oriented orthonormal frame.

## 3. Which derivatives can be tested on actual solutions?

We need three freedoms at an event.

1. Given arbitrary $g,q,X$, any Weyl curvature can be chosen. Ricci is fixed by the original Einstein equations.
2. With metric derivatives through order three fixed, the third setting derivatives may vary subject only to the differentiated setting equations, keeping lower setting derivatives fixed.
3. With lower metric derivatives and the settings through order two fixed, one can add to the third metric derivatives transverse traceless wave data
```math
 \delta g_{ij,abc}=h_{ij} k_a k_b k_c
```
where $k$ is null and $h$ purely spatial, transverse to $k$ and trace-free. One may use sums with independent multipliers.

Here are details extending the [analytic constraint construction](dynamics_test.md#2-why-the-required-initial-data-exist). Take Gaussian time with spatial metric $`h_{ij}^{\rm sp}`$ and expansion tensor $`K_{ij}=\partial_t h_{ij}^{\rm sp}/2`$. At the chosen point take orthonormal coordinates, all first metric derivatives zero. Allow nonflat initial spatial geometry. The Hamiltonian constraint now has the additional term $`R_{\rm sp}`$ on the left, and spatial derivatives in the momentum equations are covariant. Solve the Hamiltonian constraint for $`\partial_1^2 h_{22}^{\rm sp}`$, whose coefficient there is $-1$ by the scalar curvature symbol. Solve the momentum equations for the first derivatives in direction 1 of $`(K_{22},K_{12},K_{13})`$ as before, with diagonal coefficients $(-1,1,1)$. Introduce all first spatial derivatives of $`h_{22}^{\rm sp}`$ as variables. The direction-1 equations for its two transverse derivatives are obtained by commuting derivatives. This is a first-order analytic Cauchy–Kowalevski system with the remaining functions free. Initial values of the transverse derivatives are taken compatible on $x^1=0$ and compatibility propagates by construction. Thus finite Taylor data satisfying the constraints and their needed derivatives can be realized by choosing polynomial free data and Cauchy data with those coefficients. The solved derivatives then agree by recursion. Evolution and constraint propagation are as in the linked construction.

For the first freedom choose the spatial metric second derivatives to prescribe the spatial curvature, using the same simple-square spanning argument in three dimensions. The mixed components $`C_{ijk}=\mathcal R_{0ijk}`$ can be prescribed by
```math
 K_{ij,k}=(C_{ijk}+C_{jik})/3,
 \qquad K_{ij,k}-K_{ik,j}=C_{ijk}
```
by the algebraic Bianchi identity. The constraints hold because these are the corresponding components of the desired Einstein equations. The spatial evolution fixes the remaining curvature components by Ricci. The next spatial derivatives of the metric and of $K$ can be completed by the constraint construction. This works with any allowed setting derivatives through order two.

The second freedom follows because the first differentiated constraints and differentiated metric evolution use setting derivatives only through order two. The differentiated setting equations solve first for $`q_{tti}`$ and then for $`q_{ttt}`$ by the invertible time matrix. For the third freedom, the proposed variation has zero differentiated Ricci tensor by the null, transverse and trace conditions. It therefore satisfies the homogeneous differentiated constraints and metric evolution, with the Gaussian gauge preserved. Prescribe its free spatial coefficients as above. The differentiated setting equations are unaffected since they use only metric derivatives through order two.

## 4. Why the cubic cannot remain

Only the cubic contributes a term quadratic in the third metric derivatives. Indeed varying the second metric derivatives in curvature and integrating twice differentiates $`P_{\mathcal R}`$ twice. Terms with fourth metric derivatives cancel by hypothesis. At a point with first metric derivatives zero, all other occurrences of third metric derivatives are at most linear. Thus, for two independent wave variations $(k,h)$ and $`(l,\tilde h)`$ in section 3, pairing the mixed coefficient with a metric test tensor $b$ gives
```math
 P_{\mathcal R\mathcal R\mathcal R}\big[
 \mathcal S(k,h),\mathcal S(l,\tilde h),
 \mathcal S(k+l,b)-\mathcal S(k,b)-\mathcal S(l,b)\big].
```
The final slot comes from the two possible orders of differentiation on the separate curvature factors. The last two subtractions give zero separately by section 2.

Take $k=e^0+e^3$, $l=e^0-e^3$ in the orthonormal coframe. Put $h=(e^1)^2-(e^2)^2$, $`\tilde h=(e^1+e^2)^2-(e^1)^2-(e^2)^2`$ and $b=(e^1)^2$ using squares for symmetric products. The product of the three wedge pairings is nonzero after expansion. Only $`k\wedge e^2`$ contributes from the first slot, and in the second slot the term $`l\wedge(e^1+e^2)`$ contributes while the two separate squares give zero. Since both multipliers are freely variable on original solutions, $f=0$ at all $g,q,X$.

## 5. Controlling the quadratic coefficient

The [third-derivative argument for settings](riccilaw.md#2-what-third-derivatives-can-tell-us) applies at each original curvature value. In detail, the third setting derivative symbol $`\mathcal L(k)`$ of the new metric equation, paired with a metric test $`uu^\top`$ and applied to a target vector $a$, is proportional to
```math
 P_{\mathcal R X}[S_{k\wedge u},a\otimes k].
```
This is again obtained by integrating twice onto $`P_{\mathcal R}`$. It is transverse in the two metric indices because $`\mathcal S(k,kv^\top+vk^\top)=0`$ for any $v$. By the second freedom of section 3 it annihilates the kernel of the differentiated original setting equation on symmetric third tensors. Hence it factors as $`N(k)\mathcal M(k)`$, with $`\mathcal M(k)`$ the original quadratic setting symbol and $N$ linear, by linear factorization through the image of that equation. Since $`\mathcal M`$ is invertible on timelike covectors, $N$ is itself transverse there and therefore everywhere by polynomial identity. Its coefficient tensor is symmetric in the two metric indices and antisymmetric in the first metric index and the covector slot. Cycling these symmetries gives zero. Thus the displayed expression vanishes.

For $`\alpha=k\wedge u`$ let $A'$ denote the $X$ derivative of $A$ along $`a\otimes k`$. Varying just the Weyl part $W$ of the event curvature gives
```math
 A'(\alpha,WJ\alpha)=0 .
```
In the pair basis of section 2 every Weyl matrix has the form
```math
 W=\begin{pmatrix}E&F\\F&-E\end{pmatrix}
```
with $E,F$ arbitrary symmetric trace-free three-by-three matrices. Indeed these ten parameters give zero Ricci and obey the algebraic Bianchi identity by contraction, exhausting the kernel since the Ricci map is onto. For any nonzero $`\alpha`$, $`WJ\alpha`$ runs over all six components. Identifying real block vectors with complex triples, this amounts to applying an arbitrary complex symmetric trace-free matrix to one nonzero complex vector $z$. A covector $y$ annihilating the image would have $`zy^\top+yz^\top`$ proportional to the identity, impossible by rank unless it vanishes, whence $y=0$.

So $`A'(\alpha,\beta)=0`$ for all $`\beta`$. For fixed $a$ the five-linear function
```math
 (k,u,v,w,z)\longmapsto
 \partial_{a\otimes k} A(u\wedge v,w\wedge z)
```
is alternating in the first three arguments by polarization, and likewise in the first, fourth and fifth by pair symmetry. This makes it totally alternating, hence zero in four dimensions. Therefore $A$ is independent of $X$. We are left with
```math
 \partial_{a\otimes k} B(S_{k\wedge u})=0
```
for all arguments.

By naturality $A$ is now a combination of $J$ and $D$ with coefficients depending only on $q$. Spatial rotations first make each of its four blocks scalar. Boosts force the two diagonal blocks to be negatives of each other, as is seen by boosting a coordinate two-form. The corresponding densities are the Euler and Pontryagin forms up to normalization. Their coefficients must be constant. Indeed choose constant settings and prescribe arbitrary Weyl parts at the event by section 3. The setting equation tests just the setting derivatives of the coefficients, since $X$ vanishes identically and the terms linear in $X$ are forbidden by the oriented frame change $-I$. Only the two quadratic terms can contribute degree two in $W$. The polynomials
```math
 \mathrm{tr}(JWJW)=2\mathrm{tr}(F^2-E^2),\qquad
 \mathrm{tr}(JWDW)=-4\mathrm{tr}(EF)
```
are independent. This kills both derivatives, and the target is connected. These constant-coefficient terms have zero local variation. Indeed in an oriented orthonormal frame each is an invariant bilinear pairing of two curvature two-forms with wedge product. The variation of curvature is the covariant exterior derivative of the connection variation, so invariance and the Bianchi identity make the variation an exterior derivative. This also proves the sufficiency claimed in section 1.

## 6. The term linear in curvature

Fix a simple square $`S_\alpha`$, $`\alpha=u\wedge v`$. Section 5 implies $`B(S_\alpha)`$ is unchanged when the setting gradients are translated by any target vector times any covector in the plane of $`\alpha`$. It depends only on the components of $X$ modulo that plane.

**Polynomial degree in the gradients.** Along every rank-one change $`a\otimes k`$ of $X$, the third derivative of $`B(S_\alpha)`$ is zero. To see this, replace $`\alpha`$ by $`(k+t u)\wedge v`$ first. The third derivative in direction $`a\otimes k`$ is a polynomial of degree at most two in $t$ since $B$ is linear in curvature. But by the translation invariance just proved this derivative equals $(-t)^3$ times the derivative of the same order in direction $`a\otimes u`$. That is possible only for the zero polynomial. The coefficient of $t^2$ gives the claim for $`u\wedge v`$.

Evaluate on $`\alpha=e^2\wedge e^3`$. The remaining columns of $X$ are in the $01$ plane. In the null coframe $e^0+e^1,e^0-e^1$, denote their target coefficients by $p,r$. We have a polynomial of degree at most two separately in $p$ and $r$, by the previous paragraph and Taylor expansion in each variable. Boosts scale these columns reciprocally. Thus only bidegrees $(0,0),(1,1),(2,2)$ occur. Interchanging the columns preserves the value by reflecting axes 1 and 2 simultaneously.

The constant and quadratic parts on this test are represented by
```math
 \lambda(q)R+b_{ab}(q)G^{ij} X_i^a X_j^b ,
```
where $R$ is the Ricci scalar and $G$ the Einstein tensor. Indeed $R=2$ on this square and $G$ is minus the metric on the transverse $01$ plane and zero on the other two axes. Its contraction provides precisely the symmetric bilinear expression in $p,r$. The representation extends to every spacelike simple square by oriented Lorentz transformations and scaling. At fixed $X$ it then holds for all simple squares by the polynomial identity in $u,v$ for each Taylor coefficient. The same argument shows $B$ has no other orders in $X$ beyond the quartic part.

Write $F(p,r)$ for that quartic part on the initial test. It is symmetric under interchange and $F(p,p)=0$ since a rank-one change has degree at most two. Thus also $`\partial_2 F(p,p)=0`$, by differentiation and symmetry. The bidegree shows $F(p,r+tp)=F(p,r)$, and likewise for the other shear. Independent scalings and the interchange then show that changing the pair by any two-by-two matrix multiplies the value by the **square of its determinant**.

Consequently, on settings with gradients in any fixed target two-plane spanned by vectors $a,b$, writing $`X=a\otimes x+b\otimes y`$, the quartic part is exactly of the form
```math
 d(q,a,b)\,\mathcal R_{ijkl} Z^{ij} Z^{kl},\qquad
 Z^{ij}=\epsilon^{ijmn}x_m y_n .
```
Here $`\epsilon`$ is the contravariant volume tensor. Indeed at the test square the right side is a constant times the squared determinant of the two transverse columns in this target basis. As above the comparison extends to all spacelike squares and then all curvature values. Any numerical factor is included in $d$. Vanishing on all these restricted gradients suffices to kill the entire quartic part since the test square sees only two columns of any gradient.

## 7. A setting Hessian experiment

Use target normal coordinates at the event. Set $`X=\delta b\otimes e^0`$ and choose a setting Hessian $`t a\otimes H`$ with
```math
 H=\mathrm{diag}(0,1,-1,0)
```
and arbitrary real $`t,\delta`$. This is compatible with the original setting equation. At a purely temporal gradient the spatial symbol is rotationally invariant, so the trace-free spatial part drops out. The lower-order source in normal coordinates vanishes, since the target metric has zero first derivatives and the pullback gauge curvature vanishes at this rank-one gradient. More explicitly the gauge term is quadratic in the pulled-back curvature, and in its differentiated flux the part from differentiating the target curvature coefficients against a pair of collinear gradients vanishes by antisymmetry. Thus there is no required time acceleration. The original event curvature can be held fixed as $t$ varies, by section 3.

Consider the coefficient of $t^2$ in the new metric equation. After removing the two topological terms, only the twice differentiated $B$ can contribute. Third derivatives of $q$ already cancel identically by section 5. The two Hessians must come from differentiating the $X$ arguments twice. The $`\lambda`$ part contributes none, and the $`b_{ab}`$ part contributes a term independent of $`\delta`$. The quartic part gives a term proportional to $`\delta^2`$. Thus the last coefficient must vanish separately.

Here is its value up to a fixed nonzero factor. Only derivatives in the chosen target plane enter this calculation. Integrating by parts twice in the variation of $`\mathcal R_{ijkl} Z^{ij} Z^{kl}`$ gives the second-derivative term proportional to
```math
 \partial_j\partial_k(Z^{ij}Z^{kl})
```
symmetrized on $i,l$, as is seen from the four terms of the linearized curvature. Freeze the metric and target coefficients, since derivatives on them cannot contribute two setting Hessians. Take $`x=t\,df`$ with $f=((x^1)^2-(x^2)^2)/2$ in local spacetime coordinates, and $`y=\delta e^0`$. These give the desired first and second derivatives at the event. Then $Z$ is divergence-free and linear in the coordinates. The $33$ component reduces to
```math
 \sum_{j,k}(\partial_k Z^{3j})(\partial_j Z^{k3}).
```
Only $(j,k)=(1,2),(2,1)$ contribute, with equal nonzero signs and absolute value $`t^2\delta^2`$ each. Hence $d(q,a,b)=0$. This holds for every target two-plane at every setting. If the target has dimension less than two the rank-one argument already suffices.

The remaining action depends on curvature only through Ricci. The [Ricci classification and fourth-derivative test](riccilaw.md) finish the proof.

The result concerns a precise class of local Lagrangians with a specified detector, four dimensions and all original solutions as test data. It makes no assertion for independent connections, setting Hessians in the action, higher curvature derivatives or theories that have only been tested in a particular family of spacetimes.

Run **python3 -I -B metric/check_riemannlaw.py** for [exact checks](check_riemannlaw.py) and [output](riemannlaw_results.txt). The classification uses the proof, with the checks exercising the symbol dimensions, the two wave variations, Weyl and setting identities.

## 8. Requiring only a test on small disturbances

There is a different answer if the fourth derivatives are required to disappear **only in the linearized metric equation about every original solution**. Keep the requirement that every original local analytic solution itself solves the new equations. The complete answer is the formula in section 1 **plus**
```math
 \mathcal A(\mathcal R,g,q,X)[\mathcal E,\mathcal E,\mathcal E]\,dV_g
```
where $`\mathcal E=G-Z(g,q,X)`$ is the [Einstein metric residual](riccilaw.md) and $`\mathcal A`$ is an arbitrary smooth natural trilinear form on symmetric tensors. Thus for $`c\ne0`$ the local linearized equations of both fields agree up to normalization, even though only one part of the metric symbol was tested. The sufficiency follows since this correction has zero first and second variations on the original histories. Necessity uses the following finite rank certificate.

Fix $g,q,X$. The curvatures attained on original solutions are an affine space with free Weyl coordinate $W$ by section 3. At each point in this space section 2 still gives the Hessian identity
```math
 P_{\mathcal R\mathcal R}[U,V]=\mathrm{tr}(J U A(W) V)
```
for a unique symmetric six-by-six $A(W)$. Here $U,V$ are arbitrary algebraic curvature variations. This is the two-argument determinant division, which needs no differentiation away from the affine space. We cannot assume the full polynomial expansion of section 2.

**Claim.** $A$ is independent of $W$. Write $L$ for its derivative with respect to $W$. It has $`10\cdot21=210`$ scalar entries. Symmetry of the third curvature derivative gives
```math
 \mathrm{tr}(J W_j L(W_i) S_\alpha)
 -\mathrm{tr}(J W_i L(W_j) S_\alpha)=0
```
for any Weyl matrices $`W_i,W_j`$ and simple $`\alpha`$. Take the ten matrices of section 5 with, in turn, one of $E,F$ zero and the other running over the three symmetric off-diagonal units and the two diagonal differences against the last entry.

Two more equations follow from section 4, whose mixed variation still works. Indeed the fourth-derivative coefficient is zero at the fixed original curvature, so it eliminates any changes in fourth metric derivatives along this test. The first two slots in the mixed coefficient are Weyl tensors. Use the same $k,l,h,b$ and take $`\tilde h`$ either as in section 4 or equal to $h$. In each trial set
```math
 U=-2\mathcal S(k,h),\qquad V=-2\mathcal S(l,\tilde h),\qquad
 T=S_{(k+l)\wedge e^1}-S_{k\wedge e^1}-S_{l\wedge e^1}.
```
The equation is $`\mathrm{tr}(J V L(U) T)=0`$.

The [integer elimination in the checker](check_riemannlaw.py) is part of this proof. For the symmetry rows it selects simple $`\alpha`$ by wedging pairs of small integer covectors, keeping the ten Weyl matrices fixed. It forms each block of coefficients for a symmetric matrix $B$ from $`\alpha^\top B W_j J\alpha`$, summing both positions of every off-diagonal entry. These rows reach rank 208 modulo the prime 1009. Appending the two mixed rows in the very same columns raises the rank to 210. Since the entries are integers, the resulting nonzero minor is nonzero over the reals. No upper bound on the rank of the symmetry rows is needed. Thus $L=0$, proving the claim everywhere.

Finally take the Taylor polynomial of $P$ through degree two in the curvature at the unique zero-Weyl point of the original affine space. The resulting natural density has no fourth metric derivatives in its equation at **any** curvature since its constant curvature Hessian has the displayed form. The claim and integration along the affine space give agreement of the curvature Hessian, then the curvature gradient and value, everywhere on that space. At fixed Weyl part, $`\mathcal E`$ gives linear displacement coordinates transverse to the affine space, because trace reversal is invertible. Taylor expansion in these coordinates with integral remainder shows the omitted term is exactly of the stated cubic form with smooth coefficients. In particular the polynomial density still admits every original solution. Section 1 applies to it, proving necessity.

As in [the trace example](branch.md#2-no-difference-at-any-formal-order), the extra metric variation of this cubic term starts at second order in the residual and its derivatives. Hence a formal solution expanding about an original history with $`c\ne0`$ must have $`\mathcal E=0`$ to every order. The detector variation then also agrees to every order. This statement about formal series does not require the exact solution sets to coincide.

### A smooth neighborhood with no extra solutions in its interior

The [smooth exclusion argument](branch.md#3-an-exclusion-region-for-smooth-solutions) also extends, despite a difficulty with tensor residuals. Fix a smooth original history on a neighborhood of a closed coordinate ball $B$. For a fixed competing action of section 8 with $`c\ne0`$, every smooth competing solution sufficiently close on $B$ in $C^4$ for the metric and $C^3$ for the setting solves the original equations on a fixed smaller concentric ball. Use positive Euclidean coordinate norms throughout.

Indeed the metric variation of the extra term involves at most two derivatives falling on products of two or more residuals with smooth coefficients. Coefficients through two derivatives stay uniformly bounded and $`\mathcal E`$ and its first two derivatives are uniformly small. Terms retaining an undifferentiated residual are therefore absorbed against the original $`|c|\,|\mathcal E|`$ term. For some fixed $C>0$ this gives
```math
 |\mathcal E|\le C |D\mathcal E|^2 .
```
For a tensor, a large derivative need not increase the norm at first order. Instead, at a point where $`z=|\mathcal E|>0`$, choose a Euclidean coordinate unit vector $v$ with $`|D_v\mathcal E|\ge\sqrt{z/C}/2`$ using the four directions. Choose its sign so $`\mathcal E\cdot D_v\mathcal E\ge0`$. The affine approximation at a step $`\sqrt z`$ along $v$ then has norm at least $`z\sqrt{1+1/(4C)}`$. Whenever the step stays in the ball, the Taylor error is at most $`z\sup_B |D^2\mathcal E|/2`$. Make this small enough that each completed step increases the norm by a factor of at least a fixed $`\rho>1`$.

The process must eventually try to leave the ball because the norm is bounded. Summing backwards from that last attempted step bounds the total length by $`\sqrt{\sup_B|\mathcal E|}/(1-\rho^{-1/2})`$. Sufficient closeness makes this less than the distance from the smaller ball to the boundary. Thus a nonzero residual cannot occur on the smaller ball. All correction terms in the setting equation vanish there too by continuity.
