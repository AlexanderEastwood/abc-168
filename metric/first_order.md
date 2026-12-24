# A time coordinate from two complex levels

The [long-range test](tail.md) covers arbitrarily many derivatives under different assumptions, including a regular flat rest state.

**What can come from the detector itself?** A Hermitian two-by-two matrix gives four real coordinates. Its trace is one scalar and its traceless part transforms as a spatial triplet. We can use these coordinates to write down a flat spacetime metric, or an expanding one. The same detector motion works for both.

There is a reason these examples feel like relabeling a familiar spacetime. Under the hypotheses below, **every first-derivative metric formula that gives a vacuum Einstein metric for every detector wave is locally a change of coordinates on a prescribed geometry**. We also rule out automatic coupling to the detector's ordinary positive Yang–Mills stress under the same assumptions.

## 1. The spinor construction

Take the upper block $M$ of the positive Hermitian five-level metric in the [resting split](../geometry/README.md). Write

```math
M=\begin{pmatrix}
\tau+z&x-iy\\x+iy&\tau-z
\end{pmatrix},\qquad \tau>\sqrt{x^2+y^2+z^2}.
```

Conjugation by $U(2)$ preserves $`\tau`$ and acts on $(x,y,z)$ by proper rotations. The determinant gives a familiar Lorentz form by the [Pauli correspondence](https://arxiv.org/pdf/1605.07070#page=7),

```math
-\det(dM)=-d\tau^2+dx^2+dy^2+dz^2 .
```

Here the determinant is a quadratic form on each tangent vector, then polarized. Positivity of $M$ restricts its values to a future cone. It imposes no sign restriction on a general tangent $dM$. No Lorentz boost symmetry of the original branch matrices is assumed.

On a patch where the four functions have independent differentials, consider two rules,

```math
g_0=-\det(dM),\qquad g_L=\frac{L^2}{\tau^2}g_0,\qquad L>0 .
```

The first is flat. The second is a de Sitter patch with $`\mathrm{Ric}(g_L)=3g_L/L^2`$. For example, in these coordinates the conformal exponent $`\log(L/\tau)`$ has derivatives $`-1/\tau`$ and $`1/\tau^2`$ in the time direction, giving the stated Ricci tensor. Initial data for the detector can certainly give independent differentials. Variations of $M$ at the identity span all Hermitian two-by-two matrices, with the determinant constraint on the full five levels accommodated by the other three.

The choice of sign, relative time and space scale, conformal factor and radius are extra inputs. Varying the detector within a patch of full rank changes the coordinate map. It supplies no independent gravitational wave. The determinant comparison makes no change to the original unitary transport.

## 2. Precise classification

Let $q$ denote the detector settings as spacetime scalar fields, with $`X_i^a=\partial_i q^a`$. The spacetime index is $i$, the setting index is $a$. Assume the [unrestricted wave equations](../geometry/current.md) on flat four-dimensional spacetime. We use only their local freedoms in the first three derivatives. Suppose a smooth rule $g=G(q,X)$ gives a nondegenerate real metric on an open set of values and first derivatives. Require

```math
\mathrm{Ric}(g)-\tfrac14 R(g)g=\mathcal T(q,X)
```

for **every** local detector solution where the rule is defined. The right side is fixed and has no second or higher setting derivatives. This includes zero, scalar kinetic stress and algebraic stress from a pullback gauge curvature, after taking trace-free parts. The [curvature-only theorem](reconstruction.md) allows more general sources but fewer metric inputs.

Assume either that the metric rule is covariant under spacetime coordinate changes without using a background tensor, or that it may use the Minkowski metric $`\eta`$ and is Lorentz covariant. There are no additional spacetime tensors, preferred vectors or explicit coordinate dependence in the rule.

**Result, local in the space of data.** Either the answer is a constant multiple of the prescribed $`\eta`$ when allowed, or there is a submersion $`\pi`$ from the setting space onto a four-dimensional space with a prescribed metric $`\gamma`$, such that

```math
g=(\pi\circ q)^*\gamma .
```

Since $g$ is nondegenerate, $`\pi\circ q`$ is a local diffeomorphism. With zero right side, $`\gamma`$ itself must be Einstein, with cosmological constant locally constant by the contracted Bianchi identity. With a source, that source must agree with the corresponding pullback of the trace-free Ricci tensor. The proof makes no assumption of a regular limit at $X=0$.

### Step A. Dependence on the first derivatives

In the [symbol argument](reconstruction.md#step-b-two-solutions-that-share-all-those-data), vary third derivatives by $`v\otimes k^{\otimes3}`$ for any setting tangent $v$ and any $`\eta`$-null covector $k$. Holding all lower data fixed leaves the right side unchanged. For the present rule the resulting second metric derivative difference is $`k\otimes k`$ times

```math
H_v(k)=d_X G[v\otimes k].
```

Step C of the linked proof uses only linearity of this expression in $k$. It shows $`H_v(k)(w,w)=0`$ when $k$ is null and $k(w)=0$, including when the two metric cones coincide.

For any spacelike $w$ its annihilator is spanned by null covectors. Thus the vanishing holds for **all** covectors annihilating such $w$. Define a quadratic vector polynomial $`P_v(w)`$ by $`k(P_v(w))=H_v(k)(w,w)`$. This vector is parallel to $w$ on an open set, hence the polynomial identity $`P_v(w)\wedge w=0`$ holds everywhere. Its $i$-th entry is divisible by $w^i$, and the four linear quotients agree. Polarizing gives

```math
\frac{\partial G_{ij}}{\partial X_\ell^a}
=\delta_i^\ell L_{aj}+\delta_j^\ell L_{ai}.
```

To integrate, work on a small product neighborhood of the four columns of $X$. The diagonal $`G_{ii}`$ depends only on $`X_i`$ at fixed $q$, so $`L_{ai}=\tfrac12\partial G_{ii}/\partial X_i^a`$ does too. Mixed partials of $`G_{ij}`$ for $`i\ne j`$ give

```math
\frac{\partial L_{aj}}{\partial X_j^b}
=\frac{\partial L_{bi}}{\partial X_i^a}.
```

The columns vary independently, so the common value depends only on $q$. Symmetry of the diagonal Hessians gives a symmetric matrix $`P_{ab}(q)`$. Integrating again gives a constant term, a term linear in $X$ and $X^TPX$. Coordinate dilations eliminate the first two terms in the background-free case. With the background, Lorentz covariance forbids a fixed covector and only permits a scalar multiple of $`\eta`$ as the constant term. Thus in both cases

```math
g=c(q)\eta+X^T P(q)X
```

with $c=0$ in the first case. This form follows from the equation and covariance. Related metric ansätze with several scalar fields are studied by [Watanabe, Naruko and Sasaki, equation 3.1](https://arxiv.org/pdf/1504.00672#page=5).

### Step B. The quadratic Hessian test

At fixed $q,X$, change the setting second derivatives by $`t v^a S_{ij}`$ for any symmetric $S$ with zero $`\eta`$-trace. The wave equation permits arbitrary $t$. For the quadratic metric formula, third setting derivatives cancel from Riemann by symmetry of the partial derivatives. Equivalently their metric symbol has the form $`k_i a_j+k_j a_i`$, which gives zero Riemann symbol, and cubes of covectors span symmetric third derivatives.

The coefficient of $t^2$ in Riemann, up to the common curvature sign, is

```math
v^T(P-PXg^{-1}X^TP)v\,(S_{ik}S_{jl}-S_{il}S_{jk}).
```

To see both terms, the differential of $`g_{ij}`$ with respect to position has variation $`t(S_{li}b_j+S_{lj}b_i)`$ in direction $l$, with $b=X^TPv$. Hence the Christoffel symbols with first index lowered vary by $`t b_l S_{ij}`$. Their product contributes the negative $b^Tg^{-1}b$ term. The second derivatives of $X^TPX$ contribute $v^TPv$. Derivatives of $c,P$ enter at most linearly in the varied second derivatives.

Choose $`S=k\otimes k+l\otimes l`$ with independent $`\eta`$-null $k,l$ such that $`g^{-1}(k,l)\ne0`$. A pair exists because null covectors span and $g$ is nondegenerate. The Ricci contraction of the factor in parentheses is

```math
g^{-1}(k,k)l\otimes l+g^{-1}(l,l)k\otimes k
-g^{-1}(k,l)(k\otimes l+l\otimes k).
```

It is nonzero of rank at most two. It cannot be proportional to $g$. Since $`\mathcal T`$ is fixed under this variation, the scalar coefficient must vanish for every $v$. Thus

```math
P=PXg^{-1}X^TP .
```

If $`c\ne0`$, multiplying by $X$ on the right gives $`cPXg^{-1}\eta=0`$, hence $PX=0$ and $P=0$. With $`g=c(q)\eta`$, changing a single setting Hessian by $`v\otimes k\otimes k`$ with null $k$ gives a pure trace metric variation in the Ricci symbol. A nonzero $dc(v)$ would give a nonzero multiple of $`k\otimes k`$ in Ricci. Thus $dc=0$. Nonzero constant regions cannot approach a zero of $c$ on a connected local chart.

If $c=0$, the matrix identity gives $`\mathrm{rank}P\le4`$ while invertibility of $X^TPX$ requires rank at least four. So $P$ has constant rank four.

### Step C. The four surviving variables really are coordinates

Let $V$ be any local setting vector field in $`\ker P`$. Vary the map along $V$ with scalar amplitude $f$ vanishing through first order at the event and with Hessian $`k\otimes k`$ for a null $k$. Its first metric variation is $`f\,q^*(\mathcal L_VP)`$ because $`P(V,\cdot)=0`$ removes the $df$ terms. Only the two-jet of this variation is needed in the setting variables. A genuine wave-map variation with that two-jet exists, and the third derivatives have already canceled from Riemann.

Consequently the fixed symmetric tensor $`H=X^T(\mathcal L_VP)X`$ passes the Ricci symbol test for every $`\eta`$-null $k$. It must be zero. For distinct cones its restriction to each null covector's kernel vanishes by step C of the [symbol proof](reconstruction.md#step-c-what-the-ricci-tensor-sees), so $H(w,w)=0$ on all spacelike vectors. For coincident cones, the trace reversal of $H$ annihilates every null vector and these span. Since $X$ ranges over an open set, $`\mathcal L_VP=0`$.

It follows that the null directions are integrable. For null fields $V,W$, contraction with their bracket gives $`\iota_{[V,W]}P=\mathcal L_V\iota_W P-\iota_W\mathcal L_VP=0`$. In local coordinates adapted to these leaves, $P$ has no vertical entries and its remaining coefficients are independent of the vertical coordinates. It is exactly the pullback $`\pi^*\gamma`$ asserted above.

## 3. Why one plus three appears at the resting setting

There is an additional consequence for the ABC detector. Assume the rule respects $`K'=U(2)\times U(3)`$ and its domain includes the resting **value** of the setting, with some first derivatives where the metric is nondegenerate. The target tangent $(H,Y)$ there decomposes under block conjugation into

```math
1+3+8+12+12 .
```

These are relative diagonal scale, the two traceless block Hermitian parts, and two copies of the complex rectangular block regarded as real. The traceless blocks are irreducible by simplicity of the two special-unitary Lie algebras. The rectangular representation is real irreducible by the relative phase and row and column actions. It occurs twice. The matrix $P$ must be invariant, by comparing the quadratic formulas for symmetrically related first derivatives near the given ones.

Its rank-four part can therefore use **only the scalar and the triplet**. Invariant forms on each of these components have an independent coefficient and there is no mixing between them. A nonzero restriction to the other components has rank at least eight. Equivalently the surviving directions are precisely changes in the upper Hermitian block $M$ at rest. A positive or negative definite choice is possible. Opposite signs give Lorentzian signature with the scalar distinguished. The arithmetic supplies the representation dimensions under these hypotheses. The relative signs and a physical time orientation still require input.

This conclusion applies to the quotient case $c=0$. It says nothing about the number of possible spacetime dimensions in general. Four base dimensions and the wave equation on them were assumed from the beginning.

### A regular center further restricts a vacuum metric

Suppose the quotient is Lorentzian with signature $(-+++)$ and the same local coefficient $P$ respects the joint symmetry on a neighborhood of the resting value. The connected rotations preserve its kernel and descend to local isometries of the quotient fixing that point. They act on the tangent space as a fixed time line and the ordinary rotation triplet. Geodesic normal coordinates intertwine this action, giving local spherical symmetry with a regular center.

If $`\mathrm{Ric}(\gamma)=\Lambda\gamma`$, the geometry then has **constant sectional curvature** near that center. This is a regular-center case of [local Birkhoff theory](https://arxiv.org/abs/0908.4110). For a direct check, write the metric away from the center as $`b+R^2d\Omega^2`$ with $b$ the two-dimensional quotient metric, $`d\Omega^2`$ the unit round two-sphere metric and $R$ the area radius. Put $`f=|dR|_b^2`$. The base and sphere components of the warped-product Ricci equation are

```math
\mathrm{Ric}(b)-2R^{-1}\nabla^2R=\Lambda b,\qquad R\Box_b R=1-f-\Lambda R^2.
```

In two dimensions the first identity forces $`\nabla^2R=\tfrac12(\Box_b R)b`$, so $`df=(\Box_b R)dR`$. Hence $`R(1-f-\Lambda R^2/3)`$ is constant. It tends to zero at the regular center, where $`R\to0`$ and $f$ stays bounded. It follows that $`f=1-\Lambda R^2/3`$ and $`\nabla^2R=-(\Lambda R/3)b`$. The spherical, mixed and base sectional curvatures are respectively $(1-f)/R^2$, $`-\Box_b R/(2R)`$ and $`\Lambda+\Box_b R/R`$, all equal to $`\Lambda/3`$. Smoothness extends the result to the center. A patch without a regular center need not have this property.

## 4. Can the measured gauge field itself supply the ordinary stress?

There is a contradiction if the fixed right side is the ordinary nonzero Yang–Mills stress of the measured field, using a positive definite internal product with all block factors coupled. Take any $`v\in\ker P`$ in the quotient case, or any $v$ for the constant metric. Change $X$ to $`X+t v\otimes k`$ for any covector $k$ and small $t$. Values and first derivatives of the four quotient coordinates stay fixed. Therefore the metric and its Ricci tensor at the point stay fixed, since both are pullbacks of the prescribed geometry. The measured curvature changes by

```math
F\longmapsto F+t\,k\wedge\alpha,\qquad \alpha_i=B_q(v,X_i).
```

The coefficient of $t^2$ in the stress is the stress of $`k\wedge\alpha`$ itself and would have to vanish. For non-null $k$ write $s=g^{-1}(k,k)$ and $`\beta=\alpha-k\,g^{-1}(k,\alpha)/s`$. The stress for $`k\wedge\beta`$ evaluated twice on $`k^\sharp`$ is $`s^2\langle\beta,\beta\rangle_g/2`$. Once this vanishes, its restriction to $`\ker k`$ is $`s\langle\beta_i,\beta_j\rangle`$ with just the positive internal product. Thus $`\beta=0`$. Two independent non-null choices of $k$ force $`\alpha=0`$. Varying the columns of $X$ in an open set gives $`B_q(v,\cdot)=0`$ for every vertical $v$.

Hence the comparison curvature would factor through two-forms on a space of dimension at most four, giving image dimension at most six. But at every setting, brackets of the block diagonal Hermitian tangents alone span the traceless algebra $`\mathfrak{su}(2)\oplus\mathfrak{su}(3)`$ of dimension **11**. This follows from the [bracket formula](../geometry/README.md#2-the-curvature-calculation) in an adapted frame. The phase correction is central and cannot change the traceless projection. Thus the ordinary coupled equation cannot follow on this unrestricted family.

One can instead impose additional field equations or backreaction, and there may be special solutions of those equations. These tests exclude only automatic dynamics under the specified assumptions. They do not exclude independent gravitational degrees of freedom, higher derivatives, nonlocal rules or constraints on the admissible initial data.

Run **python3 metric/check_first_order.py**. The [output](first_order_results.txt) checks the symbol and Hessian tests, invariant-form dimensions, the internal curvature rank, the determinant and the de Sitter example. The classification is the analytic argument above.
