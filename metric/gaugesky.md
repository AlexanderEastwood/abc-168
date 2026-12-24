# When two gauge fields look identical in every plane

**An area test on gauge measurements forces an Einstein geometry.** Consider a smooth $`SU(2)`$ connection in four dimensions. Measure the leading trace loss of a small interference loop in each plane. If the readings are exactly squared parallelogram areas for a positive metric throughout a region, that metric must be Einstein, with one half of the Weyl tensor zero. Suppose further that two connections give the same data throughout an open set but have different curvature Gram matrices there. Then the common readings determine a **positive definite metric of constant nonzero sectional curvature**. The two connections describe its two opposite chiralities. In this case there are exactly two local gauge classes, distinguished by one extra comparison at one event. Neither Yang–Mills nor Einstein dynamics need be assumed for this result.

For the constant-curvature conclusion the two fields must differ in some *mixed* curvature inner product. A single gauge field at one event, a mere change of internal axes, or arbitrary nonuniqueness of connections does not give this conclusion. The metric determined here is Riemannian. Recovering the Lorentzian geometry that carries the signals remains a [separate problem](reconstruction.md).

There is a direct example in the [evolving Hopf detector](crossing.md). Its opposite windings have identical gravity. Even the entire interference history on any one spatial great two-sphere misses the sign. A comparison spanning multiple planes detects it locally. A second pair in ordinary Einstein–Yang–Mills theory exhibits the same distinction.

## 1. What a pair of paths measures

Use imaginary quaternion generators $`T_i`$ equal to $`i,j,k`$ divided by two in the defining complex representation. Then $`[T_i,T_j]=\epsilon_{ijk}T_k`$ and $`-2\mathrm{tr}(T_iT_j)=\delta_{ij}`$. We use twice the [earlier gauge inner product](winding.md#2-which-part-of-the-curvature-does-gravity-see). Write the curvature $`F=dA+A\wedge A`$ as $`\sum_i F_i T_i`$. At an event this gives a real linear map
```math
 f:\Lambda^2 T\longrightarrow\mathbb R^3,\qquad
 f(B)_i=F_i(B),\qquad G=f^{\mathsf T}f .
```

Use two short paths from one point to another, one stepping along $`hX`$ then $`hY`$ in a coordinate chart, the other in reverse order. They may both be future timelike when a background cone is given. Use parallel transport $`U'=-A(\dot x)U`$ and compare the second path to the first by multiplying by the inverse of the first transport on the left. For $`B=X\wedge Y`$, this matrix is
```math
 M=I+h^2\sum_i f(B)_i T_i+O(h^3).
```
Indeed in a gauge with $`A=0`$ at the base point, integrating the linear part of $`A`$ around the negatively oriented rectangle gives the displayed curvature term after the transport minus sign. Products of the small line integrals enter at higher order. Transforming back conjugates $`M`$. The inverse appears in the comparison of the two output amplitudes. Neither arm must travel backwards.

The normalized Wilson trace $`w=\mathrm{tr}(M)/2`$ is the real part of the unit quaternion, hence
```math
 I(B)=\lim_{h\to0}\frac{8(1-w)}{h^4}=G(B,B).
```
For example this trace enters balanced interference with the internal doublet initially maximally mixed. We assume coherent path control and access to the trace. Each coefficient is a limit and can require many finite measurements.

## 2. Twenty planar readings and one missing entry

Use an oriented coordinate basis with volume form $`\nu`$ of coordinate density one. On bivectors use the ordered pairs $`(01,02,03,23,31,12)`$ and put
```math
 J=\begin{pmatrix}0&I_3\\ I_3&0\end{pmatrix},\qquad
 J(B,C)=\nu(B\wedge C).
```
We identify the matrix with its bilinear pairing. In these coordinates $`J^{-1}=J`$ and a bivector is simple precisely when $`J(B,B)=0`$.

The [four-form identity](winding.md#2-which-part-of-the-curvature-does-gravity-see) says two symmetric forms giving the same planar data differ by a multiple of $`J`$. Briefly, polarizing in $`Y`$ shows their difference vanishes on $`(X\wedge Y,X\wedge Z)`$. Polarizing in $`X`$ makes the difference fully alternating. Even restricting to future timelike $`X,Y`$ suffices because a polynomial identity on that open set extends to all $`X,Y`$.

Consequently **twenty fixed directions of planar comparison are necessary and sufficient to recover all planar coefficients**, counting a pair of step vectors as one choice. Sufficiency follows by taking a basis of the measurement span of dimension $`21-1=20`$. The [checker](check_gaugesky.py) gives an exact timelike construction. For necessity, fewer than twenty readings leave a kernel containing $`J`$ and some independent symmetric $`D`$. For small nonzero $`s`$, $`J+sD`$ still has three positive and three negative eigenvalues. Splitting positive and negative parts gives a difference of two positive semidefinite Gram matrices of rank three. They agree on the queried coefficients but differ on some other plane. Both curvatures occur at a point of smooth connections, for instance use $`A_b(x)=\frac12\sum_a x^a F_{ab}`$ at a coordinate origin with the indicated constant coefficients. The argument concerns fixed lists of leading coefficients.

### When does a different Gram matrix really exist?

The matrix $`G`$ is positive semidefinite of rank at most three. It has **at most one** other such representative. The exact criterion and alternative are
```math
 \boxed{
 fJf^{\mathsf T}=\tau I_3,\quad \tau\ne0,
 \qquad G_{\rm other}=G-\tau J .}
```
To prove necessity suppose $`G+\lambda J`$ also has rank at most three, $`\lambda\ne0`$. Since their difference has rank six both matrices have rank three. Every vector in the kernel of $`G+\lambda J`$ belongs to the image of $`Jf^{\mathsf T}`$ by its defining equation. These spaces have equal dimension, so
```math
 0=(G+\lambda J)J f^{\mathsf T}
   = f^{\mathsf T}(fJ f^{\mathsf T}+\lambda I_3).
```
Injectivity of $`f^{\mathsf T}`$ gives the condition with $`\tau=-\lambda`$.

Conversely $`J`$ restricts to a definite form of sign $`\mathrm{sign}\,\tau`$ on the image of $`Jf^{\mathsf T}`$. Its $`J`$-orthogonal complement is $`\ker f`$, definite of the opposite sign. The alternative vanishes on the first space and equals $`-\tau J`$ on the second, hence is positive semidefinite of rank three. Its partner satisfies the condition with $`-\tau`$ by the necessity argument. The two values of the four-form $`\mathrm{tr}(F\wedge F)=-\frac12\mathrm{tr}(fJf^{\mathsf T})\nu`$ are opposite. Ordinary stress contractions using any common spacetime metric cannot see this difference, since a symmetric contraction of a four-form vanishes.

## 3. The geometry forced by the ambiguity

Write $`\mathcal V=|\tau|\nu/2`$ for a positive volume form in the chosen orientation. The criterion is precisely
```math
 F_i\wedge F_j=\tau\delta_{ij}\nu .
```
The three component forms thus span a definite three-plane for the wedge pairing. Choose the orientation in which that span is positive. It specifies the self-dual forms of a unique Riemannian conformal structure. Choose its metric $`q`$ with volume density $`|\mathcal V|`$. Then the three $`F_i`$ are orthogonal of squared length two. These are the defining equations of a **perfect connection** on the adjoint three-plane bundle, with a constant metric rescaling relative to the unit-length convention. See [Fine, Definition 1.5 and the preceding metric construction](https://arxiv.org/pdf/1111.5005#page=5).

Let $`Q`$ denote the induced metric on bivectors,
```math
 Q(X\wedge Y,Z\wedge T)=q(X,Z)q(Y,T)-q(X,T)q(Y,Z).
```
In a $`q`$-orthonormal basis the three curvature forms are an orthogonal recombination of $`e^{01}\pm e^{23},e^{02}\pm e^{31},e^{03}\pm e^{12}`$, with common sign fixed by the original orientation. Therefore
```math
 G=Q+\tfrac{\tau}{2}J,\qquad
 G_{\rm other}=Q-\tfrac{\tau}{2}J .
```
In particular **the common planar readings are squared parallelogram areas for $`q`$**. These determine $`q`$ without knowing which field generated them. Relative to one positive candidate, diagonalize a second. The pairwise products of its four positive eigenvalues must all be one, forcing all eigenvalues to be one. For reconstruction see also [the cofactor formulas](rigidity.md#1-recover-all-inner-products-from-areas).

### The test uses only the planar data

Conversely suppose the measured intensities equal the squared areas of some positive metric $`q`$ for all simple bivectors. In a $`q`$-orthonormal frame, a Gram representative must be $`I_6+cJ`$ by the four-form identity. Its eigenvalues $`1+c,1-c`$ each have multiplicity three, so the rank bound forces $`c=\pm1`$. Thus the area test is **equivalent** to the nonzero scalar criterion, with no mixed measurement needed for this test. It can be performed by reconstructing a candidate from areas, then checking positivity and agreement with all twenty coefficients. For smooth readings with a positive candidate throughout a region the reconstruction is smooth by the same cofactor formulas.

This is a **restriction on the measurements**, independent of information preservation. For example, use curvature columns $`(I_3,\mathrm{diag}(1,1,1+\epsilon))`$ at an event. For arbitrarily small nonzero $`\epsilon`$ the matrix $`fJf^{\mathsf T}`$ remains positive definite but fails the scalar condition. The local potential constructed in section 2 realizes these values. All its path transports are unitary. In general, preserving the doublet norm alone does not force the area test. In the regular Hopf model the test follows from the special geometry already present in the detector.

### What changes on an open set

If just one actual connection satisfies the nonzero criterion throughout a region, the [perfect-connection theorem of Plebański and Capovilla–Jacobson–Dell, proved in Fine, Theorem 2.1 and Lemma 2.2](https://arxiv.org/pdf/1111.5005#page=11) identifies the connection on its adjoint bundle with the Levi-Civita connection on the self-dual forms. The metric is Einstein with nonzero scalar curvature and vanishing self-dual Weyl part in this orientation. The identification uses the differential Bianchi identity of a connection and is local. The theorem is unchanged by the constant normalization of $`q`$.

If **two smooth connections** actually realize the different Gram matrices throughout the region, the second realizes the opposite orientation of the *same* metric. Both Weyl parts vanish. The trace-free Ricci tensor also vanishes. The Riemann decomposition and contracted Bianchi identity now give constant nonzero sectional curvature on each connected region. With our scale its magnitude is one. Indeed in constant curvature $`K`$, a unit coordinate two-plane generates a rotation with speed $`|K|`$ on the tangent bundle, hence also speed $`|K|`$ on each triple of normalized chiral two-forms. In the adjoint representation the matrix of $`T_i`$ generates rotation at unit speed. Comparison with $`G(B,B)=1`$ gives $`K^2=1`$.

Conversely every Riemannian metric of constant sectional curvature $`+1`$ or $`-1`$ supplies such a pair locally. Lift the two chiral Levi-Civita connections from $`SO(3)`$ to $`SU(2)`$ on a ball. In the two triples of forms just displayed, rotations in the complementary planes $`01,23`$ act with the same or opposite generators respectively, and cyclically for the other two pairs. The three planes $`01,02,03`$ yield orthogonal unit generators. The resulting Gram matrices are $`Q\pm\mathcal V`$ where the four-form is paired on bivectors. These connections have equal planar intensities and unequal mixed entries.

The reading ambiguity at a single event is an algebraic condition. Its pointwise alternatives need not both extend to connections on a region. In particular an Einstein metric with only one Weyl half zero and the other nonzero cannot supply a smooth pair with the same planar data and distinct Gram matrices. This is a constraint on an internal geometry under a specific measurement hypothesis. The Lorentzian propagation metric does not follow from that hypothesis.

### How many actual gauge fields are left?

On any small connected ball where $`fJf^{\mathsf T}`$ is **definite**, even without the scalar condition, a smooth Gram field $`G`$ fixes a connection up to local gauge. In particular on the ambiguous ball there are exactly two local gauge classes. Only one mixed measurement with nonzero exterior product at one event is needed to choose between them if the planar intensity fields on that ball are already known.

For a proof, suppose two connections have the same $`G`$. Their curvature maps are related by a smooth orthogonal change of three axes since the maps are surjective. Up to a single overall sign, this is a smooth rotation, which lifts locally to a gauge change. Work in that gauge so their curvatures are $`F`$ and $`\pm F`$. The two Bianchi identities imply that the difference $`a`$ of the potentials satisfies
```math
 \sum_{j,k}\epsilon_{ijk}\,a_j\wedge F_k=0 .
```
Definiteness makes the span of the $`F_i`$ a self-dual plane for some Riemannian metric and orientation. Write $`F=C\Sigma`$ for an invertible real matrix $`C`$ and the usual self-dual triple $`\Sigma`$ from section 3. Put $`a=C\alpha`$. The cross product changes by $`(\det C)C^{-\mathsf T}`$, so the same equation holds with $`\alpha,\Sigma`$. Apply the Hodge star. The maps $`I_k(\beta)=*(\beta\wedge\Sigma_k)`$ on one-forms satisfy the quaternion relations, as is checked on the four basis covectors for the plus triple. The equations become
```math
 I_3\alpha_2=I_2\alpha_3,\qquad
 I_1\alpha_3=I_3\alpha_1,\qquad
 I_2\alpha_1=I_1\alpha_2 .
```
The last two give $`\alpha_2=-I_3\alpha_1`$ and $`\alpha_3=I_2\alpha_1`$. The first now gives $`\alpha_1=-\alpha_1`$. Thus $`a=0`$ and the minus sign for the curvatures is impossible. This is the local Bianchi uniqueness mechanism behind [Fine, Lemma 2.2](https://arxiv.org/pdf/1111.5005#page=12).

This gives a reconstruction procedure as well. Choose a smooth local rank-three factor of a candidate Gram field, for instance using a positive three-by-three minor. The map $`a\mapsto [a,F]`$ is injective between spaces of dimension twelve, hence invertible. Solve $`[A,F]=-dF`$ for the unique potential, then check whether its curvature equals $`F`$ or $`-F`$. If neither holds, this candidate cannot occur. Negating $`F`$ does not affect the linear solve.

Finally in the ambiguous case a third smooth candidate must choose one of two separated Gram matrices continuously, so its choice is constant on a connected ball. The previous proof then gives the claimed count. In particular for planar data that pass the area test throughout a ball and are known to arise from a connection, the number of gauge classes is **one** if the Weyl tensor of $`q`$ is nonzero somewhere, **two** if it vanishes throughout. This argument needs neighborhood data. At one event the Bianchi identity also contains unobserved derivatives, and a further measurement can be needed.

## 4. A joint interference measurement resolves the missing information

Arrange $`k`$ small parallelogram experiments in temporal sequence, each of scale $`h`$, all collapsing to the same event as $`h\to0`$. The baseline takes the first route in each. For a subset $`S`$ compare it with a path taking the second route exactly at the positions in $`S`$. Write $`w_S`$ for the normalized trace, with $`w_\varnothing=1`$.

Transport each local relative matrix to the initial frame using the preceding **baseline** transports. Call the resulting matrix $`M_j`$. Factoring out the full baseline transport shows that $`w_S`$ is the normalized trace of the selected $`M_j`$, with later factors on the left. Thus
```math
 \sum_{S\subseteq\{1,\ldots,k\}}(-1)^{k-|S|}w_S
 =\tfrac12\mathrm{tr}\big((M_k-I)\cdots(M_1-I)\big).
```
Each $`M_j-I`$ starts with $`h^2 T(f(B_j))`$ where $`T(v)=\sum_i v_i T_i`$. Baseline transport and the shift of launch point affect higher orders only. In particular
```math
 \begin{aligned}
 \lim_{h\to0}h^{-4}(w_{12}-w_1-w_2+1)
 &=-\tfrac14 G(B_1,B_2),\\
 \lim_{h\to0}h^{-6}\sum_{S\subseteq\{1,2,3\}}(-1)^{3-|S|}w_S
 &=\tfrac18\det(f(B_1),f(B_2),f(B_3)).
 \end{aligned}
```
The second sign follows from the reversed product order and $`T_1T_2T_3=-I/8`$. The joint readings remove unwanted higher-order individual terms without differentiating the field.

One two-stage coefficient with $`J(B_1,B_2)\ne0`$ completes the Gram matrix from the planar data. For example in a Lorentzian orthonormal frame use the future timelike pairs
```math
 (e_0,e_0+\delta e_1),\qquad
 (e_0+\delta e_2,e_0+\delta e_3),
 \qquad 0<\delta<1 .
```
The exterior product of the two bivectors has volume $`\delta^3`$. The two-stage coefficients differ by magnitude $`|\tau|\delta^3/4`$ for the ambiguous pair. Comparing just a sum of two independent planar trace losses would miss this cross term.

The Gram matrix specifies the curvature map up to $`O(3)`$ in the internal coordinates. Gauge changes give $`SO(3)`$. At rank below three the orthogonal extension can always be chosen with positive determinant by reflecting an unused direction. At rank three choose any three admissible bivectors whose Gram minor is positive. They exist since the future comparisons span the bivector space. One three-stage coefficient then distinguishes the two possible handedness choices. This reconstructs the **pointwise curvature orbit**, without a claim to reconstruct an entire connection up to one common gauge on a region.

## 5. A Hopf comparison that fails in every separate slice

Use the [round evolving Hopf solution](crossing.md#1-a-round-evolving-solution) with
```math
 g=a^2(-d\eta^2+d\Omega_3^2),\qquad
 \Phi_+(\eta,x)=(\cos\chi,\sin\chi\,x),\qquad
 \Phi_-(\eta,x)=(\cos\chi,\sin\chi\,R x)
```
for $`x\in S^3\subset\mathbb R^4`$ and a fixed orthogonal reflection $`R`$ of $`\mathbb R^4`$. Here the earlier gravity and detector dynamics are imposed. The two solutions have the same spacetime metric. During one complete passage they give coarse signed winding $`+1`$ and $`-1`$, respectively, using the same spacetime orientation.

**Every measurement of closed-path traces entirely within any one fixed spatial great two-sphere over time agrees.** Choose any three-dimensional subspace $`L`$ of $`\mathbb R^4`$. Let $`R_L`$ be reflection through $`L`$. Restricted to $`x\in S^3\cap L`$, the map $`\Phi_-`$ is obtained from $`\Phi_+`$ by the fixed target rotation $`\mathrm{diag}(1,RR_L)\in SO(5)`$. Such rotations preserve the two labelled Hopf connections up to frame changes. Indeed they lift to the action of $`\mathrm{Spin}(5)=\mathrm{Sp}(2)`$ on quaternionic lines preserving their projected connections, as in the [Hopf construction](winding.md#1-the-consistent-four-dimensional-space-of-settings). This proves agreement even for finite loops, composed loops and two-arm traces on that slice. The rotation can depend on $`L`$. Data excluding comparisons between slices cannot identify that dependence.

At every regular event with $`\chi'\sin\chi\ne0`$ the curvature Gram forms for the coarse band have exactly the two alternatives in section 3, by the [Hopf block identity](winding.md#2-which-part-of-the-curvature-does-gravity-see). The inferred positive metric is
```math
 q=\chi'^2\,d\eta^2+\sin^2\chi\,d\Omega_3^2 .
```
It is locally round of curvature $`+1`$, the pullback of the four-sphere metric. Thus neither the entire Lorentzian metric nor the separate slice traces distinguish the winding sign. A two-stage comparison as in section 4 does distinguish the two specified preparations near any such event, since the signed volume Jacobian is nonzero. The global distinction uses labelled points and a fixed orientation. An orientation-reversing relabelling of space interchanges the two preparations.

## 6. The same loss with an ordinary Yang–Mills field

Here is an example outside the setting model. In conformal coordinates $`(\eta,x^1,x^2,x^3)`$ take
```math
 g=a(\eta)^2(-d\eta^2+dx^2),\qquad
 A_0=0,\quad A_i=f(\eta) T_i,\quad f''+2f^3=0.
```
This is the familiar homogeneous $`SU(2)`$ radiation ansatz of [Bielefeld and Caldwell, equations (5)–(8)](https://arxiv.org/pdf/1503.05222#page=2) at unit gauge coupling, with signs chosen for our commutator convention. Here $`dx^2`$ means the Euclidean spatial metric. The curvature columns in the order of section 2 are $`(f'I_3,\ f^2 I_3)`$, using $`f`$ here for the scalar profile. The time component of the source-free Yang–Mills equation vanishes since each electric direction commutes with its corresponding potential. The spatial component is $`-(f''+2f^3)T_i`$, with the conformal factors cancelling in four dimensions. The energy density and pressure for the standard component normalization are
```math
 \rho=\frac{3}{2a^4}(f'^2+f^4),\qquad p_{\rm mat}=\rho/3 .
```
Indeed the electric and magnetic arrays are scalar matrices with the indicated factors divided by $`a^2`$, giving isotropic stress and zero energy flux. The quantity $`C=f'^2+f^4`$ is constant. One may use a prescribed flat metric $`a=1`$ for the gauge equation alone, or solve the spatially flat Einstein equations without cosmological constant by taking $`a>0`$ affine with $`a'^2=\kappa C/2`$. Then the constraint $`3a'^2/a^4=\kappa\rho`$ and the traceless equation $`a''=0`$ both hold.

Compare $`f`$ with $`-f`$. The entire metric and stress agree. Every collection of paths whose spatial tangent vectors along the paths lie in one plane sees conjugate transports because an internal rotation by $`\pi`$ about the normal negates every vector in that plane. In particular any one affine spacetime two-plane gives identical closed traces, even at finite size. But the mixed Gram terms $`f'f^2 I_3`$ change sign. Where $`ff'\ne0`$, the inferred metric and its local form in $`s=\log|f|`$ are
```math
 q=\frac{f'^2}{f^2}\,d\eta^2+f^2 dx^2
   =ds^2+e^{2s}dx^2 .
```
The spatial and time-space parallelogram areas check the formula immediately, and $`z=e^{-s}`$ gives the hyperbolic metric $`(dz^2+dx^2)/z^2`$ of curvature $`-1`$. This realizes the other sign of the Riemannian curvature. Both signs arise while the physical theory still has a separate Lorentzian metric.

Run **python3 -I -B metric/check_gaugesky.py** for the [finite checks](check_gaugesky.py) and [results](gaugesky_results.txt). These algebra checks are separate from the geometric theorem and the exact solutions. We make no claim of priority or experimental verification.
