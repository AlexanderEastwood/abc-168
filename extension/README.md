# Two extra levels let the five visible states move

The [original measurement](../joint/README.md) split a fixed five-dimensional complex space into two bands. A pointwise cancellation followed because everything outside one band belonged to the other. Here the two bands share a moving five-plane inside an ordinary flat space. The unused directions form a third band.

**Two hidden levels suffice and are minimal** under the smooth symmetry and determinant conditions below. They realize exactly the previously excluded field on an open patch. One choice of controls gives the quaternionic Hopf connection. A small change in the allowed controls makes all 72 components of the paired curvature locally variable at a point. Even then, the values at neighboring points cannot vary freely.

| Question | Result |
|---|---|
| Can a single hidden level work with an orientation held fixed within each experiment? | Yes. This weaker condition omits some control loops. |
| Can a single level work with all smooth symmetry-related controls and determinant-one visible loops? | No. The hidden line is fixed by a conservation identity. |
| How many extra detector channels suffice if the original symmetry acts trivially on the detector register? | Eight, raising its dimension from 56 to 64. This adds two states in the joint branch-invariant sector. |
| Is the evolution reversible? | The complete, coherent interaction is unitary. Discarding auxiliary states can lose phase and information. |
| Does a dynamical metric follow? | The examples use a prescribed metric whenever one is needed. The curvature mechanism works with flat ambient geometry. |

## 1. Which conditions give the lower bound?

Keep the branch-invariant sector of the [joint model](../joint/README.md). The effective symmetry at rest is $`K'=U(2)\times U(3)`$ on $`M_2\oplus M_3`$. Enlarge that space by an orthogonal hidden representation $`H_0`$ of complex dimension $h$. Use a **fixed** flat Hermitian ambient space and the following assumptions.

* The settings form a connected smooth manifold with a smooth $K'$ action and a fixed rest setting. The three mutually orthogonal projectors of ranks $2,3,h$ transform by simultaneous conjugation. At rest their ranges are $`M_2,M_3,H_0`$.
* Each band uses the projected derivative of the flat connection. All small control loops, including those through symmetry-related settings, are allowed. The product of the two visible holonomy determinants is one on every loop.

The second condition implies zero trace curvature of the hidden projector $P$. Indeed the trace curvatures of the three bands sum to zero since their joint frame is unitary. For an anti-Hermitian symmetry generator $X$, the derivative along its orbit is $[X,P]$. Differentiating $P^2=P$ gives

```math
d\,\mathrm{tr}(XP)=\mathrm{tr}\big(P[dP,[X,P]]\big)=0.
```

The first equality follows by writing $P$ in diagonal block form. The last expression is the trace curvature evaluated on a tangent and the orbit direction. Thus these expectation values stay at their rest values throughout the settings manifold.

For $h=1$ the hidden representation is a character $`(\det u_2)^a(\det u_3)^b`$ for integers $a,b$. The two central weights on the three summands are $(1,0),(0,1),(2a,3b)$. A unit vector spanning the moving line has weights averaged with its squared norms in the summands. To retain $(2a,3b)$ with any nonzero visible component, that vector of weights must lie on the segment from $(1,0)$ to $(0,1)$. No such integer pair exists. Hence the line is fixed and the old cancellation still holds.

Even for arbitrary $h$, if **all** hidden states carry the trivial $K'$ representation, the two central expectations of $P$ are nonnegative and zero at rest. They count total overlap with the visible summands. Thus $P$ is fixed in this case as well. These statements concern flat projection models with the stated actual unitary representations.

## 2. A minimal extension from the ABC decomposition

Recall $`\mathcal H=V_1\oplus V_7\oplus(V_8\otimes M_2)\oplus(V_{48}\otimes M_3)`$, with $`V_j`$ the branch irreducibles and $`M_j`$ their multiplicity spaces. The original register $D$ contains one copy each of $`V_8^*`$ and $`V_{48}^*`$. Add just one more $`V_8^*`$. The joint states fixed by all branch moves now form

```math
M_2\oplus M_3\oplus M_2 .
```

The two doublets transform by the same $`u_2`$. This is minimal among enlargements of $D$ on which the original commutant acts trivially. Fewer than eight new register dimensions can contribute only the branch types $`V_1,V_7`$ to the invariant sector, both neutral under $K'$. Branch types absent from $`\mathcal H`$ contribute nothing. The full commutant's two additional scalar factors act trivially in the chosen seven-state sector.

Treat the two doublets together as $`\mathbb C^4`$. In them move the first doublet to the graph with orthonormal frame

```math
E(T)=\frac{1}{\sqrt{1+r^2}}\begin{pmatrix}I\\T\end{pmatrix},
\qquad
T=\begin{pmatrix}a&b\\-\bar b&\bar a\end{pmatrix},
\qquad r^2=|a|^2+|b|^2.
```

The orthogonal doublet is hidden. Conjugation $`T\mapsto u_2 T u_2^\dagger`$ preserves this real four-dimensional space because scalar phases cancel and the determinant-one part is a unit quaternion. The connection of the graph has zero trace since $`T^\dagger T=r^2 I`$ and $`\mathrm{tr}(T^\dagger dT)=d r^2`$. The visible space is the graph plus the fixed $`M_3`$. Permit any rank-two plane and its three-dimensional complement inside it. Such a split need not coincide with the graph.

The sum of the visible connection traces is the trace of the full visible connection in the adapted frame. Its determinant transport is trivial because the graph and fixed triplet supply a global frame with zero trace. Holding $T=0$ already gives all [original loops](../joint/README.md#3-how-the-loop-group-follows). Consequently the exact visible loop group stays $`S(U(2)\times U(3))`$. This is a statement about the entire settings space. Individual four-dimensional field examples below may have smaller holonomy.

If the added register is itself allowed to transform, two new branch-trivial channels suffice for this graph construction. Cancel the scalar action on $`V_1`$ with its inverse character on both channels, and multiply the second channel by $`\det u_2`$. The two hidden states now transform by $`\mathrm{diag}(1,\det u_2)`$. The transformation $`T\mapsto\mathrm{diag}(1,\det u_2)T u_2^\dagger`$ preserves the quaternionic form by direct multiplication. This alternative uses 58 register dimensions and a different symmetry assignment. Below we use the 64-dimensional choice.

## 3. Reproducing the excluded field exactly

Use real rotations inside these complex spaces. Write $`J=\begin{pmatrix}0&-1\\1&0\end{pmatrix}`$, $`R(\phi)=\exp(\phi J)`$. On $`0\lt x^1\lt x^3<1`$ put

```math
T=sR(x^2),\qquad \frac{s^2}{1+s^2}=\frac{x^1}{x^3}.
```

In the graph frame the connection is $J(x^1/x^3)dx^2$. Add one fixed vector of $`M_3`$ to this moving frame, forming a real three-frame. In it choose three orthonormal columns

```math
e_\theta=(c\cos\phi,c\sin\phi,-b),\quad
e_\phi=(-\sin\phi,\cos\phi,0),\quad
n=(b\cos\phi,b\sin\phi,c)
```

with $c=x^3$, $`b=\sqrt{1-c^2}`$ and $`\phi=x^4`$. The fine band contains $`e_\theta,e_\phi`$ and a second fixed vector of $`M_3`$. The coarse band contains $n$ and the last fixed vector. The coarse connection vanishes. In the fine pair $`e_\phi^T d e_\theta=c\,d\phi`$ and the projection of the graph rotation adds $c(x^1/x^3)dx^2$. The resulting fine connection and curvature are

```math
A_3=(J\oplus 0)(x^1dx^2+x^3dx^4),\qquad
F_3=(J\oplus 0)(dx^1\wedge dx^2+dx^3\wedge dx^4).
```

A constant unitary diagonalizes $J$ to $`\mathrm{diag}(i,-i)`$. Hence this is precisely the [previously excluded example](../joint/README.md#4-a-field-configuration-the-detector-cannot-generate), including its nonzero four-form

```math
\mathrm{tr}(F_2\wedge F_2)+\mathrm{tr}(F_3\wedge F_3)
=-4\,dx^1\wedge dx^2\wedge dx^3\wedge dx^4 .
```

**Why one hidden line can look sufficient.** In a fixed real calibration, replace the graph doublet itself by the same spherical tangent pair formula in $`M_2`$ plus one real-moving hidden line, this time with $c=x^1/x^3$ and $`\phi=x^2`$. Its connection is again $J(x^1/x^3)dx^2$. The remaining steps are identical. Rotating the entire program by a constant unitary transports this result. Allowing that orientation to vary independently during a loop would require the orbit directions in section 1, where the one-line construction fails.

## 4. What adding dynamics achieves

One possible dynamics for the projector fields is the pullback of the gauge action $`-\sum_{a=2,3}\int\mathrm{tr}(F_a\wedge *F_a)`$ for a prescribed flat metric. The example in section 3 has constant commuting curvature. Therefore $`D_{A_a}*F_a=0`$. The first variation already vanishes for every compactly supported connection variation, so it vanishes for the smaller class induced by projector variations. This is a local solution under that added action. No finite total action on infinite flat space is assumed.

A different test uses **only the graph doublet** for the coarse band and fixes the entire fine triplet. Write $a=x^1+i x^2$, $b=x^3+i x^4$ and take the standard orientation. Then

```math
F_2=\frac{dT^\dagger\wedge dT}{(1+r^2)^2},\qquad
\mathrm{tr}(F_2\wedge F_2)=
\frac{48}{(1+r^2)^4}\,dx^1\wedge dx^2\wedge dx^3\wedge dx^4 .
```

With the Euclidean metric $`*F_2=-F_2`$. The Bianchi identity then implies the Yang–Mills equation. The integral of the trace four-form divided by $`8\pi^2`$ is one, using the radial integral $`\int_0^\infty r^3(1+r^2)^{-4}dr=1/12`$. The hidden complement carries the opposite density here. This is the established quaternionic Hopf geometry of the basic instanton, as in [Landi, section 5](https://arxiv.org/pdf/math-ph/9812004#page=16). For its relation to non-Abelian quantum holonomy see [Demler and Zhang](https://arxiv.org/abs/cond-mat/9805404).

On the round unit four-sphere the graph projector extends smoothly across infinity. In its four-dimensional block write $`P=(I+\sum_{j=1}^5 n_j\Gamma_j)/2`$ with $n=(2x,1-r^2)/(1+r^2)$ and the constant Clifford matrices exhibited in the [check](check_extension.py). Each coordinate has $`\Delta n_j=-4n_j`$. Hence $`[P,\Delta P]=0`$. This is also stationary for the ordinary projector energy $`\int\mathrm{tr}(dP\wedge *dP)`$, since an infinitesimal projector variation is a commutator with $P$. The complement satisfies the same equation. These examples use specified actions, coordinates and metrics. They derive no gravitational degrees of freedom.

## 5. How many curvature components can vary at one point?

There are six coordinate two-planes and 12 real Lie algebra components, giving 72 entries. The following rank test concerns *all possible local derivatives of settings* at one point. It keeps the orthonormal visible frames available for reporting components. No gauge fixing across a neighborhood is required.

In those frames let $S$ be the $`5\times 2`$ isometric inclusion of the graph doublet. Let $`T_i`$ denote the tangent maps from that doublet into its hidden complement and $`B_i`$ the off-diagonal maps from the coarse to the fine band inside the visible bundle for directions $`i=1,\dots,4`$. Write $`\mathrm{skew}(M)=M-M^\dagger`$ and let $`\mathrm{blocks}`$ keep the two diagonal blocks. The projected curvature is

```math
(F_{2,ij},F_{3,ij})=
\mathrm{blocks}\big(S\,\mathrm{skew}(T_i^\dagger T_j) S^\dagger\big)
+\big(\mathrm{skew}(B_i^\dagger B_j),\mathrm{skew}(B_i B_j^\dagger)\big).
```

This follows by projecting first to the five-plane, then to each band. Each $`B_i`$ can be chosen independently because the internal split is arbitrary. The inclusion $S$ can be any orthonormal pair by choosing the split and adapted frames. A prescribed determinant convention can be restored by a common phase, which cancels in this formula.

### Undeformed graph

The $`T_i`$ are arbitrary quaternionic matrices, since in graph coordinates the normal derivative is $dT/(1+r^2)$. We have 16 real variables for the isometry $S$, 16 for the four quaternionic matrices, and 48 for the four complex $`3\times2`$ matrices $`B_i`$. Nine continuous directions leave the formula unchanged.

* Multiply every $`T_i`$ on the left by the same unit quaternion. This gives three directions.
* Multiply every $`T_i`$ on the right by the same unit quaternion $v$ and replace $S$ by $Sv$. This gives three more.
* Multiply the first two rows and last three rows of $S$ by two independent common phases. Multiply all $`B_i`$ by another phase.

On a dense open set these directions are independent. For example, when the $`T_i`$ span the quaternions, simultaneous left and right multiplication fixing them all has only a discrete kernel. The other phases are detected by nonzero row blocks and nonzero $`B_i`$. Thus the differential rank is at most $80-9=71$ there, and everywhere by continuity of minors. The code exhibits rank 71, so this is sharp.

### A deformation with rank 72

The missing direction is sensitive to how the graph moves. We give a second smooth covariant family in the **same seven-state model**, still using identical doublet actions. Away from coincident eigenvalues write $T=rW$ with $`W\in SU(2)`$ having eigenvalues $`\exp(\pm i\theta)`$, $`0<\theta<\pi`$. Set $p=r^2/(1+r^2)$ and $`y=\theta/2`$. On the two eigenlines the graph columns have two-copy amplitudes

```math
r_+=(\sqrt{1-p},e^{2iy}\sqrt p),\qquad
r_-=(\sqrt{1-p},e^{-2iy}\sqrt p).
```

Change only the minus column to use $`(p',y')=\Phi(p,y)`$ instead of $(p,y)$. Use an area-preserving map supported inside a small neighborhood of $`(1/2,\pi/4)`$, fixing that point, with derivative

```math
d\Phi=\begin{pmatrix}1&1\\1&2\end{pmatrix}
```

there. For existence, use centered coordinates $`u=p-1/2,v=y-\pi/4`$ and compose two time-one Hamiltonian flows with Hamiltonians $v^2/2$ then $-u^2/2$. Use $`\dot u=\partial_v H,\ \dot v=-\partial_u H`$. Multiply each Hamiltonian by a smooth cutoff equal to one near the origin, vanishing outside the chosen neighborhood. The two shears and their product retain the specified derivative at the center.

The change is equivariant under conjugation since the two eigenprojectors co-rotate. Near degeneracy and near rest the original graph is untouched. In a frame defined by the two spectral projectors the determinant connection has trace $`2i(p\,dy-p'\,dy')`$. Frame rotation terms cancel in the trace. This form is closed by area preservation and globally exact on the original $`\mathbb R^4`$ control space. Thus the visible determinant condition persists for all loops. Section 3 is still available by restricting $x^2$ away from the changed angles.

At the center use normalized orthogonal partners $`h_\pm=(-1,\pm i)/\sqrt2`$ to the two-copy columns. The normal derivatives $`h_\pm^\dagger d r_\pm`$ are $`dp+i\,dy`$ and $`dp'-i\,dy'`$. Since $`h_\pm=-r_\mp`$ there, the two off-diagonal entries from the moving eigenvectors are an arbitrary complex number $b$ and $`-\bar b`$. Each tangent matrix now has the form

```math
T_i=\begin{pmatrix}u+i v & b\\-\bar b &(u+v)-i(u+2v)\end{pmatrix},
```

with independent real $u,v$ and complex $b$ for each direction. The code obtains rank **72** for this choice. The submersion theorem gives an open set of attainable curvature values at a point. The deformation is an additional control choice. No conclusion about all possible field values follows from this local rank.

### Exact certificate

The [script](check_extension.py) fixes one rational isometry and samples the remaining parameters as specified integers. It spans the isometry tangents by the 25 anti-Hermitian generators acting from the left. Together with the 16 and 48 linear parameters this gives 89 directional derivatives of 72 outputs. Each separate dependence is quadratic. Subtracting values at opposite unit steps gives exactly twice the derivative, including for an ambient line tangent to the isometry manifold. The code clears the denominator $65^2$ and eliminates over the field of 1009 elements. A nonzero minor there is nonzero over the reals as well.

## 6. A differential obstruction survives

Even the rank-72 model has only 16 real setting functions, four for the graph and twelve for the internal split. In fixed spacetime coordinates the pair $`(F,D_\mu F)`$, with $`D_\mu`$ the internal gauge-covariant derivative, depends on the settings, their first derivatives and their symmetric second derivatives. A frame change at the point contributes at most twelve further parameters because both tensors transform by conjugation. The parameter count is at most

```math
16(1+4+10)+12=252.
```

A general connection permits $`72+4\cdot72-4\cdot12=312`$ independent entries of the same tensors. The last term is the Bianchi identity, one Lie algebra component per coordinate three-plane. To see sufficiency, prescribe antisymmetric $`F_{ji}`$ and $`G_{k,ji}`$ satisfying the cyclic Bianchi relation for $G$. Near zero take

```math
A_i(x)=\tfrac12 x^j F_{ji}+\tfrac13 x^j x^k G_{k,ji}.
```

This has $A(0)=0$ and direct differentiation yields the prescribed $F(0)$ and $`D_kF(0)=G_k`$. Thus the smooth map from the projector data misses a set of full measure in these 312 parameters. **At least 60 directions are missing** even allowing arbitrary frame choices. Full pointwise curvature rank is substantially weaker than reproducing general connections in a neighborhood.

### Does the obstruction still hold for solutions of Yang–Mills theory?

**Yes, even for analytic source-free fields in flat spacetime.** Imposing the field equation adds four independent conditions per Lie algebra component to the four Bianchi conditions on the 24 derivatives. In a frame at a single point they are

```math
G_{i,jk}+G_{j,ki}+G_{k,ij}=0,\qquad
\eta^{ij}G_{i,jk}=0,
\qquad G_{i,jk}=D_i F_{jk}.
```

The [code](check_extension.py) verifies rank eight and rank six on the time derivative columns. Thus the allowed data $(F,G)$ have dimension $12(6+24-8)=264$. To make this a test against actual solutions, we must show every allowed array occurs.

Work locally in temporal gauge $`A_0=0`$ and set $`A_i(0)=0`$. On the initial slice take the quadratic polynomial above with spatial indices only. It supplies every allowed spatial magnetic curvature and its spatial derivatives. Write $`E_i=F_{0i}`$. Prescribe analytic $`E_1,E_2`$ with the desired first spatial derivatives and prescribe $`E_3`$ on the plane $x^3=0$ with the desired tangential derivatives. The Gauss constraint is an ordinary differential equation along $x^3$,

```math
\partial_3 E_3=-[A_3,E_3]-D_1 E_1-D_2 E_2 .
```

It supplies exactly the remaining normal derivative required at the origin. Evolve the analytic data by $`\partial_t A_i=E_i`$ and $`\partial_t E_i=\sum_j D_jF_{ji}`$. After substituting for $E$ this is a system solved for the second time derivatives of $A$, so Cauchy–Kowalevski gives a local analytic solution. Gauss propagates since $`\sum_i[E_i,E_i]=0`$ and $`\sum_{i,j}D_iD_jF_{ji}=\tfrac12\sum_{i,j}[F_{ij},F_{ji}]=0`$. The evolution and Bianchi equations determine the six time derivatives per component at the origin, matching the given array. For a related local theory in temporal gauge see [Tao](https://arxiv.org/abs/math/0005064). The analytic local construction above does not need a small-data estimate.

The 252-parameter detector map therefore misses almost every allowed point-and-derivative array even within the **264-dimensional solution data**. For instance, projecting its image onto this linear space cannot increase its dimension. The deficit is at least **12**, regardless of any further equations placed on the detector. Under this first-order pullback architecture at least 17 setting functions would be necessary to pass this particular test. Sufficiency is open. This does not constrain the larger [36-setting comparison law](../geometry/local.md).

## 7. What is preserved?

Use three projectors $`P_0,P_1,P_2`$ for the coarse, fine and hidden outcomes. On a fresh three-level flag implement $`\sum_{j=0}^2 P_j\otimes X^j`$ where $X$ cycles the flag. Orthogonality and completeness give an exact unitary at any finite step. A neutral flag and co-rotating settings preserve covariance. The [quantum orientation construction](../joint/interferometer.md) applies with these three outcomes, using the symmetry action on the enlarged space. Within the branch-invariant sector all three ABC moves are trivial. Extend gates by the identity on its orthogonal complement.

With coherent access to every participating register, the whole sequence has an inverse. Tracing out the flags removes coherence between outcomes. An arbitrary initial 168-state record still needs an encoding into the branch-invariant sector. The [scale readout limits](../paths/README.md) continue to apply.

Run **python3 extension/check_extension.py** from the repository root. See the [expected output](results.txt) for the independent graph, curvature rank, exact rational field and unitary checks.
