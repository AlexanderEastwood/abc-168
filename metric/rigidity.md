# One Hopf gauge field determines the setting at rank three and above

How much information is available if we retain directions and can compare measurements at neighboring points? For smooth settings on a connected four-dimensional region suppose the derivative of the setting $`\Phi`$ into the oriented unit four-sphere has rank at least three. **One of the two labelled Hopf gauge fields determines $`\Phi`$ up to a single rotation in $SO(5)$.** It suffices to know two tensor fields, with all spacetime indices left free,

```math
G(ab,cd)=\langle F_{ab},F_{cd}\rangle,\qquad
L(X;ab,cd)=\langle(\mathcal D_X F)_{ab},F_{cd}\rangle.
```

Use either the coarse field throughout, or the fine field throughout including its spectator. The inner product is $`-\mathrm{tr}`$ of a product. Use the gauge derivative and any fixed torsion-free derivative on the domain, such as ordinary differentiation in chosen coordinates. Changing the latter adds known terms built from $G$. The theorem compares settings at the same labelled points. It assumes the [quaternionic Hopf construction](winding.md#1-the-consistent-four-dimensional-space-of-settings). **No Einstein equation or spacetime metric is needed.** Conversely, rotations in $SO(5)$ preserve both tensors by metric and orientation invariance and parallelism of the curvature map. This recovers a positive internal geometry. It does not manufacture a Lorentzian spacetime metric.

In the [rank-three wave](silent.md#3-rank-three-with-nonzero-gauge-intensity), every fully contracted polynomial scalar misses a freely specifiable function. The tensors here do recover it up to the stated equivalence. For background on a different full-rank metric construction using definite connections, see [Fine, §2](https://arxiv.org/pdf/1111.5005#page=11). Here the three-dimensional image case is essential.

## 1. Recover all inner products from areas

Write $`V_a=d\Phi(a)`$ and $`Q(a,b)=V_a\cdot V_b`$. With $`\epsilon=-1`$ for coarse and $+1$ for fine, the [block identity](winding.md#2-which-part-of-the-curvature-does-gravity-see) gives

```math
2G(ab,cd)=Q(a,c)Q(b,d)-Q(a,d)Q(b,c)
+\epsilon\,\mathrm{vol}_4(V_a,V_b,V_c,V_d).
```

Take a triple of directions with independent images. Its cyclic pairs $(23,31,12)$ give a positive definite matrix $C=2G$ restricted to these pairs. Conversely positivity detects such a triple. The four-volume drops out on a triple, so $C$ is the cofactor matrix of the three-by-three Gram matrix $`Q_3`$. Thus

```math
Q_3=\sqrt{\det C}\ C^{-1}.
```

Choose linear combinations $`e_i`$ of the directions giving orthonormal images $`E_i`$. For any fourth direction $u$, and distinct $i,j$ in this triple,

```math
Q(u,e_i)=2G(uj,ij),\qquad Q(u,u)=2G(uj,uj)+Q(u,e_j)^2 .
```

Here indices denote the $`e_i`$. Polarization recovers every entry. The volume term in the first identity is now determined separately. In particular it detects the orientation at full rank. The construction needs no choice of a spacelike three-plane. With only two independent images the area of a parallelogram is insufficient to determine its shape. In [a torus example](torus.md), even complete paired transport and the gravitational metric fail to identify the setting at rank two.

## 2. At rank three a derivative measures the bending

Work first on an open rank-three patch. Choose $`e_1,e_2,e_3`$ smoothly as above. Complete $`E_i`$ by the oriented unit normal $N$ within $`T_\Phi S^4`$. Put

```math
H(X,Y)=\nabla^{S^4}_X(d\Phi(Y))-d\Phi(\nabla_XY).
```

This is symmetric by torsion freedom. Differentiating $Q$ and using symmetry gives the tangential components even when $Q$ is singular,

```math
2\langle H(X,Y),V_Z\rangle=
(\nabla_XQ)(Y,Z)+(\nabla_YQ)(Z,X)-(\nabla_Z Q)(X,Y).
```

To obtain the remaining component, differentiate the curvature. The Hopf bivector maps are parallel by the [metric and torsion-free block connection](silent.md#2-rank-two-for-arbitrary-positive-couplings). Thus in the first slot of $L$ the differentiated bivector is $`H(X,e_i)\wedge E_j+E_i\wedge H(X,e_j)`$. For cyclic $i,j,k$, pairing with $`E_i\wedge E_k`$ yields

```math
2 L(X;ij,ik)=\langle H(X,e_j),E_k\rangle+
\epsilon\,\langle H(X,e_i),N\rangle .
```

In particular $`\mathrm{vol}_4(N,E_j,E_i,E_k)=+1`$. This recovers the normal derivative of each $`E_i`$ along every direction. One band suffices because the tangential term is already known.

To integrate, use the orthonormal frame $`(\Phi,E_1,E_2,E_3,N)`$ in $`\mathbb R^5`$. The components of $`d\Phi`$ are given by $Q$. Those of $`dE_i`$ follow from $H$ and $`d\Phi(\nabla_X e_i)`$, with radial component $`-Q(X,e_i)`$. Orthogonality gives $dN$. Thus the skew connection matrix of this frame is determined. For two settings giving the same data, the two frames satisfy the same first-order system. Their ratio is a constant orientation-preserving rotation.

These arguments are uniqueness statements for data known to arise from a Hopf setting. Arbitrary input tensors need not integrate to such a frame.

## 3. Rank changes and global alignment

On a full-rank patch the two maps giving the same $G$ are local isometries from the same $Q$ to the sphere, with matching orientation. Align the value and derivative at one point. Great circles with given initial data are unique, so the maps agree near that point after one rotation. No derivative field $L$ is needed here.

If rank varies between three and four, the triple frame still gives a unique smooth rotation between the two settings at every point. It is independent of the triple. Indeed $Q$ fixes the coordinates of every image in the triple, while the signed volume fixes its component in the remaining direction. On rank four and on the interior of rank three the rotation is locally constant by the two arguments above. These open sets have dense union. Its derivative therefore vanishes everywhere and connectedness gives one global rotation.

More generally it suffices that at each point some three-by-three minor of $Q$ has a nonzero derivative of some finite order, allowing order zero. This condition implies that the rank-at-least-three set is dense. At every point the value of $`\Phi`$ and its partial derivatives of all orders span at least four ambient dimensions. Otherwise every derivative of every four-vector $`\Phi\wedge\partial_i\Phi\wedge\partial_j\Phi\wedge\partial_k\Phi`$ would vanish, hence all three-by-three minors would vanish to infinite order by taking inner products. Choose four independent derivative columns, including order zero if needed. Orthonormalize and complete by orientation. The same columns are independent for the second map by continuity of their Gram matrix from the dense set, where local constancy of the rotation identifies every derivative. The resulting rotation is smooth locally, equals the already determined rotation on the dense open set, and thus has zero derivative. Local choices agree by density. This includes analytic settings on a connected region with rank at least three somewhere.

## 4. What a loop instrument would have to retain

Knowing traces of transports around all labelled closed paths in one band supplies these data. For a small oriented coordinate parallelogram of side scale $s$ the transport is $`I-s^2 F_{ab}+O(s^3)`$ in the convention $d+A$. This follows by expanding the four sides in a frame with $A=0$ at the base. For two loops with transports $U,V$ based at the same point form

```math
-\mathrm{tr}[(U-I)(V-I)]
=-\mathrm{tr}(UV)+\mathrm{tr}U+\mathrm{tr}V-\mathrm{tr}I .
```

All terms are available using the two loops and a concatenation. Dividing by the product of their signed areas and shrinking them recovers $G$ for the specified directions. Here area means the coordinate scale squared in the chosen ordered pair. To get $L$, move one loop a short distance along $X$, carrying its axes by the chosen domain connection. Base it at the original point via the outgoing connector and its reverse. Take the small-loop limits first and differentiate the resulting inner product in connector length. The conjugation by the connector gives precisely the gauge covariant derivative.

Thus unrestricted loop data in one band suffice. This proof assumes ideal resolution. It gives no finite noise guarantee. A trace of each isolated loop without the concatenated comparisons would not supply the displayed formula directly.

## 5. Reproduction

Run `python3 -I -B metric/check_rigidity.py`. The [script](check_rigidity.py) checks the inverse from cyclic pairs, orientation sign and normal reconstruction in both bands with rational examples and a continuum of rank-two shapes sharing the same area. See the [output](rigidity_results.txt). The moving-frame argument above establishes the global statement.
