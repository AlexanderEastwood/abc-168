# A curvature criterion without choosing a light ray

In the [Clifford sector](geodesic.md#1-affine-coordinates) a local observer can test the hypothesis behind the classification using Ricci and its **first derivative**. There is also an equivalent test on a transverse Hessian. Both statements are on open sets. A single zero at one event is insufficient.

Keep the positive couplings, scalar strain $`g^{-1}|_{dx,dy}=p^{-1}I`$ and the Einstein–Hopf equations, allowing $`\Lambda`$. Let $`\mathcal V=\ker Q`$ be the Lorentzian two-plane field tangent to the setting fibers and $`\mathcal H=\mathcal V^\perp`$. Put
```math
E_i=p g^{-1}dx^i,\qquad C=\sigma+\gamma/p,\qquad z=C^{-1/2}.
```
Then $`g(E_i,E_j)=p\delta_{ij}`$. There is no initial assumption of spacetime symmetry, integrability of $`\mathcal H`$ or geodesic null lines. The following are equivalent on an open set.

1. The scalar curvature is constant along $`\mathcal H`$, meaning $`E_i p=0`$ for both indices.
2. The restriction of the spacetime Hessian $`\nabla^2 z`$ to $`\mathcal H`$ is pure trace.
3. On a dense open subset, locally at least one null line in $`\mathcal V`$ is geodesic, allowing reparametrization.

Indeed scalar curvature is $`4\Lambda+2\kappa\sigma/p`$ and the upper Ricci eigenplane is $`\mathcal H`$. Thus the first criterion only uses metric and Ricci data with first derivatives. It does not require knowledge of the coupling values to test vanishing.

## 1. The vertical shape operators

Use $E,F$ for any constant oriented rotation of $`E_1,E_2`$. Write $V$ for vertical projection, $`P=V\nabla p`$, $Z=[E,F]$. The bracket is vertical since the coordinates $x,y$ have constant derivatives along $E,F$. For a vertical vector $U$ define
```math
B_E U=V\nabla_U E,\quad l_E=\mathrm{tr} B_E,\quad
B_E^\circ=B_E-\tfrac12 l_E I .
```
The operator is self-adjoint since vertical fields bracket to vertical fields. By the setting flux equation $`\mathrm{div}((C/p)E)=0`$. The horizontal contribution to $`\mathrm{div} E`$ is $`E\log p`$ by the Koszul formula, so
```math
l_E=-E\log C=2 E\log z .
```
Also $`\nabla_E E`$ has vertical part $-P/2$, independent of the constant rotation. This proves the implication from 1 to 2.

Here is the identity needed for the converse. At each point the quantity
```math
\boxed{\mathrm{Ric}(E,E)+\mathrm{tr}((B_E^\circ)^2)
        +\frac2z\nabla^2 z(E,E)}
```
is independent of the constant rotation.

For verification let $`D_X U=V\nabla_X U`$, and let $G$ be the horizontal part of $`\nabla_E E`$. The Koszul formula gives
```math
V\nabla_E F=Z/2,\qquad
\nabla_U E=B_E U+\frac{U(p) E-g(U,Z)F}{2p}.
```
For the second identity use that $[U,E]$ is vertical. With curvature $`\mathrm{Riem}(U,E)=[\nabla_U,\nabla_E]-\nabla_{[U,E]}`$ this gives
```math
V\mathrm{Riem}(U,E)E=
B_G U-\tfrac12 D_U P-(D_E B_E)U-B_E^2 U
 +\frac{U(p)P+g(U,Z)Z}{4p}.
```
Here $`D_E B_E`$ differentiates the endomorphism field attached to the fixed choice of $E$. In particular the commutator term uses $`[U,E]=B_E U-D_E U`$. The vertical trace thus depends on the chosen direction only through
```math
l_G-E l_E-\tfrac12 l_E^2-\mathrm{tr}((B_E^\circ)^2).
```
The notation $`B_G,l_G`$ means pointwise linear extension in the horizontal argument. The purely horizontal curvature contribution to $`\mathrm{Ric}(E,E)`$ is independent of direction by the curvature symmetries in two dimensions. Finally $`l_G-E l_E-l_E^2/2=-2(EEz-Gz)/z`$, which differs from $`-2\nabla^2 z(E,E)/z`$ by a term independent of direction. This proves the identity.

## 2. Why the Lorentzian signature matters

Einstein gives isotropic Ricci on $`\mathcal H`$. If criterion 2 holds then $`\mathrm{tr}((B_E^\circ)^2)`$ is independent of the direction of $E$. In a vertical null frame a self-adjoint trace-free operator has matrix
```math
\begin{pmatrix}0&b\\ c&0\end{pmatrix}.
```
Its squared trace form is $2bc$, of signature $(1,1)$. The two operators for $`E_1,E_2`$ are orthogonal in this form and have the same squared norm. They must therefore be null and contained in a common null line of the operator space, unless both vanish.

Where either operator is nonzero the same off-diagonal slot is zero for both throughout a small neighborhood. Take a smooth common null kernel direction $k$ there. If both operators vanish on an open set, use either vertical null line. Since $`g(\nabla_k k,E)=-g(k,B_E k)=0`$, the acceleration of $k$ is vertical. Orthogonality to $k$ in the Lorentzian two-plane makes it proportional to $k$. These neighborhoods form a dense open subset, proving 3.

For the final implication apply [the twisting calculation](geodesic.md#3-the-remaining-geometry) wherever the chosen line has nonzero twist and [the null foliation calculation](null.md) on the interior of its zero-twist set. In every case $`E_i p=0`$. This proves criterion 1 by continuity from a dense set. When $`\Lambda\ge0`$ the [Killing-field extension argument](geodesic.md) therefore works without choosing a single geodesic line consistently across patches. It uses just the dense collection of local forms.

This does not show that criterion 1 holds for every scalar strain solution. It identifies exactly what a counterexample to the local geodesic classification must violate on some open set.

There is also a [second-order obstruction to small angular twists](harmonic.md) near a warped metric. See the restrictions on [two commuting fiber symmetries](fibers.md) and [variation along a single setting axis](transverse.md).

Run `python3 -I -B metric/check_criterion.py` for [tests of the curvature identity and null operators](check_criterion.py) and the [recorded results](criterion_results.txt).
