# The same cubic torus, rotated

[Exact checks](rotation.py) · [Output](rotation_results.txt) · [Frequency criterion](lattices.md)

Changing only the orientation of the frequency lattice $B^{-1}\mathbb Z^3$ already realizes both extreme losses at this fixed anisotropic background. In fact the orientations attaining each endpoint are dense in $\mathrm{SO}(3)$. The Euclidean lengths and multiplicities of all frequencies are unchanged. The rotation is relative to the fixed eigendirections. Rotating the lattice and the background together would keep the estimates unchanged.

Let $a=\sqrt[3]{2}$ and $d=1+2a+a^2$. Take
```math
 B=\frac1d
 \begin{pmatrix}
  1-2a+a^2 &4&2a^2\\
  4&1+2a-a^2&-2a\\
  -2a^2&2a&1-2a-a^2
 \end{pmatrix}.
```
The [check](rotation.py) verifies $B^T B=I$, $\det B=1$, and that each column of $d B$ is $C_i(1,a,a^2)^T$ for a nonsingular integer matrix $C_i$. For a nonzero integer point $m$, the vector $\operatorname{adj}(C_i)m$ is also a nonzero integer point and has norm comparable to $\|m\|$. The [cubic norm argument](lattices.md) gives distance at least $c\|m\|^{-1/2}$ from this transformed point to the line through $(1,a,a^2)$. The adjugate maps the original column line onto that line and changes distances by at most a fixed factor. Therefore the distance from $m$ to each column line is at least $c'\|m\|^{-1/2}$. This proves attainment of loss $5/2$.

For any rational rotation $Q$, the columns of $QB$ have the same property by clearing denominators of $QC_i$. Rational rotations are dense. Indeed any rotation is a rotation about a real axis by an angle $\theta$. For $|\theta|<\pi$ it has the form
```math
 \frac{(1-|v|^2)I+2vv^T+2[v]_\times}{1+|v|^2}
```
with $v$ the unit axis multiplied by $\tan(\theta/2)$ and $[v]_\times x=v\times x$. This formula fixes the axis and acts by the half-angle sine and cosine formulas on the perpendicular plane. Approximate $v$ by rational vectors, and approximate half-turns by smaller rotations first. Thus the rotations $QB$ realizing $5/2$ are dense. The rational rotations $Q$ themselves give loss five since all their columns are rational. In particular there is a nonzero multiple of the second axis in the frequency lattice.
