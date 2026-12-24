# Can an oriented area give a fourth coordinate?

[Integer checks](check_area.py) · [Expected output](area_results.txt)

There is a route to a real cone with three space dimensions and one time dimension using two independently variable columns. It has a specific cost. The modular square test that oriented [single-column pulses](window.md) at seven fails here at **every** odd prime, even with the smallest possible nonzero height.

## 1. A missing sign

Write $q$ for any odd prime power. A primitive column $u$ modulo $q$ has a unit entry. Its triple determines $uu^T$ and hence $u$ up to sign. Extend $u$ to an invertible matrix $U=(u,v)$. The reflection

```math
 g=U\begin{pmatrix}1&0\\0&-1\end{pmatrix}U^{-1}
```

belongs to the [finite branch group](README.md) since its determinant is $-1$. It fixes $uu^T$ and also $vv^T$. Thus **any** extra coordinate required to transform as $z\mapsto(\det g)z$ on a single triple, or on such an ordered pair of separately unsigned triples, must satisfy $2z=0$. It vanishes with real values or odd modular values. This argument also works simultaneously at multiple odd primes by the Chinese remainder theorem. It concerns the area transformation law, not arbitrary nonlinear encodings.

A correlated third record $(u+v)(u+v)^T$ resolves the relative sign of a basis pair. Indeed the two candidate records differ by $2(uv^T+vu^T)$, nonzero in that basis. A simultaneous sign flip preserves the area. A single word applied to a fixed pair still preserves its area up to sign. In particular, a fixed integer pair has area tending to zero after division by an unbounded scale when using exact integer word images.

## 2. Adding independently variable pairs

Keep the relative sign and form the pulse

```math
 S=UU^T=uu^T+vv^T,\qquad z=\det U.
```

Then $S\mapsto gSg^T$, $z\mapsto(\det g)z$ and $\det S=z^2$. The first coordinate $S$ is symmetric. Put $t=(S_{11}+S_{22})/2$, $x=(S_{11}-S_{22})/2$ and $y=S_{12}$. Over the reals these pulses satisfy

```math
 t\ge 0,\qquad t^2=x^2+y^2+z^2.
```

Their closed conic hull for integer pairs is exactly $t\ge\sqrt{x^2+y^2+z^2}$. Every point on the future boundary has $S$ positive semidefinite and can be represented by its positive square root $U$, reflecting one column if the determinant sign requires it. Approximate $U$ by rational matrices and clear denominators, since the pulse scales quadratically. Each interior point lies between two opposite spatial directions on the boundary at the same $t$. Even requiring both columns to be primitive modulo all odd primes does not change this closure. The two lengths and directions can be adjusted independently as follows.

**Primitive pair approximation.** For a real matrix $U$ and a large scale $R$, approximate its four entries times $R$ within $O(\sqrt R)$ by two primitive columns, independently. In a square of $h\times h$ consecutive integers with $h$ of order $\sqrt R$, pairs sharing a prime $p\le h$ occupy at most

```math
 \sum_{p\le h}(h/p+1)^2\le h^2\sum_{n\ge2}n^{-2}+O(h\log h)
```

positions. The coefficient of $h^2$ is strictly less than one by comparison with the telescoping sum of $1/(n(n-1))$. Exclude any zero first entries at cost $O(h)$. A nonzero first entry of size $O(R)$ has at most a bounded number of prime factors above $h$, each excluding at most one second entry. This costs another $O(h)$. The same argument works in an odd-by-odd grid of step two since the count applies to odd primes there. Hence one may use primitive odd-odd columns from the reversible integer orbit. Indeed swaps, sign changes and even shears reduce each such column by nearest even multiples to equal absolute coordinates, necessarily one. Rescale the resulting pulses by $R^2$.

There is a choice here. With $J=\begin{pmatrix}0&1\\-1&0\end{pmatrix}$ the ordinary real matrix $S+zJ$ transforms by the same congruence. Its determinant is $\det S+z^2$, of signature $(2,2)$. Using $S+izJ$ instead gives $\det S-z^2$, as in the [Hermitian construction](../metric/first_order.md). In fact the full space of branch-invariant real quadratic forms on these four coordinates is

```math
 Q=\lambda\det S+\mu z^2.
```

To see this, write $(a,b,c)=(S_{11},S_{12},S_{22})$. Invariance under all integer powers of the lower and upper even shears extends to real shear parameters by polynomial identity. These shears generate the diagonal scalings $\operatorname{diag}(r,1/r)$ for $r$ nonzero. Indeed an upper shear with parameter $r$, a lower shear with parameter $-1/r$ and the same upper shear multiply to $\operatorname{diag}(r,1/r)J$. Take $r=1$ to obtain $J$ itself. Weight zero under these scalings leaves only $ac,b^2,bz,z^2$. A lower shear of parameter $h$ replaces $b$ by $b+ha$ and $c$ by $c+2hb+h^2a$, forcing the coefficients of $ac,b^2$ to be opposite and that of $bz$ to vanish. The requirement that even the identity pulse be null fixes $\mu=-\lambda$. Thus the pulse law together with nullity selects a Lorentz quadratic up to scale. Branch covariance alone permits all coefficient choices. There is no branch mixing of the area coordinate with the other three.

[One independent move](framecost.md) quantifies the price of retaining the two-column information.

## 3. The modular sign test fails even at height one

Use the same two-column polynomial pulse law modulo $q$ and take short primitive centered lifts of the **output**. The identity frame gives $(I,1)$. There always exist $a,b$ with $a^2+b^2=-1$ modulo $q$. Modulo $p$, the sets of squares and of minus one minus squares both have cardinality $(p+1)/2$, so they intersect. At least one coordinate is a unit and its derivative is a unit, allowing each successive digit to be lifted. Consequently

```math
 V=\begin{pmatrix}a&-b\\b&a\end{pmatrix},
 \qquad VV^T=-I,\qquad \det V=-1\pmod q.
```

This gives $(-I,-1)$. Both outputs are primitive at height one, with invertible input frames. Both are even in the common branch orbit of the identity frame modulo $q$. The two pulses form a loop at every depth. This includes $p=7$, where one can take $a=3$, $b=2$ at the first digit. Real positivity above comes from taking actual integer input columns before evaluating the quadratic law. Recovering it from the short modular output alone fails.

Even with a relative sign, passing to the pulse forgets information. Right multiplication by a rotation preserves both $S$ and $z$. For example, the identity and $J$ have different ordered columns and equal outputs at every odd modulus. Additional records must be retained for lossless pair reconstruction.
