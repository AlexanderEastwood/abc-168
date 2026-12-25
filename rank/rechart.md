# Verifying a change of frame at one event

[Exact rechart test](rechart.py) · [Output](rechart_results.txt) · [Polynomial test](phases.py) · [Output](phases_results.txt)

The order-of-vanishing argument uses a different constant chart at each event. A time-dependent coordinate change inserted into the field equations would add derivatives of the chart and could affect the test.

Fix a positive diagonal matrix $D=\operatorname{diag}(h_i)$ and $m=\det D$. Use spatial coordinates $y'=Dy$ and canonical time $t'=m t$, allowing arbitrary shifts of the origin. The spatial connection, electric field and wave covector change to

```math
 X'=D^{-1}X,\qquad E'=DE/m,\qquad k'=D^{-1}k.
```

Primes in this note denote changed frames. The field $E$ is a vector density. On each 18-column sector write $T$ for the corresponding change of perturbations, multiplying each spatial row by $1/h_i$ or $h_i/m$ respectively. The cross product identity $(D^{-1}p)\times(D^{-1}q)=D(p\times q)/m$ gives $B'=DB/m$ and the cofactor rule gives $\operatorname{cof}(E')=D^{-1}\operatorname{cof}(E)/m$. Thus $t'=mt$ restores unit densitized lapse.

Let $C$ consist of the canonical rows, $R$ of the six metric rows and $W$ the evolution operator, using the ordering in [the transport calculation](transport.py). Define

```math
 L_C=\operatorname{diag}\left(
 \frac1m,\frac1m,\frac1m,
 \frac{h_1h_2}{m^2},\frac{h_1h_3}{m^2},\frac{h_2h_3}{m^2},\frac1{m^2}\right),
 \qquad
 L_R=\operatorname{diag}_{i\le j}(h_i h_j/m^2).
```

The script verifies the following identities symbolically on arbitrary diagonal backgrounds, without a determinant restriction. Write $R_1=\partial_tR+RW$ for the first derivative of the measured residual.

```math
 W'T=TW/m,\quad C'T=L_CC,\quad R'T=L_RR,\quad
 R'_1T=L_RR_1/m .
```

They also hold in the conjugate sector by substituting $-k$. Since both sectors have the same row weights, subtracting their symmetric rows respects the transformation. At a positive event take $D$ equal to the diagonal background $X$ at that event. When the event varies, the frozen-frame identities are pointwise identities in smooth, invertible matrices. In particular, a transported basis in the original chart becomes a smooth, invertible basis after pointwise application of $T$. The transformed residuals have the same vanishing order. This assertion makes no claim that a pointwise transformed solution evolves by the time-dependent $W'$ alone.

For a fixed chart the same calculation gives $R'_j T=L_R R_j/m^j$ at every derivative order. Apply the transformed time derivative to the preceding formula, use $\partial_{t'}=m^{-1}\partial_t$ and $W'T=TW/m$, and recall that $T,L_R,m$ are constant for this calculation. Simultaneous proper signed permutations of spatial and internal frames preserve cross products and cofactors and can put distinct diagonal entries in any prescribed order.

## Independent determinant audit

For the triaxial, full-support case, the polynomial test checks the substitution with three independent formal radicals $r_i^3=u+d_i$. The resulting nine monomials use the distinct powers $r_i,r_i^2,r_i r_j$ for $i\lt j$. Each coefficient is polynomial of degree at most two in $u$. If $d_i$ is the smallest diagonal entry, expansion at $u=-d_i$ separates the unique $r_i^2$ term. Its coefficient is $K_i^4(d_j-d_\ell)^2(u+d_i)^2$. All other terms are analytic in $u+d_i$ or $r_i$ times an analytic function there. The term of order $8/3$ therefore persists under every cube-root phase choice. Multiplying the 27 expressions gives a nonzero polynomial, since the product is invariant under independent multiplication of the formal radicals by cube roots of unity. Its degree is at most $27(2+2/3)=72$. At a positive event every branch is analytic, so the vanishing order of any one branch cannot exceed this degree.
