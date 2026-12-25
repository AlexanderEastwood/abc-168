# Gauge transport at all derivative orders

[Symbolic check](transport.py) · [Output](transport_results.txt)

This argument applies to the fixed-multiplier, linearized Fourier equations in [the audit](ranks-review.md). It uses the same transcription. It avoids the need to infer closure from a smeared bracket. It establishes neither the completeness of the transcribed constraints nor a nonlinear mode count.

Write the positive diagonal background entries as $x_i,e_i$ for $X,E$, with $\prod_i e_i=(\prod_i x_i)^2$. Put $q_i=e_i x_j x_l$ and $h_i=e_j e_l$, where $j,l$ are the two indices other than $i$. Let $Q=\operatorname{diag}(q_i)$. Fix a real wave vector $k$. In the doubled Fourier system of [the rank code](ranks.py) write $W$ for the evolution matrix and $G$ for [the ten generator columns](gauge.py), evaluated along the evolving background.

Denote the columns by $R_i,\bar R_i$ for the Gauss generators, three vector columns and a lapse column $H$. Reorder the vector columns as $D_1=D_{23}, D_2=-D_{13}, D_3=D_{12}$. The symbolic check verifies, with no normalization of $X$ or $E$,

```math
 (W-\partial_t)R_i=(W-\partial_t)\bar R_i=0,
 \qquad (W-\partial_t)D_i=h_i(R_i-\bar R_i)-k_i H,
 \qquad (W-\partial_t)H=\sum_i k_i q_i D_i .
```

Thus $WG-G'=GM$ for an explicit ten by ten matrix $M$. Differentiation of $G$ uses the exact evolution of $X,E$. The metric reality rows annihilate $G$ identically, and the canonical rows annihilate it on the determinant constraint. For any initial ten-vector solve $c'=Mc$. Then $Gc$ solves the linearized evolution and satisfies both sets of rows all along the background. This shows the initial columns survive every differentiated reality test.

## Independence at every nonzero real wave vector

For $k\ne0$ the ten columns are independent. Use the variation of the symmetric part of $-EB^T$ in the first sector. The six Gauss columns give zero. The vector combination with coefficients $v_i$ and the lapse column give, respectively,

```math
 v k^T Q + Q k v^T-2(k^Tv)Q,\qquad
 P=\operatorname{diag}\left(e_i^2\sum_{j\ne i} e_j x_j +2x_i(x_j x_l)^3\right).
```

Here in the final factor $j,l$ denote the two complementary indices. Both formulas are checked symbolically. Sandwiching the first variation between $k^T$ and $k$ gives zero. In contrast $k^T P k$ is positive, forcing the lapse coefficient in a dependence to vanish. Taking the trace against $Q^{-1}$ of the remaining variation gives $-4k^Tv=0$. Applying that variation to $k$ now gives $v(k^TQk)=0$, so $v=0$. This works for complex coefficients. The remaining two triples of Gauss columns act on different sectors, each freely since the electric matrix is invertible.

Consequently the cumulative rank is at most 26 at every order and all nonzero real $k$ in this family. A rank of 26 once attained cannot grow further. The [lower bounds](README.md) use separate determinants and propagation. See also the [homogeneous calculation](ranks-review.md) for zero frequency.
