# At least three derivatives can be lost on a single ray

[Exact replay](loss.py) · [Computed residual](loss_results.txt) · [Upper estimate](four.md)

Use the unscaled slice operator of [smooth rigidity](smooth.md), including the gradient of the clock, the harmonic divergence and the skew frame conditions. The test below concerns arbitrary input to its linearization. It does not require an exact solution, or even that the input already solve the canonical equations.

Let $X=I$, $E=\operatorname{diag}(1/2,1,2)$ on the torus of period $2\pi$ in each direction. At frequency $k=(n,0,0)$ for positive integers $n$, take the doubled data $(U(1/n),V(1/n),U(-1/n),V(-1/n))$ where

```math
 U(a)=\begin{pmatrix}
 -16-891a^2&0&0\\
 0&66a^2&16a+924a^3\\
 0&-16a-1050a^3&-9a^2
 \end{pmatrix},\qquad
 V(a)=\begin{pmatrix}
 48a^2&0&0\\
 0&33a^2&-50a\\
 0&-50a&354a^2
 \end{pmatrix}.
```

Use the two sectors with signed spatial covectors $k,-k$ as in [the linear equations](ranks-review.md). For each sector $Y=-[\pm k]_\times U+U^T-\operatorname{tr}(U)I$ is the variation of $B$. The clock and harmonic rows use the real projection, so add the sector contributions before taking the common spatial derivative. Explicitly put

```math
 W=\operatorname{sym}(V-EY^T),\qquad
 T=\operatorname{tr}\big(E^{-1}(Y+VE^{-1})\big).
```

The sums across sectors of $k T$ and $(W-E\operatorname{tr}(E^{-1}W)/4)k$ both vanish. The skew electric rows vanish sector by sector.

For the canonical and reality rows, use the normalization of [the cofactor recurrence](ranks.py), including division of each time derivative by its factorial. In zero-based order the [exact calculation](loss.py) gives the following nonzero entries after multiplying by $n^3$.

| Row | 0 | 5 | 7 | 12 | 18 | 24 | 30 | 36 |
|---|---|---|---|---|---|---|---|---|
| Value | −3024 | 3024 | 3024 | −3024 | −2352 | −5712 | −16548 | −65520 |

The constant choice of row scaling and conversion to real coordinates does not affect the power of $n$. Supply the conjugate data with sectors interchanged at the opposite frequency. This realizes a real perturbation of the real and imaginary field components. Its input amplitude is bounded above and away from zero, and its output amplitude is $O(n^{-3})$. Therefore the estimate

```math
 \|w\|_{H^s}\le C\|DF(h)w\|_{H^{s+b}}
```

would require $1\le C' n^{b-3}$ uniformly, so $b\ge3$. This proves a lower bound only. It concerns the precise off-constraint operator and contradicts neither its exact injectivity on nonzero modes nor the nonlinear smallness argument.

A loss of three is necessary for this residual estimate even on this one axis. A [finite Taylor test](rayloss.md) proves that three suffices on this particular ray. The calculation does not establish a minimal number of derivatives for nonlinear rigidity. In particular, the inputs need not solve the canonical constraints exactly.
