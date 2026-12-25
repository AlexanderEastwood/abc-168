# Three active eigenspaces

**Sharper result.** [Order two suffices](sharp.md) in this case. Lemma 1 below is used in that proof. Lemmas 2 and 3 give an independent, less precise bound.

[Theorem and cases](README.md) · [Equations](ranks-review.md) · [Exact determinant](generic.py) · [Output](generic_results.txt)

Suppose the normalized diagonal entries $a,b,c$ are positive, pairwise distinct and satisfy $abc=1$. Write the real spatial frequency as $(x,y,z)$ with $xyz\ne0$. We show that the rank through derivative $1+\operatorname{ord}P$ is 26, with the order of vanishing measured **along the background** at the chosen event. We also prove that the order is at most 72. The first lemma extends to coincident entries and to zero frequency components.

## Lemma 1. A common scalar for all maximal minors

Let $M$ be the 26 by 36 matrix consisting of the two sets of seven canonical rows, six reality rows and their six first derivatives. Write $V$ for the 36 by 10 matrix of [generator columns](gauge.py). Use the row and column orders of [the matrix constructor](ratio.py). Define the cyclic sum below by rotating $(a,b,c)$ and $(x,y,z)$ together. Each bracket occurs three times, once for each choice of first index.

```math
\begin{aligned}
 P&=\sum_{\rm cyc}\bigg[
 (b-c)^2\Big(a^4x^4+4a^2\big(a(a+b+c)-3bc\big)x^2\Big)\\
 &\hspace{33mm}+2ab\Big(ab(a-c)(b-c)-4c^2(a-b)^2\Big)x^2y^2\bigg],\\
 Q&=-2^{18}xyz(a-b)(a-c)(b-c)(ax^2+by^2+cz^2)P .
\end{aligned}
```

For any ordered selection $J$ of ten distinct indices, with complement in increasing order, we have

```math
 \det M_{:,J^c}=\epsilon_J Q\,\det V_{J,:},\qquad \epsilon_J\in\{1,-1\}.
```

**Certificate.** Put $c=1/(ab)$. The [exact calculation](generic.py) verifies $MV=0$ entry by entry and the displayed identity with positive sign for the zero-based ordered list

```math
 I=(10,14,15,28,32,33,9,13,17,0).
```

It multiplies the two submatrices of $M$ and $V$ by $(ab)^4$ and $(ab)^2$, respectively, then computes the two determinants by fraction-free elimination over integer polynomials in five variables. Each nontrivial division is checked for zero remainder. The cleared polynomials have 993 and seven terms. The code checks their equality after multiplication of the second by $(ab)^{84}Q$. The power is $4\cdot26-2\cdot10$. Both minors are nonzero polynomials.

Over the rational function field the columns of $V$ therefore span the kernel of $M$. The exterior product of the 26 rows of $M$ and contraction of the coordinate volume form by the ten columns of $V$ are nonzero forms spanning the same line. Both descend to top forms on the 26-dimensional quotient by that kernel. Comparing the component at $I$ determines their ratio. This proves the formula for every $J$, with sign determined by permutations. Clearing denominators gives identities, valid also where the chosen pivot vanishes.

The [independence argument](transport.md) gives rank ten for $V$ at **every** positive event and real $k\ne0$. Some generator minor is thus nonzero there. Consequently the first-order rank is 26 exactly when $Q\ne0$. This includes the necessity of $xyz\ne0$ and pairwise different entries. For instance at $(a,b,c)=(1/2,1,2)$ and $(x,y,z)=(2,4,1)$ the particular generator minor on $I$ vanishes while $Q\ne0$. [Independent checks](crosscheck_results.txt)

## Lemma 2. Finite order of vanishing

Normalize the starting event to $X=I$, $E=\operatorname{diag}(d_i)$, $\prod_i d_i=1$ and take $u=0$ there. The positive diagonal trajectory through it solves [the background equations](ranks-review.md) by substitution.

```math
 Z_i=u+d_i,\qquad X_i=(Z_i/d_i)^{1/3},\qquad E_i=d_i X_i^2,\qquad
 m^3=Z_1Z_2Z_3,\qquad \frac{du}{dt}=3m^2 .
```

At each nearby event make a constant change of frame with spatial scale factors $X_i$ at that event. This gives normalized entries $Z_i/m$ and frequencies $K_iZ_i^{-1/3}$ where $K_i=k_i(0)d_i^{1/3}$. All $K_i$ are nonzero. Freeze the frame when taking the time derivatives in $M$. The [frame calculation](rechart.md) proves that the new matrices are related by smooth invertible row and column changes. The derivatives of a moving coordinate system are never inserted into the field equations.

Put $v_i=K_i^2 Z_i^{1/3}$. With cyclic triples $(A,B,C)$ of the $Z_i$ and $(v,w,r)$ of the $v_i$, [substitution](phases.py) gives

```math
\begin{aligned}
 m^6 P=\sum_{\rm cyc}\bigg[&
 (B-C)^2\Big(A^2v^2+4A\big(A(A+B+C)-3BC\big)v\Big)\\
 &+2\Big(AB(A-C)(B-C)-4C^2(A-B)^2\Big)vw\bigg].
\end{aligned}
```

Each coefficient of $v_i,v_i^2,v_iv_j$ has degree at most two in $u$. Indeed the differences are constant and the quadratic terms in $A(A+B+C)-3BC$ cancel.

Allow independent cube-root phases $\omega_i^3=1$ multiplying the three $v_i$. No one of these 27 functions is identically zero. Choose the unique smallest $d_i$ and write $s=(u+d_i)^{1/3}$ near the left endpoint of the interval $u>-\min d_i$. The two other roots are analytic in $s^3$ there. Terms free of $v_i$ have exponents congruent to zero modulo three. Those linear in $v_i$ have exponents congruent to one. The only term in residue class two is

```math
 \omega_i^2 K_i^4(d_j-d_\ell)^2 s^8 ,
```

and its coefficient is nonzero. This is an analytic argument for the explicit function along the interval. It requires no regular spacetime at the endpoint.

The product of all 27 expressions is invariant under each independent phase change. As a formal polynomial it therefore involves each $v_i$ only through its cube $K_i^6 Z_i$. The product is a nonzero polynomial in $u$ since none of its analytic factors vanishes identically. Each factor grows at most as $O(u^{8/3})$ at positive infinity. The degree is at most 72. At a positive event all branches are analytic, so the order of any individual factor is at most 72. Since $m>0$ and $du/dt>0$, this also bounds the time order of $P$. All factors of $Q$ outside $P$ are nonzero under the three-eigenspace assumptions.

## Lemma 3. From order to cumulative rank

Set $p=\operatorname{ord}P$ and let $\tau$ be canonical time from the event. By Lemma 1 a 26-column minor of the pointwise normalized first-order matrix has order exactly $p$. Choose the complementary generator minor nonzero at the event.

Suppose the cumulative rank through derivative $p+1$ were less than 26. There would be eleven independent initial columns in the kernel. Evolve them by the linearized ordinary differential equation. They stay independent locally. Their 14 canonical residuals vanish identically by [the propagation equations](plane.md) verified in [both sectors](propagation.py) by using $k$ and $-k$. Their reality residuals are $O(\tau^{p+2})$ and their first derivatives are $O(\tau^{p+1})$ by Taylor expansion.

Thus applying the first-order matrix to these columns gives $O(\tau^{p+1})$. This estimate holds also for the pointwise normalized matrix acting on the correspondingly transformed columns. Complete the eleven columns to a smooth invertible basis of 36. Any selection of 26 columns includes at least one of the eleven since only 25 others are available. Every maximal minor in that basis is therefore $O(\tau^{p+1})$. By multilinearity, changing back by the smooth inverse preserves that bound for every maximal minor. This contradicts the order-$`p`$ minor.

The rank is at least 26 by derivative $p+1\le73$. The [all-order upper bound](transport.md) proves equality thereafter. A [double zero](contact.md) shows why the argument cannot assume all zeros simple. It also shows that the bound $p+1$ can exceed the actual first successful order.
