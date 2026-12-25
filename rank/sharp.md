# Two derivatives suffice for three active eigenspaces

[Exact calculation](sharp.py) · [Expected output](sharp_results.txt) · [First-order determinant](full.md) · [Equations](ranks-review.md)

**Theorem.** In the normalized doubled linearization suppose the three positive entries of the electric diagonal are pairwise distinct and all three components of the real frequency are nonzero. The cumulative rank reaches 26 at order one when the scalar $P$ of [Lemma 1](full.md) is nonzero and at order two otherwise. The [example with a double zero](contact.md) illustrates why the second derivative can suffice even for a multiple zero of the scalar.

## From minors to polynomials

By a proper signed permutation of axes take $0\lt c\lt a\lt b$ with $abc=1$. Put
```math
 A=a/c=a^2b,\qquad B=b/c=ab^2,\qquad X=x^2,\quad Y=y^2,\quad Z=z^2 .
```
In particular $1\lt A\lt B$. Begin with the 26 rows through order one. Use the original determinant and twelve alternatives. For each alternative omit a single first-derivative reality row and append one second-derivative Taylor row. The dictionary at the start of [the script](sharp.py) gives the exact selections and monomial multipliers. Its first index counts from zero and its second counts from one. The pair $(0,0)$ denotes the original.

For each selection $S$ the script verifies $SV=0$ for the same ten generator columns as in Lemma 1. The script takes the determinant on the same complementary columns as in that lemma and divides by the corresponding generator minor, multiplying the quotient by $(ab)^{24}$ to clear Laurent denominators. More precisely it checks the polynomial identity by exact division with zero remainder. The cleared matrix rows carry a factor $2(ab)^6$ and the generator rows carry $(ab)^2$, so the extra divisor is
```math
 2^{26}(ab)^{6\cdot26-2\cdot10-24}.
```

To check the sign of the last exponent, write $t=ab$. For the column choice used in the script let $D$ and $G$ be the unscaled 26-row determinant and the complementary ten-generator determinant, in the selected order. After clearing the rows their values are $\widehat D=2^{26}t^{156}D$ and $\widehat G=t^{20}G$. The polynomial $f$ returned by exact division therefore satisfies
```math
 \widehat D=2^{26}t^{112}\widehat G f,\qquad
 Gf=t^{24}D,\qquad 112=156-20-24.
```
This is a polynomial identity after clearing powers of $t$. Division takes place before any particular frequency is substituted. For another complementary column choice the [exterior-product identity](full.md#lemma-1-a-common-scalar-for-all-maximal-minors) gives the same $f$ up to permutation sign. Thus one may evaluate with a nonvanishing generator determinant even if the one used in the computation vanishes.

All thirteen polynomials are nonzero as formal polynomials. For each selection the exterior-product argument of [Lemma 1](full.md) therefore applies, with the same $V$. At a given event the generator minor used in the division can vanish. Some generator minor is nevertheless nonzero by [independence](transport.md). Thus a rank below 26 through order two would force **all thirteen quotient polynomials** to vanish at that event.

Remove nonzero constant factors and powers of
```math
 a, b, x, y, z, a-b, A-1, B-1, AX+BY+Z.
```
Each is nonzero by hypothesis. In each residual polynomial all frequency exponents are even. Differences $(r,t)$ of exponent pairs of $a,b$ have $2r-t$ and $2t-r$ divisible by three. Hence
```math
 a^r b^t=A^{(2r-t)/3} B^{(2t-r)/3}.
```
Division by a common Laurent monomial in $a,b$ expresses each residual as a polynomial in $A,B,X,Y,Z$. The script checks each conversion.

## A polynomial identity with a fixed sign

Multiply the thirteen polynomials by the indicated monomials in $X,Y,Z$ to obtain 26 rows $f_i$ of total frequency-square degree at most four. The calculation constructs integer polynomials $h_i(A,B)$ and checks by fresh multiplication on all monomial columns that
```math
 \sum_{i=1}^{26} h_i(A,B) f_i(A,B,X,Y,Z)
   = H(A,B)\,(Z+BY+AX).
```
The individual multipliers may have either sign. To find them the script adjoins a 26-column identity to the coefficient matrix and eliminates columns of degrees four through two. Common row factors are removed during the search. The final check uses the original rows, so no assumption about the nonvanishing of those intermediate factors or elimination pivots enters the proof.

All nonzero coefficients of $H(1+u,1+u+v)$ have one sign and at least one coefficient is nonzero. Take $u=A-1$ and $v=B-A$, both strictly positive. The right side cannot vanish. Consequently some selected minor quotient is nonzero and the cumulative rank is at least 26. The [transport bound](transport.md) caps it there at every order. The first-order identity decides exactly which order is first.
