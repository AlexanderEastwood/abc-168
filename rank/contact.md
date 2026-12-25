# A double zero at a fully oblique frequency

[Exact check](contact.py) · [Output](contact_results.txt)

A tempting shortcut would assert that every zero of the scalar first-derivative test along a background is simple. This fails even for a triaxial background and a real wave vector with all components nonzero. In the example below the scalar has a double zero and the cumulative ranks are nevertheless 14, 20, 25 and 26 through derivative two. The order of a determinant zero alone need not equal the waiting time for full rank.

Take electric diagonal $(1/2,1,2)$. Let $X$ be the unique positive root of
```math
 11X^3+7781X^2+125992X-849008=0.
```
The polynomial increases strictly for positive arguments and changes sign between five and six. Put
```math
 R=-\frac{67-17X/4}{X^2/16-103X/2+249},\qquad
 (k_1^2,k_2^2,k_3^2)=R(X,10,1).
```
The denominator is negative throughout the interval and the numerator before negation is positive. Thus all three squared frequencies are positive.

For the cleared scalar $m^6 P$ from the fully oblique calculation, substitute $Z_i=d_i+u$ and $v_i=k_i^2 d_i^{2/3} Z_i^{1/3}$. Expand the latter as $k_i^2(d_i+u/3-u^2/(9d_i))+O(u^3)$. Substituting $R$ and reducing each coefficient modulo the irreducible cubic gives zero through first order and a nonzero second-order coefficient. All other scalar factors outside $P$ are nonzero at this event. The complementary-minor identities imply rank at most 25 through the first derivative.

For the lower bounds, evaluate the two-sector [independent calculation](independent.py) modulo 89 with $X=49$, $R=5$ and $k=(44,36,19)$. The equations defining the frequency are satisfied in this field and the denominators are units. The resulting ranks are 14, 20, 25 and 26.

Why does this give lower bounds for the specified real frequencies? The ranks are the same for every sign choice. Proper half turns reverse pairs of signs and exchanging the two sectors reverses all three. If the real rank fell below a displayed value, all corresponding minors would vanish for all eight sign choices. Grouping a minor by its eight parity patterns writes it as a sum of square-free monomials in the frequency coordinates times polynomials in their squares. Orthogonality of the eight sign characters and nonzero components force each such polynomial to vanish separately. After substituting the squared frequencies, each numerator is consequently divisible by the irreducible cubic of $X$. Reduction at the given root modulo 89 would force all these minors to vanish there too, contrary to the exact modular ranks. The row counts, first-derivative vanishing and ten-column gauge bound supply the matching upper bounds.

All entries through order two at this diagonal are polynomials in the wave components over $\mathbb Z[1/2]$. Taylor division only uses 1 and 2. Substituting the squared frequencies introduces the displayed denominator of $R$, which is a unit at $X=49$ modulo 89. Clear powers of two and this denominator before reducing. The defining cubic is primitive, so Gauss's lemma gives divisibility of each cleared integer numerator over $\mathbb Z[X]$. Its leading coefficient 11 is invertible modulo 89. This justifies specialization even though the cubic is not monic.
