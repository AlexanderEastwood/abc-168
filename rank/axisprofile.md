# The complete sequence of ranks on an eigenvector

[Independent symbolic certificate](axisprofile.py) · [Expected output](axisprofile_results.txt) · [Third derivative](axial.md)

In the normalized frame let $E=\operatorname{diag}(a,b,c)$ with $a,b,c>0$, $abc=1$ and $k=(0,n,0)$ with $n>0$. Exclude isotropy. Define
```math
 N=\frac{12}{b^3}-4-\frac{4(a+c)}b .
```
For the [original system](ranks-review.md), with **no gauge rows**, the cumulative ranks are

| Condition | Canonical | Reality | First | Second | Third and later |
|---|---:|---:|---:|---:|---:|
| $a=c$ | 14 | 20 | 22 | 24 | 26 |
| $a\ne c$ and $n^2=N$ | 14 | 20 | 23 | 25 | 26 |
| $a\ne c$ and $n^2\ne N$ | 14 | 20 | 24 | 25 | 26 |

Thus if the transverse entries differ, at most one positive wave magnitude loses an extra rank at the first derivative. It can occur only for $b<1$, since $a+c\ge2/\sqrt b$ gives $b^3 N\le 12-4b^3-8b^{3/2}$. For example, $b=1/2$, $a=(7+\sqrt{17})/4$, $c=(7-\sqrt{17})/4$ give $N=64$. On the aligned torus with period $2\pi$ this singles out $n=8$ even though all three entries differ. The rank through order two is always 25 in the last two rows.

The [symmetry axis](principal.md) gives the first row. The [axis calculation](axial.md) gives the final column and an upper bound of 25 through order two. A proper rotation identifies any eigenvector case with this one, including a direction in a repeated eigenspace.

## Four smaller matrices

Take $a\ne c$ and put $\delta=a^2b-1\ne0$, $u=b^3$, $D=au(n^2-N)$. Use [the same orthogonal input blocks](blockloss.md#four-independent-blocks), with only the original 14 canonical rows and the six reality rows at each order. The script uses [the independent three-vector recurrence](independent.py) and checks output orthogonality separately within each row class. The ranks therefore add. After removing zero rows and signed copies of earlier canonical rows the following indices remain, counted from zero in the whole matrix.

| Block | Canonical | Reality | First | Second |
|---|---|---|---|---|
| $+,+$ | 1,4,6 | 16 | 22 | 28 |
| $+,-$ | 1,4,6 | 14,17,19 | 20,23,25 | 26,29,31 |
| $-,+$ | 0,2,3,5 | 15 | 21 | 27 |
| $-,-$ | 0,2,3,5 | 18 | 24 | 30 |

The script supplies nonzero minors proving canonical ranks $3,3,4,4$ and ranks $4,6,5,5$ through order zero. In the last two blocks it verifies every six-row minor vanishes through order two. In the first block the five-row minor using columns $0,1,2,3,5$ is $-16n^2/b$, and the six-row minor on columns zero through five is
```math
 -\frac{32n^3}{a^3 b^4}\left[(a^2b^2-a)^2+(a-b)^2\right],
```
nonzero away from isotropy.

## The remaining block

For $(+,-)$ use the first eight listed rows with columns $0,1,2,3,4,5,6,9$. Their determinant is $-2048bn^3\delta^2/a^2$. On adding row 25 the nine-row determinant omitting column 8 is $16384n^3\delta^2 D/(a^4b^2)$. All other nine-row determinants for those rows are multiples of this expression by polynomials, as verified in the script. This gives rank eight or nine in that block through the first derivative. The overall rank at that stage is therefore either $5+8+5+5=23$ or $5+9+5+5=24$.

To finish, append row $i$ to the same first eight rows, omit column 8 again and divide the determinant by $16384n^3\delta$. Call the result $R_i$. Let
```math
 P=3a^2b^2-(u+5)a+3b.
```
Then $a^4b^2 R_{25}=\delta D$ and $a^3b R_{29}=2\delta P$. If both vanish, $3D-4P=a(3un^2+16(u-1))$ gives $n^2=16(1-u)/(3u)$ with $0\lt u<1$. Substitute this frequency and reduce $9a^4b^6R_{31}/4$ and $81a^3b^7R_{26}/4$ modulo $P$ in the variable $a$. The remainders are $(u-1)A$ and $(u-1)J$ with
```math
 A=a(u^2-12u+20)-3b(u+4),\qquad
 J=a(4u^3-36u^2-192u+575)-b(12u^2-60u+345).
```
They cannot both vanish since
```math
 (u^2-12u+20)J-(4u^3-36u^2-192u+575)A
 =9bu(16u^2-257u+529)>0.
```
This proves total rank at least $6+9+5+5=25$ at order two, as required.
