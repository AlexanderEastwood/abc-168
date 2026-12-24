# Two arrows retain a signal after one arrow has nearly averaged away

Use [the equal-probability walk from the root](walkmix.md), and imagine marking the fourth and fifth unit vectors on the detector. After 25 moves, keep only words that return **every one** of the 168 records. Each marked arrow has a conditional mean shorter than $0.01$.

**The pair has a measurable mathematical bias.** Project both arrows onto the first two axes and take the signed area of their parallelogram. With $Y$ the rotation matrix, $P$ the permutation, and $1$ the identity permutation, the calculation gives
```math
 0.0221<
 \mathbb E[Y_{14}Y_{25}-Y_{15}Y_{24}\mid P=1]
 <0.0224 .
```
The uniform rotation average of this signed area is zero by a half-turn flipping axes one and three. The bias is an ensemble prediction for a specified experiment. It does not assert that any individual run reveals the word, or that the natural world realizes this rotation rule.

## 1. A sharp second-moment test

Write $`\Pi`$ for the uniform average of $`Y\otimes Y`$. On five-by-five matrices it acts as $`D\mapsto I\,\mathrm{tr}(D)/5`$. Indeed $D$ transforms to $`Y D Y^\top`$. Rotation invariance under even sign flips kills off-diagonal entries of the mean, signed permutations equalize the diagonal, and trace is preserved.

We now ask when **every** permutation $b$ has positive probability and
```math
 \left\|\mathbb E[Y\otimes Y\mid P=b]-\Pi\right\|_F<\epsilon.
```
The Frobenius norm uses all 625 entries, including both symmetric and antisymmetric measurements. The first length for $`\epsilon=0.01`$ is **37**. For $`\epsilon=0.001`$ it is **54**. These bounds persist at greater lengths. As in the [first-moment test](walkmix.md), every conditional mean of the centered operator updates by convex combinations of left multiplications by orthogonal matrices, since $`(Y\otimes Y)\Pi=\Pi`$. The two thresholds use norms on different spaces. The specific area measurement above illustrates the remaining signal at 25 independently of those dimensions.

## 2. Reproduce the calculation

The [integer enumerator](arrows.cpp) uses the same predecessor permutations as the first-moment test, now with scale $L=10^{14}$. For each matrix unit $D$ start at the identity permutation with $`L(D-\Pi D)`$, zero elsewhere. Advance the 25 columns of this operator separately. At a given permutation, let $A',B',C'$ be its three predecessor matrices for that column. Form the updated matrix
```math
 \tfrac13 U\big(A'+V B' V^\top+VW C' W^\top V^\top\big)U^\top
```
with the [original rotations](densehopf.md#2-a-rational-assignment-with-dense-image), truncating each entry toward zero only at the end. This computes the **unnormalized** centered moment, up to the stated rounding. For the two entries contributing to the area, the initial centering is zero.

A step is nonexpansive in the maximum Frobenius norm over permutations, so after $n$ steps the scaled error is at most $25n$ per permutation for the full operator and $n$ for a probability. The exact scaled operator has spectral norm at most $L$ by averaging rotations of an orthogonal projection. Thus the largest numerator needed in two-sided rotation is at most $`3\cdot23^2(L+25\cdot55)`$, safe for signed 64-bit arithmetic. Only steps 22 through 55 require squaring. At these steps the program checks the bound $120000000$ on each absolute integer entry, so the sum of 625 squares is below $`9\cdot10^{18}`$.

In the [table](arrows_table.txt), the first row contains the two scaled moment entries for the area, at the identity on step 25. The other rows give step number, minimum and maximum scaled mass $l,h$, maximum squared norm $Q$ and the squared norm for the identity. The area estimate follows by differencing the first row and allowing error $`2\cdot25n`$ before dividing by bounds $l-n$ and $h+n$. For the worst conditional norm the lower and upper estimates are
```math
 \frac{\sqrt Q-25n}{h+n},\qquad
 \frac{\sqrt Q+25n}{l-n}.
```
The [Python checker](check_arrows.py) uses only integer comparisons on the saved table. To regenerate the table as well, run from the repository root with assertions enabled.

```sh
c++ -O3 -std=c++17 metric/arrows.cpp -o /tmp/abc168-arrows
/tmp/abc168-arrows | diff -u metric/arrows_table.txt -
python3 -I -B metric/check_arrows.py
```

[Recorded comparisons](arrows_results.txt)
