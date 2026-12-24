# One bit of timing feedback saves a reading

In the [49-station two-mode experiment](noise49.md), read at $T/4,T/2$. Choose **either $3T/4$ or $T$** for the last reading by the [diameter rule](robust49.md#1-rule-and-reduction). This explicit schedule attains the same optimal worst-case rate as continuous observation for sufficiently small $T$,
```math
 E\asymp\min\{M,(\varepsilon/T^{831})^{1/49}\}.
```
Thus one binary timing decision suffices, including with exact data. [Three fixed times fail](four49.md), and [two adaptive readings fail](adapt49.md). The bit refers to the timing choice only. The first two measurements themselves are complex numbers, and computing the decision could be expensive. No numerical duration threshold is claimed.

## 1. Two necessary polynomial tests

Use the [three-reading proof](robust49.md) with just two candidate final times $t=3,4$ in units of $T/4$. The contradiction now involves four waves. Its middle regime already uses just two different times. Near either axis the limiting parameters for the two bad pairs must have the form
```math
 a,\quad a' \in \{a,2f-\bar a\},
```
where we take $a$ to be the parameter for $t=3$. We can exclude both possibilities directly.

Keep the notation of [section 2](robust49.md#2-near-either-axis), using $q$ for the second squared-radius coefficient and $e$ for the low imaginary coefficient. For $j=2,t$ put
```math
 Q_j=q(j^v-j^s),\quad L_j=l(j^h-j^s),\quad
 U_j(z)=F_j(z)-j^s F_1(z),\qquad H_j(z)=G_j(z)-j^h G_1(z).
```
Write $`x=a,y=\bar a`$ for the parameter of the pair being tested. Set $`C_j=Q_j(x+y)+L_j`$ (local notation). Eliminating $`u,\Im b`$ using the first reading leaves
```math
 H_j(x)g-H_j(y)\bar g=0,
 \qquad
 2C_j\Re b+V_j(x,y)g+V_j(y,x)\bar g=0,
```
where
```math
 V_j(x,y)=U_j(x)+(Q_j/e)(x-y)G_1(x).
```
In fact $`2i\Im b=-(gG_1(x)-\bar gG_1(y))/e`$, and the real equations were doubled. Eliminate $`\Re b`$ without division by taking $`C_2`$ times the last real row minus $`C_t`$ times the second. The coefficient of $g$ becomes
```math
 J(x,y)=C_2 U_t(x)-C_t U_2(x)
    +\frac{L_2Q_t-L_tQ_2}{e}(x-y)G_1(x)
```
and that of $`\bar g`$ is $J(y,x)$. Since $`g\ne0`$ for a bad pair, two necessary determinants are
```math
 E_t(x,y)=H_2(x)H_t(y)-H_t(x)H_2(y)=0,\qquad
 D_t(x,y)=J(x,y)H_t(y)+J(y,x)H_t(x)=0 .
```
These conditions remain necessary even if one eliminated row vanishes.

## 2. Eliminating the conjugate parameter

Regard $x,y$ as independent complex variables. For a chain ending at index $n$ (8 or 6), $`E_t`$ has degree at most $n$ in each variable, $`D_t`$ at most $n+1$. Form the Sylvester determinant $`R_t(x)`$ in $y$ with those degree bounds. A common finite root in $y$ forces this determinant to vanish, by evaluating each shifted row on the vector of powers of that root.

The degree in $x$ is at most $2n(n+1)-1$. The bound before subtracting one comes from $n+1$ shifted rows of $`E_t`$ and $n$ of $`D_t`$. In the matrix of top $x$ coefficients the final column is zero. Indeed the $x^ny^n$ term cancels in $`E_t`$, and $`D_t`$ has total degree at most $2n+1$.

The [checker](check_menu49.py) evaluates these determinants modulo 4663 at consecutive integers and interpolates. It recovers exact degrees 143 and 83 for the two charts at both times. Thus the reduction preserves degree. In each chart both gcds are 1,
```math
 \gcd(R_3(x),R_4(x))=\gcd(R_3(x),R_4(2f-x))=1.
```
The reduction is the [same coefficient specialization](orbit49.md#4-exact-coefficient-certificates) as before. All divisions used to define coefficients have nonzero denominators there. The two univariate Sylvester determinants for these gcd tests therefore cannot vanish in characteristic zero, since their reductions are nonzero. Equivalently neither pair of polynomials has a common complex root.

For the reflected option, $`R_4(2f-\bar a)=0`$ would imply $`R_4(2f-a)=0`$ by real coefficients. Both options are thus excluded for $`R_3(a)=0`$. This rules out simultaneous bad pairs, proving the explicit schedule.

Run **python3 -I -B metric/check_menu49.py** for the [output](menu49_results.txt).
