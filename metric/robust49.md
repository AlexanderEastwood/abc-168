# Three adaptive readings retain the full noise rate at 49 stations

Use the [bounded two-mode experiment](noise49.md). Read at $T/4,T/2$, then choose one of **three possible final times** in $(T/2,T]$. Almost every fixed triple of final fractions works for all sufficiently short durations with optimal worst-case error
```math
 \asymp \min\{ M, (\varepsilon/T^{831})^{1/49}\}.
```
Only **one** of those final times is used. The menu size is an upper bound. [Two explicit options also suffice](menu49.md), using the estimates proved below. The result includes exact data, improving the [six-option argument](adapt49.md). The [lower bound](noise49.md) already applies to full histories. Its indistinguishable histories allow the same noisy answers to every adaptive query.

## 1. Rule and reduction

Put $`\lambda=T/4`$, $`X=-i\lambda^3 z_1`$, $`Y=-i\lambda^{17}z_2`$. Use the [response formulas](adapt49.md#1-complexifying-two-readings) at times $`\lambda t`$, multiplying the complex mean by $`(\lambda t)^2`$. In this note use $U,V$ **for squared radii** $`|X|^2,|Y|^2`$. Write
```math
 B_i=X^{1+6i}Y^{8-i},\quad C_j=\bar X^{6-j}Y^{1+8j},
 \quad B=B_0,\quad A=C_0
```
for $`0\le i\le8`$, $`0\le j\le6`$. These and $U,V$ give all invariant coordinates up to conjugation. At the origin including $`\lambda=0`$, each complex generator $J$ contributes
$`(r_J\Re J,i_J\Im J)t^{w(J)}`$ to the linearization of the two real outputs, using the signed coefficients of the linked formulas. A squared radius contributes only to the real output with coefficient $`r_J/2`$ since its partner coincides with itself. All used coefficients are nonzero by the [orbit checks](orbit49.md) and the checks below. Reflection conjugates both inputs and output in these coordinates. Average the analytic extension in independent invariant coordinates with its reflected version. Thus derivatives of imaginary output in real directions are bounded by a constant times the largest imaginary coordinate.

Keep all waves fitting the first two readings within the prescribed raw error. For each possible final time, maximize scaled orbit distance $d$ (maximum error in $X,Y$ after one common shift) over pairs of retained waves with raw final means differing by at most $`2\varepsilon`$. Choose the time minimizing this maximum. Return any fit to all three readings. Compactness suffices for these choices.

Write $`\eta=T^2\varepsilon`$. We show the minimized maximum is $`O(\eta^{1/49})`$. Dividing by $`\lambda^{17}`$ gives the claimed upper bound, also trivially capped at $2M$. Otherwise along a sequence $`T\to0`$ with common noisy prefix at each step, **each** menu entry $t$ has a bad pair satisfying $`\eta=o(d^{49})`$ and differing by $`O(\eta)`$ in scaled outputs at $1,2,t$. For each pair put $`D=\max_J|\Delta J|`$ over all invariant coordinates. By the [common-shift estimate](noise49.md), $d^{49}=O(D)$. Extract subsequences throughout for the finitely many pairs and all bounded normalized quantities.

Let $`\rho`$ be the largest scaled radius across the six waves. Thus $`\eta=o(\rho^{49})`$. For any two of them, real prefix rows at $1,2$ give
```math
 |\Delta U|+|\Delta V|=O(\eta+\max_{J\ne U,V}|\Delta J|).
```
Indeed the averaged derivative along the invariant segment has invertible radial block in the limit by weights 6 and 34. The radii squared therefore agree to $`o(\rho^2)`$. If $`|X|`$ attains $`\rho`$, put $`S=\max|Y|`$. All nonradial sizes are $`O(\rho^6 S+\rho S^8+\rho^{49})`$ by geometric interpolation along the two chains. If $`S\gg\rho^6`$ (ratio tending to infinity), this is $o(S^2)$, so all $`|Y|`$ are asymptotically equivalent. Otherwise pass to $`S=O(\rho^6)`$. With $`|Y|`$ largest the analogous threshold for $`\max |X|`$ is $`\rho^8`$. This gives the following exhaustive cases.

## 2. Near either axis

Use the appropriate row, writing $`N=|Z|^2`$ and $O$ for the other squared radius.

| $Z$ | $k$ | bounded $a$ | $L$ | chain $`M_j`$ |
|---|---|---|---|---|
| $X$ | 6 | $Y/X^6$ | $A$ | $`B_{8-j}`$ |
| $Y$ | 8 | $`\bar X/Y^8`$ | $`\bar B`$ | $`C_{6-j}`$ |

Put $P=Z^{49}$. Then
```math
 O=N^k|a|^2,\qquad L=N^k a,\qquad M_j=P a^j.
```
Use coefficients $`n=r_N/2`$, $`q=r_O/2`$, $`l=r_L`$, $`e=i_L`$, and weights $s,v,h$ of $N,O,L$. For any prefix pair $`\Delta N=O(\rho^{2k})`$ and $`\Delta a=O(D/\rho^{2k})`$. The remaining generators have size $`o(\rho^{49})`$ and differences $o(D)$. Indeed for positive indices they equal $a^{1+8j}N^{6-j}P^j$ or $`\bar a^{1+6i}N^{8-i}\bar P^i`$ respectively, omitting the last index already in the chain.

Divide prefix differences by $`\rho^{2k}`$, using $`N/\rho^2\to1`$. The imaginary row fixes a common limiting $`\Im a`$, while subtracting $2^s$ times the first real row from the second gives a common limiting
```math
 q(2^v-2^s)|a|^2+l(2^h-2^s)\Re a.
```
Thus all six limiting values belong to $`\{a,2f-\bar a\}`$ for one $a$, with $f=-l(2^h-2^s)/(2q(2^v-2^s))$.

For a bad pair denote limits of differences divided by $D$ by brackets. Then $`[M_j]=a^j[P]`$ using the first member's limit. If $[P]=0$, the three real rows force $`[N],[O],\Re[L]`$ to vanish by distinct powers at three positive times, and the imaginary row kills $`\Im[L]`$. This contradicts normalization. Thus $`D=O(\rho^{49})`$, both members have the same limiting $a$, and $`[O]=2\Re(\bar a[L])`$ by $`O=|L|^2/N^k`$.

Set $u=[N], b=[L], g=[P]$ and $`F_x(a)=\sum_j r_{M_j} x^{w(M_j)} a^j`$, with $`G_x`$ using $`i_{M_j}`$ instead. For $x=1,2,t$ these five real unknowns satisfy
```math
 n x^s u+2q x^v\Re(\bar a b)+l x^h\Re b+\Re(g F_x(a))=0,
 \qquad e x^h\Im b+\Im(g G_x(a))=0.
```

**For each fixed $a$ only finitely many final times allow rank loss.** Eliminate $`u,\Im b`$ at 1. At 2 the imaginary constraint is $`\Im(g H(a))=0`$, $`H=G_2-2^h G_1`$. The real coefficient of $`\Re b`$ is $`2q(2^v-2^s)(\Re a-f)`$. The [exact checks](check_robust49.py) certify $H(z),H(2f-z)$ coprime by degree-preserving reduction modulo 4663, hence $H$ has no zero on $`\Re a=f`$ by conjugation. They also certify $`F_2(f)-2^s F_1(f)\ne0`$.

* Off that line, when $`H\ne0`$, the prefix kernel is one-dimensional. Any nonzero vector gives a nonzero polynomial response by distinct weights. When $H=0$, $g$ parametrizes the kernel and the last two rows on it have nonzero determinant polynomial by their highest power from $P$ in both channels.
* On the line the kernel has dimension one or two. The same one-dimensional argument applies. In dimension two, a direction with $g=0$ and $b$ real gives a nonzero real polynomial and zero imaginary polynomial. An independent direction has $`g\ne0`$ and a nonzero imaginary polynomial. Otherwise the two highest powers force $g,ga$ real, hence $a=f$, $g$ real and $`\Im b=0`$, violating the real residual check. Again the determinant is a nonzero polynomial.

For each assignment of the three entries to $a$ or $`2f-\bar a`$, the incidence of three rank losses is defined by polynomial minors and has finite fibers over the two real coordinates of $a$. By the [analytic dimension argument](adapt49.md), its projection into the three times has measure zero. Take the finite union over assignments and charts.

## 3. Between the two axis regimes

Now $`|X|\sim R`$, $`|Y|\sim S`$ across all waves, with $`S/R^6,R/S^8\to\infty`$. Use $`U_*=R^2,V_*=S^2`$ as reference sizes and put
```math
 a=R^6 S,\quad b=R S^8,\quad K=\max(a,b),\quad m=\min(a,b),
 \qquad H=K/\min(U_*,V_*)\to0 .
```
Here $a,b$ are magnitudes, unrelated to section 2. The decay of $H$ follows by considering the smaller radius. The exact formulas
```math
 B_i=B(\bar A/V)^i,\qquad C_j=A(B/U)^j
```
show that nonradial sizes are $O(K)$ and differences are $O(H^iD)$ and $O(H^jD)$ respectively, by telescoping products. In particular $D=O(K)$ for all prefix pairs.

**Noise is negligible even on the next scale.** For a bad pair
```math
 d\le C\rho\min(1,D/m).
```
Indeed the relative radial errors are $O(D/m)$. Phase differences in $A,B$ are also $O(D/m)$ modulo $`2\pi`$. Their integer phase matrix has rows $(-6,1),(1,8)$ and determinant $-49$. Inverting on small phase representatives gives source phase differences of that order up to the kernel, precisely the 49 shifts. Hence $`d^{49}\le C D\rho^{49}/m`$. If $`R\ge S`$, $m=b$ and $`R^{49}/b=(R^6/S)^8\le H^8`$. If $`S\ge R`$, $`S^{49}/a=(S^8/R)^6\le H^6`$ and $`S^{49}/b=S^{33}(S^8/R)\le S^{33}H`$. Thus $`\eta=o(HD)`$.

For any prefix pair the two imaginary rows give
```math
 |\Delta\Im A|+|\Delta\Im B|=O(\eta+HD).
```
The block for these two columns is invertible in the limit by weights 35 and 139, higher differences are $O(HD)$, and the real directions contribute $O(KD)$ by reflection. Consequently $`\Im A/K\to\alpha`$, $`\Im B/K\to\beta`$ are common across the six waves, since $`\eta=o(K)`$.

For each bad pair divide all rows by $D$ and take limits. Only real $`[U],[V],\xi=[\Re A],\zeta=[\Re B]`$ remain. This nonzero vector lies in the kernel of the three real rows of powers $6,34,35,139$ with fixed nonzero column multipliers. Every entry is nonzero and $`|\xi/\zeta|`$ differs for different final times. Indeed every three-column minor is nonzero by the generalized Vandermonde property (a sum of $p$ distinct powers has at most $p-1$ positive zeros unless zero, by successive division by the smallest power and Rolle's theorem). Signs of the minors are constant on $t>2$. Equal ratios would give the same kernel direction since the first two rows then determine the remaining two entries up to the common scale. Four distinct times would annihilate this direction, impossible.

Now divide the imaginary rows by $HD$. Put $`\ell_U=\lim\min(U_*,V_*)/U_*`$ and analogously $`\ell_V`$. The imaginary differences of $`B_1,C_1`$ on this scale converge respectively to
```math
 \ell_V(\beta\xi-\alpha\zeta),\qquad \ell_U(\beta\xi+\alpha\zeta).
```
This follows by differencing the exact products above. Varying the denominators costs $O(H^2D)$ before division. Higher differences cost the same or less. Real directions cost $O(KD)=o(HD)$, and the imaginary differences of $A,B$ are $O(HD)$ so the limiting coefficients suffice. Eliminate those two columns to obtain
```math
 k_{140}(t)\ell_V(\beta\xi-\alpha\zeta)+
 k_{168}(t)\ell_U(\beta\xi+\alpha\zeta)=0 .
```
Here $`k_w`$ is the determinant of powers $35,139,w$ at $1,2,t$ times the imaginary coefficient at weight $w$. Both are nonzero, and their ratio differs at distinct final times by the four-power Vandermonde property.

If $`a/b\to\infty`$, then $`\beta=0`$. Two different final times force $`\alpha=0`$ since $`\max(\ell_U,\ell_V)=1`$. Now $`|\Re A|\sim a`$ for every wave. Its sign must change across each bad pair. Indeed $`|\Delta |A||=O(HD)`$ by differentiating $`U^3\sqrt V`$ and $`|\Delta\Im A|=O(HD)`$, so equal signs imply $`|\Delta\Re A|=O(HD)`$, contrary to $`\xi\ne0`$. Opposite signs give $`D\gtrsim a`$, contradicting $`\zeta\ne0`$ because $b=o(a)$. The same reasoning with $A,B$ exchanged rules out $`b/a\to\infty`$.

Finally, if $a/b$ tends to a positive finite value, then $`R^5\asymp S^7`$, hence $`\ell_V=0,\ell_U=1`$. Two distinct ratios $`\xi/\zeta`$ force $`\alpha=\beta=0`$. Now both real signs must change within each bad pair, so $`|\xi/\zeta|=\lim a/b`$ for every time, again impossible. This excludes the entire middle regime and proves the bound.

The result is an existence and worst-case stability theorem. It does not supply a calibrated menu, an efficient optimization algorithm or any evidence for a gravitational law. Run **python3 -I -B metric/check_robust49.py** for the [finite-field checks](robust49_results.txt).
