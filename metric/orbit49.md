# Forty-nine observers recover a wave from two averaged tidal readings

Use the same [freely falling ring](ring.md) with **49 stations**, keeping only the equal-weight mean of the two marked tidal components at each proper time. The linearized mean misses 20 out of every 21 modes. Can nonlinear motion restore the missing phases?

**Theorem.** Within the [smooth Pell wave family](pell.md), if either of the first two modes is present, the exact mean history on any sufficiently short interval from launch determines the entire profile up to one common cyclic relabeling. Infinitely many higher modes are allowed. The condition on the first two modes is itself observable. The same conclusion holds whenever the first occupied mode missed by the linearized mean has charge of order seven, and also when no occupied mode is missed. In particular **any one of the first three modes may serve as the first occupied mode**.

The hardest early ambiguity occurs when the first two modes are present and the third is unknown. Two different products give their first phase signal at exactly the same time order, 137. There is a continuous family giving identical data through that order. **One more Taylor coefficient separates them.** The proof uses both real channels and a finite arithmetic check that applies to the whole infinite tail.

## 1. What survives averaging

Write $z_j$ for the positive-frequency complex amplitudes of [the ring experiment](ring.md#1-the-array-and-its-linear-blind-spots), with $j$ now indexing successive modes. The two real readings form $Z=(E_{11}-E_{22})/2+iE_{12}$. Set $x=z_1,\ y=z_2,\ z=z_3,\ w=z_4$. From $(q_0,m_0)=(1,0)$ iterate $(q,m)\mapsto(3q+4m,2q+3m)$. Use charges $h_j=m_j/2\bmod 49$. This division is harmless since 2 is a unit. A station shift acts by $z_j\mapsto\omega^{h_j}z_j$ with $\omega$ ranging over the 49th roots of unity.

| Mode | $x$ | $y$ | $z$ | $w$ |
|---|---:|---:|---:|---:|
| Weight $q_j$ | 3 | 17 | 99 | 577 |
| Charge $h_j$ | 1 | 6 | 35 | 8 |

At weight $W$ read the Taylor coefficient of the **mean** of $Z$ at $\tau^{W-2}$. By the [grading rule](ring.md#2-the-grading-of-the-nonlinear-signal), a monomial with net exponents $a_j$ (copies of $z_j$ minus copies of $\bar z_j$) can occur only if
$$
 \sum_j a_j h_j=0\pmod{49},\qquad
 W=\sum_j |a_j|q_j+2\sum_j b_jq_j+2s,\qquad b_j,s\ge0.
$$
Here $b_j$ counts extra conjugate pairs and $s$ counts powers of the speed parameter. At minimum weight all these extras vanish. Products of already determined invariants can be subtracted even before choosing a station origin. All calculations at a fixed weight involve only finitely many inputs.

For any nonconstant monomial $M$ with nonzero net vector, write $L_M(M)$ for its minimum-weight contribution together with its conjugate partner. This is a real-linear map on the complex plane. We use three results of [the smaller-ring analysis](ring.md), whose coefficient calculations are independent of ring size.

* A mode and its own conjugate give a nonzero multiple of the squared magnitude.
* A pair of signed harmonics at distinct weights gives an invertible $L_M$ whenever the charges cancel.
* For a mode whose charge has order $d$, its pure $d$th power gives an invertible $L_M$ on an odd ring. For $d=1$ this is the linear response.

The other maps needed below are certified in section 4.

## 2. The first modes and a collision

Weights 6 and 34 give $|x|^2$ and $|y|^2$ successively. At 34 there is no term linear in $y$ with enough copies of $x$ to cancel its charge. Consider the following cases.

### Both $x$ and $y$ present

Weight 35 gives $x^6\bar y$, hence $\rho=x^6/y\ne0$. Below 139 every surviving term depends only on these known quantities. Indeed for $3|a|+17|b|+99|c|\le140$ and $a+6b+35c\equiv0$ the only net vectors besides multiples of $(6,-1,0)$ are the following and their negatives.

| Weight | First product | Second product |
|---|---|---|
| 139 | $p=xy^8$ | $t=x^2y^2z$ |
| 140 | $\rho p=x^7y^7$ | $\rho t=x^8yz$ |

This small enumeration and those below are checked directly. A pair $z\bar z$ costs 198 and no speed correction costs just one unit. Thus the residual readings are exactly the sums of the two indicated maps in each row.

For each map let $\sigma_-,\sigma_+$ denote its smaller and larger singular values. Section 4 gives the following strict bounds.

| Input | Lower bound on $\sigma_-$ | Upper bound on $\sigma_+$ |
|---|---:|---:|
| $p$ | $22\cdot10^{-6}$ | $23\cdot10^{-6}$ |
| $t$ | $16\cdot10^5$ | $17\cdot10^5$ |
| $\rho p$ | $18\cdot10^{-3}$ | $19\cdot10^{-3}$ |
| $\rho t$ | $84\cdot10^6$ | $85\cdot10^6$ |

Compare two profiles giving the same data. The first row of products implies $|\Delta t|\le 2\cdot10^{-11}|\Delta p|$. The second implies $|\Delta t|\ge 2\cdot10^{-10}|\Delta p|$ after cancelling the common nonzero $|\rho|$. Therefore both differences vanish. This works for every phase of $\rho$. Now $x^{49}=p\rho^8$ determines $x$ up to a station shift. Then $\rho,t$ determine $y,z$.

Order 138 is sharp for this step. Replace $(x,y)$ by $(e^{i\theta}x,e^{6i\theta}y)$, keeping $\rho$ fixed. Since $L_t$ is invertible, there is a unique new $t$, hence a new $z$, that keeps weight 139 fixed as well. Unless $e^{49i\theta}=1$ these profiles are inequivalent. With a known two-mode cutoff, $t=0$ is fixed and the first row already suffices at order 137. Orders below that leave the displayed continuous rotation undetected.

### Only $x$ present among the first two

With $y=0$, the only nonzero surviving net vectors through 147, up to sign, give $x^{14}z$ at 141 and $x^{49}$ at 147. Their maps are invertible. Extras multiplying the former by weight 147 use known quantities. Fix $x$ up to a shift and recover $z$.

### Only $y$ present among the first two

First read $|z|^2$ at 198. Through weight 416 the only nonzero surviving nets up to sign give $\bar y^{14}z$ at 337 and $y^7z^3$ at 416. The first determines $z/y^{14}$. If $z\ne0$, divide the second product by the cube of this ratio to get $y^{49}$. Again this fixes the phase up to a shift since 6 is a unit modulo 49.

When $z=0$, the fourth mode can enter before $y^{49}$. The only surviving nonzero nets up to sign through 833 now give $y^{15}w$ at 832 and $y^{49}$ at 833. Both maps are invertible and the former cannot contribute a correction one unit later. This also recovers $w$.

### Neither present

The third charge has order seven. A pure third mode is determined up to the seven choices realized by station shifts. Section 5 handles an arbitrary tail when the third mode is present.

## 3. The infinite tail when the first or second mode is present

After fixing one shift, suppose $z_i$ is next with $i\ge4$ and $Q=q_i$. A neutral charge is read directly at $Q$. Otherwise find the **least weight** $D$ of a product of known nonzero signed harmonics cancelling $h_i$. Use copies of $x$ or its conjugate if available to get $D\le24\cdot3=72$. This excludes $z$ and every higher mode from the minimum. When $x=0$, copies of $y$ or its conjugate give $D\le24\cdot17=408$, excluding all modes from the fourth on.

Thus the only sets of candidate indices are $\{1\},\{1,2\},\{2\},\{2,3\}$ according to which coefficients are available. For each index one need try only signed counts from $-24$ to 24. A larger absolute value can be decreased by reducing modulo 49. The charge sequence repeats after 21 steps, as the initial pair returns modulo 49. Enumeration gives a unique minimum for every nonneutral residue in each case.

| Candidate indices | Largest minimum $D$ | Quadratic cases | Other nonneutral cases |
|---|---:|---:|---:|
| 1 | 66 | 2 | 18 |
| 1, 2 | 63 | 4 | 16 |
| 2 | 374 | 2 | 18 |
| 2, 3 | 215 | 4 | 16 |

Since $D<Q$ and $q_{i+1}>2Q$, the first possible terms involving an unknown are exactly $z_i$ times the minimizing product and its conjugate partner at $Q+D$. Two unknown factors, any extra pairs and all speed corrections are excluded. The multiplier of $z_i$ is known and nonzero. Invertibility follows from the distinct-weight quadratic calculation or the modular certificate below. This proves the induction even if the coefficient being tested is zero.

## 4. Exact coefficient certificates

The [Python check](check_orbit49.py) uses integer arithmetic throughout. Run `python3 -I -B metric/check_orbit49.py` from the repository root and compare [the results](orbit49_results.txt). Here is how to reproduce the recurrence.

Give each distinct signed harmonic a formal coefficient $i t_j$ with signed frequency $k_j=\pm\sqrt2 m_j$. Treat opposite signs as independent inputs. At minimum weight set the squared-speed parameter to zero. With $\tau$ the affine parameter in the [geodesic equations](phase.md#2-the-geodesic-and-the-proper-time-powers), use the scaled variables
$$
 U=u/\tau,\quad h=\tau wv,\quad a=\tau P_X,\quad b=\tau P_Y/i,\quad
 R=\exp(i\int_0^\tau wc_{\rm phys}\,d\tau).
$$
Here $w=\dot u$ locally denotes velocity, and $c_{\rm phys}$ is the curl field in those equations. Let $E_j=\exp(q_j X+i k_jY)$ and form
$$
 f_j=t_j\tau^{q_j}E_j U^{q_j-1},\qquad
 (c,C_X,C_Y,H)=\sum_j f_j(1,q_j,k_j,(q_j-k_j)^2).
$$
Thus $c_{\rm phys}=ic/\tau$. Subscript $u$ on these sums denotes replacing $U^{q_j-1}$ by $(q_j-1)U^{q_j-2}$. For compactness put $A=C_X,\ B=C_Y$. With $\partial=\tau\,d/d\tau$ the equations become
$$
\begin{aligned}
 (\partial-1)h&=(h^2-w^2c^2)/4+(a^2-b^2)/2+w(Ba-Ab),\\
 (\partial-1)a&=-w^2B_u-whB/2-w^2cA/2-wcb,\\
 (\partial-1)b&=-w^2A_u-whA/2-w^2cB/2-wca,\\
 \partial E_j&=E_j(q_ja-k_jb),\qquad
 \partial w=wh/2,\qquad \partial R=-wcR,\qquad
 (\partial+1)U=w .
\end{aligned}
$$
The constant terms of $U,w,E_j,R$ are one, all others zero. At each positive multiindex of weight $W$ solve in the displayed order by division by $W-1,W,W+1$. The first three right sides need only lower degrees since the field sums each contain an explicit input factor and $h,a,b$ have zero constant term. With $G=A-B,\ V=a-b$, the [electric tensor](tidal.md#2-exact-electric-tensor-and-linear-response) gives
$$
 \tau^2 Z=R\left[-\tfrac12(w^2H_u+whH/2)
 +\tfrac14 w^2(G^2+cH)+\tfrac14(V-wG)^2-\tfrac12wGV\right].
$$

For a monomial $M$ of total degree $d$ let $C_+$ be the resulting real coefficient and $C_-$ the coefficient with every frequency reversed. Undoing the formal input substitution gives
$$
 L_M(M)=i^{-d}(C_+M+C_-\overline M).
$$
The singular values are $\big||C_+|-|C_-|\big|$ and $|C_+|+|C_-|$. For the four colliding products, enclose $\sqrt2$ between consecutive multiples of $2^{-280}$ using integer square root, then round every product and division outwards on the same grid. The check verifies the strict bounds of section 2 by integer comparisons.

For other mixed products only nonvanishing of $C_+^2-C_-^2$ is needed. Reduce modulo the prime 4663 with $\sqrt2\mapsto676$. Every divisor in the requested recurrences is checked to be a unit by modular inversion. A nonzero image certifies a nonzero exact value. This same finite test works for arbitrarily high $i$ because $(q_i,m_i)$ also returns after 21 steps modulo 4663. For the powers of $U$ it suffices to reduce the exponent modulo 4663, since $U$ has constant term one and $U^{4663}=1$ through every tested total degree in that field. The check treats the higher input as independent even when its reduced label coincides with a lower one. Quadratic cases use the real proof for distinct **actual** weights, since the modular reduction can make those weights coincide.

## 5. When the first hidden charge has order seven

There is a second infinite class with an exact inverse. **If the first occupied mode invisible to the linearized mean has charge of order seven, all modes are recoverable up to a common shift.** In particular this covers $x=y=0$, $z\ne0$ with an arbitrary tail. Profiles with only linearly visible modes are also identifiable.

Call a charge zero modulo 49 *neutral*. Call the other charges *hidden*, distinguishing order seven (nonzero multiples of seven) and order 49 (units). To identify the first occupied hidden mode, compare any two profiles and take the earliest such index $j$ of either. Write $B=q_j$. Neutral modes below $2B$ can be read successively by linear response since every term containing a hidden factor needs at least two. At $2B$ the only new term is the squared magnitude of the first hidden coefficient. Thus both profiles have the same first hidden index, or neither has one and linear comparison finishes the proof.

Suppose $b=z_j$ has charge of order seven. The index $j$ is a multiple of three, but not of 21. Both next indices have unit charge. Each would need another unit to survive modulo seven, already costing more than $7B$. The next possible nonunit index is three steps away. At $7B$ the pure seventh power determines $b$ up to a shift. Fix that shift. The remaining shifts form a group of order seven.

Write $b^{[d]}=b^d$ for $d\ge0$ and $\bar b^{-d}$ otherwise. Any charge divisible by seven is balanced by a unique least-cost factor $b^{[d]}$ with $-3\le d\le3$. This costs at most $3B$, while the next hidden mode costs more than $5B$ and neutral modes cannot change charge. Thus an unknown nonunit mode of weight $P>B$ can be read at $P+|d|B$ by its product with this factor, provided earlier terms involving units are accounted for. Its map is invertible by linear response, the quadratic argument or the check below.

### The first unit and its neighbor

Let $u=z_i$ be the first occupied unit of either profile and $Q=q_i$. If there is none, the nonunit comparisons suffice. All nonunit indices between $j$ and $i$ are settled before $Q$ by the weight gap. At $2Q$ the magnitude of $u$ is common, since each unit requires at least one more. The unit charges are $+1$ or $-1$ modulo seven. Before any other unit is involved, the first unknown phase product is
$$
 b^{[e]}u^7,\qquad eh_j+7h_i\equiv0\pmod{49},\qquad
 W_1=7Q+|e|B.
$$
Indeed lower powers with nonzero net exponent cannot pass modulo seven, and the least-cost balancing factor is unique.

Only the very next mode $v=z_{i+1}$ can intervene, since $q_{i+2}>25Q$. If its charge is divisible by seven, its first comparison weight is at most $q_{i+1}+3B<7Q$. Read it as above, then use $W_1$. If it is a unit, its charge is opposite to that of $u$ modulo seven. Its first product is
$$
 b^{[f]}uv,\qquad fh_j+h_i+h_{i+1}\equiv0\pmod{49},\qquad
 W_2=Q+q_{i+1}+|f|B.
$$
Here $e,f$ always use representatives in $[-3,3]$. No other net exponents of these units besides the two indicated pairs and their conjugates need consideration through $W_1+2$. Indeed two copies of $v$ cost more than this. With one positive copy the net exponent of $u$ must be $1$ modulo seven, and even six copies would cost too much. With no $v$, net exponent zero gives known magnitude terms and the only other possibilities are $\pm7$.

By the recurrence,
$$
 W_2-W_1=-q_{i-1}+(|f|-|e|)B .
$$
This is negative if $i>j+1$. For $i=j+1$ the complete table is

| $j\bmod21$ | 3 | 6 | 9 | 12 | 15 | 18 |
|---|---:|---:|---:|---:|---:|---:|
| $e$ | $-3$ | 2 | $-1$ | 1 | $-2$ | 3 |
| $f$ | $-2$ | 3 | 0 | 2 | $-1$ | $-3$ |

When $W_2<W_1$, read $uv$ first. Any terms with the same net exponents at $W_1$ are then known, since $v\bar v$ is too costly. Recover $u^7$ at $W_1$. The remaining seven choices are exactly the shifts preserving $b$, since $h_i$ is a unit. Then $uv$ fixes $v$ in the chosen frame.

### Exact ties at indices 6 and 12 modulo 21

In both tied cases $e>0$ and $f=e+1$. At the common weight $W$ the two unknown products are $b^e u^7$ and $b^{e+1}uv$. At $W+2$ they recur with a single speed correction. No extra conjugate pair costs two, no neutral input has weight two, and a different balancing factor costs at least $B$ more. The products have degrees differing by four, hence the same factor $i^{-d}$ in section 4.

For each product take a column of two coefficients $C_+$ at speed powers zero and one, and similarly $C_-$ with reversed frequencies. After removing the common factor, the two real equations have columns $C_++C_-$ and the two imaginary equations have columns $C_+-C_-$. Both two-by-two determinants are nonzero for each tied class, as checked below. Thus the products are recovered together. The same sevenfold alignment finishes this step.

### Later modes and verification

Every later nonunit uses its unique cheapest power of $b$. For a later unit, multiply by one signed copy of $u$ to cancel modulo seven, then by the cheapest $b^{[d]}$ to cancel modulo 49. This is uniquely cheapest. A unit factor is mandatory, the sign is forced for a single copy of $u$, and the cost $Q+3B$ is less than $2Q$ or any later unit weight. For either kind of mode this added cost is below the new weight, so the same induction as in section 3 applies.

The check enumerates all six residues of $j$, all nonzero charge classes of the new input, all seventh-power products for units, and all mixed unit pairs up to interchange and conjugation. Quadratics again use the analytic argument. The prime 4663 suffices for 576 higher products. Where a divisor is not invertible, check every lift of the indices modulo 63 instead. This gives 756 further tests at the prime $471978251263$, with $\sqrt2$ mapped to $471823795403$ and Pell period 63. For the tied products use this latter prime directly at all three lifts of each tied class. To compute speed order one, add $\mu\tau^2/2$ to the right side for $(\partial-1)h$ in section 4 and assign the new variable weight two. The script verifies both determinants at every lift.

This leaves profiles whose first hidden mode is a unit at index four or later outside the general recovery results here.

The result is an exact inverse for a prescribed measurement protocol and metric family. It gives no uniform stability claim for the multimode 49-station experiment. Even a single second mode can hide phase until proper-time order 831. The geometry and free-fall dynamics are inputs, and recoverability supplies no selection rule for the number of stations or states.
