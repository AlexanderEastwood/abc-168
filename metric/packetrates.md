# When can a packet update succeed without learning its label?

On the twelve-direction ABC design, **nine identical inputs** suffice to return one exact successor with certainty. Asking for two, three or four successors gives the same optimal chance, **90%**. Asking for five makes success impossible even with a failure flag.

On the four-direction design the best chance to update a packet of three into another packet of three is $3/4$. Two such updates on independent labels succeed together at most $9/16$ of the time, even with a joint device. When the two packets have the **same unknown label**, a joint update succeeds with certainty.

## 1. Experiment and results

The [plane criterion and calculator](packetplane.md) extend this analysis to all input and output counts for twelve directions, including a separate result for packets of mixed orientation.

Take either [ABC qubit design](spinrays.md). The source supplies $`m\ge1`$ identical copies of an unknown pure state $`\psi_i`$ from the design. The apparatus must return $`k\ge1`$ copies of its image under the orientation-reversing move B. Undoing a known output unitary reduces the target to $`\bar\psi_i^{\otimes k}`$. The device knows the design, with no label or correlated memory supplied. It can announce failure, but all successes must be exact. No preparation of extra copies from an arbitrary unknown qubit is assumed.

Let $`p_{m,k}`$ be the best worst-label success probability of a completely positive trace-nonincreasing operation. It is also the best uniform-average probability. The proper rotations of each design act transitively on its labels. Randomize by such a rotation on the inputs and undo its complex conjugate on the outputs. This equalizes the probabilities at their uniform mean and preserves correctness.

**Minimum inputs for the twelve rays.** All entries are sharp.

| Output copies $k$ | 1 | 2 | 3 or 4 | 5 through 10 | 11 or more |
|---|---:|---:|---:|---:|---:|
| Minimum $m$ for any positive chance | 6 | 8 | 9 | 10 | 11 |

For certainty write $k=10a+s$ with $`1\le s\le10`$. Then

```math
 p_{m,k}=1\quad\Longleftrightarrow\quad
 m\ge 10a+\begin{cases}9&s=1,\\10&2\le s\le10.\end{cases}
```

All probabilities through ten inputs are as follows. For larger inputs the two thresholds above still hold, and Section 2 gives a fixed-size optimization for the intermediate probabilities.

| $m$ | $k=1$ | $k=2$ | $k=3,4$ | $`k=5,\ldots,10`$ | $`k\ge11`$ |
|---|---:|---:|---:|---:|---:|
| 1 through 5 | 0 | 0 | 0 | 0 | 0 |
| 6 or 7 | $3/5$ | 0 | 0 | 0 | 0 |
| 8 | $4/5$ | $4/5$ | 0 | 0 | 0 |
| 9 | 1 | $9/10$ | $9/10$ | 0 | 0 |
| 10 | 1 | 1 | 1 | 1 | 0 |

**Four rays.** For any $k$, certainty requires and suffices that $`m\ge2\lceil k/2\rceil`$. The minimum for a positive chance is the smaller of this threshold and three. Section 3 gives a closed expression for every probability.

## 2. Gram matrices and independent slots

Write $`G_{ij}=\langle\psi_i,\psi_j\rangle`$ for the normalized spinor Gram matrix, $`G_j`$ for its entrywise $j$-th power, $N$ for the number of labels and $`\circ`$ for entrywise multiplication. The exact optimization, including the possibility of linearly dependent inputs, is

```math
 p_{m,k}=\max_{E\succeq0}\frac{\mathrm{tr}\,E}{N},\qquad F=G_m-\overline{G_k}\circ E\succeq0.
```

The diagonal of $E$ records the success probabilities. Apply the successful Kraus operators with an orthogonal flag for each. Every contribution to the reduced output is positive and supported on the target line, so the flagged vector factors into the target times an environment vector whose squared norm is that probability. The environment Gram matrix is $E$. The failed part has Gram matrix $F$. Conversely, choose vectors realizing the two positive semidefinite matrices and put the successful and failed branches in orthogonal subspaces. Matching the input Gram matrix gives an isometry on the span, which can be extended using extra output space. This is the pure-state transformation criterion of [Chefles, Jozsa and Winter, Theorems 2 and 3](https://arxiv.org/pdf/quant-ph/0307227#page=6).

For an independent product of tasks, require every output to be correct on a single joint success event. The best probability is the **product of the individual probabilities**. To prove the upper bound use the dual

```math
 \inf_{Z\succeq0}\mathrm{tr}(G_m Z),\qquad G_k\circ Z\succeq I/N.
```

Indeed the adjoint of multiplication by $`\overline{G_k}`$ is multiplication by $`G_k`$ for the trace inner product. The primal is feasible with $E=0$ and bounded by one. The dual is strictly feasible with $Z=2I$, so the values agree by [Slater's theorem, Watrous, Theorem 1.18](https://cs.uwaterloo.ca/~watrous/TQI/TQI.pdf#page=63), taking the two primal blocks to be $E,F$. For independent labels the two Gram matrices are tensor products. Tensoring dual feasible points gives a feasible product point with the product objective, even if the actual device can act jointly. Taking infima proves the upper bound. Independent optimal operations attain it at every label tuple.

If several slots instead share a single input label, concatenate their identical copies. Their joint probability is $`p_{\sum m_i,\sum k_i}`$. For several mutually independent groups of shared labels multiply these group probabilities. These statements assume the same design and target rule within a group. An identical sequence of controls applied to initially unrelated states does not supply duplicate labels.

For comparison, if three stations must share the *classical labels* of $r$ independent groups of $N$ choices each, their [ATG shared-index cost](raymemory.md) at perimeter $P$ is $`(P/2)r\log_2 N`$. That cost makes a stronger demand than these quantum packet updates. A detector need never identify the label. For example with nine copies any eleven of the twelve input packets span the symmetric space by Vandermonde independence. A positive effect that identifies the twelfth label with no false positives must vanish, even though a single exact successor can be produced deterministically.

## 3. All probabilities for the tetrahedron

Put $`r=1/\sqrt3`$ and extend the list $`(\mu_0,\mu_1,\mu_2,\mu_3)=(1,\sqrt3,3,\sqrt3)`$ periodically. Define

```math
 X=\mu_m r^m,\qquad Y=\mu_m r^k/\mu_{m+k}.
```

Then

```math
 p_{m,k}=
 \begin{cases}
 1 & X\le Y,\\
 (1-X)/(1-Y)& X>Y .
 \end{cases}
```

Here $`X\le1`$, so the second denominator is positive. In particular $`p_{3,3}=3/4`$ and $`p_{6,6}=1`$, giving the independent and shared examples above.

**Proof.** Choose one state at the north pole and the other three as $`(1,\sqrt2\,w)/\sqrt3`$ for the three cube roots of unity $w$. Write $`G_j=I+r^j A_j`$ for $`j\ge1`$. The matrix $`A_j`$ has zero diagonal and off-diagonal entries equal to the $j$-th powers of the one-copy overlap phases. These phases are one at the pole and $`\pm i`$ on the ring. Direct multiplication gives $`A_j^2=3I+c_j A_j`$ with $`c_j=2,0,-2,0`$ according to residue $0,1,2,3$. Since the trace vanishes, the least eigenvalue is $`-\mu_j`$.

After rotation averaging, the successful environment matrix must have the form $`pI+xA_{m+k}`$ with real $x$. In detail, a rotation $`U\psi_i=\lambda_i\psi_{\pi(i)}`$ gives a transformed success vector at label $i$ equal to $`\lambda_i^{m+k}`$ times the old vector at $`\pi(i)`$. This includes the output phase from undoing $`\bar U`$. Thus the ratio of $`E_{ij}`$ to the $(m+k)$-th power of the overlap phase is constant on ordered distinct pairs after averaging. Tetrahedral rotations are transitive on these pairs, and Hermitian symmetry makes the ratio real.

Consequently $`x\le p/\mu_{m+k}`$ and

```math
 F=(1-p)I+(r^m-r^k x)A_m,\qquad
 1-p\ge X-pY.
```

These necessary conditions suffice by taking $`x=\min(r^{m-k},p/\mu_{m+k})`$. Both coefficients of the $A$ matrices are then nonnegative. Solving gives the claimed formula. For $`m\lt k`$ one has $X>Y$. For $m=k$ the condition $`X\le Y`$ holds precisely for even $k$. When $m=k+1$ the residue $m+k$ is odd, so $X=Y$. Further inputs can be discarded. Finally $X=1$ only for $m=1,2$, proving both thresholds.

## 4. Exact certificates for twelve rays through ten inputs

Use the [two-ring coordinates](raypacket.md#3-twelve-directions) $`z=t\zeta^j`$ with $t^2+t-1=0$, $`\zeta=e^{2\pi i/5}`$ and $`j=0,\dots,4`$, together with $`0,\infty`$. Use symmetric tensor coordinates

```math
 v_m(z)=(1,z,\ldots,z^m)^{\mathsf T},\qquad
 R_m=\mathrm{diag}\left(\binom m0,\ldots,\binom mm\right).
```

The basis vectors are sums of all strings of each weight. Input and output squared norms use $`R_m`$ and $`R_k`$ respectively. At the finite inputs the normalized column is $`v_m(z)/(1+|z|^2)^{m/2}`$. At infinity take the last basis vector. For $`m\le10`$ the input labels span the symmetric space, so the successful Kraus matrices on that space have range in the symmetric output space.

The rows of any such matrix give polynomials $`P_0,\ldots,P_k`$ of degree at most $m$. Successful pure outputs require $`P_{j+1}(z)=\bar zP_j(z)`$ at finite labels for $`0\le j\lt k`$, admitting zero. Thus impose

```math
 P_{j+1}(0)=0,\qquad [z^m]P_j=0,\qquad
 zP_{j+1}(z)=t^2P_j(z)\quad\text{on the rings}.
```

Equate the five residue classes of powers of $`\zeta`$ on each ring. Equivalently each residue gives two rational equations by reducing powers of $t$ via $t^2=1-t$ and setting both coefficients to zero. These are exact even for complex unknowns since both roots have to work.

The [rational elimination](check_packetrates.py) gives zero solution space at $(m,k)=(5,1),(7,2),(8,3),(9,5),(10,11)$. This proves all zero entries by discarding surplus inputs or outputs. The deterministic $9$ to $1$ construction is in [the one-output calculation](raypacket.md#5-nine-copies-and-uniqueness). The [ten-copy unitary](spinrays.md#7-can-extra-copies-replace-the-sign-record) supplies ten or fewer outputs from ten inputs.

**Intermediate probabilities.** Let $`K_1,\ldots,K_d`$ be any rational basis of the allowed matrices. Define $T$ as the uniform mean of the normalized input columns times their adjoints in these coordinates. With $`a,b=0,\ldots,m`$,

```math
 12T_{ab}=\delta_{a0}\delta_{b0}+\delta_{am}\delta_{bm}
 +5\,\mathbf 1_{5\mid a-b}
 \sum_{t^2+t-1=0}t^{a+b}\left(\frac{3+t}{5}\right)^m.
```

Put $`M_{ij}=K_i^\dagger R_k K_j`$, $`S_{ij}=\mathrm{tr}(M_{ij}T)`$ and $`D(H)=\sum H_{ij}M_{ij}`$. The real symmetric $S$ is positive definite because the inputs span and the matrices are independent. The allowed successful operations are described by $`H\succeq0`$ with $`D(H)\preceq R_m`$. Indeed writing each Kraus matrix as $`\sum_i a_{li}K_i`$ gives $`H_{ij}=\sum_l\bar a_{li}a_{lj}`$, and conversely one factors $H$.

The following table specifies the candidate and its certificate via

```math
 H_*=\frac pd S^{-1},\qquad
 J=\frac{R_m^{-1}D(H_*)-\ell I}{1-\ell},\qquad W=J R_m^{-1}.
```

| $(m,k)$ | $d$ | $p$ | $`\ell`$ | $`h=\mathrm{tr}\,J`$ |
|---|---:|---:|---:|---:|
| $(6,1)$ | 2 | $3/5$ | 0 | 4 |
| $(7,1)$ | 4 | $3/5$ | $3/7$ | 2 |
| $(8,1)$ | 6 | $4/5$ | $4/7$ | 4 |
| $(8,2)$ | 3 | $4/5$ | $4/7$ | 4 |
| $(9,2)$ | 6 | $9/10$ | $9/14$ | 6 |
| $(9,3)$ | 4 | $9/10$ | $9/14$ | 6 |
| $(9,4)$ | 2 | $9/10$ | $9/14$ | 6 |

For each row the script checks $J^2=J$, its trace, success $p$ on every input, and

```math
 h\,\mathrm{tr}(M_{ij}T)=p\,\mathrm{tr}(M_{ij}W)
 \qquad\text{for all }i,j .
```

These identities suffice. Since $J$ is self-adjoint for $`R_m`$, it is an orthogonal projector in that metric. Thus $`D(H_*)\preceq R_m`$ and $`W\succeq0`$. Every feasible $H$ has mean success

```math
 \mathrm{tr}(D(H)T)=\frac ph\,\mathrm{tr}(D(H)W)
 \le\frac ph\,\mathrm{tr}(R_m W)=p.
```

Equality forces $`(R_m-D(H))W=0`$ by positivity and zero trace of the product. The script checks that the flattened matrices $`M_{ij}W`$ have rank $d^2$, so $H$ is unique. The successful operation on the symmetric input space is therefore unique, and its minimum Kraus count is $d$ since $`H_*`$ has full rank.

## 5. Why the thresholds repeat

At $`m\ge11`$ the twelve input vectors are independent. The Gram matrix $`G_m`$ is positive definite, and taking $`E=\lambda_{\min}(G_m)I`$ in Section 2 gives positive success for every $k$. For deterministic conversion the environment matrix must have unit diagonal and satisfy $`G_m=\overline{G_k}\circ E`$. Taking the magnitude on any nonorthogonal distinct pair proves $`m\ge k`$.

Whenever both counts exceed ten we can subtract ten from each without changing deterministic feasibility. On nonzero entries the phase ratio $`G_{ij}^{10}/\bar G_{ij}^{10}`$ is a vertex phase difference by the [ten-copy unitary criterion](spinrays.md#7-can-extra-copies-replace-the-sign-record). It can be removed from or restored to the environment by a diagonal unitary conjugation. On zero overlaps the reduced counts are still positive, so the equations there remain trivial. Repetition reduces certainty to $`1\le k\le10`$, proving the stated formula. This cancellation is specific to certainty because the failure matrix is then zero.

## 6. How fast does uncertainty disappear?

On either design let $r$ be the largest one-copy absolute overlap between distinct labels. Then $r^2=1/3$ or $`(1+1/\sqrt5)/2`$. A row-sum bound on $`G_m`$ and the diagonal environment construction give

```math
 1-p_{m,k}\le (N-1)r^m
```

for every output size. Conversely, for $k>m$ the closest pair gives $`r^m\le p_{m,k} r^k +1-p_{m,k}`$ by positivity of the two Gram matrices with constant diagonals. Thus failure lies between $(1-r)r^m$ and $(N-1)r^m$ whenever extra outputs are requested.

For equal counts the failure is zero at the deterministic periods and of order $r^m$ elsewhere. Choose three mutually nearest neighbors. Their one-copy overlap product has phase $`\phi`$ with $`2\phi=\pm\pi`$ at three and $`2\phi=\pm\pi/5`$ at five by the [triangle products](spinrays.md#7-can-extra-copies-replace-the-sign-record). Such a triple exists at five by taking the north pole and two adjacent vertices on the upper ring. Let $`\delta\in[-\pi,\pi]`$ represent $`2m\phi`$ modulo $`2\pi`$, and $`c=\cos(\delta/3)`$. Then

```math
 1-p_{m,m}\ge \frac{r^m(1-c)}{1-r^m c}.
```

Indeed put $`p=p_{m,m}`$, and for the three cyclic edges set $`\beta_{ij}=2m\arg G_{ij}`$. Section 2 implies $`\mathrm{Re}(e^{-i\beta_{ij}}E_{ij})\ge1-(1-p)/r^m`$ on each edge. Their sum is at most $3pc$. To see this, form the Hermitian matrix with zero diagonal and entries $`e^{i\beta_{ij}}/2`$ on these edges. Its trace product with the three-label restriction of $E$ is the sum in question. Diagonal phase changes make all three cyclic phases $`\delta/3`$. Fourier diagonalization gives largest eigenvalue $c$, and the positive matrix has trace $3p$. Rearrangement proves the bound. Off the deterministic periods the finitely many possible values of $c$ stay strictly below one.

## 7. A second rate for twelve directions

The twelve-ray design has two nonzero absolute overlaps between distinct labels,

```math
 r=\sqrt{(1+1/\sqrt5)/2},\qquad q=\sqrt{(1-1/\sqrt5)/2}.
```

Suppose $`m\ge k`$ but certainty is impossible. Section 5 puts the counts in the form

```math
 m=10a+M,\qquad k=10a+K,\qquad
 1\le K\le M\le9,\quad (M,K)\ne(9,1).
```

As $a$ grows, the failure probability has **two possible exponential rates**. The constants implicit in $`\Theta`$ are strictly positive and independent of $a$.

```math
 1-p_{m,k}=
 \begin{cases}
 \Theta(q^m) & (M,K)\in\{(6,1),(7,1),(8,1),(8,2),(9,2),(9,3),(9,4)\},\\
 \Theta(r^m) & \text{otherwise}.
 \end{cases}
```

The faster cases coincide exactly with the seven intermediate probabilities in Section 4. The following argument tests all 44 cases using the same small matrix.

**Matching the nearest pairs.** Let $`A_j`$ be the Hermitian matrix with entries $`(G_{uv}/r)^j`$ on the nearest edges $`|G_{uv}|=r`$ and zero elsewhere. There are five neighbors per vertex. By rotation averaging, an optimal $E$ restricts on these edges to $`x A_{m+k}`$ with real $x$ by the phase rule of Section 3. The rotations are transitive on directed edges because they are transitive on vertices and the fivefold stabilizer cycles the neighbors.

For any positive semidefinite matrix $C$ with unit diagonal that restricts to $`y A_j`$ on these edges,

```math
 60y=\mathrm{tr}(A_j C)\le12\lambda_{\max}(A_j).
```

The bound is attained. Start with twelve times the projector onto a unit top eigenvector, then rotate and average with the phase rule for power $j$. More explicitly each rotation replaces the entry $`C_{uv}`$ by $`\bar\lambda_u^j\lambda_v^j C_{\pi(u),\pi(v)}`$. This preserves positivity and the trace product with $`A_j`$, and makes all diagonals one. Mixing with the identity fills in every smaller nonnegative $y$.

Put $`L=\lambda_{\max}(A_{m+k})/5`$ and $h=m-k$. The matrices $`A_j`$ are periodic in $j$ with period 20 in the basis below. If $`L\lt r^h`$, then $`x\le p_{m,k}L\le L`$ and the magnitude of a nearest entry of $F$ is at least $r^m(1-L/r^h)$. This cannot exceed its diagonal $`1-p_{m,k}`$. Together with the general upper bound in Section 6 this gives the slower rate.

If $`L\ge r^h`$, take $C$ attaining $y=r^h$ and put $`E=(1-\epsilon)C`$. The diagonal of $F$ is $`\epsilon`$. Its nearest entries have magnitude $`\epsilon r^m`$, its five other non-antipodal entries per row have magnitude at most $q^m+q^k$, and antipodal entries vanish. For sufficiently large $a$, take $`\epsilon=10(q^m+q^k)`$. Then $`5r^m\le1/2`$, $`\epsilon\le1`$, and diagonal dominance gives $`F\succeq0`$. This proves the faster upper bound because $h$ is fixed.

**The faster rate cannot improve further.** The minimum largest absolute entry of $`G_M-\overline{G_K}\circ C`$ over all positive semidefinite $C$ with unit diagonal is a positive number $d$. The set is compact and zero discrepancy would mean deterministic feasibility. Take the optimal equalized $E$ at the larger counts. Divide each nonzero-overlap entry of the Gram equation by $`G_{uv}^{10a}`$ and use the phase cancellation of Section 5. The resulting environment matrix is obtained from $E$ by diagonal unitary conjugation. Add $`(1-p_{m,k})I`$ to give it unit diagonal. This sets the diagonal discrepancy to zero, leaves antipodal discrepancies zero, and bounds all others by $`(1-p_{m,k})q^{-10a}`$. Hence $`1-p_{m,k}\ge d q^{10a}`$.

**Reproducing the spectral comparison.** Use north and south spinors $(1,0),(0,1)$, upper-ring spinors $`(1,t\zeta^i)/\sqrt{1+t^2}`$ for the positive root $t$, and corresponding lower spinors $`(-t\zeta^{-i},1)/\sqrt{1+t^2}`$. By inner products, the directed one-copy edge phases in units of $`\pi/10`$ are as follows, with reverse directions negated.

| Edge | Phase |
|---|---:|
| Pole to its ring | 0 |
| Upper $i$ to upper $i+1$ | 1 |
| Lower $i$ to lower $i+1$ | $-1$ |
| Upper $i$ to lower $i+2e$, $`e=\pm1`$ | $e-4i$ |

Indices wrap modulo five. The script counts closed walks at the north pole through length twelve by total phase modulo 20. Multiply the summed phase factors at power $j$ by twelve to get $`\mathrm{tr}(A_j^\ell)`$ at each length $`\ell`$, since rotation symmetry makes the diagonal constant. Newton's identities give the characteristic polynomial. Shift the polynomial's argument by $5r^h$. Its roots are real, so all coefficients are nonnegative exactly when no root is positive. Indeed then each linear factor has nonnegative coefficients, and conversely a positive root would contradict coefficient nonnegativity. The checker also verifies that the constant coefficient after shifting never vanishes in these cases, excluding equality. This compares $L$ with $r^h$.

All computations use $`X=2\cos(\pi/10)`$, $X^4-5X^2+5=0$, $`X^2=(5+\sqrt5)/2`$ and $r=2X^3/5-X$. The cosine recurrence computes the real parts. Each shifted coefficient is either even or odd in $X$ after reduction, so the sign follows by comparing rational multiples of $1$ and $`\sqrt5`$ after removing a possible positive factor $X$. There is no floating-point eigenvalue test.

These asymptotics concern packets prepared at the source. They provide no physical reason for nature to supply redundant copies or to prefer a particular arithmetic label. See [the reproducible checks](check_packetrates.py) and [their results](packetrates_results.txt) for the finite certificates.
