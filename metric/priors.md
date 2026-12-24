# When does the most likely branch give the best correction?

A device applies one of several known unitaries to an unknown input. If we have no other information, we can just undo the most probable one. When is the optimal worst-case error exactly the probability of guessing wrong?

For [three rotations about two axes](collective.md#when-is-guessing-already-optimal), the answer changes sharply with the priors. With equally likely branches it takes four spins. Raising the probability of the identity to 40% reduces the threshold to three spins, and raising it to 50% reduces it to two. Here each of the other branches has half of the remaining probability, and **one** decision controls the whole row.

A surviving quantum record can change the threshold again. With pure records and an optimal measurement that sometimes identifies each branch, a graph specifies exactly which pairs of unitaries must pass the invariant test below. With three branches, [processing the record and spins together can strictly beat every strategy that reads the record first](#5-when-measuring-the-record-first-is-strictly-worse).

## 1. An exact test for any prior

Use the [collective recovery task](collective.md). Branch $j$ applies $`V_j`$ with probability $`p_j>0`$ independently of the input. Every input is allowed, including entanglement with a private reference. The receiver may apply any trace-preserving quantum channel. There is no pre-encoding. Let $`\epsilon`$ be the smallest worst-case trace distance of the recovered joint state to its original value, after averaging the noise. All spaces are finite dimensional. Merge identical unitary channels first and start with **no surviving record**.

Take $`p_0=\max_j p_j`$, and absorb the inverse of branch zero into the known output frame, so $`V_0=I`$. Doing nothing now gives $`\epsilon\le1-p_0`$. We call equality **saturation**. This is equality of error values. It is stronger than saying that one particular decoder is optimal, since the outputs of wrong guesses may still overlap the target.

**Theorem.** Saturation holds exactly when there exists a density matrix $`\tau`$ satisfying, for every complex matrix $D$,

```math
 \boxed{\sum_j p_j |\mathrm{tr}(\tau D V_j)|^2
       \le p_0\,\mathrm{tr}(\tau D^\dagger D).}
```

For each fixed $D$ the constraint is convex in $`\tau`$. It is also a single finite semidefinite test. The vector of linear functionals $`D\mapsto\sqrt{p_j}\mathrm{tr}(\tau D V_j)`$ has matrix $L$ in any fixed orthonormal operator basis. Let $B$ represent $`p_0\mathrm{tr}(\tau D^\dagger D)`$. The constraint is $`B\succeq L^\dagger L`$, equivalently positivity of the block matrix with rows $`(B,L^\dagger)`$ and $(L,I)$.

**Proof.** By the [identity-weight theorem](identityweight.md) saturation is equivalent to the existence of an input density $`\tau`$ such that the probability of passing a projection back onto its purification is at most $`p_0`$ after every recovery. For a recovery with Kraus matrices $`D_l`$ the pass probability is the sum of the displayed left side over $l$. Thus summing the inequality proves sufficiency.

Conversely the identity recovery already passes with probability at least $`p_0`$. Equality forces $`\mathrm{tr}(\tau V_j)=0`$ for every $j>0$. Now use two Kraus matrices

```math
 \sqrt{I-tD^\dagger D},\qquad \sqrt{t}\,D
```

for small positive $t$. The first matrix contributes $`p_0-tp_0\mathrm{tr}(\tau D^\dagger D)+O(t^2)`$, since every wrong-branch amplitude from it vanishes at zero. The second contributes $t$ times the left side of the test. The right derivative must be nonpositive. This proves necessity.

**Smaller matrix for a given witness.** The support of $`\tau`$ must reduce every $`V_j`$. Indeed if $D$ vanishes on the support then $`\mathrm{tr}(V_j\tau D)=0`$ for every such $D$, forcing $`V_j\tau`$ to have range in the support. Unitarity gives equality of subspaces. Restrict to that support, and define

```math
 G_{ij}=\sqrt{p_i p_j}\,\mathrm{tr}(\tau^{-1}V_i\tau^2 V_j^\dagger).
```

Then the test is exactly $`G\preceq p_0 I`$. This is the Gram matrix of the representing vectors $`\sqrt{p_j}\,\tau V_j^\dagger\tau^{-1/2}`$ for the linear functionals in the Hilbert-Schmidt variable $`D\sqrt\tau`$. In particular $`G_{00}=p_0`$ and the other entries of its row must vanish. For equal priors the condition reduces to the [commuting orthogonality test](collective.md#when-is-guessing-already-optimal).

## 2. A sharp transition from two to four spins

Put $X,Y,Z$ for the Pauli matrices, and take

```math
 V_0=I,\qquad
 V_1=\left(\frac{3I+4iX}{5}\right)^{\otimes n},\qquad
 V_2=\left(\frac{3I+4iY}{5}\right)^{\otimes n},
 \qquad p_1=p_2=(1-p_0)/2 .
```

For $`1/3\le p_0<1`$ the **first** number of spins giving saturation is as follows. The two cutoffs are defined exactly below. The intervals are certified by rational arithmetic.

| Most likely probability | First length |
|---|---|
| $`1/3\le p_0\lt p^{(3)}`$ | 4 |
| $`p^{(3)}\le p_0\lt p^{(2)}`$ | 3 |
| $`p^{(2)}\le p_0<1`$ | 2 |

```math
 \begin{aligned}
 0.458602778 &< p^{(2)} < 0.458602779,\\
 0.338823600 &< p^{(3)} < 0.338823601 .
 \end{aligned}
```

One spin cannot satisfy $`\mathrm{tr}(\tau V_1)=0`$, since its real part is $3/5$. The [four-spin witness](collective.md#when-is-guessing-already-optimal) works for all priors by Section 1. A witness at any length extends to a longer row by tensoring with maximally mixed states. Indeed in the Gram test this multiplies each entry by the normalized trace of the associated extra relative unitary, a positive semidefinite correlation matrix acting entrywise. Such multiplication preserves the order bound by tensoring Gram representations and leaves the diagonal unchanged.

**Three real parameters.** For $n=2,3$, average a feasible $`\tau`$ over permutations, spin reversal and the interchange of $X,Y$ sending $Z$ to $-Z$. Spin reversal is the antiunitary $`Y^{\otimes n}`$ followed by complex conjugation in the computational basis. It negates every Pauli matrix and conjugates $i$, fixing the rotations. Interchange is conjugation on every site by $`(X+Y)/\sqrt2`$. These symmetries preserve feasibility by the boxed test, convexity and equal side priors. In the Pauli expansion only even weights survive reversal, so only the identity and pairs remain. Permutation symmetry and interchange give

```math
 \begin{aligned}
 T(s,u,w)&=2^{-n}\left(I+
 \sum_{i\lt j}\sum_{a,b=1}^3 C_{ab}\sigma_a^{(i)}\sigma_b^{(j)}\right),\\
 C&=\begin{pmatrix}
 c&u&w\\
 u&c&-w\\
 w&-w&1-2c-hs
 \end{pmatrix},
 \qquad
 (c,h)=\begin{cases}
 (9/16,4)&n=2,\\
 (3/16,2)&n=3.
 \end{cases}
 \end{aligned}
```

Here $`(\sigma_1,\sigma_2,\sigma_3)=(X,Y,Z)`$. The constraints $`\mathrm{tr}(T V_j)=0`$ for $j=1,2$ give $`c=9/(16\binom n2)`$ by expansion. The parameter $s$ is the weight outside the symmetric subspace, so $`0\le s\le1`$, and $`|u|,|w|\le1`$ since they are Pauli expectations. To see the formula for $s$, use $`\sum_a\sigma_a\otimes\sigma_a=2\,\mathrm{Swap}-I`$. For two spins the swap is $`2P_{\rm sym}-I`$. For three the sum of the three swaps is $`3P_{\rm sym}`$, by subtracting the vanishing totally antisymmetric projector from the symmetric one.

**Exact cutoffs.** Write $`W_\pm=V_1\pm V_2`$. Define

```math
 \begin{aligned}
 f_\pm(T)&=\frac12\sup_D\left(2\,\mathrm{Re}\,\mathrm{tr}(T D W_\pm)
                         -\mathrm{tr}(T D^\dagger D)\right),\\
 g_n&=\min_{T(s,u,w)\succeq0}\max(f_+(T),f_-(T)),\qquad
 p^{(n)}=\frac{g_n}{g_n+2}.
 \end{aligned}
```

The supremum here gives half the squared norm of the functional for $`W_\pm`$ in the variable $`D\sqrt T`$, or infinity if it fails to vanish on the null space. These norms give the two eigenvalues of the $1,2$ block of $G$ divided by $`p_1`$. Indeed interchange swaps the two vectors with equal norm and makes their inner product real. The identity vector is already orthogonal to both by the trace conditions. Thus saturation is equivalent to $`p_0/p_1\ge g_n`$. The minimum is attained by lower semicontinuity on a compact set.

**Certificates.** The following terminating decimals are exact trial values.

| $n$ | $s$ | $u$ | $w$ | $t$ |
|---|---:|---:|---:|---:|
| 2 | 0 | $-0.00303225905268$ | 0.01419536394855 | 0.46557851133866 |
| 3 | 0.22807782415306 | 0.00914804497718 | 0.03049400237398 | 0.29987576085460 |

At the trial $`T_*`$ let $Q$ be the singlet projector for two spins and zero for three. The checker verifies $`T_*Q=0`$ and $`T_*+Q`$ positive definite. Since $Q$ commutes with both rotations, the matrices

```math
 D_\pm=(T_*+Q)W_\pm^\dagger(T_*+Q)^{-1}
```

satisfy $`D_\pm T_*=T_* W_\pm^\dagger`$, so they maximize the respective quadratics at $`T_*`$ by completing the square. This gives an upper bound on $`g_n`$. Keep these $`D_\pm`$ fixed and average the two affine expressions inside the suprema, including their factors $1/2$, with weights $t,1-t$. This gives a lower bound $a+bs+du+ew$ on the maximum for **every** feasible $T$. Hence $`a+\min(0,b)-|d|-|e|`$ bounds $`g_n`$ from below. Substituting the two bounds in $`g_n/(g_n+2)`$ certifies both intervals without any assumption about a numerical optimizer.

## 3. Any surviving record

Suppose branch $j$ also supplies a register in state $`\rho_j`$ independent of the input. The receiver may consume it. Write $`M_j`$ for the effects of any optimal measurement for guessing the branch from that register, $`P=\sum_j p_j\mathrm{tr}(M_j\rho_j)`$ for its success probability. Guessing and inverting gives $`\epsilon\le1-P`$. Call equality saturation with this record.

For any operator $D$ from system and register back to the system, write $D(v)$ for its restriction to register vector $v$. Choose decompositions $`\rho_j=\sum_a |v_{ja}\rangle\langle v_{ja}|`$ with weights included in the vectors. Put

```math
 \begin{aligned}
 B_j&=V_j\tau V_j^\dagger,\qquad
 H=\sum_j p_j B_j\otimes\rho_j M_j,\\
 F_\tau(D)&=\sum_{j,a} p_j |\mathrm{tr}(\tau D(v_{ja})V_j)|^2 .
 \end{aligned}
```

**General criterion.** Saturation holds exactly when some density $`\tau`$ gives Hermitian $H$ and

```math
 F_\tau(D)\le\mathrm{tr}(H D^\dagger D)\qquad\text{for every }D.
```

Again this is a linear matrix inequality in $`\tau`$ by the block construction in Section 1. Sufficiency follows by summing over recovery Kraus matrices, since $`\mathrm{tr}(H)=P`$.

For necessity choose $`\tau`$ by the identity-weight theorem. Resolve $`M_i=\sum_b |m_{ib}\rangle\langle m_{ib}|`$. The guess-and-invert decoder has Kraus operators $`V_i^\dagger(I\otimes\langle m_{ib}|)`$. Its pass probability is at least $P$ from correct guesses alone, so every wrong-guess amplitude

```math
 \langle m_{ib}|v_{ja}\rangle\,\mathrm{tr}(\tau V_i^\dagger V_j),
 \qquad i\ne j,
```

must vanish. If we right multiply those decoder operators by $I+tZ+O(t^2)$, the derivative of their total pass contribution is $`2\,\mathrm{Re}\,\mathrm{tr}(HZ)`$. Indeed wrong guesses contribute no derivative. For a correct guess multiply the new amplitude coefficient
$`\mathrm{tr}(\tau V_j^\dagger(I\otimes\langle m_{jb}|)Z(V_j\otimes|v_{ja}\rangle))`$
by $`\langle v_{ja}|m_{jb}\rangle`$ and sum. This gives the stated ordering $`\rho_j M_j`$.

For skew-Hermitian $Z$ use a unitary perturbation for both signs of $t$. The derivative must vanish, giving $`H=H^\dagger`$. Now multiply on the right by $`\sqrt{I-tD^\dagger D}`$ and add the Kraus operator $`\sqrt{t}\,D`$. As in Section 1, a nonpositive derivative gives precisely the claimed bound.

## 4. A graph for pure records

Take pure records $`\rho_j=|\phi_j\rangle\langle\phi_j|`$ and assume an optimal guessing measurement has positive probability of a correct guess **on each branch**. This holds in particular for linearly independent pure records. Restrict the register to the span of the records. By the [measurement optimality criterion, equation (3.43) in Watrous](https://cs.uwaterloo.ca/~watrous/TQI/TQI.pdf#page=144),

```math
 \Gamma=\sum_j p_j\rho_j M_j=\Gamma^\dagger,\qquad
 \Gamma\succeq p_j\rho_j,\qquad
 (\Gamma-p_j\rho_j)M_j=0 .
```

Here $`\Gamma`$ is positive definite on the span. Subtracting a rank-one matrix gives nullity at most one, so the nonzero $`M_j`$ have rank one. For independent records their number must equal the dimension to sum to identity, and nonzero effects have positive conditional success by the displayed equations.

Write $`M_j=|m_j\rangle\langle m_j|`$. Embed the register isometrically by $`v\mapsto\sum_j |j\rangle\langle m_j|v\rangle`$, so we can measure the coordinate basis. This neither adds nor loses information. In this representation $`\Gamma`$ can have null space outside the embedded span. Its $j$-th column is $`p_j\phi_j\langle\phi_j|j\rangle`$ by the same optimality equations. Join distinct vertices $i,j$ when $`\Gamma_{ij}\ne0`$.

**Graph criterion.** Saturation is equivalent to existence of a single density $`\tau`$ obeying

```math
 \boxed{V_i\tau V_i^\dagger=V_j\tau V_j^\dagger,\qquad
 \mathrm{tr}(\tau V_i^\dagger V_j)=0
 \quad\text{on every edge }ij.}
```

For necessity, the block $ij$ of $H$ is $`\Gamma_{ij} B_j`$. Hermiticity forces $`B_i=B_j`$ on every edge. On that edge the wrong guess $i$ for $j$ has nonzero probability, forcing the zero trace from Section 3.

For sufficiency split the register into the coordinate subspaces of graph components. These contain their respective record vectors since the columns of $`\Gamma`$ are proportional to them. On one component all $`B_j`$ equal a common $B$, and $`H=B\otimes\Gamma`$ there, using the corresponding block of $`\Gamma`$. Put

```math
 y_j=\sqrt{p_j}\,\Gamma^{-1/2}\phi_j,\qquad
 R_j=V_j^\dagger\sqrt B\otimes\langle y_j| .
```

Use the inverse on the support. Up to phase $`y_j=\sqrt\Gamma |j\rangle/\sqrt{\Gamma_{jj}}`$ by the column formula. These unit vectors are orthogonal on nonedges. The $`R_j`$ are orthonormal in Hilbert-Schmidt inner product, since the remaining factor of their inner product is $`\mathrm{tr}(B V_i V_j^\dagger)=\mathrm{tr}(\tau V_j^\dagger V_i)`$, zero on edges. Direct multiplication gives

```math
 \mathrm{tr}(R_j^\dagger D(\sqrt B\otimes\sqrt\Gamma))
 =\sqrt{p_j}\,\mathrm{tr}(\tau D(\phi_j)V_j).
```

Here $D$ acts by matrix multiplication on the left side and by restriction to a register vector on the right. Bessel's inequality on each component gives the bound in Section 3 after summation.

**Same guessing probability, different thresholds.** At priors $(1/2,1/4,1/4)$ Section 2 gives a two-spin threshold without a record. Now compare two sets of three pure states in a three-dimensional register. For each choose a positive vector $d$ and a real symmetric positive definite $C$ with unit diagonal, and put

```math
 \Gamma=\mathrm{diag}(\sqrt d)\,C\,\mathrm{diag}(\sqrt d),\qquad
 \phi_j=\frac{\Gamma|j\rangle}{\sqrt{p_j d_j}} .
```

| Graph | $d$ | $`C_{01}=C_{02}`$ | $`C_{12}`$ | First saturation |
|---|---|---|---|---|
| Path | $(144,63,63)/316$ | $1/3$ | $0$ | 3 spins |
| Complete | $`270(135,56,56)/(316\cdot247)`$ | $`\sqrt{23/270}`$ | $`\sqrt{23/270}`$ | 4 spins |

In both cases $`p_j=\sum_i d_i C_{ij}^2`$ gives the required normalization. The coordinate measurement gives the displayed $`\Gamma`$, and $`\Gamma\succeq p_j\rho_j`$ by Cauchy-Schwarz in the $`\Gamma`$ inner product. Thus it is optimal with the same $`P=\mathrm{tr}(\Gamma)=135/158`$. Both examples have **all** pairwise record overlaps nonzero. The optimal measurement determines the graph. Testing pairs of records for orthogonality alone misses this distinction.

For the complete graph saturation needs exactly four spins by the [invariant witness calculation](collective.md#when-is-guessing-already-optimal). For the path the witness must commute with both rotations and so with every collective rotation, by the same density-of-powers argument. At two spins this requires the $XX,YY,ZZ$ expectations all equal to $9/16$ by the two trace equations and rotation symmetry. Their sum would exceed one, contradicting the swap bound. At three spins take weight $25/32$ on the normalized symmetric projector and the rest on one singlet times a maximally mixed spin. For relative cosine $c=3/5$ the expectation is

```math
 \tfrac{25}{32}(2c^3-c)+\tfrac7{32}c=0.
```

Both edges are therefore satisfied. The two records improve the guessing benchmark over no record. A later threshold need not mean a worse recovery.

## 5. When measuring the record first is strictly worse

Take two spins and the same three rotations, with **equal** priors. Use the construction in Section 4 with all off-diagonal entries of $C$ equal to $x=1/2000$ and each $`d_j=1/(3+6x^2)`$. The best guessing probability is $P=1/(1+2x^2)$, close to one. We will show that the optimal errors satisfy

```math
 \epsilon_{\rm joint}<1-P=\epsilon_{\rm read\ first}.
```

The second class measures the record alone, discards it and applies an arbitrary spin recovery chosen from the classical outcome. The first class may process spins and record together. The strict inequality follows immediately from the complete graph and the four-spin threshold. It remains to prove equality for **all** strategies measuring first.

Use the input density $T=T(49/1024,0,0)$ of Section 2 with $n=2$. Its Bell weights are $(49,175,175,625)/1024$, so $`T\succeq b I`$ for $b=49/1024$. All three unitaries are orthogonal for this input,

```math
 \mathrm{tr}(T V_i^\dagger V_j)=0\qquad(i\ne j).
```

Indeed for the remaining pair $1,2$ the one-spin relative matrix is $(9I+i(-12X+12Y+16Z))/25$. In the numerator of the two-spin expectation the scalar square $81$ cancels the quadratic form on $(-12,12,16)$ with diagonal $(9/16,9/16,-81/256)$.

For a fixed spin recovery with Kraus matrices $`D_l`$ write $`P_j(T)=\sum_l |\mathrm{tr}(T D_l V_j)|^2`$. For a rank-one measurement effect $`|m\rangle\langle m|`$ on the record, divide its pass contribution by $`\langle m|\Gamma|m\rangle`$ to obtain

```math
 \sum_j q_j P_j(T),\qquad
 q_j=|\langle z|y_j\rangle|^2,\qquad
 z=\frac{\sqrt\Gamma m}{\|\sqrt\Gamma m\|}.
```

The $`y_j`$ from Section 4 have Gram matrix $C$, so $`q_j\le1`$ and $`\sum_j q_j\le1+2x`$. We prove the contribution ratio is at most one.

**One large weight.** If all but at most one $`q_j`$ are below $1/100$, let $i$ maximize $`q_i`$. When $`q_i<1/2`$ the sum of weights is already below one. Otherwise normalize the output by $`V_i^\dagger`$ and apply the Gram bound of Section 1 with unnormalized weights $`q_j`$. Its $i$-th vector is orthogonal to the others by the trace identities. The remaining block has trace at most $`2/(100 b)<1/2`$, since each diagonal is at most $`q_j\mathrm{tr}(T^2)/b`$. The Gram bound gives $`\sum_j q_jP_j(T)\le q_i`$.
**Two large weights.** Otherwise two weights $`q_i,q_j`$ are at least $1/100$. For each branch

```math
 1-P_i(T)=\sum_l\min_{c\in\mathbb C}
 \mathrm{tr}\big(T(D_l V_i-cI)^\dagger(D_l V_i-cI)\big)
 \ge4b(1-P_i(I/4)).
```

For $I/4$ the two pass probabilities sum to at most $`1+|\mathrm{tr}(V_i^\dagger V_j)|/4\le1+9/25`$. This is the top eigenvalue bound of the two-vector Gram matrix with equal unit weights. Therefore the ratio is at most

```math
 1+2x-\frac{4b}{100}(1-9/25)<1.
```

Any measurement can be refined into rank-one contributions. Summing the bounds gives pass probability at most $`\mathrm{tr}(\Gamma)=P`$ on this one purification. The same bound holds by integration for a general outcome space, using the trace measure of the measurement and its positive matrix density. Guessing and inverting achieves error at most $1-P$, proving equality. The binary rotation result where [measuring first suffices](sharednoise.md#1-results-for-a-single-shared-choice) therefore does not extend to all three-branch problems.

### How large is the advantage, and does it survive mixing?

For the same example set $d=1/(3+6x^2)$. We have the quantitative bound

```math
 \epsilon_{\rm joint}\le 1-P-g,\qquad g= d x^2/50>10^{-9}.
```

By the [identity-weight theorem](identityweight.md) it suffices, for each density $`\tau`$, to find a joint decoder with pass probability at least $P+g$ on its purification. The decoder in this minimax argument can depend on $`\tau`$.

For $i=1,2$ put $`u_i=\mathrm{tr}(\tau V_i)`$. If either $`|u_i|\ge1/10`$, guess and invert with the coordinate measurement. The two wrong guesses interchanging $0,i$ alone add $`2dx^2|u_i|^2\ge g`$ to the pass probability $P$ of correct guesses.

Otherwise put $`C_{ab}=\mathrm{tr}(\tau\,\sigma_a\otimes\sigma_b)`$. Taking real parts of $`u_i`$ gives $`C_{XX},C_{YY}\ge13/32`$. The swap bound gives $`C_{ZZ}\le 6/32`$. Thus $`C_{YY}-C_{ZZ}\ge7/32`$. Under conjugation by $`V_1`$ the pair

```math
 (C_{YY}-C_{ZZ}, C_{YZ}+C_{ZY})
```

rotates by angle $`4\theta`$ up to sign, with $`\cos\theta=3/5`$. Every real unit combination of the two associated observables has operator norm at most two, since it is $`\sigma_{a}\otimes\sigma_{a}-\sigma_{b}\otimes\sigma_{b}`$ for suitably rotated orthogonal axes $a,b$ in the $YZ$ plane. Hence

```math
 \|B_1-B_0\|_1\ge |\sin(2\theta)|\,7/32=21/100.
```

Take a Hermitian unitary $A$ with $`\mathrm{tr}((B_1-B_0)A)=\|B_1-B_0\|_1`$, using either sign on the kernel. Before the coordinate measurement apply the joint unitary

```math
 \exp\big(t A\otimes(|1\rangle\langle0|-|0\rangle\langle1|)\big),\qquad \tan t=x/10,\qquad 0\lt t<\pi/2.
```

Then invert the guessed rotation. Count just the correct guesses. Their pass contribution on branch zero including its prior is $`d(\cos t-x\sin t\,\mathrm{tr}(B_0 A))^2`$. Branch one contributes the same expression with a plus sign and $`B_1`$, and branch two contributes $d$. Summing and dropping nonnegative squares leaves at least

```math
 P+2d\big(x\sin t\cos t\,\|B_1-B_0\|_1-\sin^2t\big)
 \ge P+\frac{2dx^2}{1+x^2/100}\left(\frac{21}{1000}-\frac{1}{100}\right)>P+g.
```

This proves the bound. Even **full-rank mixed records** exhibit a strict gap. Replace every pure record by $`(1-y)\rho_j+y I/3`$ with $y=10^{-9}$. Measuring first cannot improve since the mixing can already be simulated before a measurement by modifying its effects. The joint error rises by at most $y$ by convexity of trace distance, so the advantage remains strict.

For independent devices the [product theorem](identityweight.md#2-independent-devices-and-a-shared-choice) applies to the full channels, records included. These transitions concern a reused branch, with completely unrestricted joint correction. They do not force a detector to erase or preserve a given record and they supply no law for gravitational dynamics.

Run the [rational checks](check_priors.py) for [the certificates](priors_results.txt). The general tests are analytic.
