# Which Farey graphs are Ramanujan?

**The classification in Stanier’s Corollary 8.2 survives. Lemma 8.1 needs a correction.** At level 15 the second-largest eigenvalue modulus is $3\sqrt5$, exceeding the stated $5$. This example already follows from Nica’s earlier spectrum. The error occurs even when the two factors are prime and the product spectrum is correct.

## Statement and scope

For $n\ge2$, take primitive vectors in $(\mathbb Z/n)^2$ up to simultaneous negation. Primitivity means $\gcd(x,y,n)=1$. Join two vertices when their determinant is $\pm1$ modulo $n$. This is the underlying graph of $M_3(n)$ in [Stanier, p. 3](https://www.iam.fmph.uniba.sk/amuc/ojs/index.php/amuc/article/download/1723/916/#page=3). Write $A_n$ for its adjacency matrix and $\rho(n)$ for the largest eigenvalue modulus on the orthogonal complement of the constants.

For every prime dividing $n$, put $r_2=1/2$, $r_3=1/3$ and $r_p=1/\sqrt p$ for $p\ge5$. Then

$$
\boxed{\rho(n)=-\lambda_{\min}(A_n)=n\max_{p\mid n}r_p.}
$$

Consequently the discrepancy with [Lemma 8.1, pp. 14–15](https://www.iam.fmph.uniba.sk/amuc/ojs/index.php/amuc/article/download/1723/916/#page=14) occurs exactly at **odd multiples of 15 or 21**. In particular, $1/\sqrt5$ and $1/\sqrt7$ both exceed $1/3$. Selecting the smallest prime divisor before comparing the ratios loses those cases.

The proof below is elementary and covers powers of two. It uses neither a conjectured composite spectrum nor an assumption about the extra eigenvalues in a double cover. The odd cases, including the odd Ramanujan list, were already established in [Nica, *Unimodular graphs and Eisenstein sums*, Theorems 1.12–1.13, pp. 5–6](https://arxiv.org/pdf/1505.05034v2#page=5). His [§8, p. 18](https://arxiv.org/pdf/1505.05034v2#page=18) already gives the sign decomposition for products. Earlier [Lanphier and Rosenhouse, Theorem 3(ii)](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v18i1p164/pdf/0#page=3) excluded a class of odd composites. We make no priority claim.

## Proof

**Keep both signs until the last step.** On all primitive vectors define $T_n(v,w)=[\det(v,w)=1]$ and let $R$ act by negation. Each row contains $n$ ones since a primitive vector extends to a determinant-one basis. Each solution is automatically primitive. We have $T_n^t=RT_n=T_nR$. Thus $T_n$ is symmetric on the even functions and skew-symmetric on the odd functions. The even restriction is exactly $A_n$. For $n>2$ each adjacent sign pair contains just one solution with determinant $1$, and for $n=2$ negation is trivial.

**Prime level.** With $G=T_pT_p^t$, distinct rows have one common solution if their vectors are independent, and none if proportional. Hence

$$
G=pI+J-\bigoplus_L J_{p-1},
$$

where $J$ denotes all ones and $L$ ranges over lines through zero. On functions constant along each punctured line, $T_p$ acts as the adjacency of $K_{p+1}$, since each other line contributes one solution. On functions summing to zero separately on each line, $G=pI$. This space contains nonzero even functions exactly for $p\ge5$ and nonzero odd functions exactly for $p\ge3$. Both signs of $\sqrt p$ occur on its even part when present, since the whole even operator and its line-constant part each have trace zero.

**One more digit.** Let $q=p^e$, $e\ge2$, and $b=q/p$. Functions pulled back from level $b$ carry $pT_b$. Indeed each solution modulo $b$ has $p$ admissible lifts, by one nonzero linear equation over $\mathbb F_p$. This subspace is invariant under negation and transpose. Its orthogonal complement consists of functions summing to zero on each reduction fiber.

For primitive $v,w$, write $w=av+cu$ with $\det(v,u)=1$. The common solutions have the form $z=tv+u$ with $ct=a-1$. Their number is $g=\gcd(c,q)$ if $w\equiv v\bmod g$, and zero otherwise. Here $c=\det(v,w)$. Across distinct fibers this count is constant on each pair of fibers. Indeed if $b\nmid c$, reduction modulo $b$ fixes $g$ and the test, while if $b\mid c$, the test fails.

Inside a fiber write its $p^2$ lifts as $v_0+bx$ with $x\in\mathbb F_p^2$. Partition them into $p$ lines parallel to $v_0\bmod p$. Since $b^2$ is divisible by $q$, two lifts have zero determinant modulo $q$ exactly on the same line. The diagonal Gram block is therefore

$$
qI+b\left(J_{p^2}-\bigoplus_{a=1}^{p}J_p\right).
$$

On the fiber-sum-zero subspace the eigenvalues are $0$ on line-constant functions and $q$ on functions summing to zero on each line. Thus every new nonzero singular value is $\sqrt q$. When $b>2$, negation pairs distinct fibers, so both parities attain it. At $q=4$ negation translates each fiber by $v_0\bmod2$, interchanging the two points of each line. Only odd functions attain the new singular value there. The new even part again has trace zero, so its nonzero eigenvalues occur with both signs.

**Combine the levels.** Divide local eigenvalues by the local degree. Each lift preserves old ratios and adds only $0$ or moduli $p^{-e/2}$. For $p^e$ exactly dividing $n$, the table records the magnitude $r_p$ of the most negative even eigenvalue, the largest positive nonconstant even ratio $u_p$ (zero if absent), and the largest odd modulus $o_p$ (zero if absent).

| Local level | $r_p$ | $u_p$ | $o_p$ |
|---|---:|---:|---:|
| $2$ | $1/2$ | $0$ | $0$ |
| $4$ | $1/2$ | $0$ | $1/2$ |
| $2^e$, $e\ge3$ | $1/2$ | $1/\sqrt8$ | $1/2$ |
| $3$ | $1/3$ | $0$ | $1/\sqrt3$ |
| $3^e$, $e\ge2$ | $1/3$ | $1/3$ | $1/\sqrt3$ |
| $p^e$, $p\ge5$ | $1/\sqrt p$ | $1/\sqrt p$ | $1/\sqrt p$ |

The Chinese remainder theorem gives $T_n$ as the tensor product of these local operators. They are normal, so their complex eigenbases tensor together. Global evenness requires an even number of odd factors. Any all-even nonconstant product has modulus at most $\max r_p$, attained with negative sign by changing one local constant. A product involving odd factors has modulus bounded by $o_p o_s$ for two distinct primes. This is at most $r_p$ for a member $p\ne3$ of the pair. This proves the box, including simplicity of the top eigenvalue.

For clarity, the **second-largest algebraic eigenvalue** equals $-1$ at $n=2,3$. For $n\ge4$ it is

$$
n\max\left(\{0\}\cup\{u_p\}\cup\{r_pr_s,\ o_po_s:p<s\}\right),
$$

with all indices taken among prime divisors. Positive products either use a positive nonconstant eigenvalue, two negatives, or two odd factors. Each positive candidate occurs, since real skew-symmetric operators have conjugate imaginary eigenvalues. When every candidate vanishes, $n=4$ and zero occurs.

## The threshold and its consequences

For each prime divisor the test is $nr_p<2\sqrt{n-1}$. The component at 2 requires $n\le14$ among even levels. The component at 3 requires $n\le34$ among multiples of 3. For $p\ge5$ the test is $n^2<4p(n-1)$. A multiple of $p$ passes exactly when $n/p\le3$, by direct substitution for $1,2,3$ and failure from $4$ onward. Equality never occurs, so the weak and strict conventions agree. Intersecting all tests yields every prime and exactly the composites

$$
4,\ 6,\ 8,\ 9,\ 10,\ 12,\ 14,\ 15,\ 21,\ 27,\ 33.
$$

This proves [Corollary 8.2](https://www.iam.fmph.uniba.sk/amuc/ojs/index.php/amuc/article/download/1723/916/#page=15) independently. For example, at 15 and 21 the corrected squared moduli are $45$ and $63$, below $56$ and $80$ respectively.

**Hecke graphs.** Under the hypotheses of [§9, Theorem 9.1 and Corollary 9.2](https://www.iam.fmph.uniba.sk/amuc/ojs/index.php/amuc/article/download/1723/916/#page=16), let $d=2$ for $M_4$ and $d=3$ for $M_6$, with $\gcd(d,n)=1$. The adjacency test is $ae-dbc=\pm1$ for the two colors labelled $(a,c)$ and $(b,e)$. Relabel the first by $(a,dc)$ and keep the second unchanged. This unit rescaling gives the bipartite double cover with off-diagonal blocks $A_n$ and diagonal blocks zero. With the unscaled labels in the printed proof, the two colors both labelled $(1,1)$ at $d=2,n=3$ are adjacent but map to a single vertex. The cover’s spectrum is the union with multiplicities of the spectra of $A_n$ and $-A_n$. Excluding both trivial eigenvalues $\pm n$ gives exactly the same Ramanujan test. For the exceptional primes $n=d$, the unit conditions on $a,e$ and sign normalization give $a=e=1$, hence $K_{d,d}$. This also verifies Corollary 9.3 under the usual bipartite convention. No diameter assertion is needed.

**Checks.** The [exact level sweep](computations.md) checks the nontrivial modulus and its attainment at a negative eigenvalue at every level from 2 to 50. This hand proof and the finite computations are separate from the Lean proof of the product theorem.
