# Changing the prime pair changes the smallest obstruction

**Replacing 11 with 17 fills all three missing sizes.** For the three-step Farey walks below, a minimal blocker can contain 3, 4 or 5 primes at $(7,17)$. All three sizes are impossible at $(7,11)$. The two pairs together realize every positive size. The [earlier proof](../farey-blocks/README.md) supplies sizes 1, 2 and every size from 6 onward at $(7,11)$.

**Update for $(11,q)$, prime $q\ge127$.** The [full reversal criterion](../farey-growth/README.md) now covers every multiplier regardless of size. A reversal exists exactly when both scores can fit inside the window. The original bound $\lfloor q/20\rfloor$ below is a special case.

[Proof guide](Proof.md) · [Compare the two pairs](proof/PairChange.lean) · [Growing lower bound](proof/PairFamily.lean) · [Reproduce the checks](Verification.md) · [Related work](Prior.md)

## What a blocker does

Compare two random walks by how far each is from uniform after three steps. Multiply both graph levels by a common product of distinct primes. Can the walk that was behind overtake the other one? A **blocker** prevents that reversal for every allowed starting comparison. It is **minimal** if each nonempty proper subset of its primes permits a reversal for some allowed start. Different subsets may need different starts.

Take the same multiplier $19\cdot23$ in both experiments. It blocks at $(7,11)$ and permits a reversal at $(7,17)$, even with an arbitrarily high lower bound on the starting primes. At $(7,17)$, adjoining 29 produces a blocker, and each of the six nonempty proper subsets permits a reversal. [Lean comparison](proof/PairChange.lean)

| Base primes | Possible minimal sizes through five | What else is proved |
|---|---|---|
| $(7,11)$ | 1, 2 | [Every size from six onward occurs](../farey-blocks/README.md) |
| $(7,17)$ | 3, 4, 5 | Every eligible singleton and pair permits a reversal |
| $(11,q)$, prime $q\ge127$ | None | [Every blocker has an empty comparison set](../farey-growth/proof/Growth.lean) |

The following are [strict examples](proof/PairExamples.lean) for $(7,17)$. For the full block, the right walk ends strictly closer for every allowed start. There is at least one allowed start at which it is closer both before and after. All statements hold for every auxiliary cutoff.

| Size | Prime factors | Proper nonempty subsets checked |
|---:|---|---:|
| 3 | 19, 23, 29 | 6 |
| 4 | 19, 23, 47, 53 | 14 |
| 5 | 19, 23, 59, 61, 67 | 30 |

## Exact setup

Use the finite graph whose vertices are primitive pairs modulo $m$ up to simultaneous negation. Two classes are adjacent if their determinant is $1$ or $-1$ modulo $m$. Start at the class of $(1,0)$ and make three uniform neighbor steps. Let $D(m)$ be the total variation distance of the endpoint from uniform. The [walk identity](proof/PairGaps.lean) relates the formal gap to this distance.

For primes $5\le p<q$, set

$$
\Delta_{p,q}(T)=D(3p^7q^6T)-D(3p^6q^7T).
$$

A positive value means the right walk is closer. Write

$$
F(T)=\prod_{r\mid T}(1-1/r)(1-1/r^2),\qquad
z_{p,q}(T)=\frac{2}{F(3p^6q^6T)}=\frac{27}{8 F(p) F(q) F(T)}.
$$

Products are over distinct prime divisors. [The density identity](proof/PairBound.lean) removes the repeated powers in the score coefficient. Require $T$ to be positive and squarefree with every prime divisor greater than $q$, and impose $19/2<z_{p,q}(T)<12$. We keep the exponents, factor 3, score definition and open window fixed. The score coefficient changes with the pair as required by the density. For example, it changes from $456533/102400$ to $1685159/393216$.

Fix any natural cutoff $B$. A multiplier $R>1$ is squarefree with all prime factors above $q$. An allowed start $S$ is coprime to $R$, has all primes above $B$, and both $S$ and $RS$ meet the conditions on $T$. A reversal means

$$
\Delta_{p,q}(S)>0>\Delta_{p,q}(RS).
$$

For minimality test every divisor $1<M<R$ using its own allowed start at that same cutoff. [Walk definitions](proof/PairBridge.lean) · [Minimality and strict witnesses](proof/PairExamples.lean)

## How far the result goes

The original argument proves a reversal through size 6 for $(11,127)$ and through size 50 for $(11,1009)$. The [follow-up](../farey-growth/README.md) raises these guaranteed ranges to 60 and 654. At any size, the density alone decides feasibility and hence the existence of a reversal for this family.

The ordinary definition counts a block with no allowed starts as a blocker. For each pair and cutoff, [existence](proof/PairExistence.lean) follows by exhausting the score window and taking a minimal divisor that still blocks. For $(11,q)$ with prime $q\ge127$, the [new proof](../farey-growth/proof/Growth.lean) shows every blocker has this empty-window property. The explicit $(7,17)$ examples all have allowed starts.

Open questions include the least sufficient cutoff in the $(11,q)$ family, the sizes beyond five at $(7,17)$ and a classification over all prime pairs.

## Authorship and review

Codex and its agents developed the mathematics, formalization and text. Claude reviewed the supplied arguments and source excerpts. The research note and proofs are AI-generated. There has been no independent human peer review. The [literature search](Prior.md) did not locate these exact conclusions and does not establish priority.

