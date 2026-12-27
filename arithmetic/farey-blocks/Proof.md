# How to build a minimal obstruction

[Statement](README.md) · [Lean entry point](proof/ArbitraryBlocks.lean)

The proof has two tasks. A finite list of primes must change a sign only at its last step. That sign test must then control **actual distances on the graphs**, including the behavior of every proper divisor.

## 1. A one-variable sign test

Write $K(x)$ for [coreGap x 1](proof/PairWindow.lean), the difference of the two [piecewise-linear arms](proof/WindowKernel.lean). For the empty block set $H_1=K$. For each new prime $p$ coprime to $R$, put

$$
u_p=\frac{p(p-3)}{p^2-1},\quad v_p=\frac{1}{p+1},\quad w_p=\frac{p}{p-1}.
$$

On $x\le12$, [block_fold](proof/BlockFold.lean) gives

$$
H_{Rp}(x)=u_p H_R(x)+v_p w_p H_R(x/w_p).
$$

Here $H_R(x)$ is the [block kernel](proof/BlockKernel.lean) at $(x,1,1)$. The signed comparison uses the quotient by one simultaneous sign. Taking independent sign quotients at every prime would change the problem.

For $F(R)>19/24$ it suffices to prove

* $H_R(x)>0$ throughout $19/2<x<12$,
* $H_{R/p}(12)<0$ for every $p$ dividing $R$.

The endpoint 12 is a test argument only. The [transfer argument](#5-from-signs-to-walks) produces witnesses strictly inside the window.

## 2. Why the endpoint controls the constructed blocks

Let $z_0=264743569/22645020$ and $W(R)=\prod_{p\mid R}(1-1/p)$. The base kernel vanishes up to $19/2$ and is positive between $19/2$ and $z_0$. Every fold preserves positivity there, since the unshifted term is strictly positive and shifted terms are nonnegative. See [lower_positive](proof/SeedMinimal.lean).

Our blocks contain 23 and 29 and satisfy $W(R)\ge827/1000$. Thus for $z_0\le x\le12$, all shifted arguments are at least $z_0 W(R)>29/3$. On $[29/3,12]$ every secant slope of $10^9 K$ is at most 7. On $[29/3,176/15]$ the bound improves to $-96$. Lean checks [eight affine pieces](proof/SeedPieces.lean) and joins their bounds across knots.

After dividing each fold by $u_p+v_p>0$, the shifted branch has weight

$$
\mu_p=\frac{p-1}{p^2-2p-1}.
$$

The factor $w_p$ cancels in slopes. If either 23 or 29 shifts the argument, the upper endpoint falls below $176/15$. With $U=(1-\mu_{23})(1-\mu_{29})$, the normalized slope bound is

$$
7U-96(1-U)=-5002/4097<0.
$$

[SeedSlope.lean](proof/SeedSlope.lean) propagates weak decrease under all further folds. Hence $H_R(12)>0$ suffices. This argument cannot simply drop the second prime. For 23 alone the normalized profile increases from 11.99 to 12, as checked by [exact rational arithmetic](checks/SwarmAttack.txt).

## 3. The finite certificates

Use the ordered prefix

$$
P=(23,29,31,37,41,127,263,1319,12239,344371).
$$

For $n=6,7,8,9,10$ take the first $n-1$ primes of $P$, appending respectively $43,131,269,1321,12241$. [SeedSmall.lean](proof/SeedSmall.lean) checks five positive endpoints and forty negative deletions. Its two sign hypotheses are discharged by [pos_pass and neg_pass](proof/SeedEval.lean) in [all_sizes](proof/ArbitraryBlocks.lean).

For larger sizes keep all ten primes of $P$. On $I=[2999999/250000,12]$ the function $H_P(x)=A-Cx$ has $A>0$, and

$$
\delta(53000000)<\rho=12C/A-1<\delta(52000000),\qquad
\delta(t)=\frac{1}{t^2-2t-1}.
$$

Write $\varepsilon=1/5000000$. Each of the ten one-prime deletions has its own affine piece $a-cx$ on the same $I$, with $0<a<12c(1-2\varepsilon^2)$. We also have $W(P)\ge0.83$ and $F(P)\ge0.82$, interpreting a list by its product.

The [integer evaluator](proof/SeedInt.lean) tracks separate positive and negative parts of the two coefficients. A flag certifies a single affine branch on the whole interval for each leaf. [SeedLeaf](proof/SeedLeaf.lean) proves this test sound, [SeedEval](proof/SeedEval.lean) proves the recursion up to a positive scale, and [SeedCert](proof/SeedCert.lean) converts the integer comparisons into real inequalities. [SeedMain](proof/SeedMain.lean) checks the actual prefix and all its deletions with the Lean kernel.

## 4. Postpone the crossing as long as needed

For $k=n-10\ge1$ add exactly $k$ increasing primes $q>10^7$ in a set $Q$, keeping $\sum_{q\in Q}1/q<\varepsilon$. Put $N=\prod_{q\in Q}q$ and $Y(Q)=\prod_{q\in Q}(1+\delta(q))$.

The budget guarantees $12 F(N)\ge2999999/250000$, so all arguments needed at the endpoint lie in $I$. It also keeps $W(PN)\ge0.827$ and $F(PN)>19/24$. An affine fold gives the exact identity

$$
\frac{H_{PN}(12)}{\prod_{q\in Q}(u_q+v_q)}=A Y(Q)-12C,
\qquad \mu_q(w_q-1)=\delta(q).
$$

[SeedTail](proof/SeedTail.lean) proves this identity and the bound $Y(Q)(1-2\varepsilon^2)\le1$. Indeed $\delta(q)\le2/q^2$, so the sum of the increments is at most $2\varepsilon^2$. Multiplying the inequalities $(1+\delta)(1-\delta)\le1$ gives the bound. Consequently **every deletion from the fixed prefix** stays negative.

For the growing part maintain $Y(1+\tau)=1+\rho$ and solve $\delta(r)=\tau$ with $r>3$. Initially $52\cdot10^6<r<53\cdot10^6$.

1. For each of the first $k-1$ steps choose a prime $r<q\le5r/4$. The new residual $(\tau-\delta(q))/(1+\delta(q))$ is positive and below $0.37\tau$. The new threshold exceeds $8r/5$.
2. On the last step choose a prime in $(t,5t/4]$ where $t$ is the last prime chosen, or $10^7$ if this is the first step. Since $(5/4)^2<8/5$, this prime is below the current threshold and crosses it strictly.

[The induction](proof/TailBuild.lean) bounds the sum of reciprocals by $10^{-7}+3/(52\cdot10^6)<\varepsilon$. It proves that deleting **any added prime** drops the product strictly below the target, since the last prime has the smallest increment. [SeedExtend](proof/SeedExtend.lean) combines both deletion arguments.

The interval input is itself [proved in Lean](proof/Supply.lean). A [five-term log-factorial combination](proof/SupplyKernel.lean) lies between $\psi(x)-\psi(x/6)$ and $\psi(x)$. Four iterations of the [upper bound](proof/SupplyBounds.lean) and control of repeated powers give $\theta(5x/4)>\theta(x)$ for $x\ge10^7$.

## 5. From signs to walks

[positive_forced](proof/PairBarrier.lean) uses the positive diagonal weights, vanishing below the window and the strictly positive unshifted term to give the full-block sign. To handle a proper divisor $D$, choose a one-prime deletion $M$ still divisible by $D$. Its endpoint is negative and $12F(M)>19/2$. [smaller_target](proof/BlockInheritance.lean) extracts an argument $y\le12$ with $H_D(y)<0$ and $F(D)y>19/2$.

[reverse_target](proof/BlockInheritance.lean) and [reverse_endpoint](proof/BlockReverse.lean) handle the open endpoint by continuity. If the initial score could be too high, [reverse_large_floor](proof/BlockReverse.lean) instead constructs an interior target using the moment ratio. The extraction uses [sparse_point](proof/BlockPoint.lean). The [density step, block_dense](proof/BlockRange.lean) supplies an actual squarefree auxiliary factor with primes beyond any prescribed cutoff. The [every_subblock theorem](proof/BlockInheritance.lean) applies this to each nontrivial divisor of the deletion. These steps are combined in [minimal_by_deletions](proof/MinimalBlock.lean). [Nonvacuity](proof/SeedMinimal.lean) supplies an allowed full-block comparison with both gaps positive.

Finally, consider the pair 29 and $23\cdot29$, which are proper divisors in every constructed example. This is the case $D=29$ of [no_common_23](proof/SeedCommon.lean). Suppose the same $S$ worked for the divisors 29 and $23\cdot29$. Put $T=29S$. Both $T$ and $23T$ must lie in the window. Squarefreeness and the score identity give

$$
z(T)=(1-1/23)(1-1/23^2)z(23T)<139392/12167<z_0.
$$

So $\Delta(T)>0$, contradicting the reversal at 29. [SeedCommon.lean](proof/SeedCommon.lean) proves the obstruction to a common witness. [ArbitraryBlocks.lean](proof/ArbitraryBlocks.lean) packages all four conclusions with their quantifiers.
