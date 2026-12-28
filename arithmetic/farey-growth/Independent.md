# Independent check by grouping shifts

The Lean proof controls each fold by a power estimate. A second argument counts the possible continuations of a sequence of shifts. The numerical constants here are checked in [GrowthAttack.py](checks/GrowthAttack.py).

Fix the pair $(11,q)$ where $q\ge127$ is prime. Write $K=H_1$ and $w_r=r/(r-1)$. The base profile changes sign at $10.6<\rho\le10.7$. The tent estimates give $K>0$ on $(9.5,\rho)$, $K<0$ on $(\rho,11.4]$, $K\le0$ from $10.7$ onward, $K\le-1/(240q^7)$ on $[11.4,11.5]$ and $K\le10^{-7}$ everywhere.

Let $P$ be a nonempty finite set of primes above $q$ with product $R$ and density $F(R)>19/24$. For $A\subseteq P$, set $W(A)=\prod_{r\in A} w_r$. Dividing the expanded fold by its positive all-unshifted coefficient gives

$$
\frac{H_R(z)}{\prod_{r\in P}u_r}
=\sum_{A\subseteq P} K(z/W(A))\prod_{r\in A}\frac{1}{r-3}.
$$

Choose $z=\min(12,\rho W(P))$. The starting score $zF(R)$ lies strictly between $9.5$ and $\rho$. Indeed $F(R)W(P)=\prod_{r\in P}(1-r^{-2})$ is strictly below 1 and at least $1-1/q$ by the tail sum over all integers above $q$. When $z=12$ the assumed density supplies the lower bound directly.

If $z=\rho W(P)<12$, every argument is at least $\rho$ and $K$ is nonpositive there. Omitting just one prime gives argument $\rho w_r\in(\rho,11.4]$, so the sum is strictly negative.

Now take $z=12$. Read each selected subset in increasing order and stop as soon as its prefix $A$ reaches $W(A)\ge12/11.5$. Subsets that never reach it contribute nonpositively. At least one prefix reaches it because $\rho W(P)\ge12$. Each prime is at least 131, so a single step multiplies $W$ by at most $131/130$. The score at first crossing belongs to $[11.4,11.5]$. Stopping immediately contributes at most $-1/(240q^7)$ after removing the prefix weight.

For the remaining available primes $T$ after this prefix, $W(T)<(24/19)/(12/11.5)=23/19$ since $W(P)<1/F(R)$. Thus

$$
\sum_{r\in T}\frac{1}{r-3}\le\frac{130}{128}\sum_{r\in T}\frac{1}{r-1}
\le\frac{130}{128}(W(T)-1)<\frac14.
$$

A continuation $C\subseteq T$ of length $n$ can contribute positively only if the argument falls below $10.7$. Therefore

$$
1-\sum_{r\in C}\frac1r\le\frac1{W(C)}<\frac{107}{114}.
$$

It follows that $n\ge9$ and $q<17n$, using $r\ge131$ and $r>q$ respectively. For each length the sum of weights is at most $4^{-n}/n!$ by expanding the $n$th power of the sum of individual weights. Relative to the negative term from stopping immediately, all positive continuations together contribute at most

$$
\sum_{n\ge9}\frac{240(17n)^7}{10^7\,4^n n!}<1.
$$

The ratio of consecutive terms is at most $(10/9)^7/40<1/4$. The first term times $4/3$ is less than $0.661$. Each first-crossing class has a strictly negative total. Thus $H_R(12)<0$ in the second case.

At $z=12$, the inequalities $9.5<F(R)z<\rho$, $K(F(R)z)>0$ and $H_R(z)<0$ are strict. The functions are continuous finite sums of scaled tents, so the same inequalities hold for some $z$ strictly below 12. The transfer to actual walks then uses the same squarefree auxiliary-prime argument as in the main proof.
