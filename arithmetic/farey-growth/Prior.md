# Related work and the size threshold

A targeted search of the web and arXiv full text covered finite Farey and Platonic graphs, modular convergents, exact product total variation, common auxiliary factors and thresholds for consecutive prime products. We found no earlier statement that every feasible squarefree multiplier in this large-prime family permits a three-step reversal, with a starting level that may depend on the multiplier. Other terminology and unindexed work remain possible. Priority is open.

## Which comparison is specific to this problem?

[Nica, §1.3 and Theorem 1.13](https://arxiv.org/pdf/1505.05034#page=5) explains the sign constraint in the spectral decomposition of Platonic graphs over product rings. [Stanier, Chapter 6](https://oro.open.ac.uk/85206/1/Thesisfinal.pdf#page=108) discusses random walks, Euclidean-norm mixing and modular convergents on Farey maps. [Kontorovich, Theorem 1](https://arxiv.org/pdf/2604.03882#page=2) represents total variation of strictly positive finite product distributions by convolution. The issue here is a strict comparison of two total variation distances at a fixed time after the graph's simultaneous sign quotient. The multiplier can contain arbitrarily many primes, and both scores must remain in one open interval.

[Mu, Pomatto, Strack and Tamuz, §3.3](https://arxiv.org/pdf/1906.02838#page=12) investigate whether a common experiment can make two experiments comparable in the Blackwell order. In our problem the common multiplier is fixed first. The comparison is of one distance, with the starting arithmetic factors chosen afterward. [Earlier search notes](../farey-pairs/Prior.md) include other related work.

## The prime-product growth has a close precedent

[Zelinsky, *Integers* 23 (2023), A13, pp. 3–4, Theorem 5](https://math.colgate.edu/~integers/x13/x13.pdf#page=4) studies how many consecutive primes starting at a prime $p$ it takes for the product of $r/(r-1)$ to exceed a fixed $a>1$. The answer is asymptotic to $p^a/(a\log p)$.

The following analytic corollary is separate from the Lean proof. Write $m(q)$ for the fewest distinct primes above $q$ whose combined density is at most $19/24$. The individual density increases with the prime, so the earliest crossing uses consecutive primes. At $a=24/19$ we obtain

$$
m(q)\sim\frac{q^{24/19}}{(24/19)\log q}.
$$

To account for the extra factor here, let $y$ be the prime at the first crossing. The product of $(1-1/r^2)$ over the primes $q<r\le y$ lies between $1-1/q$ and $1$, by bounding the sum of $1/r^2$ over all integers above $q$. The last factor changes the total density by a relative $O(1/q)$. Hence the inverse product of $(1-1/r)$ over this interval is $a(1+O(1/q))$. Let $P(t)=\prod_{r\le t}(1-1/r)^{-1}$ over primes. For $t>2973$, [Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11) bounds $P(t)/(e^\gamma\log t)$ between $1\pm0.2/\log^2 t$. Taking the ratio for $y>q>2973$ gives

$$
a(1+O(1/q))=\frac{P(y)}{P(q)}
=\frac{\log y}{\log q}\frac{1+O(1/\log^2 y)}{1+O(1/\log^2 q)}
=\frac{\log y}{\log q}(1+O(1/\log^2 q)).
$$

Thus $\log y=a\log q+O(1/\log q)$ and $y\sim q^a$. Now $m(q)=\pi(y)-\pi(q)$ gives the estimate by [Dusart, Theorem 6.9](https://arxiv.org/pdf/1002.0442#page=9).

The asymptotic counts primes needed to make the comparison set empty. The [walk theorem](proof/Growth.lean) proves that no other obstruction occurs for $(11,q)$ with prime $q\ge127$. The potential contribution is this uniform reversal result for **every prescribed eligible multiplier** and **every auxiliary cutoff**. The growth estimate follows a classical prime-product argument.
