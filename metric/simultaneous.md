# Why pricing every group separately can miss a conflict

Six stations want to prepare one coherent bit with certainty. **Every group has enough outgoing communication when considered separately. No protocol can respect the six allowances simultaneously.** This is an obstruction even for arbitrary local quantum operations and interactive classical broadcasts.

Use the [independent-pair model](many.md#1-what-is-counted). For the uniform target on $Q=2^b$ labels, write $`y_i`$ for the expected bits sent by site $i$ and $`u_e`$ for the log dimension limit on pair $e$. We consider perfect deterministic preparation throughout.

## 1. Six stations

Take $b=1$. The available links, each of capacity one, and outgoing limits in alphabetical order are

```math
 AC,\ AE,\ BD,\ BE,\ CD,\ CF,\ DF,\qquad
 c=(1,1,1,1,0,0).
```

To check the [minimum for any one chosen group](treebudget.md), two candidate trees suffice.

| Edges | Bits sent by $A,B,C,D,E,F$ |
| --- | --- |
| $AC,AE,BD,BE,CF$ | $(1,1,1,0,1,0)$ |
| $AC,AE,BD,CD,DF$ | $(1,0,1,2,0,0)$ |

The first tree respects the group budget unless the group includes $E$ and excludes $D$. In that case the second tree works. These are separate comparisons. Neither tree respects every allowance.

The stronger necessary inequality proved below is

```math
 \boxed{y_C+y_D+2y_E+2y_F\ge 3b.}
```

It holds on this graph even with arbitrarily large dimensions on the seven links. The allowed weighted sum is only two. The obstruction persists after scaling all budgets and $b$ by any common integer. It excludes even fractional mixtures of trees and also excludes protocols outside that class. Increasing the allowance at $D$ by one suffices via the second tree.

## 2. Three nested partitions

Assign each station a price $`d_i\in\{0,1,2\}`$. Partition price-zero sites into inner blocks, sites of price at most one into middle blocks, and all sites into outer blocks. Each inner block lies inside one middle block, and each middle block lies inside one outer block. A set appearing in more than one partition counts once per occurrence. Let $k$ be the total number of blocks. For edge $e$, count the blocks meeting at least one endpoint, denoting this number by $`h_e`$. Then

```math
 \boxed{\sum_i d_i y_i+W\ge(k-3)b,\qquad
 W=\sum_e (h_e-3)_+ u_e.}
```

In section 1 use the prices $(0,0,1,1,2,2)$ and the following blocks.

| Inner | Middle | Outer |
| --- | --- | --- |
| $A,B$ | $AC,BD$ | $ABCDE,F$ |

Each of the seven links meets just three blocks. Thus $k=6$ and $W=0$.

The failure survives even on a complete graph. Multiply the original capacities, target length and allowances by seven. Give each missing link one pair bit. The same group tests still pass, but now $W=6$. Edge $AB$ costs two, $AD,AF,BC,BF$ cost one each and $CE,DE,EF$ cost zero. The required weighted total is at least $21-6=15$, exceeding the available 14. The weighted minimum of 15 itself is attained. Use seven copies of the tree $AC,BD,BE,CD,CF$. In three separate copies replace $CD$ with $AB,AD,BC$ respectively. In two other copies replace $CF$ with $AF,BF$ respectively. The substitutions save six weighted bits in total.

### A short proof for the original example

Fix the seed and a transcript $t$ as in the [two-partition proof](treebudget.md#pointwise-comparison), freezing all incoming messages. For a fixed label $j$, call a site successful if it matches its outgoing messages and reads $j$. Write $`a_S`$ for the probability that all sites in $S$ succeed, ignoring the others. Put $`P=a_{ABCDEF}`$.

First condition on success at $A$ and $B$, an event of probability $`z=a_A a_B`$. A zero probability gives the desired inequality immediately. Each of these two operations acts on a disjoint set of pairs. Conditioning replaces them by independent states between $C,E$ and $D,E$, respectively. The remaining pairs are untouched. Applying the [quantum Finner inequality, Theorem 2](https://arxiv.org/pdf/1901.08287#page=3) on $C,D,E,F$, bounding the new marginal at $E$ by one, gives

```math
 (P/z)^2\le (a_{AC}/a_A)(a_{BD}/a_B)a_F.
```

Also $`P\le a_{ABCDE}`$. Multiplying yields

```math
 P^3\le a_A a_B a_{AC} a_{BD} a_{ABCDE} a_F .
```

The transcript calculation in section 4 now proves the six-station claim.

## 3. Why the weighted bound follows

Use the [simultaneous pair and sender theorem](excess.md). The lower bound follows from counting on a single tree $T$. Each block $B$ in the three levels meets at least $`1+\sum_{i\in B}(\deg_T(i)-1)`$ tree edges. Indeed the degree sum counts its internal edges twice, and there are at most $`|B|-1`$ internal edges. Sum over all block occurrences. Station $i$ occurs $`3-d_i`$ times. Thus

```math
 \sum_{e\in T}(h_e-3)_+
 \ge\sum_{e\in T} h_e-3(n-1)
 \ge k-3-\sum_i d_i(\deg_T(i)-1).
```

Multiply by the tree weights and sum, using the edge and sender bounds. This gives the inequality in section 2. Exactly the same argument works for any number of levels, replacing three throughout by that number.

## 4. Charge the transcript in the short proof

The six-site example without the added links also admits the direct proof in section 2. To complete it, for almost every fixed initial seed each transcript $t$ of positive probability $`p_t`$ gives the pure target. Thus $`P=p_t/Q`$. For each of the six blocks let $`a_{Sj}`$ be its marginal success probability including label $j$ and $`a_S`$ its check-only probability. Then $`\sum_j a_{Sj}\le a_S`$. Taking sixth roots of the short proof's inequality and summing over labels by Hölder gives

```math
 Q^3p_t^3\le \prod_S a_S .
```

At each level run the protocol on the product of the blocks' marginal input states, keeping internal pairs intact. Omitted senders emit fair bits. Denote the three normalized path laws by $`r_1,r_2,r_3`$. If $`c_i(t)`$ is the number of bits sent by site $i$, then

```math
 \prod_S a_S=2^{\sum_i d_i c_i(t)} r_1(t)r_2(t)r_3(t).
```

This holds because site $i$ is omitted from exactly $`d_i`$ levels. Taking logarithms and averaging under $`p_t`$ proves the claim by nonnegativity of the relative entropies from $p$ to the three laws, then averaging over seeds.

## 5. Exact optimum for arbitrary nonnegative sender prices

Let $`b,u_e`$ be integers and suppose the ordinary partition test for certainty holds. Give station $i$ any nonnegative price $`d_i`$. Replace edge $ij$ by $`u_{ij}`$ copies, each with cost $`d_i+d_j`$. A minimum-cost family of $b$ edge-disjoint spanning trees attains the optimum weighted communication, both in expectation and in the worst case. Each tree pays its edge cost minus $`\sum_i d_i`$.

To see this, let $J$ be any set of original edges and $r(J)$ the largest number of copies in that set that can be split into $b$ forests. Any feasible fractional tree allocation uses at most $r(J)$ units on $J$. Indeed for any partition $`\pi`$, each tree has at most $`n-|\pi|`$ internal edges and the crossing uses in $J$ cannot exceed their capacities. Minimize over $`\pi`$ and apply the [matroid union formula](treebudget.md#3-why-the-price-is-attainable).

Using the same matroid, greedily extend an independent set in ascending edge cost order. This gives a basis of $b(n-1)$ copies, splittable into $b$ spanning trees. It simultaneously attains the respective ranks of all sets of edges costing at most a threshold. Every fractional allocation uses $b(n-1)$ edges in total, so cannot have fewer edges above any threshold. Integration over thresholds proves the lower bound on weighted cost. The [tree protocol](many.md#4-certainty-on-a-weighted-graph) attains it. This argument minimizes one price vector at a time. It does not round an arbitrary collection of simultaneous hard caps at a finite block size.

Run **python3 -I -B metric/check_simultaneous.py** for [checks](check_simultaneous.py) and [results](simultaneous_results.txt).
