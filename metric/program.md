# How the apparatus can learn which test was chosen

[Exact comparisons](check_blank.py) · [Results](blank_results.txt) · [Blank workspace](blank.md)

The [ten tests](jointarc.md) use one fixed change of basis on the whole device. Suppose a separate controller is told the test index. With ten perfectly distinguishable states this controller can choose among the ten successful changes of basis without destroying its instruction. If its pure instructions must all overlap, it cannot do this exactly. Below is a quantitative version that allows a small implementation error.

## What changes

Keep the same transposition $F$, test set $K$ and unitary representation $R$. Give the implementation a normalized program $v_k$ in a memory space $M$. It has to implement a unitary $U_k$ on the **original** space $H$, sending each sector onto its assigned sector, with
```math
 \inf_{h,\,|z|=1}\|U_kR(p^k)U_k^*-zR(h)\|\le\tau,
 \qquad \tau\lt B=2\sin(\pi/7).
```
All norms are operator norms. Require a single unitary processor $W$ on $H\otimes M$ with
```math
 \|W J_k-J_k U_k\|\le\epsilon,
 \qquad J_k x=x\otimes v_k.
```
At zero implementation error the memory returns in exactly the program supplied, unentangled with the data for that input program. Absorb any program-dependent global phase into $U_k$. The assumption on $J_k U_k$ distinguishes this model from a [blank workspace](blank.md), where the memory can encode part of the data.

Orthogonal basis programs suffice at $\epsilon=0$ and $\tau=0.65$. Take
```math
 W=\sum_{k\in K}U_k\otimes |k\rangle\langle k|
```
using the separate constructions in the ten-test proof. This processor is reversible. With coherently controlled source and target operations, allowing their phases to be controlled too, the norm error is the maximum of the branch errors by the direct-sum norm formula. The processor can entangle a superposition of programs with the data. Demanding that **every** superposition return untouched would impose a stronger condition.

## A quantitative obstruction for overlapping programs

For exact programming, the general orthogonality theorem is due to [Nielsen and Chuang, page 2](https://arxiv.org/pdf/quant-ph/9703032#page=2). Here we use its inner-product argument with errors. Since $J_i^*J_j=\langle v_i,v_j\rangle I$, the two isometry approximations give
```math
 |\langle v_i,v_j\rangle|\,\|I-U_i^*U_j\|\le2\epsilon.
```
Indeed replace the two factors of $(WJ_i)^*(WJ_j)$ one at a time, each at cost at most $\epsilon$. Join nonorthogonal pairs by edges of length $1/|\langle v_i,v_j\rangle|$. Let $d(i,j)$ be the shortest path length and $r=\min_i\max_j d(i,j)$, allowing infinite distances. If the graph is connected then
```math
 \boxed{\tau+4\epsilon r\ge B.}
```
Choose the minimizing $i$. Along each path the norm distances between consecutive implemented unitaries sum to at most twice $\epsilon$ times the path length. Replacing $U_j$ by $U_i$ in a conjugation costs at most $2\|U_i-U_j\|$. The resulting single implementing unitary would therefore attain all ten test errors at most $\tau+4\epsilon r$, which proves the claim by the shared lower bound.

Consequences for the ten tests are as follows.

* At $\epsilon=0$ the overlap graph must be disconnected. The distinct connected components span mutually orthogonal subspaces. A measurement of the component reveals a nonconstant function of the test without disturbing any supplied program. If the tests are equiprobable, a lower bound for the entropy of such a partition is the binary entropy of $1/10$, about 0.469 bits. Indeed isolating one component gives a binary coarse graining whose smaller probability is at least $1/10$.
* Even for approximate implementation, **every** program $v_i$ has a partner $v_j$ with $|\langle v_i,v_j\rangle|\le 4\epsilon/(B-\tau)$. Otherwise the direct edges from $i$ suffice for a contradiction. With $\tau=0.65$ and $\epsilon=0.01$ this forces an overlap below $0.184$.
* If one fixed pure program and a common data unitary are required, the [ten-test obstruction](jointarc.md) applies directly. A full spectator subjected to tests on every joint input leaves that bound unchanged as well.

The results do not determine the smallest number of distinguishable programs needed. More generally an exact reusable processor of dimension $d$ exists at a specified tolerance if and only if the tests can be partitioned into at most $d$ groups, each feasible with a common data unitary. Necessity follows from the orthogonality of components and equality of data unitaries on each component. Sufficiency follows by programming one orthogonal label per group.

The same control words, signs and reversible information storage thus allow different error thresholds depending on what the apparatus can know and store. Information preservation alone does not select between these experimental rules. No spatial metric, causal speed or gravitational field equation is inferred.

## Preservation leaves the motion undecided

See also [two perfectly calibrated detectors](fast.md) and [when a cost selects the measurement](action.md).

For an explicit continuous example take any data space here and two apparatus levels. Choose two slots of the same active type. Let $S$ exchange just their two spin factors, leaving every record in place. Put $P=(I-S)/2$, the projector onto the antisymmetric spin subspace of the pair. This subspace and its complement both occur because a single spin factor has dimension four. Set
```math
 V_0(t)=I,\qquad
 V_1(t)=(I-P)\otimes I+P\otimes \exp(-itX),
 \qquad X=\begin{pmatrix}0&1\\1&0\end{pmatrix}.
```
Both are continuous unitary groups. They commute with all sector projectors and retain all information jointly. In fact both commute with every joint word $R(g)\otimes I$. The two spin factors receive the same rotation, so $S$ commutes with their tensor action. The record permutations and signs act separately from the spin factors. Starting from the first apparatus level, at $t=\pi/2$ the second motion reversibly writes the binary answer to the spin symmetry question into the apparatus. The first motion leaves the answer unwritten. This tests information preservation, sector preservation and full control symmetry simultaneously. The additional apparatus carries the trivial control action. Neither motion is required to be a request word. A physical derivation must explain which additional restrictions on interactions hold, including any locality and covariance assumptions.
