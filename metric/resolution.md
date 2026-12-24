# How many different momentum records matter?

In the [signed ABC controller](raymemory.md), three overlapping types of slots can carry 256 joint states. Suppose we only need the record to correct spin rotations after a short trip. For one direction of motion we can reduce that count to **64**, for another to **108**, and for another to **235**. With enough spins the required number can rise again to 256.

The smaller counts are for errors that vanish in a specified limit. They are **not** prices for perfect recovery at a fixed duration.

## 1. Setup and operational meaning

Use $r$ distinct active types. Type $i$ is affected by a nonempty subset of the controls, indicated by row $i$ of a binary matrix $M$. Let $k$ be its rank over the two-element field. Start every slot at the common root. The [reachability theorem](raymemory.md#2-reachability-with-linked-controls) for the three triangle moves gives precisely these signed directions modulo three.

* The orientation bits form any word in $`\mathrm{im}\,M`$.
* For each such word the four tetrahedral directions can be chosen independently at every type. The bit negates the direction.

The whole set has $N=4^r 2^k$ elements. Choose one with a fixed full-support probability law, independently of the spin input. Within each type all $n$ spins get the same momentum with half-rapidity vector $t$ equal to the signed direction times a fixed magnitude in $(0,1)$. Each of the eight possibilities is therefore a cube vertex $`t=c(\pm1,\pm1,\pm1)`$ with $`0\lt c<1/\sqrt3`$. Orientation zero has positive sign product.

Transport is the [common Wigner comparison](movingprobe.md#2-measuring-a-boost-entirely-through-rotations) with known boost parameter $b(s)=s v+O(s^2)$ as proper duration $s$ tends to zero. For the [free-fall clock comparison](collective.md#4-a-clock-and-four-abc-momenta), $v$ is minus half the spatial gradient of the logarithmic scale. After removing the common rotation the spin channel uses

```math
 W_t=\frac{I+i d_t\cdot\sigma}{\sqrt{1+|d_t|^2}},\qquad
 d_t=\frac{b(s)\times t}{1+b(s)\cdot t}.
```

A controller knowing the setting can send a register of dimension $h$ to a receiver with no preshared resource. We optimize over record states and joint recoveries. Score the worst trace distance after averaging over settings, allowing entanglement with a private reference and no pre-encoding. The goal here is to correct the spins once. This task does not require updating the summary under future control words.

## 2. The number that controls recovery

Take $`ns\to\infty`$ and $`ns^2\to0`$, with fixed $r$. Group settings by their entire tuple of projected values $`v\times t`$. Let the class probabilities be $`p_1\ge\cdots\ge p_D`$. Then the limiting optimal error is

```math
 \boxed{1-\sum_{j=1}^{\min(h,D)}p_j .}
```

Indeed replacing rotations by $`\exp(i s(v\times t)\cdot\sigma)`$ costs $O(rns^2)$ uniformly by telescoping. For each type, distinct projections have nonzero relative angle of order $s$. With $n$ spins the [invariant test](collective.md#1-finite-saturation-with-a-quantum-record) therefore applies eventually. Tensor the tests over types. Two distinct tuples differ somewhere, making them orthogonal in the weighted trace test even though not every tuple need occur. The record conditioned on any merged class is its averaged state. The guessing bound and the dimension construction give the formula.

Thus exactly $D$ messages, or equally many quantum dimensions, are needed for vanishing error. Under the [three-station ATG convention](raymemory.md#5-what-arithmetic-tensor-geometry-charges) sharing the exact classical class label costs $`(P/2)\log_2 D`$ at triangle perimeter $P$. This prices a stipulated label, independently of the cost of the spins and without a claim about distributing quantum states.

## 3. Count by the direction of the boost

The directions below refer to the signed cube axes. For a row subset $S$ write $`M_S`$ for the corresponding submatrix.

| Direction of $v$ | $D$ | Largest class size |
|---|---|---|
| Zero | $1$ | $N$ |
| Coordinate axis | $4^r$ | $2^k$ |
| Face diagonal | $3^r2^k$ | $2^r$ |
| Body diagonal | $`\sum_{S\subseteq\{1,\ldots,r\}}3^{|S|}2^{\mathrm{rank}(M_S)}`$ | $2^k$ |
| Any other line | $N$ | $1$ |

Two projections collide exactly when the vertex difference is parallel to $v$ for nonzero $v$. Changes of one, two or three signs give the first three nonzero cases, respectively.

* Along an axis the two tetrahedra project to the same four points, each once. Each projected tuple permits every orientation word.
* Along a face diagonal one pair merges inside each tetrahedron and their projected sets remain disjoint. Each word gives $3^r$ choices and the doubled point can be chosen at every type.
* Along a body diagonal a single antipodal pair merges. Each tetrahedron has three exclusive points and one common point. Let $S$ be the types using exclusive points. They expose exactly the restriction of the orientation word to $S$, giving $`2^{\mathrm{rank}(M_S)}`$ possible restricted words and $`3^{|S|}`$ choices of exclusive points. Each such tuple has $`2^{k-\mathrm{rank}(M_S)}`$ preimages.

For one control shared by all slots there is one type. For $r$ independently controlled types the counts at an axis, face diagonal, body diagonal and generic direction are $4^r,6^r,7^r,8^r$. For two controls with rows $(1,0),(0,1),(1,1)$ the counts are $64,108,235,256$. With uniform priors and **no record**, subtract the largest class size divided by $N$ from one to obtain the limiting error. Equal error need not mean equal record cost.

## 4. What a longer row can resolve

A [second transition calculation](regime.md) covers the intermediate scale for all eight vertices along a coordinate axis.

Consider the straight boost $b(s)=s v$ with fixed nonzero $v$. If two first-order projections agree and equal $w$, then

```math
 d_{t_1}-d_{t_2}
 =\frac{-s^2 w\,[v\cdot(t_1-t_2)]}
 {(1+s v\cdot t_1)(1+s v\cdot t_2)} .
```

For distinct vertices the dot product here is nonzero. Unless $w=0$, the rotations separate at order $s^2$. Indeed the normalized real quaternion $`(1,d)/\sqrt{1+|d|^2}`$ has injective differential at $d=0$, and the relative angle is asymptotic to the quaternion chord length. The case $w=0$ occurs only for the antipodal body-diagonal pair and gives identity rotations at all lengths.

For $`ns^2\to\infty`$ the invariant test now applies to the actual rotations, with a sufficient length $O(s^{-2})$ per type. The same guessing formula holds with all $N$ labels for axis and face-diagonal boosts, and the same body-diagonal count as before. At any fixed sufficiently small positive duration, even one spin per type needs the complete distinct-channel label for **perfect** correction, by the [perfect-record argument](sharednoise.md#6-what-sharing-costs). In a turning boost the second-order term of $b$ can change this last separation calculation.

These counts depend on the allowed gradients, preparation and scoring. Readable momenta remove the loss outright. The arithmetic organizes the records but does not require nature to erase them, pick a detector rule or select a gravitational action.

Run the [exact enumeration](check_resolution.py) for [the results](resolution_results.txt).
