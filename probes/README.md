# How much hidden scale can one direction measurement reveal?

**Conditional theorem.** Suppose each distinguishable state costs one equal physical resource, such as one separately addressed mode. Measure an incoming direction, perform one stochastic interaction covariant under all three branches, then measure the outgoing direction. The information gained about the hidden scale per mode has a unique maximizing record, up to redundant parity and relabeling. It keeps the side lengths modulo 7 and the direction modulo 49. It has 168 states. A probe satisfying detailed balance attains the bound.

**Physical status.** The experimental arrangement, allowed interaction and cost model are postulates. A fixed sequence of branch moves, or a random sequence chosen independently of the record, yields zero information in this experiment. The maximizing probe adds a scale-dependent interaction. The result concerns finite sensors and supplies no evidence that nature realizes one.

## Model and objective

For the primitive odd pair $x=(u,v)$ with root $(1,3)$ use

```math
T(x)=(uv,(v^2-u^2)/2,(u^2+v^2)/2).
```

The branches send the pair to $(u,2u+v)$, $(v,u+2v)$ and $(v,2v-u)$ respectively. Their determinants are $1,-1,1$. Choose any integer $`L\ge 1`$. Start with reachable triples modulo $L$. Keep every direction $[u:v]$ modulo $L$, identifying vectors that differ by a unit factor. Allow any merging of triple labels within each direction that respects all three moves. Call the remaining hidden label the scale. It is a finite residue, unrelated to any specific physical unit.

Write $D$ for the number of directions and $h$ for the number of scales per direction. Transitivity gives the same $h$ everywhere. The state count is $N=Dh$. Give the incoming records equal probability. For a transition matrix $P$, require $P(gx,gy)=P(x,y)$ for each branch $g$. Here $x,y$ denote records, using representatives as convenient. The weaker observation of direction alone is then also covariant. Symmetry $P(x,y)=P(y,x)$ means detailed balance for the uniform distribution. It is optional for the bound.

Let $S$ be the incoming scale, $U$ the incoming direction and $V$ the outgoing direction. We maximize

```math
\eta=\frac{I(S;V\mid U)}{N}\le\frac{\log_2 h}{Dh}.
```

The bound follows by subtracting the nonnegative residual uncertainty $`H(S\mid U,V)`$ from $`H(S\mid U)=\log_2 h`$. For arbitrary priors use $`H(S\mid U)\le\log_2 h`$ to get the same upper bound. The entropy convention follows [Shannon (1948)](https://people.math.harvard.edu/~ctm/home/text/others/shannon/entropy/entropy.pdf). The denominator charges only the record modes, with the apparatus treated as external.

## Why any informative probe needs at least 56 directions

The following is a finite proof by exhaustion with an explicit bound. An arithmetic explanation follows below. For a prime power $p^r$ dividing $L$ exactly, count the affine chart $[1:t]$ and its complement $[pw:1]$ at odd primes. At 2 only odd affine slopes occur. Hence

```math
D=\prod_{p^r\parallel L}D(p^r),\qquad
D(p^r)=\begin{cases}p^{r-1}(p+1)&p\text{ odd},\\2^{r-1}&p=2.\end{cases}
```

In particular $`D\ge L/2`$. Every $L$ with $`D\le56`$ therefore occurs between 1 and 112. The reachable columns fill those charts, by the group argument below or directly by the traversal in [probe.py](probe.py).

For a proposed probe, sum its transition probabilities over all output records above a given direction $v$. The result depends only on the simultaneous orbit of (input record, $`v`$). Even a probe on merged labels gives such a function by pulling its input back to full triples. If all scales above a fixed input direction are in one such orbit for every $v$, every scale induces the same output distribution. The information gain is zero. By transitivity a single input direction suffices.

The program computes these orbits by applying all three moves simultaneously until no new pair appears. Of the 73 moduli with $`D\le56`$, only 49 and 98 admit a split. Both have $D=56$. Fifty outgoing directions give one class of scales and the other six give three classes. Parity of every component is fixed, so both moduli give identical actions.

### Arithmetic explanation of the bound

Finite permutations give inverse moves by taking positive powers. The pair matrices generate all matrices of determinant $`\epsilon=\pm1`$ that reduce modulo 2 to identity or swap when $L$ is even. Indeed, $A$ is a lower shear of step two, $A^{-1}B$ is the swap and $B^{-1}C$ changes the sign of the first coordinate. Thus both even shears and both sign changes occur. Remove the determinant sign and parity permutation, then use an even row addition to make the top left entry a unit by avoiding zero at each odd prime. Even shears clear the off-diagonal entries. For the diagonal, after a possible factor $-I$ choose $t=1+2b$ modulo $L$ with $b$ even. Then

```math
E_{12}(2)E_{21}(b)E_{12}(-2/t)E_{21}(-tb)=\mathrm{diag}(t,t^{-1}),
```

where $`E_{ij}`$ denotes an elementary shear. All primitive columns with both entries odd at 2 occur, by completing initial and target columns to determinant-one bases with matching parity.

In a local chart the triple gives $u^2,uv,v^2$, hence direction and a unit square as scale. These also determine the triple. At 2 this uses that two odd lifts of a slope modulo $2^r$ have squares equal modulo $2^{r+1}$. A matrix returning a chosen direction can multiply its scale by any unit square via a diagonal matrix in an adapted basis.

For two directions over $p^r$, identical or transverse directions allow every first scale for either determinant sign. Otherwise put them in the form $`e_1,e_1+p^i w e_2`$ with $w$ a unit and $`0\lt i\lt r`$. A matrix fixing the first has rows $`(a,b),(0,\epsilon/a)`$. It fixes the second exactly when

```math
a(a+bp^i w)\equiv\epsilon\pmod{p^{r-i}}.
```

This admits a choice of $b$ exactly if $`a^2\equiv\epsilon\pmod{p^{\min(i,r-i)}}`$. At 2 the adapted upper triangular matrix automatically preserves the odd-odd vector modulo 2. Put $`F=\prod p^{\lfloor r/2\rfloor}`$. If every unit square modulo $F$ is a global sign, every scale is reachable for every direction pair. Choose that common sign, then solve for $b$ independently at each prime. For $`L\le112`$ one has $`F\le10`$. The only exceptions in this range to the unit-square condition are 7 and 9. The factor 9 in $F$ would require $`81\mid L`$ and $`D\ge108`$. Thus only $L=49,98$ remain.

## The optimizer and an explicit physical interaction

For positive information the preceding bound gives

```math
\eta\le\frac{\log_2 h}{56h}\le\frac{\log_2 3}{168}.
```

As a function of real $h$, $`\log(h)/h`$ increases up to $h=e$ and then decreases. The unique integer maximum is 3 since $3^2>2^3$. Equality therefore requires 56 directions and three scales. At 49 the unit-square group has order 21. It acts by all translations within each direction. Translation-invariant partitions are cosets of a subgroup. The unique index-three subgroup is the kernel of reduction modulo 7, since the group is cyclic (the square of 3 has order 21 modulo 49). Thus the three classes retain exactly the triple modulo 7.

Use a primitive pair $x$ modulo 49 for that record and choose $y$ with $`\det(x,y)=1`$. With a fair sign $`\sigma`$, make the jump

```math
x\longmapsto x+\sigma\,7y\pmod{49}.
```

A different complement $y+b x$ gives the same mixed label, since $49=0$ in the ring. Replacing $x$ by $a x$ with $`a\equiv\pm1\pmod7`$ and $y$ by $a^{-1}y$ also leaves the output label unchanged. A branch of determinant $-1$ exchanges the two signs. The averaged kernel is covariant and symmetric because the opposite sign undoes the jump. A fixed branch word acts linearly on $x$, whereas this jump uses a complement that depends on $x$.

At one incoming direction, scaling its representative by $a$ changes the outgoing directions to $`[x\pm7a^{-2}y]`$. The three squares $`s=a^2\bmod 7`$ are $1,2,4$. The sets $`\{\pm s^{-1}\}`$ are disjoint. The observer learns the scale exactly from one direction change, yielding $`\log_2 3`$ bits for uniform inputs. At incoming slope 3 the three possibilities are

| Triple mod 7 | Outgoing slopes mod 49 |
|---|---|
| $(3,4,5)$ | 10 or 45 |
| $(6,1,3)$ | 24 or 31 |
| $(5,2,6)$ | 17 or 38 |

Each coarse direction has seven fine directions. The three scales trace three different seven-cycles. Together these cycles use every undirected edge on seven vertices once.

### Why exactly three symmetric probes attain the bound

In coordinates above the coarse line of $`e_1`$, write a record as $(t,s)$ with fine direction $[1:7t]$ and triple scale $s$ modulo 7. Perfect readout forbids the unchanged and transverse output directions because the simultaneous stabilizer is transitive on the input scales there. Reflection about the initial tick fixes its scale and pairs the six other ticks. Three disjoint nonempty supports must therefore contain exactly one pair each. Translation of $t$ by a lower shear and rescaling by $`\mathrm{diag}(a,a^{-1})`$ force those pairs to be $`t\pm c/s`$ for a single nonzero $c$ up to sign. The branch group transports this rule to all coarse directions.

For a symmetric probe the reverse hop must be possible at scale $s'$, so $`\pm c/s'=\pm c/s`$. No two scales are negatives modulo 7. Thus $s'=s$. Reflection gives both probabilities $1/2$. This proves that detailed balance and optimality force preservation of the coarse triple. The three choices $c=1,2,3$ give all maximizers, equivalent by scale relabeling.

### Reversibility and the role of a binary auxiliary register

The symmetric stochastic transition satisfies detailed balance. Given only the final record, two different starting records can have led to it. No unitary on the 168 basis states that commutes with all three permutations gives perfect readout by measuring output direction on basis inputs. Indeed the squared amplitudes must have the same opposite-pair supports in direction, even if the output scale can change. Take two inputs of equal scale two hops apart. Their output supports share just the middle direction. Reflection in that middle tick exchanges the inputs and fixes each label above the middle direction. Commuting with reflection makes the two columns equal on the overlap. Their inner product is $1/2$, contradicting orthogonality.

A binary register suffices. Keep $`\sigma`$ with the record and let determinant-negative branches flip it. The signed jump leaving this register unchanged is a covariant permutation on the enlarged space, with inverse given by the opposite jump. Prepare the two signs with equal probabilities or equal quantum amplitudes and ignore the register when measuring direction. This construction adds an apparatus.

## Tests that change the conclusion

- A sequence of the original moves alone takes each incoming direction to a direction independent of scale. Even randomly mixing such sequences independently of the input leaves $I=0$.
- If the probe must also respect external scale changes that fix direction, all scales yield identical output distributions. Again $I=0$.
- The same signed hop at $p,p^2$ reveals all scales for each odd prime $`p\equiv3\pmod4`$, because no two unit squares are negatives. At $11,121$ it reads five scales on 660 states. Charging $`\log_2 N`$ bits of storage instead of $N$ separate modes favors this competitor over 168, with ratios 0.24790 and 0.21441 respectively. The record cost matters.
- A two-direction observation concerns one use of an apparatus. More observations, a different family of coarse variables or an additional external reference may change the bound.

Run `python3 probe.py` with Python 3.9 or later. The script checks every small modulus required by the bound, classifies the symmetric supports by exact permutation orbits, verifies covariance and the signed inverse, and compares six prime cases. [Expected output](checks.txt). No third-party packages or network access are needed.
