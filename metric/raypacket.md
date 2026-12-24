# How many copies buy one exact ABC update?

A source supplies $m$ identical copies of an unknown pure qubit from one of the [two ABC designs](spinrays.md). The detector must return **one** copy of its image under move B. It may declare failure. Every accepted result must be exact. How often can it succeed?

| Input copies $m$ | Tetrahedron at three | Icosahedron at five |
|---|---:|---:|
| 1 | 0 | 0 |
| 2 through 5 | 1 | 0 |
| 6 | 1 | $3/5$ |
| 7 | 1 | $3/5$ |
| 8 | 1 | $4/5$ |
| 9 or more | 1 | 1 |

Each entry is both the **best worst-label success probability** and the **best uniform-average success probability**. The same device attains both. With twelve directions the seventh copy buys no improvement. The ninth makes failure unnecessary.

The detector has no preparation label or correlated side information. These are one-use results. The [whole-packet problem](spinrays.md#7-can-extra-copies-replace-the-sign-record) requires $m$ outputs and has a different answer. A single output cannot generally supply the next packet. A and C are proper rotations, so one copy already suffices for those moves.

## 1. A finite test for an operation

For several output copies see [packet conversion rates](packetrates.md).

Undo the known unitary part of B. Its target is complex conjugation in the chosen basis. Any change of basis can be absorbed into the input and output unitaries. Use the unnormalized spinor $(1,z)$, with the second basis state denoted by $`z=\infty`$. In the symmetric input space use one basis vector for each $`j=0,\ldots,m`$, the sum of computational strings with $j$ ones. Thus

```math
 v_m(z)=(1,z,\ldots,z^m)^{\mathsf T},\qquad
 R=\mathrm{diag}\left(\binom m0,\ldots,\binom mm\right),\qquad
 v_m(z)^\dagger R v_m(z)=(1+|z|^2)^m.
```

Here $R$ is the metric in this unnormalized basis. Each successful Kraus operator is a pair of polynomials $P,Q$ of degree at most $m$ acting on this column. The two output coordinates must satisfy

```math
 Q(z)=\bar z P(z)
```

at every finite label, and $`P_m=0`$ at infinity if that label occurs. The condition permits a zero vector. It holds for every successful Kraus operator since a positive sum supported on the target line has every summand supported there.

Let $`K_1,\ldots,K_d`$ be coefficient matrices of a basis of the allowed pairs. Write each successful Kraus operator as $`\sum_i a_{li} K_i`$ and put $`H_{ij}=\sum_l\bar a_{li}a_{lj}`$. The exact conditions are

```math
 H\succeq0,\qquad E(H)=\sum_{i,j}H_{ij}K_i^\dagger K_j\preceq R .
```

These suffice because $H$ can be factored as above. The unused positive effect $R-E(H)$ can go to failure. Outside the symmetric subspace one can fail or prepare an arbitrary output to extend the operation to all inputs. Success on a finite label equals $`v_m^\dagger E(H)v_m/(1+|z|^2)^m`$, and at infinity it is the last diagonal entry of $E(H)$. For general criteria for probabilistic state transformations see [Chefles, Jozsa and Winter, Theorem 3](https://arxiv.org/pdf/quant-ph/0307227#page=6). Here we solve the small coefficient problems directly.

## 2. Four directions

Take one vertex at $0$ and the other three at $`z=\sqrt2\,w`$ with $w^3=1$. Their Bloch inner products are $-1/3$. On the ring the condition is $zQ=2P$, and at the pole it is $`Q_0=0`$. At $m=1$ only the zero pair works. At $m=2$ equating powers modulo three gives the basis

```math
 (1,z^2/\sqrt2),\qquad (z^2/\sqrt2,\sqrt2 z).
```

Taking $H=I$ gives $E=R$. This proves the first column, since extra copies can be discarded. At $m=2$ any optimum is deterministic on the four labels, which span the three-dimensional packet space by Vandermonde independence. Thus $E=R$ is required. The four products $`K_i^\dagger K_j`$ are linearly independent, so the optimal successful map on this space is unique.

## 3. Twelve directions

Choose one vertex at $0$ and its antipode at infinity. From the [six-axis Gram matrix](spinrays.md#five), the remaining Bloch vectors have third coordinate $`\pm1/\sqrt5`$. Each latitude is a regular pentagon since the order-five rotation fixing the pole permutes its five vertices. Choosing the azimuthal origin and using antipodal pairing gives both rings as

```math
 z=t\zeta^j,\qquad t^2+t-1=0,\qquad
 \zeta=e^{2\pi i/5},\qquad 0\le j<5.
```

Indeed the third coordinate is $(1-t^2)/(1+t^2)$. On each ring require $zQ=t^2P$.

**Five copies do not work.** For $m=5$, set $`Q_0=P_5=0`$. Comparing powers of $`\zeta^j`$ modulo five gives

```math
 P_0=t^3Q_4,\qquad P_1=t^3Q_5,\qquad
 t^2 P_i=Q_{i-1}\quad (i=2,3,4).
```

The two roots have different squares and cubes, forcing every coefficient to vanish. Fewer copies cannot help since we could always discard the excess.

**A basis for six through nine.** For $m=6,7,8,9$, put $h=m-6$. In the following order take $z^j X,z^j Y$ for $`j=0,\ldots,h`$, where

```math
 X=(1+2z^5,5z^4),\qquad Y=(5z^2,2z-z^6).
```

The equations hold by substitution using $t^2=1-t$. Independence follows since the determinant of the two polynomial columns is $2z(1-11z^5-z^{10})$, a nonzero polynomial. There are twelve independent linear constraints. They have full rank at degree five as just proved. Homogenizing both polynomials, one can multiply the degree-five pairs by a common form of degree $m-5$ nonzero at all twelve points. This rescales each constraint by a nonzero factor, preserving its rank. The dimension is therefore $d=2m-10$ as required.

## 4. Certificates for six, seven and eight

Let $C$ be diagonal with each binomial coefficient $`\binom hj`$ repeated twice in the order of the basis. Our candidate is $H=pC$, where $p$ is the success probability in the opening table. On either ring,

```math
 \|X(z)\|^2+\|Y(z)\|^2=(1+|z|^2)^6.
```

This follows by substituting $z^5=t^5$ and $t^2=1-t$. Summing with the binomial weights multiplies this expression by $`(1+|z|^2)^h`$. The two poles also have success $p$.

Here are finite matrix identities certifying feasibility and optimality. Set $D=R^{-1}E(pC)$ and

```math
 F=\frac{D-\ell I}{1-\ell},\qquad W=FR^{-1}.
```

| $m$ | $p$ | $`\ell`$ | $`k=\mathrm{tr}(F)`$ | $d$ |
|---|---|---|---|---|
| 6 | $3/5$ | 0 | 4 | 2 |
| 7 | $3/5$ | $3/7$ | 2 | 4 |
| 8 | $4/5$ | $4/7$ | 4 | 6 |

In each row $F^2=F$. Since $D$ is self-adjoint in metric $R$, this gives $`0\preceq E(pC)\preceq R`$ and $`W\succeq0`$. For instance $R^{1/2}FR^{-1/2}$ is an orthogonal projector.

Define $T$ as the uniform mean of $`v_m v_m^\dagger/(1+|z|^2)^m`$, taking the limit at infinity. Write $`M_{ij}=K_i^\dagger K_j`$. Direct multiplication gives

```math
 \mathrm{tr}(M_{ij}T)=\frac{p}{k}\mathrm{tr}(M_{ij}W)
 =\frac{\delta_{ij}}{d C_{ii}}.
```

For reproducibility, with row and column indices $`a,b=0,\ldots,m`$, the entries of $12T$ are

```math
 \delta_{a0}\delta_{b0}+\delta_{am}\delta_{bm}
 +5\,\mathbf 1_{5\mid a-b}
 \sum_{t^2+t-1=0} t^{a+b}\left(\frac{3+t}{5}\right)^m .
```

This is the finite geometric sum over each ring using $(1+t^2)^{-1}=(3+t)/5$. Reducing every power by $t^2=1-t$ leaves rational arithmetic after summing the roots. The [short verification program](check_raypacket.py) performs these products and the rank tests below.

Now any feasible $H$ has uniform-average success

```math
 \mathrm{tr}(E(H)T)=\frac pk\mathrm{tr}(E(H)W)
 \le\frac pk\mathrm{tr}(RW)=p .
```

This is also an upper bound on the worst-label guarantee. The candidate meets it at every label.

## 5. Nine copies and uniqueness

For $m=9$, choose $H$ by giving $5H$ diagonal entries

```math
 (5,6,21,12,12,21,6,5)
```

and off-diagonal entries $-2,-3,3$ in positions $(1,8),(2,5),(4,7)$ respectively and their transposes, counting from one. All other entries are zero. It is positive definite by strict diagonal dominance. Multiplication gives $E(H)=R$, so this is a deterministic operation. For $m>9$ discard excess copies.

In the preceding three cases equality of the average bound forces $(R-E(H))W=0$ because both factors are positive semidefinite and their product has trace zero. At nine set $W=I$ for this step. An optimal device succeeds with certainty at every label, so the positive failure effect kills all twelve input vectors. They span by Vandermonde independence, again giving $(R-E(H))W=0$.

The lists $`M_{ij}W`$, flattened into columns, have ranks $4,16,36,64$ respectively for $m=6,7,8,9$ by rational elimination. Each rank is $d^2$. The coefficients of $H$ are therefore uniquely determined. Changing the coefficient basis changes the matrix representation but preserves the operation. The optimal successful operation is unique on the symmetric packet space in all four cases. Its minimum number of successful Kraus operators is $2,4,6,8$ respectively, since the exhibited $H$ has full rank and every Kraus representation yields a factorization of it. These claims leave the failure operation and the behavior outside that space unspecified.

The device can update a state without knowing its label. In fact, through nine copies, any eleven of the twelve inputs span the symmetric space. No measurement can identify even one label with nonzero probability and no false positives, since its positive effect would have to vanish on the other eleven. This separates the task from reading and sharing an exact [classical controller record](raymemory.md). Neither task establishes a physical law for the detector.

Run [the exact checks](check_raypacket.py) for the [recorded results](raypacket_results.txt).
