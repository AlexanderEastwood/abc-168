# When identical readings hide opposite interference

[Interactive interference test](https://abc-168.awake-rose-7336.chatgpt.site/#signs) · [Exact checks](check_caprule.py) · [Output](caprule_results.txt) · [A separate reference](downstream.md) · [Free readout model](energyblocks.md)

Two detectors can be equally economical, use the same energies, respect the same independent label moves and give identical answer probabilities on **every** input, yet leave opposite signs in a conditional interference experiment. This happens at a cap of 57 states per detector energy. At a cap of 50, attaining the motion bound fixes a unique conditional rule. Both examples have 64 answers and correct probability $25/32$.

## What is being optimized?

Use the [finite input model and cost](multiread.md) with $m=64$ equally likely labels from two independently controlled eight-point directions. The two directions are distinguishable. We impose independent moves on each coordinate, with no requirement to interchange the coordinates. The input density in each label has full support there. The first detector starts in a pure blank $b$. Its energy $F$ has maximum multiplicity at most $h$, where $2\le h\le m$. Data energy commutes with the projections $P_i$ onto the labels. The coupling respects simultaneous moves and conserves additive energy throughout. As in the [energy-preserving model](energyblocks.md), companion moves on the detector commute with $F$ and fix $b$.

Read the first detector with a positive operator-valued measure. Its effects $M_i$ sum to identity, commute with $F$ and are permuted by the companion moves. They may have overlapping ranges. A separate reader starting independently with no energy coherence and using a conserving interaction and commuting final effects induces effects commuting with the detector energy. Indeed conjugating by the joint energy evolution and tracing out the invariant reader leaves them unchanged. We additionally require covariance of the effects. Conversely use the [commuting implementation](downstream.md#exact-discrimination) with a degenerate register. The square-root isometry there respects the simultaneous control and answer permutations. Complete it by swapping the input and image subspaces using a separate fixed blank line. The cost and multiplicity cap apply to the first detector and exclude this later reader.

Require correct probability at least $s>1/m$ for every unit input of each definite label. We permit data disturbance. The input states need not commute with the data energy. For duration $T$ and expected integrated squared speed $A$ we have
```math
 s\le\frac hm,\qquad
 TA\ge\theta^2,\qquad
 \theta=\arccos(1/\sqrt h)-\arccos\sqrt{ms/h}.
```
Both bounds are sharp for $h=8,15,50,57,64$. For each of those caps every success requirement in the given interval is feasible at this cost. For the other caps the proof excludes equality in the motion bound. We make no claim of sharpness for those caps.

## A bound allowing energy exchange

Write $E_e$ for the energy projections, $p_e=\|E_e b\|^2$ and $b_e=E_e b/\sqrt{p_e}$ on occupied energies. For each label $i$ the trace of $mM_i$ on energy $e$ equals the dimension of that energy space by transitivity and completeness. Its expectation on $b_e$ is one by the same argument. The trace of the compression to the orthogonal complement of $b_e$ in that block is at most $h-1$.

For an input $v=x\otimes b$ in label $i$, let $y$ be the joint endpoint. Split $y$ by detector energies with probabilities $q_e$. For each nonzero component normalize it to a unit vector. Write $t_e$ for the squared norm along the data space tensored with the line of $b_e$, and set $t_e=0$ at initially absent energies. The success in a normalized occupied block multiplied by $m$ is bounded by
```math
 f(t_e)=\left(\sqrt{t_e}+\sqrt{(h-1)(1-t_e)}\right)^2.
```
Apply the square root of the scaled effect to the two pieces, using the triangle inequality. On the second piece the squared operator norm is bounded by the trace of the positive compression, even after tensoring the operator with identity on the data. For every block the full trace also gives the bound $h$ on scaled success.

Define $g(t)=h$ for $t\le1/h$ and $g(t)=f(t)$ above that threshold. This concave nonincreasing function is strictly concave on the upper interval by the square-root cross term. The pieces meet with slope zero. Put $a=\sum_e q_e t_e$. Then
```math
 ms\le \sum_e q_e g(t_e)\le g(a)\le g(|\langle v,y\rangle|^2)
```
since $a$ is the squared projection norm along all blank lines, including the input. In particular $s\le h/m$. Solving on the decreasing interval gives $|\langle v,y\rangle|\le\cos\theta$. Real spherical distance and Cauchy–Schwarz give the motion bound for each input and hence on average.

The lower bound itself only used the readout and blank symmetries. The constructions below also satisfy the conservation law throughout.

At equality every unit input in each label attains the bound. Indeed the cost excess defines a positive semidefinite quadratic form on the label, and its average in a full-support state vanishes. Each path is a shortest constant-speed arc with $\langle v,y\rangle=\cos\theta$ real and positive.

## Checking the equality step

Let $z$ be the projection of the final vector onto the data space tensored with the span of all occupied blank lines. The output-mass average of $t$ is $\|z\|^2$. It is at least the squared real overlap with the initial unit vector $v$. Equality in the motion bound implies that the overlap is $\cos\theta>0$. The clipped function has strictly negative second derivative on $(1/h,1)$ and zero right derivative at $1/h$. Thus when $ms\lt h$ its tangent at $\cos^2\theta$ touches it only there. Every output block of positive mass has $t=\cos^2\theta$, and equality holds in the projection estimate. When $ms=h$ every such block has $t\le1/h$ while their average is at least $1/h$, giving the same conclusion.

Consequently $z=v\cos\theta$. No initially absent energy is populated since it would have $t=0$. Since $t$ is constant, the final weights equal the initial weights. In each occupied block write the normalized endpoint as $x\otimes b_e\cos\theta+w\sin\theta$, with $w$ a unit vector in the orthogonal part. Compress $mM_i$ to $b_e^\perp$. Equality requires its top eigenvalue to be $h-1$, exhausting its trace budget and making that compression rank one. Therefore $w=x'\otimes u$ for a unit eigenvector $u$. The cross term must attain its positive upper bound, so both $|\langle x,x'\rangle|=1$ and $|\langle b_e,mM_i u\rangle|=\sqrt{h-1}$. Choose the phase of $u$ to make the latter inner product positive. Then $x'=x$, and $mM_i$ on this block is the outer product of $b_e+\sqrt{h-1}\,u$ with itself. In particular this phase is fixed by the effect, independently of $x$.

## The available rules

For each occupied $e$ let $W_e$ have columns $w_{ie}/\sqrt m$, with $w_{ie}=b_e+\sqrt{h-1}\,u_{ie}$ from the equality case. Completeness gives $W_eW_e^*=I$. The projection $D_e=W_e^*W_e$ has rank $h$ and contains the normalized constant line, since $W_e^*b_e$ is its unit vector. The columns permute exactly under the controls by the fixed phase. By the [sector decomposition](energyblocks.md#arithmetic-directions-split-into-sectors) the invariant projection $D_e$ consists of the constant line plus a subset of the row, column and mixed sectors of ranks $7,7,49$. This proves the list of possible ranks above one.

Conversely choose any such projection at each occupied energy. Use its range as the energy space, its normalized constant as $b_e$, and $\sqrt m D_e|i\rangle$ as $w_{ie}$. The constant diagonal $h/m$ gives the required norms. Rotate each $b_e$ toward $u_{ie}$ through angle $\theta$ at constant speed controlled by label $i$. The coupling is covariant and conserves both energies separately. These choices give probability $s$ and cost $\theta^2$ for arbitrary prescribed positive blank masses summing to one.

Writing $J$ for the all-ones matrix, the unnormalized state after answer $j$ on input density matrix $Z$ is $\sum_e K_{je} Z K_{je}^*$ with
```math
 K_{je}=\sqrt{\frac{p_e}{m}}\sum_i
 \left(\cos\theta+\frac{m\sin\theta}{\sqrt{h-1}}
      (D_e-J/m)_{ji}\right)P_i .
```
This follows by taking the detector inner products in each energy block. The final reader acts on the detector alone. If every $D_e$ is the same the probabilities $p_e$ drop out after summation. For $h=64$ and perfect calibration the formula reduces to projection.

## Two paths distinguish the optimal rules

At $h=50$ only the mixed sector fits in addition to the constant. At maximum success the conditional amplitudes for the correct cell, a different cell sharing one coordinate and a cell sharing neither are respectively $50,-6,2$ divided by $\sqrt{64\cdot50}$. Thus $50^2+14\cdot6^2+49\cdot2^2=64\cdot50$. This detector achieves 78.125% success. A reader with no energy coherence applied to the already fixed orthogonal [49 and 15 encoding](downstream.md#exact-price-of-a-finite-reference) only achieves about 64.11%. Here we could redesign the encoding.

At $h=57$ use the constant and mixed sectors and add either the row or the column sector. Take one occupied energy and set $\tan\theta=\sqrt{56}/4$. For any answer $j$, the coefficient of $P_j$ is $15/\sqrt{288}$. Every other coefficient has magnitude $1/\sqrt{288}$. Its sign is negative precisely for another cell sharing the coordinate of the omitted sector. This follows by subtracting that sector's projection from the identity in $D_e$. Both designs give the same answer probabilities on every state, since the coefficient signs disappear in $K_{je}^*K_{je}$. They are optimal for $s=225/288=25/32$. Their costs agree with each other. The optimal cost at cap 50 for this same accuracy is different.

Choose two unit inputs in distinct cells sharing just the first coordinate. Prepare their equal positive superposition, read the first cell as the answer and retain only those trials. For both designs the probability of keeping a trial is $(15^2+1)/(2\cdot288)=113/288$, about 39.24%. The unnormalized off-diagonal entry is multiplied by $+5/96$ or $-5/96$. In the two-path basis the normalized states have amplitudes $(15,1)/\sqrt{226}$ or $(15,-1)/\sqrt{226}$. Recombining the paths and testing the initial superposition gives probabilities
```math
 \frac{(15+1)^2}{2\cdot226}=\frac{64}{113},\qquad
 \frac{(15-1)^2}{2\cdot226}=\frac{49}{113}.
```
If we discard the answer, the two channels still differ here. Summing over answers multiplies the coherence by the inner product of the two detector states. It is $\cos^2\theta+\sin^2\theta\,m(D_e-J/m)_{12}/(h-1)$, using indices 1 and 2 for the chosen cells. These give $2/9$ and $1/9$, respectively. With every trial included, the probabilities at the same exit at zero phase are $11/18$ and $5/9$. Both coherence factors are positive. The sign change occurs in the selected trials.

More generally, for a phase $\phi$ at recombination the exit probability is $(1+v\cos\phi)/2$. For the selected trials $v$ is $15/113$ or $-15/113$. For all trials use the corresponding positive coherence factor above. Choosing paths in the same column instead of the same row swaps the two designs' predictions. With neither coordinate shared both have the positive selected sign and the all-trial factor $2/9$.

## What if we also exchange the coordinates?

The independent label moves form $G^2$ with $G=\mathrm{PGL}_2(\mathbb F_7)$. Swapping the two addresses is an [additional symmetry of the record array](routing.md), outside this control group. Suppose the data also admit this swap and require a companion fixing the blank and preserving energy, with the same covariance conditions. Then each $D_e$ must take the row and column sectors together or omit both. The only ranks above one that can attain the motion bound are now 15, 50 and 64. Their constructions respect the swap because the chosen projections do. The rank-8 and rank-57 designs no longer attain the bound under the extra symmetry. In the surviving constructions the uniform blank in each energy block is invariant under the swap. The swap acts within each block and leaves its weight unchanged. This does not determine the new best cost at cap 57.

## What if we fix how the apparatus transforms?

**At equality, fixing the apparatus control action fixes the conditional state rule.** Here the label action, data labels, occupied energies, blank probabilities and accuracy are fixed too. The two examples at cap 57 use the same label moves but realize them differently on the detector. There are also two sector choices at cap eight.

To see the distinction, consider two saturating designs on the same apparatus and write $W,W'$ for their column matrices at one occupied energy. They both map the label permutations to the same detector transformations in the sense that $W\Pi_g=V_gW$ and $W'\Pi_g=V_gW'$. Therefore $L=W'^*W$ commutes with every $\Pi_g$. By the sector description it is a linear combination of pairwise orthogonal projections, hence normal. Since $WW^*=W'W'^*=I$ on this energy,
```math
 W^*W=L^*L=LL^*=W'^*W'.
```
Thus $D_e$ in the conditional formula is fixed at each energy. It is enough for the detector actions to be unitarily equivalent at each occupied energy, by making that identification first. This proves uniqueness of the instrument when the bound is attained. It gives no uniqueness for the unitary outside the prepared states.

In the example, act by a seven-cycle on the first coordinate alone. Its eight-point character is one, so its trace on the seven-dimensional constant complement is zero. The mixed sector also has trace zero. The sector on the other coordinate has trace seven. Including the constant line, the two 57-dimensional actions have traces **one and eight** on this same move. Thus the two detectors can be distinguished by their symmetry implementation even before an interference test.

The fixed-action proof works for any transitive label action whose commuting matrices form a commutative algebra. In particular it works for [independent or jointly controlled retained directions](jointticks.md#classifying-the-ticks), where the tensor products of the constant and constant-complement projections span that algebra. For these larger label sets use their actual count $m$ in the bounds and the corresponding sector ranks in the constructions.

The symmetry, probability rule, energy law and motion objective are inputs to this finite calculation. It predicts how to distinguish two stipulated quantum instruments. It does not establish that nature selects either detector or a spacetime metric.
