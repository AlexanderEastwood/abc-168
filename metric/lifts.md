# Can the full record and spinor system carry the proposed routes?

**On a fourteen-slot device, two summaries of twelve bits each allow different routes.** Both summaries admit every permutation of four addresses. Once an update must preserve the full record and spinor action, one summary still allows a four-cycle. The other can reach only three addresses from a single starting point. [Jump to the example](#fourteen-slots-where-the-difference-survives-lifting).

**A six-address route and a four-address route both shrink to two when we insist on lifting them to the controlled system.** The [same nineteen physical slots](jointticks.md#what-if-the-stations-must-use-available-controls) still admit two cheapest choices. In one choice three addresses must stay put. In the other five must stay put.

[Exact checks](check_lifts.py) · [Results](lifts_results.txt) · [Joint controls](overlap.md) · [Summary permutations](jointticks.md)

[Independent enumeration](check_liftcounts.py) · [Outputs](liftcounts_results.txt). One check enumerates code permutations using the dual supports. The other extends candidate linear maps one basis vector at a time, checking all sums in their span.

**How small can the device be?** Fourteen slots are [minimal with global control](minimal.md). The [same threshold holds without it](unrestricted.md). For this device the [approximate test](robust.md) gives a positive error bound for moving the exceptional address, even if each individual request can be matched to a different word.

## What a lift must preserve

Use the root rotations of [the Hopf construction](densehopf.md) and the explicit minimum-summary construction in [the sign proof](overlap.md#1-the-full-multiplication-defect-and-an-upper-bound). Combine each 168-record basis space with its four-component spinor. Each selected incidence type contributes its direction at one designated physical slot and its prescribed sign there. Write $R$ for this exact unitary representation of the request group $\Lambda$ on the tensor product of all slots. For each summary label $q$ the sector $V_q$ is the span of the corresponding record tuples tensored with all spinors.

A unitary $U_*$ lifts a summary permutation $F$ if

* $U_* V_q=V_{Fq}$ for every $q$,
* conjugation by $U_*$ maps the **actual** group $R(\Lambda)$ onto itself, allowing an overall scalar per group element.

More precisely, write $[U]$ for the image in the projective unitary group, which identifies operators differing only by an overall phase. The condition is equality
```math
 [U_*]\,[R(\Lambda)]\,[U_*]^{-1}=[R(\Lambda)] .
```
It applies to each fixed choice of designated slots, including its sector decomposition. Ancillary systems, approximate actions and exchanges between two different summary maps are outside this claim.

Taking the topological closure first would change the question. We allow entangling unitaries and reassignment of controls by words, with no assumed physical implementation. The upper bound also holds if conjugation must be exact without phases. For routes we require the same three-station tensor test as [before](jointticks.md).

Let $I$ be the set of active types, $n_t$ their multiplicities, $J$ the selected types. Inactive slots can be left alone. Use the **whole** binary incidence code
```math
 \mathcal C_I=\{(a^{\mathsf T}v_t)_{t\in I}:a\in\mathbb F_2^m\}.
```

**Route theorem.** The possible permutations of the $J$ addresses are precisely
```math
 \boxed{\{\pi|_J:\pi\in\operatorname{Aut}(\mathcal C_I),\quad
        \pi J=J,\quad n_{\pi t}=n_t\text{ for every }t\in I\}.}
```
Each is achievable by a permutation of whole slots, with exact conjugation and no local relabeling. The formula concerns the address part of any lift. We do not classify all local relabelings or unitaries inside a sector.

## 1. Every listed route works

Use the three involutions $S,D,AD$. The [presentation](densehopf.md#1-an-exact-presentation-in-the-triangle-convention) gives $(AD)^2=1$, and $(AD)D=A$. For each of these three letters, applying it on the support of *any* codeword belongs to $\Lambda$. Indeed multiplying the corresponding control requests adds their supports modulo two. These operations generate $\Lambda$, so any code permutation normalizes the group on types.

When multiplicities match, permute the whole physical slots accordingly, sending designated slots to designated slots. This transports the record permutations, tensor spin operators and product of correction signs exactly. In particular the slot permutation intertwines the actual group and acts as the requested address permutation on the labels. It commutes with all simultaneous station maps, preserving the array.

## 2. Faithfulness before taking the closure

The root assignment $\rho:\Gamma\to SO(5)$ is faithful. Here is a direct check. In the reduced word move $D$ to the right and alternate nonzero powers of $A$ with $S$, possibly with endpoint copies of $S$. For $r\ne0$ reduce $17^{|r|}\rho(A)^r$ modulo 17, with denominators prime to 17. Only the block on coordinates 3 and 4 survives. It is $M_{\pm}^{|r|}$ with the sign of $r$, where
```math
 M_{\pm}=\begin{pmatrix}15&\mp 8\\ \pm 8&15\end{pmatrix},
 \qquad M_{\pm}^2=30M_{\pm}\pmod {17}.
```
Thus its entry on coordinate 3 is nonzero. Between two such blocks $\rho(S)$ fixes 3 and takes 4 out of the plane. The product after clearing all the powers of 17 therefore still has a nonzero entry on 3. Endpoint permutations and $\rho(D)$ do not change nonvanishing. The identity scaled by the same positive power of 17 vanishes modulo 17. If there are no powers of $A$, the four possibilities $1,S,D,SD$ have distinct matrices.

Each slot's five Clifford matrices transform by its own $\rho(g_t)$ under conjugation by $R(g)$. Record signs act only on the record part. Hence $R$ is faithful even projectively. Every lift induces an automorphism of $\Lambda$.

## 3. Recovering the type coordinates

Two nontrivial normal subgroups of $\Gamma$ cannot commute. Indeed take a nonidentity projective map in the first and let $P$ be its set of one or two fixed lines over $\mathbb C$. Conjugate first if necessary to make all points finite, using an opposite shear whose pole avoids $P$. Every element of the other subgroup preserves $P+2j$ for every integer $j$, by normality and commutation. It must fix infinity by taking $j$ to infinity. An affine map preserving all these sets fixes their infinitely many arithmetic means, hence is identity.

Projection onto each active type is onto $\Gamma$. Write $N_t$ for its kernel and $L_t$ for all group elements supported on that type alone. Here $L_t$ denotes the full subgroup supported on $t$. It can be larger than the derived subgroup used to prove localization. The [localization argument](overlap.md#2-independent-localized-operations-in-the-infinite-group) gives a nontrivial $L_t$, containing the localized $m$-th derived subgroup. Indeed all derived subgroups are nontrivial by the preceding noncommutation fact. The $N_t$ are precisely the maximal normal subgroups with nontrivial centralizer. Each centralizes $L_t$. Conversely a normal subgroup with nontrivial centralizer projects trivially wherever its centralizer projects nontrivially, by the preceding fact applied to their normal projections. The $N_t$ are pairwise incomparable by localization. Thus any automorphism permutes the $N_t$, and also the $L_t=\bigcap_{u\ne t}N_u$.

For any subset $B\subseteq I$, project the group to those types and take its image in the product of their abelianizations. The order is
```math
 2^{3\operatorname{rank}_{\mathbb F_2}(v_t:t\in B)} .
```
Indeed $\Gamma$ abelianizes to three independent binary letters, and each letter supplies the projected incidence code. This order is preserved since the automorphism induces isomorphisms on the individual quotients $\Lambda/N_t$. Thus the type permutation preserves all binary column ranks. In particular it preserves minimal dependent subsets. Each gives a binary relation with every coefficient one on its support, and these relations span the entire relation space by successively subtracting minimal dependencies. The incidence code is its orthogonal complement. Thus the permutation preserves $\mathcal C_I$.

On the summary $L_t$ acts nontrivially at address $t$ alone if $t\in J$, and acts trivially otherwise, by the same localization calculation modulo seven. Sector conjugation therefore preserves $J$ and forces the corresponding address permutation. Here the [summary theorem](jointticks.md) applies because the induced $F$ normalizes the summary control image.

## 4. Reading multiplicity from the unitary group

Fix $t$. For $g\in L_t$ take the power $p=2(168!)$. The signed record operation becomes identity, since each underlying record permutation has order dividing $168!$ and its remaining signs square to one. Up to scalar, $R(g)^p$ acts by the same four-dimensional spin operator on each of the $n_t$ slots of this type and trivially elsewhere. The smallest possible nonzero eigenvalue multiplicity of such powers, divided by the full Hilbert dimension, is
```math
 4^{-n_t}.
```
This is a lower bound by tensoring with the untouched factors. To attain it, the localized rotations are dense in $SO(5)$. The [root image is dense](densehopf.md#2-a-rational-assignment-with-dense-image), and density passes to every derived subgroup because every coordinate-plane rotation is a commutator of its half-angle rotation and a sign flip reversing that plane and one further axis. Plane rotations generate $SO(5)$.

Approximate $\rho(A)$ by localized rotations. The spin operator implementing a rotation depends continuously on it up to phase. Indeed compactness gives limit points, and two implementers of the same Clifford action differ by a scalar by [the spinor calculation](spinlift.md#1-the-sign-in-a-reversible-comparison). For the root angles $\alpha,\beta$, the spin lift has eigenvalues $\exp(i(\pm\alpha\pm\beta)/2)$ with independent signs, by the two commuting Pauli factors. In the $n_t$-fold tensor of its $p$-th power, the all-plus product occurs just once by [multiplicative independence](densehopf.md#2-a-rational-assignment-with-dense-image) of $e^{i\alpha},e^{i\beta}$. A simple eigenvalue stays simple nearby. This proves attainability.

Conjugation preserves multiplicities, also after taking powers and ignoring overall phase. Since it transports each $L_t$ onto $L_{\pi t}$, it preserves $n_t$. This completes necessity.

## 5. Nineteen slots

Use the [nineteen-slot device](jointticks.md#what-if-the-stations-must-use-available-controls) and order the addresses as there. The binary code on **all fifteen types** has dimension six. Its 512 dual supports include the empty support. The [enumeration](check_lifts.py) groups addresses by the multiset of incident dual support sizes and tests every remaining permutation on the whole code.

| First four retained types | Summary routes | Lifted routes | Lifted orbit sizes | Longest cycle before and after |
|---|---:|---:|---|---|
| 4, 124, 134, 234 | 48 | 4 | 2, 2, 2, 2, 1, 1, 1 | 6 to 2 |
| 14, 24, 34, 1234 | 32 | 4 | 2, 2, 2, 1, 1, 1, 1, 1 | 4 to 2 |

Both lifted groups are generated by restricting the following two permutations of **type names**. Each parenthesis swaps two types.
```math
 (124\;134)(14\;1234)(45\;2345),\qquad
 (4\;234)(124\;134)(46\;2346).
```
They commute, and each squares to identity. The two selections still differ as actions on addresses. The gap in longest route disappears. This example depends on the chosen spin rotations and exact controls, with no dynamical rule selected by the shared tensor cost.

## Seven addresses on separate devices and one shared device

For each [separate seven-slot device](jointticks.md#equal-cost-and-overlap-counts-different-routes), every type is selected and occurs once. The route theorem therefore keeps all 12 permutations on the left and all 72 on the right. The longest cycles still have lengths three and six.

For the [single fifteen-slot device](jointticks.md#one-fixed-device-with-two-inequivalent-minima), both selections instead have **the same twelve lifted permutations** in the displayed order. Write $e_i$ for a control basis vector. Let $W$ be the even-parity plane in the first three coordinates. The two halves of the cube are
```math
 E=e_4+W,\qquad O=e_4+e_1+W.
```
The remaining three columns are $e_5,e_4+e_5,e_1$. A code permutation is exactly an invertible linear map of the column span permuting the columns. Indeed the kernel of the column map is the dual code, so preserving it makes the induced linear bijection well defined.

Multiplicity forces $O$ to stay invariant. For the right selection the omitted set $E$ is also invariant. Of the three common columns only $e_1$ lies in the span of $E$ and $O$. It is fixed. The other two may exchange, so their sum $e_4$ is fixed as well. Thus $e_4+e_1$ is fixed, leaving at most six permutations of the other three points of $O$ and two of the common pair. The left selection already has at most twelve routes by the summary calculation.

All twelve occur simultaneously. Act by an arbitrary invertible linear map on $W$, fix $e_1,e_4$ and send $e_5$ to either $e_5$ or $e_5+e_4$. These linear maps preserve both selections and all multiplicities. In either address order they give independent permutations of addresses 2, 3, 4 and 5, 6. Addresses 1 and 7 are fixed. The longest cycle has length three in both.

## Fourteen slots where the difference survives lifting

The two summary calculations can agree on the entire address group and still conceal different full routes. Use four controls and the following eight types.

| Selection | Types in order | Physical multiplicities | Summary address group | Lifted address group |
|---|---|---|---|---|
| Even | 4, 124, 134, 234 | 1, 1, 1, 1 | $S_4$ | $S_4$ |
| Odd | 14, 24, 34, 1234 | 2, 2, 2, 4 | $S_4$ | $S_3$ |

Here even and odd refer to the sum of the first three control bits. Control 4 touches all fourteen slots. Both choices use 12 bits and have ATG cost 18 at unit distances. Their common incidence code up to address labeling consists of all even-weight words of length four. The first can route a difference around all four addresses. The second must leave one fixed and can cycle the other three.

Indeed each type has indicator $(x,1)$ for a binary triple $x$. The outer products yield exactly the [seven independent functions on the cube](jointticks.md#one-fixed-device-with-two-inequivalent-minima) of degree at most two. Their only column relation involves every type. Since the odd physical multiplicities pick the even half, the only feasible selections are that half and its complement. On each affine plane of four points, the restricted code consists of affine functions. Their eight truth tables have even weight, so the code is invariant under every permutation.

For the full action the unique fourfold type $1234$ must stay fixed by the multiplicity test. Translate the origin to this marked point. The original odd plane becomes a two-dimensional vector space $W$ and the original even plane is the coset $a+W$. For every invertible linear $L$ on $W$ and every $b\in W$, the binary linear map
```math
 w+sa\longmapsto Lw+s(a+b),\qquad w\in W,\quad s\in\mathbb F_2
```
preserves the complete affine-function code, the selections and the multiplicities. On the odd plane it realizes all six permutations of the three unmarked points. On the even plane it realizes all $6\cdot4=24$ permutations of four points. The lift theorem gives all these routes as exact slot permutations and excludes any additional address permutation, even for a unitary mixing the slots. Thus equal memory, equal station tensors and equal summary control groups need not give the same routing options on the full system.

The spin rotations, sector-preservation requirement and reversible group action are explicit assumptions. Routing here describes how a difference moves among addresses. This example supplies no metric on those addresses, time scale, energy law or gravitational field equation.
