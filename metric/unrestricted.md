# Fourteen slots remain necessary without global control

The [fourteen-slot lower bound](minimal.md) for separating lifted address actions holds even with no global control. The sharper assertion that every tie has full symmetric action on four letters does require global control. Retain all the other hypotheses of the [minimality argument](minimal.md), including the exact lift theorem and comparison of two canonical minimum selections on one device. We compare permutation actions up to arbitrary address relabeling.

## Relations on at most thirteen distinct nonzero columns

For each nonzero outer-product relation of weight $w$, self-orthogonality of its row space of dimension $d$ still gives $d\le w/2$ and now $w\le2^d-1$. These inequalities exclude weights one through five. A six-point relation would have rank three and use all the nonzero points of its span except one point $p$. Pick a linear functional nonzero at $p$. It is one at four points in the span, so it is one at exactly three of the six chosen points. This contradicts even weight for every word in the row space. Hence $w\ge7$. At seven we obtain a punctured three-dimensional linear space, meaning all its nonzero points. At eight, $d=4$ and the row space is self-dual. As every row has even weight, the all-ones word belongs to that row space. Thus the relation support is an affine cube disjoint from zero. Weight nine is impossible. Indeed $d=4$ would be necessary, and all fifteen nonzero points of a four-space sum to zero under the outer-product test by counting ones and pairs in a basis. Their complement after deleting nine points would be a forbidden relation of weight six.

Four independent relations are impossible, since the fifteen nonzero combinations have total weight at least $105$ whereas thirteen coordinates occurring at most eight times contribute at most $104$.

With one relation, a tie forces weight eight as before. Its affine cube lies in the linear span of dimension four as the set of all points with a particular linear coordinate one. The only possible extra point either lies outside that span or is a vector in the direction space of the cube. A cube translation swapping the two halves fixes all direction vectors in its linear extension. Extend by fixing any extra point outside the span as well. The two restricted actions are conjugate by that translation, just as in the global case.

As in the global case, whenever there are no nonempty relations there is a unique selection. The possible extra point above is fixed by the code group because the unique nonzero relation is invariant.

## Two independent relations

The three nonzero weights sum to twice the union size, hence at most 26. If the sum is 26, all multiplicities are one and toggling a largest support is optimal. A tie for largest would require weights $(8,9,9)$ or $(6,10,10)$ or smaller minimum weight. Both are impossible. If the sum is at most 24 the only possible weight triples before checking intersections are
```math
 (7,7,8),\qquad (7,7,10),\qquad (8,8,8).
```
Two punctured three-spaces cannot meet in two points, so $(7,7,10)$ is impossible.

For $(7,7,8)$ the punctured spaces meet in the three nonzero points of a two-space $W$. Denote these by $C$. The spaces are $C\cup A$ and $C\cup B$ with $A,B$ distinct four-point cosets of $W$. The third support is $A\cup B$. The union uses eleven types. Toggling a support of weight $w$ reduces $|P|$ by $w-2j$ where $j$ counts even-multiplicity points on that support. At most two points have even multiplicity. A tie must be between the two seven-point supports by parity, and both gains are positive. The numbers of even-multiplicity points in $A$ and $B$ must be equal and nonzero, as otherwise the eight-point gain is larger. Thus there is one double point in each and no extra point. A linear transformation fixing $W$ and exchanging the two doubled points exchanges the two cosets, since they are independent modulo $W$. It preserves multiplicities and conjugates the two actions.

## Three independent relations

Seven nonzero combinations have total weight at most $52$. If all combinations have even weight they contribute at least 56. Otherwise exactly four are odd and three even. Every odd combination must have size seven and every nonzero even one size eight, since $4\cdot7+3\cdot8=52$. All thirteen points are present and have multiplicity one. The three even relations give precisely the three minimum selections. Their union has twelve points.

## The common case of three even supports of size eight

This applies to the remaining $(8,8,8)$ case and to the preceding three-dimensional relation space. Two cubes meet in an affine plane of direction $W$. Their union consists of three distinct four-point cosets of $W$ in the original linear space, with the three supports comprising pairs of cosets. Their labels $a,b,c$ modulo $W$ are nonzero because none contains zero. At most one point is doubled or extra. With one double there is a unique optimum as in the global case. Otherwise the minima select one coset and any extra point. The extra point is fixed by every code permutation because it is the only point outside the union of the eight-point relations.

Choose a splitting into $W$ and a complement carrying the coset labels. If the extra point belongs to $W$ or is absent, every label permutation extends fixing $W$, since three distinct nonzero labels are either independent or have sum zero. If an extra point lies outside the full linear span of the union, extend by fixing it. These transformations conjugate the three actions.

The remaining possibility is an extra point in the span, with nonzero label distinct from $a,b,c$. The labels must then be independent. Choose representatives for them so that the extra point has $W$ component zero, which is possible by adjusting the splitting on one contributing basis label. For any chosen label $y_0$ among the three and any desired translation $u\in W$, choose a linear map $B$ from the label span to $W$ with $B y_0=u$ and $B$ zero on the extra point's label. These two labels are linearly independent. Hence $(w,y)\mapsto(Lw+By,y)$ with $L$ invertible induces the full affine group on each chosen plane while fixing the extra point. All three lifted actions are the full symmetric group on four points with one fixed point.

Thus the unrestricted version also gives the same lifted actions up to relabeling below fourteen slots. The comparison concerns the exact physical realization of the controls. If one requires the simultaneous station maps themselves to be available requests, the fourteen-slot witness still qualifies because it has a global control.

## Why the common action can now be smaller

Take the eleven types of the $(7,7,8)$ case and double exactly one point in each of $A$ and $B$. Each minimum now retains a doubled point from one coset and the three singleton points of the other. Multiplicity distinguishes the doubled point so it stays fixed. Every permutation of the other three occurs by fixing the two doubled points and acting on $W$ by an arbitrary invertible linear map. Thus the common action is $S_3$ with one fixed address. The [finite checks](check_unrestricted.py) give concrete examples using nonzero binary columns in integer notation, with [results](unrestricted_results.txt).
