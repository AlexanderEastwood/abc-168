# The last beam needs nine options even with the whole sky available

Take the [feedback experiment](skyfeedback.md) with its first nine intensity readings on one meridian. The controller then chooses **one** last direction from a fixed menu. Allow the menu entries to lie anywhere on the sky.

**The smallest menu has nine entries.** Thus the actuator still needs four bits for a fixed-length instruction when it has no other information. The [second-meridian construction](skymenu.md) already attains the minimum. The result here rules out *all* eight-entry menus, including those with projected positions inside the convex hull of the others.

More generally, for complex polynomials of degree at most $`m\ge4`$, take $2m+1$ distinct real positions first. The exact minimum size of the final menu is $2m+1$. This is an ideal noiseless statement about a particular two-stage rule. The first measurements can determine the choice of the last beam. Even with randomized choices **within a fixed menu**, a smaller menu has worst-case success probability at most $3/4$. We impose no bound on computation. The lower bound uses a small exhaustive proof over sign tables in [section 3](#3-the-eight-point-lemma). No priority claim is intended.

## 1. Turn a menu into a planar geometry problem

Use stereographic coordinates with the first meridian on the real line. For a complex polynomial $p(z)$ of degree at most $m$ we seek its coefficients up to a common complex phase. In finite coordinates the normalization of an intensity by $`(1+|z|^2)^m`$ is known and has no effect on equality. Two monic polynomials obtained from each other by conjugating any subset of their roots have the same real-line intensities and the same intensity at infinity in homogeneous coordinates.

Choose a list of $m$ upper-half-plane roots. Each choice of conjugating some of them defines a candidate. These candidates give a **single first-stage transcript**. It suffices to ensure that for every menu position some two different candidates have equal intensity there. The colliding pair can depend on which position is chosen. Because the first transcript is common, the controller cannot always succeed. Distinct monic candidates are inequivalent up to phase.

Real menu positions and infinity supply no new information. Reflect lower-half-plane positions into the upper half-plane. A collision at a reflected position yields a collision at the original position by conjugating both candidates' coefficients. Remove duplicates. To rule out menus of size at most $2m$, we may add arbitrary distinct upper-half-plane points until there are $2m$.

For a sample $z=x+iy$ and a root $r=u+iv$, with $y,v>0$, use the coordinates
```math
 Z=(x,|z|^2),\qquad R=(u,|r|^2),\qquad q_r=(1,-2u,|r|^2)/v .
```
Both planar points belong to the open convex region $`\mathcal H=\{(X,Y):Y>X^2\}`$. For triples $q=(A,B,C)$ put
```math
 U_Z(q)=A Y+B X+C,\qquad
 [q,q']=\tfrac12(AC'+CA')-BB'/4 .
```
The root triples form exactly the sheet $[q,q]=1$, $A>0$. Indeed $u=-B/(2A)$, $v=1/A$, and $R=(-B/(2A),C/A)$. We call the menu point covered if it admits a collision. The following suffice.

* When $`U_Z(q_r)=U_Z(q_s)`$ for distinct chosen roots $r,s$, the two factors $`(z-r)(z-\bar s)`$ and $`(z-\bar r)(z-s)`$ have equal moduli. This follows from $`|z-r|^2=v(U_Z(q_r)-2y)`$ and $`|z-\bar r|^2=v(U_Z(q_r)+2y)`$. Use identical remaining factors. This also works when some other factor vanishes.
* A menu position that itself occurs as a chosen root is covered. Keep this root unchanged and flip another one. Both polynomials vanish there.

For a line $`U_Z(D)=0`$ through a point of $`\mathcal H`$, the triple $D=(d,e,f)$ has
```math
 [D,D]=-(dx+e/2)^2-d^2y^2<0 .
```
Use the reflection
```math
 q'=q+\lambda D,\qquad
 \lambda=\frac{2[q,D]}{-[D,D]}=\frac{A\,U_R(D)}{-[D,D]} .
```
It preserves norm and the positive sheet. For the latter, on the line $`U_Z(q')=U_Z(q)`$, and $`A U_Z(q)=(Ax+B/2)^2+A^2 y^2+1`$ on either unit sheet. The reflected root differs from the first exactly when $R$ is off the line. Thus one reflection starting off the line covers every menu position on it.

## 2. Collinear cases and reduction to eight points

If four projected points are collinear, cover them by one line and pair the remaining points on $m-2$ more lines. If there are two disjoint collinear triples, use their two lines and pair the remaining points on $m-3$ lines. In either case choose a starting root off all lines and reflect it in each. At most $m$ roots suffice.

If a collinear triple remains and neither case applies, the other $2m-3$ points are off its line and have no collinear triple. Put the starting root at one of those other positions. Use the triple line and the lines of $m-2$ pairs of the rest. None contains the starting point. We obtain coverage including the starting position by the second rule of section 1.

Now suppose no three are collinear. We will cover any eight positions using four roots whose projections are not all collinear. For each remaining pair, some selected root is off its line. Add the reflection of that root to cover the pair, or use an existing root if the reflection already occurs. This takes at most $4+(m-4)=m$ roots. In any construction with fewer roots one can pad the candidates by identical extra factors.

## 3. The eight-point lemma

Take any eight planar points with no three collinear. We can choose three disjoint pairs whose lines $`L_1,L_2,L_3`$ have these properties.

1. Each two lines intersect in the open segment of at least one of the two defining pairs.
2. The three lines are not concurrent.
3. Of the three lines, at least one separates the two spare points and at least one does not.

**Finite proof.** We explain the full reduction to signs and give [executable enumeration](check_freemenu.py). Pick a vertex of the convex hull, label it zero and put it at the origin by translation. Choose oriented orthogonal axes so that the seven remaining points $`(x_i,y_i)`$ have $`x_i>0`$. Sort them by increasing $`t_i=y_i/x_i`$. All ordered triples $(0,i,j)$ with $`i\lt j`$ have positive orientation. For $`1\le i\lt j\lt k\le7`$ the remaining signs equal the orientations of the points
```math
 (t_i,1/x_i),\quad(t_j,1/x_j),\quad(t_k,1/x_k).
```
Indeed divide the rows $`(x_i,y_i,1)`$ of the determinant by positive $`x_i`$.

On every increasing quadruple the four triple signs listed lexicographically change at most once. Fit one cubic polynomial $a t^3+b t^2+c t+d$ to the four transformed points. Each triple determinant divided by its positive Vandermonde factor is $`a(t_i+t_j+t_k)+b`$. The sums are increasing in the specified order. This gives the sign restriction directly. For terminology see [Bergold, Felsner and Scheucher on rank-three signotopes](https://drops.dagstuhl.de/storage/00lipics/lipics-vol258-socg2023/LIPIcs.SoCG.2023.17/LIPIcs.SoCG.2023.17.pdf#page=2).

The checker assigns both signs to the 35 triples of the seven indices, in lexicographic order. On assigning the last triple in any quadruple, discard the branch only if the four signs change more than once. Exactly **24,698** tables survive. We need only that every real configuration gives a retained table.

For each table, signs of arbitrary ordered triples follow by permutation parity. The search uses only these tests.

* Two disjoint pairs pass test 1 when either directed line gives opposite signs on the endpoints of the other pair.
* Fix two disjoint pairs passing this test. Among the six possible third pairs, retain those passing test 1 against both fixed pairs and test 3 on the remaining two points. Test 3 means the three products of endpoint signs are not all equal.
* Seek two retained third pairs sharing exactly one endpoint. Then at most one of their lines can contain the intersection of the fixed lines. Otherwise that shared endpoint is the intersection, impossible since it is off both fixed lines. This certifies property 2 without any numerical test for concurrency.

The search tries every choice of the two fixed pairs until it finds such a witness. Every table has one. This proves the lemma by exhaustion. The rotations and changes of coordinates here justify the sign enumeration only. Use the actual projected positions for the construction below.

## 4. Choose the four roots

Apply the lemma to eight positions in $`\mathcal H`$. The three pairwise intersections $`V_i=L_j\cap L_k`$ for $`\{i,j,k\}=\{1,2,3\}`$ all lie in $`\mathcal H`$ by property 1 and convexity. By property 2 they are the vertices of a nondegenerate triangle. Orient the three line triples $`D_i`$ so that $`U_{V_i}(D_i)>0`$.

Take a starting root at a point $R$ inside this triangle, with barycentric coordinates $`b_i>0`$ summing to one. The three reflections give
```math
 q_i=q+\lambda_i D_i,\qquad
 \lambda_i=A\,b_i\,\frac{U_{V_i}(D_i)}{-[D_i,D_i]} .
```
Thus **any prescribed positive ratios of the three $`\lambda_i`$** are attainable by scaling the barycentric coordinates. The common factor $A$ need not be specified.

At each spare point $Z$ at least two of the three nonzero line evaluations have the same sign. Choose a same-sign pair of indices $i,j$ for each spare, making the two pairs different. This is always possible. If each had just one available pair and the choices were identical, the sign triples at the two spares would agree up to overall negation. That would violate property 3.

For each chosen pair set
```math
 \frac{\lambda_i}{\lambda_j}=\frac{U_Z(D_j)}{U_Z(D_i)} .
```
These are two compatible positive ratios since the two different pairs form a tree on three indices. Choose $R$ accordingly. Now $`U_Z(q_i)=U_Z(q_j)`$ at each spare. The original six points were covered by reflections of the starting root. The four roots are distinct because all increments are nonzero along distinct line triples.

Finally the projections of the four roots cannot lie on one line. If they did, a nonzero linear functional on triples would vanish on all four root triples and hence on the three $`D_i`$. Those triples are linearly independent since their evaluations on the three vertices form an invertible diagonal matrix. This finishes the lower bound for every $`m\ge4`$.

## 5. Matching upper bound

Choose $2m+1$ algebraically independent positive slopes over the rationals on the rotated meridian $`\zeta t`$ with $`\zeta=(5+12i)/13`$. This rotation has infinite order, since it is not one of the four roots of unity in $`\mathbb Q(i)`$. The [two-meridian argument](skyfeedback.md#two-lines-of-sight) gives a nonzero real polynomial of intensity differences for every two inequivalent candidates on the same first-stage transcript. After removing a common scale its coefficients belong to the field generated by the real and imaginary parts of at most $m$ roots. Indeed every candidate is obtained by splitting the same conjugate pairs. This field has transcendence degree at most $2m$. There are finitely many candidates, with at most $2^m$ choices of conjugations, so the controller can compare all predictions. Every slope that fails to separate some pair is algebraic over it. Hence at least one of the chosen slopes separates every pair. The zero input is determined by the first measurements alone.

## 6. Randomization and initial observations

The lower bound holds even if the controller has already seen the **whole** first meridian. Every candidate in the construction agrees at all of those positions. In particular it also covers arbitrary adaptive measurements confined to that meridian before the last query.

The $m$ upper roots can always be chosen distinct. In section 2 omit repeated lines and skip adding a reflection when its root already occurs. Pad with distinct new roots if necessary. Section 4 already gives distinct roots. The $2^m$ candidates are therefore pairwise inequivalent. Put the uniform distribution on them.

At every menu position covered by equality of two root evaluations, the two opposite choices of which one of these roots to conjugate give a collision for **every** choice of the other $m-2$ factors. These are $2^{m-2}$ disjoint pairs. At a menu position equal to a chosen root, all $2^{m-1}$ candidates keeping that root vanish, again giving at least as many disjoint pairs. Folding or repeating positions preserves the bounds. Positions on the initial meridian or at infinity give identical data for all candidates.

For a fixed random seed, the controller sees the same first transcript and chooses the same last direction for all candidates. It must give an incorrect answer for at least one member of each colliding pair, so its mean success probability is at most $3/4$. Averaging over input-independent randomness proves that some single input has success probability at most $3/4$. No sharpness claim for randomized success is needed.

In degree four this obstruction also applies to the **entire short area histories** in the [one-sided vacuum examples](nullsky.md#two-consequences-for-actual-optical-paths). In that family each such history is a function of the launch intensity alone. There are only finitely many candidate fields, so one may take the minimum of their positive observation radii. This is a local statement on a common short interval for each given menu. It does not identify the detector with a particular physical apparatus.

Run **python3 -I -B metric/check_freemenu.py** for the [exhaustive proof and exact rational examples](check_freemenu.py) and [results](freemenu_results.txt). The finite proof covers all no-three-collinear configurations through the sign reduction. The rational examples separately illustrate how to obtain the reflection increments.
