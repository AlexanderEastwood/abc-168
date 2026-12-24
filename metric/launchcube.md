# Can all the laboratories launch at one speed?

**Yes.** Instead of [five laboratories at two speeds](fiveclock.md), six suffice with one common speed on either of the two [ABC direction sets](spinrays.md), the signed cube at three and the icosahedron at five. Five cannot suffice on either set at one speed. At five, five successive B moves give a complete scan from every starting label.

A launch asks for the [local split-trip test](routeclock.md) at one velocity from the same event. We are designing a list of initial data, without assuming that a single laboratory can try several histories at once. These are not six individual measurements of a qubit. The speed is positive and subluminal. The list is complete when the tests force

```math
 w\wedge u\wedge Tu=0
```

for **all** velocities $u$, with arbitrary unknown $w$ and Lorentz-self-adjoint $T$ as in [the pointwise criterion](fiveclock.md). All conclusions about a metric retain the physical assumptions there.

## 1. The exact cube criterion

In the signed encoding at three, take velocities $(t,x,y,z)$ with $`x,y,z=\pm1`$, $`t>\sqrt3`$. Call $xyz$ the sign. A set of cube vertices is complete **if and only if it contains at least three distinct vertices of each sign**.

**Necessity.** If two vertices of the same sign are missing, permute axes and change signs to put the missing pair at $(1,1,1)$ and $(1,-1,-1)$ spatially. Use

```math
 w=(0,0,1,1),\qquad n=(-t,1,0,0),\qquad
 Tu=w\,g(n,u)+n\,g(w,u).
```

When $y=-z$ the second term is zero. In the remaining tested cases $x=-1$ and $y=z$, so $u=-n+yw$. All tests therefore pass. But $T$ has rank two, whereas $`cI+d\,w\otimes g(w,\cdot)`$ has rank at most one or at least three. This rules out any five vertices by counting the missing signs.

**Sufficiency.** It suffices to retain exactly three of each sign. The two missing vertices have opposite signs and are adjacent or antipodal. Use coordinates $v=(a,x,y,z)$ representing the physical vector $(ta,x,y,z)$. Let $Q(v)$ be the covector taking $v'$ to the oriented volume of $w,v,Tv,v'$ in these coordinates. It is homogeneous quadratic. It satisfies

```math
 Q(v)v=0,\qquad
 \left(-t^{-2}\partial_a^2+\partial_x^2+\partial_y^2+\partial_z^2\right)Q=0.
```

The second identity holds because contracting the two variable slots inserts a symmetric matrix $Tg^{-1}$ into the alternating volume.

At $a=1$ on the cube, the sum of each quadratic monomial against $xyz$ vanishes. So if only the two missing values can be nonzero, they must be equal. Up to coordinate symmetry the missing pair is either $`(1,1,\pm1)`$ or $`\pm(1,1,1)`$. Write

```math
 Q(v)=r L(v)+D_1(x^2-a^2)+D_2(y^2-a^2)+D_3(z^2-a^2),
```

where $L=(a+x)(a+y)$ in the adjacent case and $L=a^2+xy+xz+yz$ in the antipodal case. Each $L$ is four at the two missing points and zero elsewhere on the cube. Here $`r,D_i`$ are constant covectors. The formula follows by subtracting the matching multiple of $L$. The seven remaining functions $1,x,y,z,xy,xz,yz$ on the cube are independent.

Compare coefficients in the cubic $Q(v)v=0$. In the adjacent case they give

```math
 r=(-p-q,p,q,0),\quad D_1=(-p,0,-p,0),\quad
 D_2=(-q,-q,0,0),\quad D_3=0.
```

The time component of the second identity gives $p+q=0$, after which its spatial components give $p=q=0$. In the antipodal case $r=(0,p,q,s)$ with $p+q+s=0$. Then $`D_i`$ is zero in the time slot and slot $i$, and equals $`-r_i`$ in the other two spatial slots. The spatial part of the second identity gives $2(p,q,s)=0$. Thus all coefficients vanish. This proves the criterion.

## 2. Which ABC commands work?

Use the [slope and sign assignment](fiveclock.md#5-a-four-move-realization) from the root pair $(1,3)$ and include the initial launch.

| Word | Purpose | Outcome |
|---|---|---|
| AABC | Two speeds | Five suffice with the second speed changed |
| AABAA | One speed | Three antipodal pairs |
| AABCC | One speed | Six vertices with an adjacent pair omitted |
| ABABABA | One speed, unknown initial signed direction | Complete from all eight starts |

The first three words have minimum length for their stated speeds because a request adds at most one launch. The last is shortest for a fixed schedule that must work from every initial signed direction at one speed. The [finite check](check_launchcube.py) enumerates all shorter words. The sign reversal of an entire trajectory does not affect completeness. Adaptation or a reset would be a different experiment.


## 3. At five a single repeated instruction works

Here use the twelve icosahedral directions from [the one-prime calculation](spinrays.md#five). These are labels of known preparations. An isolated unknown qubit cannot implement the improper B update.

**Why five fail.** For each of the $`\binom{12}{5}=792`$ choices, either four velocities are linearly dependent or the [pentad](fiveclock.md#2-the-exact-criterion) vanishes. The verification uses unit spatial vectors $`n_i`$ and velocities $`(t,n_i)`$ for $t>1$. Test four-row independence by the ordinary Gram determinant at $t=1$, since scaling the time column by a nonzero number cannot change independence. For the 240 survivors, evaluate the Lorentz pentad at six distinct values of $t^2$. This suffices identically by degree at most five. All dot products belong to $`\mathbb Q(\sqrt5)`$, and changing the Gram choice conjugates this field.

**Why six suffice.** Any three antipodal pairs whose three unit axes span space and are pairwise nonorthogonal work. To see this, write

```math
 w=(\beta,z),\qquad
 T=\begin{pmatrix}a&-v^{\mathsf T}\\v&M\end{pmatrix},
 \qquad M=M^{\mathsf T}.
```

Take the odd part of the wedge test under $`n\mapsto -n`$. It is linear in $n$, so it holds in every direction. Separating the spatial part and the part with a time index gives

```math
 z\wedge n\wedge v=0,\qquad
 z\wedge(aI-M)n+\beta n\wedge v=0.
```

If $z=0$ and $`\beta\ne0`$, then $v=0$ and the even tests say that all three axes are eigenvectors of $M$. Pairwise nonorthogonality forces the same eigenvalue. If $`z\ne0`$, the odd tests first give $`v=\gamma z`$, then by symmetry $`M=(a-\beta\gamma)I+dzz^{\mathsf T}`$. The remaining tests reduce to

```math
 (\gamma+\beta d)(z\cdot n)n\wedge z=0 .
```

Some tested axis has nonzero dot product with $z$ by spanning. If that axis is parallel to $z$, either other axis works by nonorthogonality and independence. Thus $`\gamma=-\beta d`$, giving exactly the full condition. The case $w=0$ is automatic.

The three icosahedral axes always satisfy these hypotheses. Their off-diagonal dot products are $`\pm1/\sqrt5`$ and the three-vector Gram determinant is $`2/5\pm2/(5\sqrt5)>0`$. On primitive pairs modulo five the matrix B satisfies $B^3=2I$ modulo five. It has no invariant line since its characteristic discriminant is $8$, a nonsquare modulo five. Thus the first three positions have distinct axes and the next three give their negatives. The word **BBBBB** works from every label.

## 4. The memory for deciding whether to start

Use the [linked controls](raymemory.md) on slots starting at the root. Each control updates its specified set of slots by A, B or C. Let $r$ count the distinct nonempty sets of controls affecting a slot, called types. Active slots are those affected by at least one control. After any request sequence the controller must answer one question. Does at least one active slot now support the complete one-speed **AABAA** scan, starting from its current signed direction at three?

The exact answer requires $4^r$ deterministic states or the same quantum memory dimension, with no external history. Indeed from slopes $0,1$ this scan succeeds and from $`2,\infty`$ it fails, independent of the sign. This gives the upper bound by keeping the four-valued slopes. For reachability and distinguishability use the [localization proof](raymemory.md#2-reachability-with-linked-controls). Each type separately admits the determinant-one permutations of the four slopes, transitive on ordered distinct pairs. For the latter, scale representatives of two different lines to make a determinant-one basis. Thus all tuples occur. For any two tuples differing at some type, send the two different slopes there to $0,2$ respectively. Set every other slope of the second tuple to $2$. This common future separates the two tuples. A quantum memory must therefore have mutually orthogonal supports by the [one-bit argument](raymemory.md#3-why-one-output-bit-needs-all-those-states).

With one shared control on any positive number of slots the dimension is four. With $n$ independent controls on $n$ slots it is $4^n$. If three stations must hold this exact controller label, the [ATG cost](raymemory.md#5-what-arithmetic-tensor-geometry-charges) at perimeter $P$ is

```math
 \frac P2\log_2(4^r)=Pr.
```

If instead we ask whether **ABABABA** will work at three, the answer for any active slot is always yes. This decision requires no stored state beyond a singleton. Neither price covers operating a launcher, tracking the full signed direction or supplying probes. These are different tasks, and neither forces 168 states.

Run [the checks](check_launchcube.py) for the [results](launchcube_results.txt).
