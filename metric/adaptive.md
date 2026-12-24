# Four readings if the fourth direction can depend on the first three

There is a distinction between fixing every direction in advance and choosing one direction after three readings. Under the same assumptions on $E,F,K$ and convergence as in the [six-observer experiment](observers.md), **four sequential scalar readings suffice and are necessary for exact orientation recovery**. The fourth direction can be chosen from a finite precomputed list. The construction tolerates small measurement errors with a linear error bound uniform in the scaling parameters. All directions can lie in any prescribed open cone of future timelike vectors.

This is a mathematical adaptive measurement at one event. It can be interpreted as querying a stored local tensor. It does not allow sending messages between spacelike points, or physically changing an observer's velocity in response to data collected at that same event. Physically predeploying every possible fourth observer could cost more than the six fixed observers.

A [sequential version](parity.md) moves the samples apart in time and allows a processing delay before the last turn.

## 1. Choose three directions

Write $`a_i=Ev_i,b_i=Fv_i`$. Choose three timelike directions in the cone such that

* Both triples are linearly independent.
* No corresponding pair of lines has the same acute or right angle in the two triples.
* For each $i$, the angle between line $i$ and the plane through the other two differs between the triples.

These conditions are generic. Equality of angles is a polynomial equation after squaring normalized dot products and clearing denominators, with cross products as normals for the plane tests. Neither determinant vanishes identically by surjectivity. For a given angle test, vary $`v_i`$ along $`\ker E`$. This fixes $`a_i`$ and replaces $`b_i`$ by $`b_i+t k`$ where $`k\ne0`$ spans $`F(\ker E)`$. The other $b$ vectors may be chosen so the direction being tested against, either $`b_j`$ or $`b_j\times b_l`$, is not orthogonal to $k$. Choose $`b_i`$ independent of $k$. The squared normalized dot product then varies with $t$, since the squared numerator vanishes at one real point and is nonzero elsewhere. This argument takes place in the dense open set where the indicated independence and dot product conditions hold. Thus the polynomials are nonzero and finitely many can be avoided in any open cone.

Denote the first three limiting outputs by
```math
P(C)=(a_i^\top Cb_i)_{i=1}^3 .
```

Its derivative has rank at least two everywhere on $O(3)$. Under infinitesimal left rotations the derivative rows are $`Cb_i\times a_i`$. If all three are nonzero but parallel, their common direction is perpendicular to three independent $`a_i`$. Two zero rows would require a matching angle between a pair of lines. If only row $i$ is zero and the other two are parallel, $C$ maps the line of $`b_i`$ to that of $`a_i`$ and the plane of the remaining $b$ vectors onto the corresponding plane for $a$. That contradicts the third choice condition. Hence each derivative kernel has dimension at most one.

## 2. Each limiting fiber has at most sixteen points

For a fixed output triple and either determinant write $`C=\pm R(q)`$ for a unit real quaternion $`q=(q_0,w)`$ with

```math
R(q)=(q_0^2-w^\top w)I+2ww^\top+2q_0[w]_\times .
```

This is conjugation on imaginary quaternions. The polar form $`q=\cos(\theta/2)+n\sin(\theta/2)`$ gives rotation by $`\theta`$ about $n$, so every rotation occurs and each has exactly two lifts. The kernel of this action consists of the two real units.

Add the equation $`q^\top q=1`$. The four equations have homogeneous quadratic parts $`q^\top q`$ and $`\pm a_i^\top R(q)b_i`$. Impose one additional generic condition on our three directions. In each degree $d=2,3,4,5$, multiply those leading quadratics by every monomial of degree $d-2$. Require the resulting coefficient ranks to be at least $4,16,34,56$ respectively.

To see that these tests are generic, it suffices to produce a triple anywhere, even outside the timelike cone, since the minors are polynomials. In the three-plane $W$ of the [fixed construction](observers.md#2-six-timelike-directions) use a singular vector basis for the invertible map $`H^\top`$ from $`a_i`$ to $`b_i`$. Take preimages under $`E|_W`$. Up to lengths the two resulting triples are orthonormal bases. Signs can be absorbed so both bases are oriented. In quaternion coordinates, left and right rotations amount to an invertible linear change of $q$. Thus these quadratics are equivalent to the norm and the three diagonal entries of $R(q)$. They span the four squares of the coordinates. The monomials left outside their multiples are exactly the square-free ones. This gives the claimed ranks. Nonzero minors for these tests and the earlier angle conditions can all hold simultaneously in any open cone.

For any answers, the degree-five condition reduces every degree-five monomial on the solution set to lower degrees, by replacing a leading quadratic by its prescribed constant. Multiplication and iteration reduce every higher degree as well. In degrees zero through four at most $1+4+6+4+1=16$ independent functions remain. At any finite set of distinct points polynomials interpolate arbitrary values, by using a linear functional separating the points and ordinary one-variable interpolation. Thus there are at most sixteen real quaternions per parity. Antipodal unit quaternions give the same rotation, so at most sixteen orthogonal matrices remain across both signs.

## 3. One further direction, chosen stably

For each $y$ in the compact image of $P$, the fiber $P^{-1}(y)$ is finite. Choose a fourth timelike direction $v$ in the prescribed cone such that $`L_v`$ separates every pair in the fiber and is nonzero on each nonzero derivative kernel line of $P$ at its points. There are only finitely many quadratic equations to avoid. Each is nontrivial because all readings together separate every pair and detect every nonzero tangent. Indeed the common kernel generator $K$ has unequal nonzero singular values, whereas nonzero tangent matrices have two equal nonzero singular values.

For this choice there is an open ball about $y$ and a constant $c>0$ such that

```math
\|(P,L_v)(C)-(P,L_v)(D)\|\ge c\|C-D\|_F
```

whenever both first-three outputs lie in the ball. Otherwise take shrinking balls and pairs with ratios tending to zero. By compactness a subsequence tends to a pair in the fiber. Distinct limits contradict separation. A common limit gives a unit tangent from a subsequence of normalized chords, killed by all four derivatives, also impossible. This bound persists for sufficiently small $C^1$ perturbations of the readings on that fixed set by the uniform arc-to-chord estimate on each component and the positive distance between components.

Cover the limiting first-three image by finitely many such balls of original radii $`r_j`$ whose concentric balls of radius $`r_j/3`$ still cover the image. Take $`\delta<\min_j r_j/3`$. For sufficiently small scaling parameters and noise, the measured first-three vector is within $`\delta`$ of the limiting value for every configuration consistent with the measurements. Choose any index where the measured triple is within $`2r_j/3`$ of the center. One exists by the shrunken cover. Every consistent configuration then has its limiting triple in the original safe ball. Use that index's fourth direction. The lower chord estimate, with a uniform positive constant over this finite list, bounds orientation error by a fixed multiple of the measurement tolerance for the calibrated finite model. If only limiting equations are used, add the model approximation error to the tolerance.

An optional constructive menu bound is $7(120+16)+1=953$ directions. Choose that many timelike vectors so every eight corresponding linear functionals are independent in the eight-dimensional span. These are finitely many nonzero determinant tests, since the timelike cone spans the full measurement family by polynomial continuation. Any pair or tangent forbids at most seven menu directions. There are at most $`\binom{16}{2}=120`$ pairs and sixteen lines per fiber. This bound is deliberately loose.

## 4. Three sequential scalar readings cannot suffice

On one connected component of $O(3)$, a compact smooth three-manifold without boundary, choose a nonempty regular level of the first scalar reading if it is nonconstant, and keep a connected component. The scalar regular-value argument below gives such a level inside the interval of attained values. If the reading is constant keep the whole manifold. With the first answer now fixed, repeat for the second reading on that component. The remaining candidate set contains a connected compact boundaryless manifold of positive dimension. No continuous real-valued third reading can be injective there, since such a manifold contains a circle. This reasoning allows arbitrary choices of later directions as functions of the previous answers, provided each scalar reading for fixed choices is smooth. For finite models it uses smooth dependence on orientations from smooth data with sufficiently many spare derivatives in the hyperbolic estimates.

For completeness, the necessary case of Sard's theorem follows by induction on the dimension $n$. At critical points where some derivative of order two through $n$ is the first nonzero derivative of positive order, a derivative one order lower vanishes with nonzero gradient. Its zero set locally gives a smooth hypersurface containing the corresponding stratum. The restriction of the original function there is still critical at the stratum, so induction and countably many patches give a null set of values. On the remaining critical points all derivatives of orders one through $n$ vanish. Cover a compact coordinate box by $O(h^{-n})$ cubes of side $h$. Each cube meeting these points has image of length $O(h^{n+1})$ by Taylor's formula with bounded derivatives on a slightly larger box. The total tends to zero. This last argument also gives the base case $n=1$. A nonconstant function on a connected manifold takes an interval of values, so some attained value is regular.

## 5. An explicit menu for the rational six-observer example

For the same $E,F$ use future timelike vectors $v(t)=(1,t,t^2,t^4)$ with $`0\lt t<1/2`$. As before, normalizing to unit Lorentz length only rescales each reading. Use $(1,0,0,0),(3,1,0,1),(4,0,1,-1)$ for the first three queries before normalization.

For the fourth reading take a menu of the $953$ parameters $i/2000$ for $`1\le i\le953`$. Here is a certificate that every eight corresponding linear forms are independent. A quadratic form in $v$ restricted to this curve has possible exponents $0,1,2,3,4,5,6,8$. There are exactly two independent quadratics vanishing on the entire curve,

```math
v^0v^2-(v^1)^2,\qquad v^0v^3-(v^2)^2 .
```

They evaluate independently at the two kernel vectors $(1,-h/a,0,0)$ and $(1,0,-j/b,0)$. Every measured quadratic $`(Ev)^\top C(Fv)`$ vanishes on these two vectors, so its restriction is identically zero only when the quadratic itself vanishes. A nonzero polynomial with these exponents cannot have eight distinct positive roots. It would have degree eight and their sum would vanish by the absent degree-seven coefficient. Therefore eight different menu parameters give the same common kernel as the full rank-eight experiment. The [companion script](check_observers.py) checks these algebraic conditions and all first-three tests with rational arithmetic. The proof of stability uses compactness and does not give a practical error threshold for this large menu.
