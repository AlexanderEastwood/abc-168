# All curvature values at a point, but a restriction across a region

**Question.** Can the same five joint levels escape the [old trace identity](../joint/README.md#4-a-field-configuration-the-detector-cannot-generate) without adding a gauge field by hand?

**Conditional answer.** Allow a positive Hermitian form to change how the five internal levels are compared, as well as allowing the two bands to move. Use the metric-compatible connection specified below. On a four-dimensional base, every curvature value for $`S(U(2)\times U(3))`$ is possible at a single point. This remains true on solutions of a particular wave equation for the detector. Yet the same model misses generic connection fields over a region, even locally. We prove this by counting independent derivatives. Neither statement requires interpreting any internal direction as a spacetime dimension.

In simple terms, a snapshot of the field passes a much stronger test than before. A detailed map of its changes can still reveal that it came from a constrained detector.

## 1. What we add

The [arithmetic construction](../joint/README.md) supplies a particular five-dimensional invariant sector once its detector is chosen. The branch group acts trivially there. Keep the original flat comparison $d$ as a reference, and add a positive Hermitian form $h$ with determinant one, together with an $h$-orthogonal splitting of ranks two and three. They may vary independently. A fixed reference comparison and a law relating it to $h$ are physical inputs.

Choose an adapted frame $`g\in SL(5,\mathbb C)`$ with

```math
h=(g^{-1})^\dagger g^{-1},\qquad
P=gP_0g^{-1},\qquad P_0=\mathrm{diag}(1,1,0,0,0).
```

Right multiplication by $`u\in L=S(U(2)\times U(3))`$ leaves these data unchanged. There are $48-12=36$ real setting variables. The individual state space still has dimension five. Use the metric-compatible connection

```math
\nabla=d+\tfrac12 h^{-1}dh .
```

This is the average of the reference flat connection and its metric adjoint. See [Bismut, Ma and Zhang, equations 5.1–5.3](https://www.imo.universite-paris-saclay.fr/~jean-michel.bismut/Bismut/2017.pdf#page=48). It is an explicit choice. The same metric also admits the flat connection obtained by declaring the columns of $h^{-1/2}$ parallel. That alternative restores the original trace restriction after projecting the flat connection.

In the adapted orthonormal frame the chosen connection is the anti-Hermitian part of $g^{-1}dg$. Write

```math
g^{-1}dg=A+H+iY ,
```

where $H$ is traceless Hermitian, $Y$ is Hermitian with only off-diagonal **blocks**, and $A$ is block diagonal anti-Hermitian with total trace zero. Repeatedly monitoring just the two bands projects the connection to $A$. Changing the adapted frame gives $`A\mapsto u^\dagger A u+u^\dagger du`$.

**Symmetry.** The original simultaneous branch rotations still act trivially in this sector. A constant $`k\in U(2)\times U(3)`$ acts by conjugation on $h,P$ and on the full comparison law. One can lift this as $`g\mapsto kgk^{-1}`$, including when $`\det k\ne1`$. The two other scalar factors of the original commutant are spectators. This is joint covariance of the family. A particular prepared setting can carry an orientation. The transport itself always has paired determinant one. The old constant-metric loops are included, so the full family still has exactly the earlier paired loop group.

**Information.** Metric compatibility gives $`U^\dagger h_{\rm end}U=h_{\rm start}`$ for parallel transport. Equivalently, in fixed laboratory coordinates one can implement the anti-Hermitian generator in the orthonormal frame, with no nonunitary filter on a state. The projected evolution preserves inner products within each band. Coherent measurement flags preserve joint information. Throwing away the flags can still destroy coherence between bands. For a quantum orientation, use the same joint shift and controlled rotations as in the [history experiment](../joint/interferometer.md). This does not evade its restriction on deterministic measurement of an unknown absolute scale.

## 2. The curvature calculation

Write $`\pi`$ for projection of a traceless matrix onto its block anti-Hermitian part. The Maurer–Cartan equation for $g^{-1}dg$ yields

```math
F_{\mu\nu}=\partial_\mu A_\nu-\partial_\nu A_\mu+[A_\mu,A_\nu]
=\pi\big([Y_\mu,Y_\nu]-[H_\mu,H_\nu]\big).
```

The mixed bracket of a Hermitian and an anti-Hermitian matrix is Hermitian. The bracket of a block diagonal and a block off-diagonal matrix is off-diagonal. These facts remove all cross terms after projection.

Here is a small example at $g=I$. Number the first two levels as coarse and the last three as fine. Put $`S_{ab}=E_{ab}+E_{ba}`$, $Y=0$ at that point and

```math
(H_1,H_2,H_3,H_4)=(E_{55}-E_{33},S_{34},S_{13},-S_{14}) .
```

Then $`F_2=0`$ and $`F_3=(E_{34}-E_{43})(dx^1\wedge dx^2+dx^3\wedge dx^4)`$ on the fine block. Its sum of trace squares is $-4$ times the coordinate volume form. These first derivatives are realized by $`g(x)=\exp(\sum x^\mu H_\mu)`$. The full unprojected comparison still has zero trace square by graded cyclicity. Projection discards off-diagonal contributions that were essential to that cancellation.

## 3. A surjectivity proof in four dimensions

At one point each of four directions admits 24 real entries of $`H_\mu`$ and 12 of $`Y_\mu`$. All are free, for example by exponentiating the four tangent matrices. The displayed bracket is a homogeneous quadratic map

```math
\mathcal B:\mathbb R^{144}\longrightarrow\mathbb R^{72}.
```

There are six spacetime index pairs and twelve independent real entries in each block curvature. Counting dimensions alone cannot establish surjectivity. Even maximal derivative rank at a general nonzero value would only give an open set near that value.

The [integer certificate](check_geometry.py) provides a **regular preimage of zero**. Its function `zero_jet()` gives four pairs $`(H_\mu,Y_\mu)`$ with Gaussian integer entries. The two projected commutators agree on all six pairs. The script forms every column of the derivative, checks each against a unit increment in the corresponding variable, and finds 72 independent columns by elimination modulo 101. A nonzero minor modulo 101 is a nonzero integer minor, proving real rank 72. All coordinates and the elimination are exact. See the [output](results.txt).

The submersion theorem now gives a ball around **zero** in the image. For any desired field value $f$, take $t>0$ small enough that $t^2 f$ is in that ball. Divide the resulting tangent matrices by $t$ to get $f$. This proves surjectivity for values at a point, with no bound imposed on the size of the derivatives.

## 4. Putting the geometry in motion

For a concrete dynamical test, take a prescribed Minkowski background of signature $(-+++)$. On the space of settings use the positive metric defined by $`\mathrm{tr}(H^2+Y^2)`$ on tangents. Both terms transform by conjugation under the frame changes, so this metric descends to the quotient. Use the two-derivative action

```math
S=-\tfrac12\int\mathrm{tr}(H_\mu H^\mu+Y_\mu Y^\mu)\,d^4x.
```

In local setting coordinates $q^a$ its equations are wave maps,

```math
\Box q^a+\Gamma^a_{bc}(q)\partial_\mu q^b\,\partial^\mu q^c=0.
```

They determine second time derivatives. On the initial surface, prescribe an analytic profile with arbitrary value and three first spatial derivatives at a point, and independently prescribe its first time derivative. Linear profiles in a local chart suffice near that point. The metric is analytic and the equations are solved for the second time derivatives, so the Cauchy–Kowalevski theorem gives a local analytic solution. Thus **every point value proved above is realized on a solution**. Continuity keeps a nonzero trace sum nonzero on some neighborhood. This argument does not prescribe its shape there.

The [first-derivative study](current.md) strengthens this result to arbitrary curvature and first covariant derivative data consistent with Bianchi at finitely many simultaneous points. It also tests the source-free equation directly.

The [non-Abelian wave](beam.md) solves both the setting and source-free gauge equations on a region. The [propagation obstruction](propagation.md) shows why other gauge fields cannot be obtained by a regular wave-map realization.

The spacetime metric is an input. Around a constant setting this action has 36 scalar perturbations with a positive kinetic form. There is no dynamical spacetime spin-two field in this linearization. The internal comparison and its curvature by themselves do not imply Einstein equations.

## 5. A restriction that survives over a region

There is an additional redundancy in the **output connection**, even though the chosen kinetic energy can distinguish the underlying settings. Put

```math
D=\mathrm{diag}(3,3,-2,-2,-2).
```

Replacing $g$ by $`g\exp(r(x)D)`$ leaves $A$ unchanged for every real function $r$. The diagonal blocks of the Maurer–Cartan form are unchanged except for the Hermitian term $`D\,dr`$. The off-diagonal blocks stay off-diagonal. Thus only **35** setting functions can affect the connection after removing this redundancy and the 12 frame directions.

For precision, fix a base point and left translate $g$ by a constant so that $g(0)=I$. This leaves $g^{-1}dg$ unchanged. Factor locally by the inverse function theorem,

```math
g=\exp(Z)\exp(rD)\,u,\qquad u\in L,
```

with $Z$ in any 35-dimensional complement of $`\mathbb R D`$ inside $`\ker\pi`$. All factors equal identity at zero in group coordinates. The connection becomes

```math
A=u^{-1}\pi(e^{-Z}d e^Z)u+u^{-1}du .
```

Since $`\pi(dZ)=0`$, the first projected expression starts with terms containing both $Z$ and $dZ$. At the origin derivatives of $A$ through order $k$ need derivatives of $Z$ only through order $k$, and of $u$ through order $k+1$. Values at the origin are fixed. With $`N_k=\binom{k+4}{4}`$ the number of Taylor coefficients of one scalar in four variables through order $k$, the source and target dimensions obey

```math
\dim(\text{source})\le35(N_k-1)+12(N_{k+1}-1),\qquad
\dim(\text{target})=48N_k .
```

At $k=47$ these numbers are **11,995,153** and **11,995,200**. A smooth finite-dimensional map from the smaller space has measure-zero image by Sard's theorem. Every target array is realized by some polynomial connection. All local frame changes have already been allowed through $u$. Consequently generic local connection fields are impossible even before the detector equations of motion are imposed. Order 47 is a sufficient counting bound. The first actual obstruction might occur much earlier.

**A lower order test for the chosen wave dynamics.** Its equations determine all derivatives with at least two time indices from the initial field and velocity. The 36 setting functions now supply at most $`36[\binom{k+3}{3}+\binom{k+2}{3}-1]`$ coefficients through order $k$, after fixing the base value by the global left action. The same 12 frame functions through order $k+1$ remain available. The projected connection is horizontal to first order in the setting coordinates at the origin, as above. At order **five** the total is at most 5,748, against 6,048 arbitrary connection coefficients. This comparison is to unrestricted connections. Yang–Mills solutions obey their own differential equations, so this count alone cannot decide whether all of those solutions can be represented.

There is a small improvement. In the coordinates $(Z,r)$ the wave map for $Z$ has diagonal principal part. Derivatives of $r$ on its right side have order at most one. Thus the order-$`k`$ derivatives of $Z$ only need derivatives of $r$ through order $k-1$, and the connection has no direct $r$ dependence. Discarding the highest initial spatial and velocity coefficients of $r$ removes $`\binom{k+2}{2}+\binom{k+1}{2}`$ variables. At order five the bound tightens to **5,712 versus 6,048**.

At leading order, 35 visible setting functions face $`4\times 12-12=36`$ connection functions after allowing for frame changes. The [relative phase test](local.md) shows what happens if the transport law really uses the 36th variable.

The [universal connection problem](https://msp.org/pjm/1982/98-1/pjm-v98-n1-p15-s.pdf) has a long history. The calculation here tests a particular noncompact frame space, positive metric rule and simultaneous pair of bands. It gives neither a priority claim nor a general impossibility result for other comparison laws.

Run **python3 geometry/check_geometry.py** from the repository root.
