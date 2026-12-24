# A smooth field rotating one internal plane

A [generic analytic lifting test](local.md) fails whenever the curvature at the base point points in just one Lie algebra direction. That is a limit of the test. In an important special case there is a direct construction which works even through field zeros.

**Claim.** With the original varying inner product, a moving split and no added phase, every smooth connection of the form $J a$ on a four-dimensional patch can be reproduced locally for the particular generator $J$ below. Here $a$ is any smooth real one-form and $J$ rotates a real two-plane inside the fine triplet. The same construction works with the roles of coarse and fine exchanged. It requires freely chosen settings, with no wave equation imposed.

The generator has eigenvalues $+i,-i,0$ on the triplet and vanishes on the doublet. Thus a transported state in either charged eigenline acquires the phase of a one-component Abelian gauge potential with opposite unit charges. This observation concerns transport alone. It neither fixes the physical electromagnetic generator nor implies Maxwell's equations or electromagnetic forces on matter.

## Explicit frames

Use three active slots, one coarse and two fine. Fix the remaining coarse and fine spectators. Write

```math
J_{\rm pair}=\begin{pmatrix}0&1\\-1&0\end{pmatrix}
```

on the active fine pair and extend by zero. In a coordinate box write $`a=d\psi+A\,dx+B\,dz+y\,dt`$ by integrating the component of $a$ along the fourth coordinate to obtain $`\psi`$. The labels $x,z,t$ here are just three of the four coordinates. No time direction or spacetime metric is needed.

In the three active slots use a real adapted frame of determinant one. Let

```math
u=\binom{x}{z},\qquad
S=\begin{pmatrix}e^t& e^t y\\0&e^{-t}\end{pmatrix},
\qquad
v=2(SS^T)^{-1}\binom{-B}{A}.
```

Form the product

```math
g=\begin{pmatrix}1&0\\u&I_2\end{pmatrix}
\begin{pmatrix}1&v^T\\0&I_2\end{pmatrix}
\begin{pmatrix}1&0\\0&S\end{pmatrix}.
```

It defines $h=(g^{-1})^Tg^{-1}$ and the splitting by its columns, exactly as in the [five-state model](README.md). Direct multiplication gives the bottom two-by-two block of $g^{-1}dg$ as

```math
S^{-1}du\,v^T S+S^{-1}dS .
```

The first term has skew coefficient along $`J_{\rm pair}`$ equal to $`\tfrac12\det[du,SS^Tv]=A\,dx+B\,dz`$. The second has upper-right entry $`dy+2y\,dt`$ and zero lower-left entry. The remaining visible blocks have no skew contribution since they contain only one active real slot or fixed spectators. The projected connection is therefore

```math
J(A\,dx+B\,dz+y\,dt+dy/2).
```

Right multiplication by the paired frame rotation $`\exp[J(\psi-y/2)]`$ adds exactly the missing exact differential. The result is $J a$. The rotation is just a frame choice. In particular the original measured transport already gives the required loop phases.

## What this resolves

This formula recovers the old excluded example by taking $a=x^1 dx^2+x^3 dx^4$ and diagonalizing $J$. It also works for smooth $a$ where the rank of $da$ varies and where $da=0$. No constant-rank assumption, division by the curvature or analyticity is involved. The selected two-plane can be co-rotated with the settings. This construction does not treat every possible fixed generator or every non-Abelian field.

Run **python3 geometry/check_plane.py**. The [exact checks](plane_results.txt) multiply and differentiate the three frame factors at 324 rational test inputs, including independent variations of the auxiliary shear. The proof above is an identity for all inputs.
