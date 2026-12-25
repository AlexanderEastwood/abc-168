# Why the isotropic rank stays 22 at every order

[Symbolic calculation](isotropy.py) · [Recorded output](isotropy_results.txt) · [Conventions](ranks-review.md)

**Conditional statement.** For the linearized, fixed-multiplier equations used here, the cumulative constraint rank at a positive isotropic event is 22 from the first derivative onward, for every real nonzero spatial wave vector. The argument uses propagation of a row space. Agreement of the first four derivatives alone would be insufficient.

## Normalize the evolution

Use the isotropic background $X=xI$, $E=x^2I$ with $x>0$. Then $B=-x^2 I$, $x'=x^4$, where the prime is the canonical time derivative, and $s=\log x$ gives $\partial_t=x^3\partial_s$. By simultaneous proper rotations of the spatial and internal axes take $k=(0,0,k_3)$ and let $z=k_3/x$. Thus $\partial_s z=-z$. Normalize the perturbations by $\delta X=xU$, $\delta E=x^2V$.

Write $J$ for the derivative of the cofactor map at the identity, and $L(z)=-[(0,0,z)]_\times\otimes I_3-J$. The cross-product matrix acts on the spatial rows. In the first sector, linearizing the Hamiltonian equations in the stated variables gives

```math
 \partial_s\binom{U}{V}
 =W_+(z)\binom{U}{V},
 \qquad W_+(z)=
 \begin{pmatrix}
 -I_9 & J\\
 J+L(z)J L(z) & -2I_9
 \end{pmatrix}.
```

In fact the unnormalized first equation has right side $x^4JV$. In the second, the cofactor derivatives at $\operatorname{cof} B$ and $B$ are $x^4J$ and $-x^2J$, and the curl and cofactor combination is $xL(z)$. This yields the bottom row after differentiating $x^2 V$. The other sector uses $-z$. Let $W=\operatorname{diag}(W_+(z),W_+(-z))$.

## Propagate the constraints

In these normalized variables divide out the nonzero powers of $x$ in the rows. They are $x^3$ for Gauss, $x^4$ for the vector and metric reality conditions, and $x^6$ for the Hamiltonian. The 14 canonical rows $C(z)$ and six metric reality rows $R(z)$ then equal those from the unit background at wave number $z$. For any row matrix $A$ define

```math
 \mathcal D A=A W-z\partial_z A,\qquad
 B_*=\begin{pmatrix}C\\R\\\mathcal D R\end{pmatrix}.
```

Multiplication by nonzero weight factors and replacing $t$ with $s$ leave cumulative derivative ranks unchanged by triangular row operations. For instance the first derivative of the unnormalized reality condition has rows $x^7(\mathcal D R+4R)$. The script compares that row and the second derivative to the original Taylor calculation at $x=1$.

Exact elimination over $\mathbb Q(z)$ gives

```math
 \operatorname{rank}B_*=\operatorname{rank}
 \begin{pmatrix}B_*\\\mathcal D B_*\end{pmatrix}=22.
```

All larger minors are polynomial identities. A 22-row minor of $B_*$ is $-8192z^6$, so those ranks persist for every $z\ne0$. Solving for the coefficients on those same 22 independent rows expresses $\mathcal D B_*=A(z)B_*$ with coefficients smooth away from zero. Along any normalized perturbation $w$, the residual $B_*w$ therefore satisfies a homogeneous first-order system. A zero residual stays zero, including all subsequent time derivatives of the reality condition.

This proves closure in the stated system only. It does not identify a nonlinear constraint manifold or determine how many of the surviving linearized variations integrate to actual solutions.
