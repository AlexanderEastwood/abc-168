# Every anisotropic principal axis reaches rank 26 at the third derivative

[Exact check](axial.py) · [Results](axial_results.txt)

Use the 36-column [linearized system](ranks-review.md) with positive diagonal background and real wave vector along one of its principal axes. After cyclic relabelling write the normalized electric entries as $(a,b,1/(ab))$ and the wave vector as $(0,0,x)$ with $x\ne0$. If $a=b$, the [symmetry-axis calculation](principal.md) treats this case. Suppose now $a\ne b$. This includes a wave perpendicular to the symmetry axis when two entries coincide.

## Three complementary minors

Stack the 14 canonical rows followed by the groups of six reality rows from derivative zero through three. Use the Taylor coefficients of [the rank code](ranks.py). Scaling derivative rows by nonzero factorials makes no difference to rank. With zero-based inclusive ranges, take columns $0$ through $11$, then $13,14,17$, then $18$ through $28$. Take rows $0$ through $21$, then $23,j,27,33$ in that order. Write

```math
 U=a^2b,\qquad V=ab^2,\qquad R=UV,\qquad S=U+V,\qquad z=x^2.
```

All three determinants have a common factor

```math
 P=\frac{131072 x^{10}(a-b)^2}{3a^{14}b^{11}}
 \left((R-1)^2z+4(U-1)^2(V-1)^2\right).
```

It is strictly positive. A vanishing bracket would require $R=1$ and one of $U,V$ equal to one, forcing both to equal one and $a=b$. Direct determinants in the script give the following quotients.

```math
 \begin{aligned}
 j=25&\quad D=z+4+4S-12R,\\
 j=31&\quad 2abE,\qquad E=-R-9S+3z+19,\\
 j=37&\quad -F/(6ab),\\
 F&=-100R^2+328RS+20(S^2-2R)-97Rz-152R-33Sz-216S+z^2+z-12.
 \end{aligned}
```

If the first two vanish, then $E-3D=7(5R-3S+1)=0$. Thus $S=(5R+1)/3$ and $z=16(R-1)/3$, so $R>1$. Substituting $D=0$ gives $F=-56(2R-S)(10R+3S-1)$. With this value of $S$ we get $F=-280R(R-1)\ne0$. Thus at least one determinant is nonzero everywhere in the stated domain. The [gauge transport bound](transport.md) caps the rank at 26 at all orders.

## Why the third derivative is needed

Let $M_2$ include the rows through derivative two. Let $G$ be the ten gauge columns. Stack the 18-dimensional identity on top of $T$, where $T$ acts on each three-by-three perturbation by conjugation with $\operatorname{diag}(1,-1,1)$. Retain only columns $0,1,3,4,8,9,10,12,13,17$ to obtain $Y$. These columns correspond to perturbations respecting a transverse reflection between the sectors and having no entries mixing the wave axis and transverse plane.

Direct multiplication shows $M_2G=0$. The only potentially nonzero rows of $M_2Y$ are $2,3,6,9,10,13,15,21,27$. Rows $9,10,13$ repeat $2,3,6$ up to signs, so the rank is at most six. Yet the joined matrix $[Y\ G]$ has a 17-row minor equal to $x^2$. Its image therefore contains at least $17-6=11$ independent vectors in the kernel of $M_2$. This proves rank at most 25 through derivative two. Together with the symmetry-axis result the rank first reaches 26 at derivative three on every anisotropic principal axis. The argument concerns the specified linearized equations only.
