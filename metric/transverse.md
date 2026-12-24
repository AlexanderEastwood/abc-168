# An obstruction even with nonorthogonal transverse shifts

Can a solution evade [the curvature criterion](criterion.md) by varying the radius along a setting coordinate? There is a substantial restriction on a geometry with three translational symmetries. Assume $Q=dx^2+dy^2$, scalar strain and the same positive couplings as before. Let all coefficients depend only on $x$, allowing $dy$ to mix with both other orbit coordinates. The orbits of constant $x$ are Lorentzian. Choose the outward proper distance $s$ and remove the radial shifts by translating the orbit coordinates along each normal. The $y$ translation is constant because $g^{-1}(dx,dy)=0$. Thus
```math
g=ds^2+G(s)_{ij}dt^i dt^j,\qquad
p=e^{2A},\quad x'=e^{-A},\quad
w^\top G^{-1}w=1/p,\qquad w=dy .
```
Here $G$ is any Lorentzian three-by-three matrix, $w$ is written as a column of components and primes mean $s$ derivatives. We prove **no solution exists in this class**, for any fixed $`\Lambda`$.

Put $`C=\sigma+\gamma/p`$, $`c=\gamma/(\sigma p+\gamma)`$, $`V=\log\sqrt{|\det G|}`$, $L=G^{-1}G'/2$, $`H=\mathrm{tr}L`$, $X=A'$. The $x$ flux equation fixes $e^V$ proportional to $`\sqrt p/C`$. Hence $H=bX$, $b=1+2c$. Define $`\lambda=\Lambda-\kappa\gamma/(2p^2)`$, $`m=\kappa C/p`$, $`P=pG^{-1}ww^\top`$. Directly from the radial Christoffel symbols $`\Gamma^s_{ij}=-(GL)_{ij}`$ and $`\Gamma^i_{sj}=L^i_j`$ the orbit and normal equations are
```math
L'=-HL-\lambda I-mP,\qquad -H'-\mathrm{tr}(L^2)=\lambda+m .
```
In particular $`H'=-H^2-3\lambda-m`$, and the second elementary coefficient of $L$ is $`e_2=-\lambda`$.

Suppose $p$ varies. On a monotone interval the trace equation integrates from
```math
\frac{d}{dp}\left(\frac{p^3 H^2}{(\sigma p+\gamma)^2}\right)=
-\frac{(3\Lambda p^2+\kappa\sigma p-\kappa\gamma/2)(\sigma p+3\gamma)}{(\sigma p+\gamma)^3}.
```
The primitive is rational plus $`-(\kappa/\sigma)\log(\sigma p+\gamma)`$. Therefore $X$ obeys no nonzero polynomial relation with rational coefficients in $p$. For example, analytic continuation around the pole gives infinitely many values for $X^2$ at a generic base point, whereas a nonzero polynomial gives only finitely many.

But the orbit dynamics force just such a relation. Write $`t_j=\mathrm{tr}(P L^j)`$, $`t_0=1`$. The inverse-metric constraint gives $`t_1=X`$ and $P'=2XP-2LP$. Thus
```math
2t_{j+1}=(2X-jH)t_j-j(\lambda+m)t_{j-1}-t_j',\qquad j=1,2.
```
Cayley–Hamilton gives $`e_3=\det L=t_3-Ht_2+e_2X`$. Differentiating the determinant by its adjugate yields
```math
e_3'+3H e_3+\lambda e_2+m(t_2-HX+e_2)=0 .
```
This is polynomial in $X$ with rational coefficients in $p$. Indeed $`X'=-(3\lambda+m)/b+dX^2`$, $d=-b-(D b)/b$ where $`D=2p\partial_p=-2c(1-c)\partial_c`$. The leading coefficients in $`t_2`$ and $`e_3`$ are $T=(2-b-d)/2$ and $E=(1-2b-d)T-DT/2$. The coefficient of $X^4$ in the determinant equation is
```math
D E+3(d+b)E=
\frac{8c(c-1)(2c^4+8c^3-18c^2+19c-2)}{(2c+1)^3},
```
which is not identically zero since $c$ varies. This is the contradiction.

For constant $p$, $X=H=0$ and $`3\lambda+m=0`$. The recurrence gives $`t_2=-(\lambda+m)/2=\lambda`$, $`t_3=e_3=0`$. Thus the determinant equation reduces to $`-\lambda^2=0`$, impossible for $m>0$. The argument needs no diagonalization or causal assumption on the eigenvectors of $L$.

Run `python3 -I -B metric/check_transverse.py` for [algebra checks](check_transverse.py) and [results](transverse_results.txt). A [global argument](fibers.md) treats two independent angular variables under chronology and a growth condition.
