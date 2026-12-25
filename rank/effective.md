# An explicit upper bound for the derivative loss

This supplement to the [smooth argument](smooth.md) replaces the qualitative semialgebraic power bound by an elementary, very large upper bound. It gives no reason to expect the actual loss is large.

The [check](effective.py) verifies the degree arithmetic and an illustrative one-variable elimination. [Recorded output](effective_results.txt). The proof uses section 3 of [smooth rigidity](smooth.md) through the injectivity of the symbol, independently of the subsequent estimates.

See also the [improved upper estimate](four.md) and the [lower example](loss.md) for the unscaled linearized slice operator.

## Orders of the equations

Use the fixed evolution on unconstrained spatial fields and augment it by $B=i\operatorname{curl} X-\operatorname{cof} X$. With $L=i\operatorname{curl}-J(X)$ it reads

```math
 X'=\operatorname{cof} E,\qquad
 E'=-L\operatorname{cof} B,\qquad
 B'=L\operatorname{cof} E.
```

This is first order in space in the augmented variables. Eliminating $B$ costs one spatial derivative. Thus the reality tests through derivative three have order at most four in $(X,E)$. All gauge rows have order at most two. Set $r=4$.

The rows can also be made polynomial in the real and imaginary parts of spatial jets. Give each jet degree one regardless of its differential order. After eliminating $B$, the equations for $X',E'$ have degree at most five. Each time differentiation raises the degree of a polynomial by at most four. The reality expression has degree at most three, hence degree at most fifteen after three derivatives. The canonical constraints have degree at most six.

For the harmonic condition put $S=\operatorname{Re}\operatorname{sym}(-EB^T)$ and $d=\det S$. For the clock let $a=\operatorname{Re}(\operatorname{tr}((\operatorname{adj} E)B)\overline{\det E})$ and $e=|\det E|^2$. Use rows

```math
 4d\partial_i S^{ij}-S^{ij}\partial_i d,\qquad
 e\nabla a-a\nabla e.
```

They have degrees at most twelve and thirteen. At a constant center these rows linearize to the original rows multiplied by $4d^{5/4}$ and $e^2$, respectively, bounded above and away from zero on our patch. Write $H_h(k)$ for the new symbol in 36 real field coordinates complexified at frequency $k$. Each entry has degree at most fourteen in center coordinates and degree at most four in $k$.

## One polynomial on a box

Use a closed rectangular box of 18 real entries of $h=(X,E)$ sufficiently close to the given event that $X$ has positive determinant and $S$ is positive definite. Require

```math
 E-E^T=0,\qquad Q-Q^T=0,\qquad
 \det E-(\det X)^2=0,\qquad Q=E(\operatorname{cof}X)^T .
```

Here $Q$ abbreviates the stated product, with no extra variables. The constrained points are homogeneous centers by the positive square root formula, after shrinking the box to ensure positivity of symmetric $E$ and anisotropy of the normalized event.

Adjoin $\omega\in[-1,1]^3$ and the 72 real coordinates of $u\in\mathbb C^{36}$ in $[-1,1]$. This gives $n=93$ real variables $z$ in a compact box. For $0\lt t\le1$ form the polynomial

```math
 R(t,z)=\|t^4 H_h(\omega/t)u\|^2
  +(\|u\|^2-1)^2+(|\omega|^2-1)^2
  +\|E-E^T\|^2+\|Q-Q^T\|^2
  +(\det E-(\det X)^2)^2 .
```

The first term has degree at most $2(14+4+1)=38$ in $z$ and at most eight in $t$. Thus forty and eight are safe bounds for the entire expression. The minimum $m(t)$ is positive by compactness and the full-column-rank result at all nonzero real frequencies.

## An elementary power bound

Perturb $R$ to $R_\epsilon=R+\epsilon\sum_i z_i^{41}$ for $\epsilon>0$. Its minimum $m_\epsilon(t)$ tends to $m(t)$ by uniform convergence on the box. A minimizer is in the relative interior of some face, allowing the box itself or a vertex. Fix that face by substituting endpoint constants for its fixed variables. At this point the free coordinates satisfy

```math
 z_i^{40}=-(41\epsilon)^{-1}\partial_i R .
```

For every monomial with all free exponents below forty, multiply by $R_\epsilon$, then use these rules repeatedly to reduce to a linear combination of the same list of monomials. Each substitution strictly decreases total degree on each term, so at most $41+39n$ substitutions occur along any path. Select any fixed reduction order. No uniqueness of the reduced polynomial is needed because every substitution preserves evaluation at the stationary point.

These combinations form the rows of a matrix of size at most $40^n$. Its entries are Laurent polynomials in $\epsilon$ with polynomial coefficients in $t$ of degree at most $8(42+39n)$. The vector of monomials evaluated at the minimizer is nonzero since it includes 1. It is an eigenvector of this matrix with eigenvalue $m_\epsilon(t)$. The characteristic polynomial in $Y$ is monic and its coefficients have degree in $t$ at most

```math
 N=8(42+39n)40^n.
```

On each face take the coefficient of the lowest Laurent power of $\epsilon$ appearing in this polynomial, giving a nonzero polynomial $p(t,Y)$ of $t$-degree at most $N$. For any fixed $t$, choose a sequence $\epsilon\to0$ for which a single face occurs. Dividing the characteristic equation by that lowest power and taking the limit gives $p(t,m(t))=0$ for one of the finitely many face polynomials. Divide out all powers of $Y$, allowed because $m(t)>0$. The resulting constant coefficient in $Y$ is a nonzero polynomial in $t$ and thus bounded below in absolute value by $ct^N$ for sufficiently small positive $t$. All higher coefficients are bounded there. When $m(t)\le1$ the polynomial equation gives $m(t)\ge c't^N$. This bound is immediate if $m(t)>1$, and the constants can be chosen uniformly over the finitely many faces.

Set $t=1/|k|$ for large $|k|$ and use admissible centers with unit $u,\omega$. We obtain

```math
 \|H_h(k)u\|^2\ge c|k|^{8-N}.
```

Compactness covers the remaining radii down to the first nonzero lattice length. Taking $b=(N-8)/2$ suffices in the Sobolev estimate, with no optimality claimed.

## A finite margin for the change of coordinates

Let $s=2$, $M=s+2(b+4)$. Smooth fields $(A,\psi,\varphi)$ sufficiently close in $C^{M+6}$ on the larger cylinder give normalized spatial data close in $H^M$ uniformly on the inner cylinder. The hypothesis includes $\psi$ itself in $C^{M+6}$. Thus the scalar $\tau=\operatorname{Re}\operatorname{tr}\psi$ has all $M+6$ derivatives directly. Estimating it only from the curvature of the connection would cost a derivative at this step. Curvature and $\Sigma$ are close in $C^{M+5}$. The inverse clock is close in $C^{M+6}$ by implicit differentiation, so their two-form pullbacks stay close in $C^{M+5}$. This controls the harmonic density in $C_x^{M+5}$ uniformly. The absolute Fourier norm with weight $(1+|k|)^{M+1}$ needs four additional derivatives in three dimensions. The harmonic Neumann series gives small gradients in $C_x^{M+1}$, hence an inverse spatial chart close in $C_x^{M+2}$. The spatial electric field and its polar frame remain close in $C_x^{M+1}$. One spatial derivative of that frame enters the transformed connection. This gives $C_x^M$ control and hence $H_x^M$ control. All time dependence is smooth, and high time derivatives of the final chart are unnecessary for the slice estimate.
