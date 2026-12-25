# Frequencies in a principal plane

[Exact checks](plane.py) · [Results](plane_results.txt) · [Canonical propagation](propagation.py) · [Results](propagation_results.txt)

**Claim.** Use the [fixed-multiplier linearized system](ranks-review.md). Suppose the normalized electric entries are $(a,b,c)$ positive with $abc=1$ and wave vector $(x,y,0)$ with $xy\ne0$. If $a\ne b$, the cumulative rank reaches 26 by the second time derivative of reality. This includes $c=a$ and $c=b$. When $a=b$, rotate in the repeated plane to make this a single-axis frequency instead.

## Splitting the problem

The half turn $J=\operatorname{diag}(-1,-1,1)$ sends the wave vector to its negative while fixing the background. Let $T$ act on the two variation matrices by $U\mapsto JUJ^T$ in each. This intertwines the sector evolutions since the determinant, curl and cofactor equations respect simultaneous proper rotations. Thus the doubled system splits into inputs $(v,-Tv)$ and $(v,Tv)$ with 18 columns each. In each block the canonical equations reduce to one copy of seven rows. Subtracting the two metric variations retains, respectively, the even metric entries $(11,12,22,33)$ or the odd entries $(13,23)$, in each case up to a factor two.

Here are exact minors in the single-sector normalization of [the code](ranks.py), using Taylor coefficients. Permute the first two axes if necessary so $b\ne c$, realizable by a proper signed permutation.

* In the odd block take the seven canonical rows, both odd rows at orders zero and one, and one odd row at order two. On the first twelve columns the respective determinants are
```math
 \frac{16x^3y^2(a-b)^2(ab^2-1)}{a^5b^3}
 \left\{y(ax^2+a-b),\ x(by^2+b-a)\right\}.
```
The prefactor is nonzero since $ab^2=b/c$. At least one determinant is nonzero since the two parenthetical factors sum to $ax^2+by^2>0$. This gives rank at least 12.

* In the even block take the seven canonical rows, all even rows at order zero, and the first three even rows at order one. On the first twelve columns together with columns 14 and 18, counting from one, the determinant is
```math
 -512 bxy^2(a-b)a^{-2}\left[f(a,b)x^2+f(b,a)y^2\right],
 \qquad
 f(a,b)=a(ab^2-1)(a^3b+a^2b^2+2a-4b).
```

## Even determinant zeros are simple

Follow the same exact trajectory locally, renormalizing at each event by a spatial change constant for the purpose of computing the rows there. Write $Z_i=u+d_i>0$, $m^3=Z_1 Z_2 Z_3$. Thus $a=Z_1/m$, $b=Z_2/m$, $c=Z_3/m$, $x=K_1 Z_1^{-1/3}$ and $y=K_2 Z_2^{-1/3}$ for fixed nonzero original wave components $K_i$. These follow by scaling each original spatial coordinate by $Z_i^{1/3}$, since the electric field is a vector density. A constant rescaling of canonical time restores unit densitized lapse. All changes are smooth and invertible locally. The parameter $u$ has nonvanishing time derivative.

Put $q=(Z_1/Z_2)^{1/3}$, $t=q^3$ and $\lambda=(d_3-d_2)/(d_1-d_2)$. Then $Z_3/Z_2=\lambda t+1-\lambda$ and $q$ has nonzero derivative. Substitution gives the bracketed factor in the even determinant as
```math
 -\frac{(d_1-d_2) Z_2^{7/3}(t-1)}{m^2 Z_3^2}
 \left[
 \lambda K_1^2 q\big((1+2\lambda)t+4(1-\lambda)\big)
 +(1-\lambda)K_2^2(4\lambda t+3-2\lambda)
 \right].
```

For $0\le\lambda\le1$ the square bracket is positive. Otherwise interchange the two axes to take $\lambda>1$. This preserves the symmetric bracket $f(a,b)x^2+f(b,a)y^2$ under study. Divide the square bracket by $4\lambda(1-\lambda)K_2^2$ to obtain
```math
 F=A R q^4+q^3+R q+B,\qquad
 A=\frac{1+2\lambda}{4(1-\lambda)},\quad
 B=\frac{3-2\lambda}{4\lambda},\quad
 R=K_1^2/K_2^2>0.
```
If $B\ge0$, the derivative of $F/q^4$ is strictly negative. Otherwise $A,B<0$ and
```math
 (4Aq^3+1)F-(Aq^4+q)F'
 =Aq^6+(4AB-2)q^3+B<0,
 \qquad AB=\frac14-\frac3{16\lambda(\lambda-1)} .
```
Thus $F$ and $F'$ cannot vanish simultaneously.

## From a simple zero to rank

If the selected 14-row test has a simple minor zero at the initial event, consider initial kernel columns transported by the linearized evolution. The canonical conditions propagate. In fact for the canonical residuals $G_i,D_i,H$ with $D=(D_{23},-D_{13},D_{12})$, [direct differentiation](propagation.py) on diagonal backgrounds gives
```math
 G_i'=0,\qquad D_i'=-(\operatorname{cof} E)_iG_i-k_i H,\qquad
 H'=\sum_i k_i E_i(\operatorname{cof} X)_iD_i .
```
Here the primes use the original unit densitized lapse, and the cofactor entries are diagonal.

If the even rank through derivative two were below 14, there would be at least five independent initial columns satisfying all even tests through that order. On their evolved values, the 14 selected rows would have residuals $O(\tau^2)$ at time offset $\tau$, since reality and its first two derivatives vanish initially. Smooth, nonsingular frame changes preserve this estimate. Complete these five moving columns to a smooth invertible basis of the 18-column space. Every 14-column minor in that basis must involve one of the five, so all would vanish to order at least two. Multiplying back by the smooth inverse preserves this conclusion by multilinearity. This contradicts the simple-zero test. Hence the even rank is at least 14 in every case.

The blocks together give rank at least 26. The [gauge transport bound](transport.md) supplies the reverse inequality and precludes further growth.
