# Seven sampling times suffice

For the [scalar observation experiment](sampling.md) seven known distinct proper times suffice, with $R$ at all seven, the Ricci square at two and $`\mathrm{Ric}(T,T)`$ at one. Together with [the six-time counterexample](sampling.md#2-six-times-can-always-be-fooled) this gives the minimum number for universal exact recovery using these three scalars along one observer on a fixed schedule. The proof uses an [exact rational interval check](check_seven.py) at the end. Section 5 extends the [stability bounds](sampling.md#3-uniform-stability-on-compact-regular-classes) to the same seven times.

In plain terms, think of setting an alarm seven times on a falling clock. Read scalar curvature each time. At two of those alarms read a second scalar, and once measure the contraction of Ricci with the clock's velocity. These ten exact numbers and the elapsed times distinguish the normalized mass and twist within this family. For any six alarms, two different models can agree even if all three scalars are recorded every time.

The model assumes the Einstein equations and a particular geometry and observation protocol. For adaptive timing see [continuous and randomized schedules](schedule.md) and [exact discontinuous feedback](choices.md). We do not establish optimality for the number of scalar values or for other curvature measurements. The proof never uses the A, B and C matrices or reduction modulo seven.

The [six-crossing picture](crossings.md) gives an explicit pair and certified brackets for all six common readings.

## 1. Eliminate the two mass terms

By [the gap calculation](sampling.md#1-eleven-numbers-at-eight-known-times), both fits have the same $`\Lambda,K,L`$ and sampled values of $t$. Six elapsed-time integrals force six distinct coincidences of the [curves $`G_i`$](nine.md#2-an-equation-for-elapsed-time) inside the regular interval. Equal $`b_i`$ are already covered by [the direct comparison](nine.md#3-why-eight-coincidences-force-an-identity), since the nonconstant ratio has at most two critical points, allowing at most three coincidences unless the parameters agree. Suppose $`b_1\lt b_2`$. If the pole term in the difference vanishes, three differentiations leave a combination of $`(t-b_i)^{-3/2}`$, which cannot have three zeros unless both coefficients vanish, by strict monotonicity of the ratio. The polynomial difference then vanishes too, excluded by [the massless argument](nine.md#4-can-two-massless-curves-agree).

Thus $L>0$. Rescale $`t,b_i,L,K`$ by $`1/(b_2+L)`$, the masses by the square root of that factor, and $`\Lambda`$ by its reciprocal. This preserves coincidences and the signs of $`F_i`$, with $`J_i`$ unchanged. Use the rescaled variables throughout. Put
```math
b_2+L=1,\quad r=b_1+L,\quad d=1-r,\quad h=1-L=b_2,
\quad S=b_1+b_2=2h-d,\quad P=b_1 b_2=h(h-d).
```
Thus $`0\lt d\le h<1`$. Write $w=t+L=1+x$ with $x>0$, and
```math
a=(J_1-J_2)/d,\qquad J_1=D/L^2+a,\qquad J_2=D/L^2+ra.
```
For $`Z=(G_1-G_2)/d`$, the pole term is $D/w$ with $`D\ne0`$.

Define $`A_{b,n}Z=2(t-b)Z'-n Z`$. This is a positive factor times the derivative of $Z/(t-b)^{n/2}$. By Rolle's theorem $`Y=A_{b_2,3}Z`$ has at least five zeros and $`Q=A_{b_1,1}Y`$ at least four, interlaced in the observation interval. In particular the first and last chosen zeros of $Y$ surround the four chosen zeros of $Q$.

Two identities do the work. At a zero of $Y$ the following expression must be positive:
```math
a w^2(w+3L-4)-\frac D{L^2}\{w^2+(2-5L)w+2L\}>0. \tag{1}
```
Indeed $Y$ equals this expression times $t/w^2$, minus $`3(P_{b_1}(t)+m_1\sqrt{t-b_1})`$. The latter parenthesis is strictly positive by the assumption $`F_1>0`$. The other identity is
```math
Q=-3(\Lambda t^2+t+K/2)+a(3t^2-4St+8P)
+\frac D{L^2}(-t+2S-3L)
+\frac D{w^3}\{15w^2-10(1+r)w+8r\}.
```
Both follow by expansion. In particular $`Q=4(t-b_1)(t-b_2)Z''-2(2t-S)Z'+3Z`$, which kills both mass terms.

Write $p(w)=w^3 Q/D$. Its constant term is $8r$ and it factors as
```math
p(w)=8r\prod_{i=1}^5(1-y_i w),\qquad 0\lt y_i<1\quad(1\le i\le4)
```
where the first four are reciprocals of the chosen roots. The fifth is real and may be set to zero if the degree is four. With $`e_j`$ the elementary symmetric functions of all five numbers, we get
```math
e_1=A=5(1+r)/(4r),\qquad e_2=15/(8r),\qquad
\sum y_i^2=A^2-15/(4r)\ge A
```
since the last difference from $A$ is $5(1-r)(5-r)/(16r^2)$. Hence $`y_5>1`$ or $`y_5<0`$.

Comparison of the three remaining coefficients gives
```math
T=1+8rL^2(e_4-2Le_5),\quad W=8rL^2(e_3-Le_4+L^2e_5)+2S-3L,
```
```math
4Sa=-3-(D/L^2)T,\qquad 3K/2=8Pa+(D/L^2)W.
```
For example the leading coefficient gives $`3(a-\Lambda)=-8rDe_5`$. In particular
```math
\Gamma=W-(2P/S)T,\qquad (D/L^2)\Gamma=3K/2+6P/S>0. \tag{2}
```

## 2. The fifth reciprocal cannot exceed one

Suppose $`y_5>1`$. Then $T>0$ since $`e_4/e_5=\sum 1/y_i>4`$. In fact $`\Gamma>0`$. To see this put $`z=2P/S\le h`$ and note that
```math
e_3-(L+z)e_4+(L^2+2Lz)e_5
=e_3-e_4+e_5+(h-z)(e_4-2Le_5)-h^2 e_5 .
```
Here $`e_3-e_4+e_5>(5-2r)/(8r)`$ by $`p(1)<0`$. Also $`\sum_{i=1}^4 y_i<2`$. Indeed $`y_5^2-y_5>A^2-15/(4r)-A`$, and the right side exceeds $(A-2)^2-(A-2)$ by $5/(4r)-1$. Thus $`y_5>A-2`$, since $`A\ge5/2`$. By the arithmetic-geometric mean inequality $`e_5\lt A/16\le5/(32r)`$.

Substituting and using $`z\le S/2`$ gives
```math
\Gamma>\tfrac32(1+r)-6L+(5-2r)L^2-\tfrac54 L^2 h^2>0 .
```
For the second inequality check the two endpoints of this affine function of $r$ on $[L,1]$. At $1$ it is $h^2(3-5L^2/4)$. At $L$ it is $h(2L^2-3L+3/2-5L^2 h/4)$, positive since the quadratic has minimum $3/8$ and $`L^2h\le4/27`$.

Now $D>0$ by (2), so $`a<0`$. At least one of the four reciprocals is below $1/2$. At the last chosen zero of $Y$ we therefore have $w>2$. Since $w^2+(2-5L)w+2L=(w-1)(w-2)+h(5w-2)>0$, (1) requires $`w+3L-4<0`$. But $`a\ge-D/L^2`$ since $`J_1\ge0`$. Even substituting that lower endpoint in (1) gives after division by $D/L^2$
```math
-(w-1)\{w^2+(3L-2)w-2L\}<0
```
for $w>2$, a contradiction.

## 3. If the fifth reciprocal is negative

Write $`y_5=-u<0`$, $`s=A+u=\sum_{i=1}^4 y_i`$ and $`c=A^2-15/(4r)-u^2=\sum_{i=1}^4 y_i^2`$. Then $`s<4`$, $`0\lt u<3/2`$ and $r>5/8$. The last bound follows from $`A^2-15/(4r)=c+u^2<4+(4-A)^2`$. We have $p(1)>0$ and $`p'(1)<0`$ by the product formula, since $`\sum_{i\le4} y_i/(1-y_i)>s\ge5/2`$ and $`u/(1+u)<1`$.

Expansion gives two useful identities:
```math
T=1-L^2-4dL^2+L^2(p'(1)-3p(1))+16rL^2 h e_5,
```
```math
W=3h^2-4dh+2dh^2-L^2p(1)+hT-8rL^2h^2e_5.
```
Thus $`T<2h`$. If $`D<0`$ then $`J_2\ge0`$ requires $`a\ge-D/(rL^2)`$, so $`T>4S/r\ge4h`$, impossible. We have $D>0$, hence $`\Gamma>0`$.

Inserting the first identity into the second, with $`e_5<0`$, yields
```math
W\lt h^2(5-h)-dh(8-10h+4h^2)\le \tfrac{31}5 P .
```
For the last inequality the difference between the middle expression and $31P/5$, divided by $h$, is $-6h/5-h^2+d(-9/5+10h-4h^2)$. It is negative at both $d=0$ and $d=3/8$, the latter by a quadratic with negative discriminant. Consequently $k=aL^2/D>-31/40$ by positivity of $K$. If $P=0$ the bound on $W$ already contradicts that positivity.

Use the **first** chosen zero of $Y$, writing $w=1+x$. Since the largest of the four reciprocals exceeds $5/8$, we have $`x<3/5`$. Equation (1) becomes
```math
k(1+x)^2(x-3h)>3h-x+5hx+x^2. \tag{3}
```
Thus $x>3h$. Otherwise equality $x=3h$ is impossible, and $`x<3h`$ requires
```math
-k>\frac{3h-x+5hx+x^2}{(1+x)^2(3h-x)}
\ge \frac{3+5x}{3(1+x)^2}\ge\frac{25}{32},
```
contrary to $k>-31/40$. This leaves $`0\lt h<1/5`$.

## 4. Rational exclusion of the remaining range

We give the explicit inequalities so the final bounded arithmetic check is reproducible. Put $`v=d/h\in[0,1]`$. Since all four reciprocals are less than $1/(1+x)$ we have
```math
s^2/4\le c,\qquad 1+x\lt s/c.
```
Set $`E=u(s/4)^4\ge |e_5|`$. From $`-p'(1)+3p(1)\le32r(1+u)((4-s)/4)^3`$ and the formula for $T$ we obtain
```math
h\max(k,0)\le M=
\frac{\max\{0,L^2-1+4dL^2+32rL^2(1+u)((4-s)/4)^3+16rL^2hE\}}{4(2-v)} .
```
In detail, for $`\delta_i=1-y_i`$ with $`1\le i\le4`$, differentiation gives
```math
-p'(1)+3p(1)=8r\left[(1+u)\sum_{i=1}^4\prod_{j\ne i,\ j\le4}\delta_j
  -(1+2u)\prod_{i=1}^4 \delta_i\right].
```
The bound on $-p'(1)+3p(1)$ follows by bounding the sum of the four triple products of the deficits $`1-y_i`$ by four times the cube of their mean. This elementary symmetric mean inequality also follows by replacing pairs by their averages, which increases that sum at fixed total until the equal case.

By (3), $(x-3h)(1+k(1+x)^2)>24h^2$. Therefore
```math
x>h j,\qquad j=3+\frac{24h^2}{h+M(s/c)^2},\qquad c(1+h j)\lt s.
```
The sum of pair products of the four deficits is
```math
e=6-3s+(s^2-c)/2=9/4-15/(8r)+(A-3)u+u^2 .
```
Each deficit is at least $hj/(1+hj)$, so multiplying each pair by the complementary pair gives
```math
p(1)/h^2\ge B=8r(1+u)\left(\frac j{1+h j}\right)^2 e/6 .
```
Finally substitute $T$ into $`\Gamma`$ using $h-2P/S=dh/S$. Discarding nonpositive terms gives
```math
0<\Gamma/h^2\le
3-4v+2vh-L^2 B+\frac{v(2-h)}{2-v}
-\frac{4v^2 L^2}{2-v}
+8rL^2 E\max\left(0,1-\frac{2v}{2-v}\right).
```

The [rational check](check_seven.py) covers $`[0,1/5]\times[0,1]\times[0,3/2]`$ for $(h,v,u)$ by bisection cycling through the coordinates. Each box is excluded either by the two bounds on $c$, or by a nonpositive upper bound for the last display. Lowercase and uppercase arguments in the script are lower and upper endpoints. It uses $`A\le45/16<3`$ and monotonicity of $A^2-15/(4r)$ in $1/r$. The bound for $j$ uses monotonicity of $h^2/(h+q)$ in $h$ for $`q\ge0`$, with lower bound zero at the endpoint. Similarly $j/(1+h j)$ increases in $j$ and decreases in $h$. All tests use exact fractions. There are 1,269 excluded boxes and the deepest takes 18 bisections. Reversing the order of coordinate splits gives 708 boxes with the same maximum depth. The check also sums the partition volume and the area on the face $v=0$ used below. This contradiction proves the seven-time assertion.

## 5. The seven-time inverse is stable too

The [linearization argument](sampling.md#3-uniform-stability-on-compact-regular-classes) now gives six distinct zeros of $`\delta G`$. We show that the preceding proof excludes this possibility for any nonzero parameter variation with zero first-order data. An identically zero $`\delta G`$ is already handled there, as is the case $`\delta b=0`$ by the [equal-twist comparison](nine.md#3-why-eight-coincidences-force-an-identity), since $G$ is affine in $m,J$.

Otherwise divide by $`-\delta b`$ to obtain
```math
Z=-\partial_b G+a\partial_J G+f\partial_m G .
```
If the pole term vanishes, three derivatives leave a combination of $(t-b)^{-3/2}$ and $(t-b)^{-5/2}$ and thus force an identity as before. With a pole, normalize $b+L=1$. The two elimination identities in section 1 still hold for $`b_1=b_2=b`$, $`J_1=J_2=J`$, $D=L^2(J-a)$. Indeed take the limit in those identities with $`b_2=b`$, $`b_1=b-d`$, $`J_2=J`$, $`J_1=J+da`$, $`m_2=m`$, $`m_1=m+df`$. This is an algebraic limit of smooth expressions on $t>b$, even if intermediate parameters such as $`b_1`$ are negative. In particular (1) is still strict at zeros of $Y$ because $F>0$ at the limiting parameters.

For $b>0$ we now have $d=0$, $h=b>0$, $r=1$, $S=2b>0$. Every inequality in sections 1 through 4 remains valid, including the rational cover with $v=0$. In the sum of squares argument the weak bound $`\sum y_i^2\ge A`$ still excludes $`0\le y_5\le1`$ since the first four reciprocals are strictly between zero and one.

If $b=0$ then $S=P=h=d=0$, $L=r=1$. Use the coefficient identities before division by $S$. They give $DT=-3$ and $DW=3K/2>0$. The expansion of section 3 gives $W=-p(1)$ in either case. For $`y_5>1`$, both $W$ and $T$ are positive. For $`y_5<0`$, both $W$ and $T=p'(1)-3p(1)$ are negative. Both cases contradict the required opposite signs.

Thus the derivative still has trivial kernel. The compact inverse and sharp square-root conclusions of the [stability argument](sampling.md#3-uniform-stability-on-compact-regular-classes) hold with these ten scalar observations at seven times.

The [short-window calculation](window.md) gives the sharp sixth-power precision cost as sampling times coalesce.

Run `python3 -I -B metric/check_seven.py` for the [results](seven_results.txt).
