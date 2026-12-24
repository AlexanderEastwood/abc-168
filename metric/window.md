# How long does the falling clock need to watch?

[Seven sampling times](seven.md) settle the noiseless question. A short experiment can still be very misleading. In this model, cutting the observation window in half can cost a **factor of 64** in the precision needed for the same worst-case accuracy. This is an asymptotic scaling law. Its constants depend on the parameter range and units.

## 1. Result and measurement convention

Use the unperturbed [expanding family](nine.md#1-the-observable-parameters). Fix units and a compact regular set of
```math
\theta=(\Lambda,K,L,b,m,J,t_0),\qquad t_0=t(0).
```
Here $b$ is squared normalized twist, $m$ is normalized mass and $J,L$ encode the motion. Take the branch with $t$ increasing. Use the three scalar observations $R$, $`S=\mathrm{Ric}_{ab}\mathrm{Ric}^{ab}`$ and $`P=\mathrm{Ric}(T,T)`$, each with absolute error at most $`\varepsilon`$. The proper times are exact. This is worst-case bounded error, allowing systematic errors and arbitrary correlation between readings.

For small window length $H>0$ set
```math
\eta=\min(1,\varepsilon/H^6).
```
On every such compact set the worst-case error in $`\theta`$ is at most a constant times $`\eta`$, and that in normalized twist magnitude $`\sqrt b`$ is at most a constant times $`\sqrt\eta`$. Use $R$ at $`0,H/6,\ldots,H`$, $S$ at $0,H$ and $P$ at zero. Other fixed distinct fractions including zero work, using a nonzero fraction for the second $S$.

**Both orders are sharp** on compact regular sets containing a relative neighborhood of the point displayed in section 3, including a small one-sided range of twists. The lower bounds already hold separately for $b$ and $m$, and even if **all three scalars are available continuously** with the same error bound. This common record argument covers every choice of times inside the window. Additional types of measurements can change the problem.

## 2. Six time derivatives suffice in the limit

Consider the ten data
```math
R^{(j)}(0)\ (0\le j\le6),\qquad S(0),\,S'(0),\,P(0).
```
They give an injective map with injective differential on the regular parameter domain. We spell out the repeated-root step because injectivity at separated times would not alone imply this.

Form $`\Delta=\sqrt{S-(R/2)^2}`$ and $`q=R/2-2\Lambda=1/t`$. Then $`\Delta=q+Kq^2`$ and $`\Delta'/(R'/2)=1+2Kq`$, using $`R'\ne0`$. Thus at zero the ratio fixes $Kq$, the gap fixes $q$, and these give $`\Lambda,K`$ and the six derivatives of $t$ together with $`t_0`$. The observation $P$ fixes $L$ as in the [clock calculation](nine.md#1-the-observable-parameters). Each step is smooth.

Since
```math
G(t(s))=\frac{t(s)^2\dot t(s)^2}{4(t(s)+L)}
```
and $`\dot t>0`$, the data fix $G$ and its first five derivatives in $t$ at $`t_0`$. Two fits thus give a difference with a zero of multiplicity at least six. A parameter variation annihilating the ten data likewise gives a variation of $G$ with this multiplicity. In the latter case $`t_0,\Lambda,K,L`$ are already fixed to first order.

The proof of [the seven-time theorem](seven.md) works for these repeated zeros too.

* With equal twist the nonconstant ratio in [the elementary comparison](nine.md#3-why-eight-coincidences-force-an-identity) has derivative with nonzero numerator of degree at most two after removing nonvanishing factors. Sixfold contact is impossible unless the coefficients agree. With no pole the third derivative comparison uses a ratio with nowhere-zero derivative. The massless identity exclusions are unchanged.
* In the pole case the two differential eliminations give multiplicities at least five for $Y$ and four for $Q$ at the same point. Choose the four reciprocal roots with multiplicity. Inequality (1) of the seven-time proof still holds at that point. For $`y_5>1`$ the four equal reciprocals have sum less than two, so the common $w$ is strictly greater than two. For $`y_5<0`$ the common reciprocal exceeds $5/8$, so $`x<3/5`$ as before.
* In the last box argument we now have $1+x=s/c$ in the notation of [section 4](seven.md#4-rational-exclusion-of-the-remaining-range). The weak inequality suffices. Indeed the strict lower bound $x>hj$ comes from $(x-3h)(1+k(1+x)^2)>24h^2$, so $`c(1+hj)\lt s`$ still holds. The deficit bounds remain valid. All other inequalities use symmetric coefficients and remain unchanged. The same reasoning applies to the [variation argument](seven.md#5-the-seven-time-inverse-is-stable-too) including $b=0$.

Thus the limiting map has a Lipschitz inverse on each compact regular set by the local minor and compactness argument in [the stability proof](sampling.md#3-uniform-stability-on-compact-regular-classes).

Interpolate $R$ by a polynomial of degree six at the seven fractions of $H$, using its derivatives at zero as substitutes for the corresponding exact derivatives. Use the first difference for $S'$. For exact data these maps converge to the limiting map in $C^1$ in the parameters on a neighborhood of the compact set. Indeed each order-$`j`$ differentiation formula has weights of order $H^{-j}$ and is exact through degree six, giving error $O(H^{7-j})$ by Taylor expansion. The first difference has error $O(H)$. The same estimates hold for parameter derivatives by smooth dependence of the scalar evolution on the parameters. The formulas extend smoothly a little past zero values of the squared parameters since $G>0$.

The inverse Lipschitz constant for these transformed maps stays bounded as $H$ shrinks. For nearby parameter pairs the derivative of the error map has small norm on the segment between them. For pairs separated by a fixed distance the uniform error is enough. In both cases the positive lower Lipschitz bound of the limiting map survives. The data errors after this transformation are $`O(\varepsilon/H^6)`$. Fitting a closest admissible record, using the diameter bound and $`|\sqrt b-\sqrt{b'}|\le\sqrt{|b-b'|}`$, proves the upper bounds.

## 3. Two nearly indistinguishable paths of parameters

For the matching example fix $`\Lambda=0`$, $L=3/2$ and $`t_0=1`$. Let
```math
(K,J,m,f,a)_*=\left(\frac{198}{157},\frac{5943}{314},\frac{144}{157},
-\frac{1944}{157},\frac{837}{314}\right).
```
The central parameter point has $b=0$ and the indicated $K,J,m$. It is regular, with $F(1)/C=202/157>0$ in the notation of [the normalized model](nine.md). The two rows below share the same $K$.
```math
\begin{array}{c|ccc}
& b & J_{\rm row} & m_{\rm row}\\ \hline
1&0&J+da&m+df\\
2&d&J&m
\end{array}
```
Use small $`d\ge0`$. Define $`Z_d=(G_1-G_2)/d`$ by smooth continuation at zero. Its value there is
```math
Z_0(t)=3t-K/2+\tfrac32m\sqrt t+Jt^2/(t+L)
       +a t^3/(t+L)+f t^{3/2}.
```
At the displayed point its Taylor coefficients in $t-1$ of orders zero through four vanish, and the coefficient at order five is $567/12560$. The determinant of the first five coefficients with respect to $(K,J,m,f,a)$ is $-471/3200000$ at $L=3/2$. These identities follow by expanding the powers and the rational denominator, with an [exact check](check_window.py).

For every sufficiently small $d$ we can therefore solve the same five linear coefficient equations for $`Z_d`$ with parameters depending smoothly on $d$, starting at the displayed point. The dependence on the five unknowns is affine even before taking the limit. Positivity persists. Uniformly near $t=1$,
```math
|G_1(t)-G_2(t)|\le C_1 d |t-1|^5 .
```
The scalar evolution has velocity $`2\sqrt{(t+L)G(t)}/t`$. Its derivative with respect to $t$ stays bounded, the two trajectories stay within $O(H)$ of 1, and the velocities at a common $t$ there differ by $O(dH^5)$. Integration and Gronwall bound the trajectory separation by $O(dH^6)$ throughout the window. With the same $`\Lambda,K,L`$, the three observables are smooth functions of $t$ alone and have the same separation bound.

Choose $`d=c_0\eta`$ with sufficiently small fixed $`c_0>0`$. The midpoint of the two complete histories is consistent with both models. The difference in $b$ is $d$, that in $m$ is at least $`|f_*|d/2`$, and the twist magnitudes differ by $`\sqrt d`$. Any inference must incur at least half of each such separation on some admissible input. This proves the lower bounds.

Run `python3 -I -B metric/check_window.py` for [algebra checks](check_window.py) and [results](window_results.txt). The limiting comparison and the uniform error estimates are analytical.
