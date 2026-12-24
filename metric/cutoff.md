# Which side of the limiting time window is attainable?

The [limiting cutoff](diameter.md) for global hyperbolicity leaves an important question. Suppose a clock segment spans exactly the limiting value. Can it fit inside a globally hyperbolic open region?

**For an oscillating fall the answer switches infinitely often as the starting event approaches the end.** This holds both for a fixed logarithmic span and for a fixed ratio of remaining proper times. For a nonoscillating fall, if such a launch occurs, the answer is eventually no.

We give the first two corrections to the limiting cutoff. The first oscillates and has the scale of the square root of remaining time. The next always shortens the window and has the scale of the two-thirds power. The latter comes from a cubic term in the cost of transverse travel.

These are properties of the prescribed geometry, including its continuation and angular identifications. The proof uses arbitrary causal paths. It does not establish physical feasibility of controlling the travel, measuring the asymptotic coefficients or producing the singular wave.

## 1. The expansion

Keep the [positive profiles, notation and conventions](diameter.md#1-the-threshold) there. Use $`t=\xi-\xi_0`$, starting rate $`\epsilon=e(0)`$, $`b=\exp(\int_0^t c)`$ and $`e=\epsilon/b`$. Let
```math
 V=\mu-c^2/4-c'/2,\qquad
 B=L_*/2,\qquad
 P_1=\frac{1}{B}\int_0^{L_*}(V-\Omega^2)\sin^2(\Omega t)\,dt .
```
Here $V$ is a local notation for the radial coefficient. Write $`C=c_*`$, $`J=j(x_*)`$, $`m=j_x(x_*)`$, $`n=j_{xx}(x_*)`$, $`l=j_{xxx}(x_*)`$, $`a_*=J-1`$. Use the constants
```math
 \begin{aligned}
 A&=\tfrac12\int_0^{L_*}\exp(-Ct)\,dt,\\
 D&=\left(\frac{l+Cn}{6}+\frac{a_*m}{4}-\frac{a_* C}{12}\right)
       \int_0^{L_*}\exp(-Ct/2)\sin^3(\Omega t)\,dt,\\
 S&=\frac{(54D^2 A)^{1/3}}{B}.
 \end{aligned}
```
They are strictly positive since $`l\ge9m>0`$ and $`-1\lt a_*<0`$. Then
```math
 \boxed{\displaystyle
 L_{\max}(\xi_0)=L_*-\frac{L_*}{2\Omega^2}\big(P_1+S\epsilon^{2/3}\big)
                    +o(\epsilon^{2/3}) .}
```
No finite supremum can be attained, since any open region containing a closed segment contains a short extension. All constants and error estimates in the proof concern one fixed profile. The conclusions hold on both the unwrapped and the angularly periodic spaces. Section 6 explains the oscillation.

We will use the [radial expansion](subleading.md#3-the-expansion-and-the-two-rates), whose hypotheses hold by positivity and the moment bound. In particular $`x_0-x_*,W,c-C`$ and their first few derivatives are $`O(\sqrt\epsilon)`$ uniformly on bounded forward intervals. Hence $`P_1=O(\sqrt\epsilon)`$. For $L$ near $`L_*`$ set
```math
 f=\sin(\pi t/L),\qquad \varphi=b^{-1/2}f,\qquad B_L=L/2,\qquad
 \sigma=(\pi/L)^2-B_L^{-1}\int_0^L V f^2\,dt .
```
The derivative of $`\sigma`$ in $L$ tends uniformly to $`-2\pi^2/L^3`$ on a small fixed interval about $`L_*`$. For any fixed $`0<\eta\lt S`$ choose the two nearby lengths solving
```math
 \sigma=(S\pm\eta)\epsilon^{2/3}.
```
They differ from $`L_*`$ by $`O(\sqrt\epsilon)`$. Taylor expansion gives the boxed formula with $`S\pm\eta`$ and error $`O(\epsilon)`$ for these two choices. We will prove the shorter one fits and the longer one fails. Monotonicity in the span and then $`\eta\downarrow0`$ prove the assertion.

## 2. Measuring the cost of a transverse path

Center at the actual clock in the coordinates of [the tube argument](diameter.md#2-why-shorter-segments-fit). For a path with the same transverse endpoints write
```math
 z=(w,Y),\quad x=x_0+w,\quad
 h=h_0+U+H,\qquad
 U=P(x,Y)-P(x_0,0)+W w,
```
where $P$ is the antiderivative there, with $`P_x(x,0)=j(x)-1`$ and $`P(x,Y)=P(x,0)-j_x(x)Y^2/2`$. Use $`\|z\|=(\int_0^L |z'|^2dt)^{1/2}`$ on absolutely continuous endpoint-zero paths, which also bounds their maximum size up to a fixed constant. In the next expressions derivatives of $j$ without displayed argument are evaluated at $`x_0(t)`$.

The half squared speed is
```math
 E=-H'-cH-UH/2-H^2/4+F,
```
```math
 F=-e^2/2+|z'|^2/2+Q_Y+j+Q^2/4-cU-U^2/4-W'w
       +(-Q_Y-1-P_x,Q_x-P_Y)\cdot(W+w',Y').
```
Here $Q=sC(s,Y)$ from the metric formula, with the profile function distinguished from the constant $`C=c_*`$. This identity follows by substitution using $`W'+cW=-j_x-c(j-1)`$. The same equation cancels all terms linear in $z,z'$ in $F$. More explicitly,
```math
 F=-e^2/2+\tfrac12\big(|z'|^2-\mu w^2+\nu Y^2\big)+F_3+F_{\ge4},
 \qquad \nu=k-j+j^2/2+Wj .
```
Indeed the residual one-form in $F$ has first entry $`jY^2/2+O(|z|^3)`$ and second entry $`O(|z|^3)`$ by the odd sine expansion. In particular $`\nu`$ stays positive. The cubic part $`F_3`$ is homogeneous of degree three in $z,z'$ and has integrated absolute value at most $`O(\|z\|^3)`$. The integrated absolute remainder is $`O(\|z\|^4)`$ by Taylor expansion, since the only derivative term beyond the quadratic is linear in $z'$.

Define $`H_z`$ by $E=0$ with $`H_z(0)=0`$ and define its final weighted height $`\mathcal A(z)=b(L)H_z(L)`$. For small $`\epsilon,\|z\|`$ this is well defined. Indeed
```math
 (bH_z)'=b(F-U H_z/2-H_z^2/4),\qquad
 \sup|H_z|=O(\epsilon^2+\|z\|^2)
```
by integration, absorbing the small terms until a first exit from a small interval. Existence and uniqueness follow also by iterating the integral equation on that uniform ball, since the right side is Lipschitz with small constant in $`bH_z`$. Positive final height rules out a causal path with these transverse data and original endpoints. Negative height means we can add positive slack in the equation for $H'$ to make a timelike path. We quantify both uses below.

Put $`F_2=(|z'|^2-\mu w^2+\nu Y^2)/2`$ and $`H_2(t)=b(t)^{-1}\int_0^t b F_2`$. Then $`H_z=H_2+O(\epsilon^2+\|z\|^3)`$ uniformly, and a second substitution gives
```math
 \begin{aligned}
 \mathcal A(z)&=-A_L\epsilon^2+\int b F_2+\mathcal C(z)
      +O(\epsilon^4+\epsilon^2\|z\|+\|z\|^4),\\
 A_L&=\tfrac12\int b^{-1}\longrightarrow A,\qquad
 \mathcal C(z)=\int b\big(F_3-a w H_2/2\big).
 \end{aligned}
```
Unspecified integrals are over $[0,L]$. The cubic functional and its polarized trilinear form have bounded norms independently of late starts, directly from the integral formulas and the sup norm estimate for $z$.

## 3. The one direction with small quadratic cost

Write
```math
 z=d(\varphi,0)+r,\qquad \int f\sqrt b\,r_1=0 .
```
Using $`\int b((w')^2-\mu w^2)=\int(((\sqrt b\,w)')^2-V(\sqrt b\,w)^2)`$ by integration by parts, we have
```math
 \int bF_2=\sigma B_L d^2/2+\mathcal Q(r)+O(\sqrt\epsilon\,|d|\|r\|),
 \qquad \mathcal Q(r)\ge\kappa\|r\|^2
```
for some uniform $`\kappa>0`$. Indeed the next Dirichlet sine frequency is $`2\pi/L`$ and $`V=\Omega^2+O(\sqrt\epsilon)`$. Orthogonality eliminates the constant part of the cross term. The second direction is controlled by $`\nu>0`$.

For the radial cubic part, at $`z=(\varphi,0)`$,
```math
 F_3=-\left((j_{xxx}+c j_{xx})/6+a j_x/4\right)\varphi^3.
```
At the limiting values $`b=\exp(Ct)`$, $`\varphi=\exp(-Ct/2)\sin(\Omega t)`$, we have $`H_2=\varphi\varphi'/2`$ because $`\varphi''+C\varphi'+\mu_*\varphi=0`$. Thus
```math
 \mathcal C((\varphi,0))\longrightarrow-D .
```
The last term in $D$ comes from integrating $`-a_* b\varphi^2\varphi'/4`$ by parts. These coefficients yield a simple competition at $`d=O(\epsilon^{2/3})`$,
```math
 -A\epsilon^2+\sigma B d^2/2-Dd^3 .
```
For positive $`\sigma`$ the peak at $`d=\sigma B/(3D)`$ has value $`-A\epsilon^2+\sigma^3 B^3/(54D^2)`$. This explains the constant $S$ and the two-thirds power. The next sections justify the comparison in the full geometry.

## 4. Positive peak gives a globally hyperbolic region

Take $`\sigma=(S+\eta)\epsilon^{2/3}`$ and put $`d_*=\sigma B/(3D)`$, $`\rho=d_*\max\varphi`$. Use the open tube $`|z|,|H|<\rho`$ around the actual clock on a slightly extended time interval. The time coordinate $t+H$ still works by continuity, and the tube embeds in both versions of the spacetime as in [the limiting argument](diameter.md#2-why-shorter-segments-fit).

Initially consider all causal paths in the tube from $`(0,0,-\delta)`$ to $`(L,0,\delta)`$ with $`\delta=\epsilon^3`$. The causal inequality, including vertical changes as in the limiting proof, gives
```math
 \|z\|^2=O(\epsilon^2+\delta+\rho^2),\qquad
 \sup|H|=O(\epsilon^2+\delta+\rho^2).
```
For the first bound integrate $`d(bH)\ge b(F-UH/2-H^2/4)dt`$, using $`|U|=O(\rho)`$ and $`F\ge |z'|^2/4-O(\rho^2+\epsilon^2)`$. For the second integrate the same lower bound from both ends. Comparison of this scalar inequality with the null lift starting at zero gives $`\mathcal A(z)\le C_1\delta`$. Indeed subtract the two height equations, obtaining a linear inequality for their difference with a uniformly bounded coefficient. Its integrating factor also handles vertical parts.

Therefore $`\|z\|=O(\rho)`$, and section 3 yields
```math
 \mathcal A(z)\ge -A\epsilon^2+\sigma B d^2/2-Dd^3+
                    \kappa\|r\|^2/2-o(\epsilon^2).
```
To see the uniform error, terms involving $r$ beyond the positive quadratic are bounded by a constant times $`(\sqrt\epsilon\,\rho+\rho^2)\|r\|`$. After absorbing half of the positive quadratic, the loss is $`O(\epsilon\rho^2+\rho^4)=o(\epsilon^2)`$. It follows first that $`\|r\|=O(\epsilon)=o(\rho)`$.

Consequently all paths stay strictly inside a smaller tube with a uniform relative margin for late starts. Otherwise along a sequence $`\sup |z|/\rho\to1`$ since $`\sup|H|=o(\rho)`$. This forces $`|d|/d_*\to1`$. At either sign the last lower bound divided by $`\epsilon^2`$ has positive lower limit, at least
```math
 -A+(S+\eta)^3 B^3/(54D^2)>0 ,
```
contradicting $`\mathcal A(z)\le C_1\epsilon^3`$.

The same bounds hold if the two tube endpoints above are moved out to $`-\epsilon^3`$ and $`L+\epsilon^3`$, keeping the transverse and height coordinates unchanged in the moving tube. Indeed reset the origin of the estimates there. This changes the rate by a factor $`1+O(\epsilon^3)`$, the potential average and $`\sigma`$ by $`O(\epsilon^3)`$, and $`\max\varphi`$ by $o(1)$. The strict margin and the resulting confinement persist. The chronological diamond of these extended endpoints contains the whole specified segment. Join the endpoints to the clock at $0,L$ with $z=0$ and $bH$ linearly increasing across the two small extensions, using $E=-e^2/2-H'-cH-H^2/4$ there. Compactness inside the tube now proves global hyperbolicity exactly as in the limiting argument.

## 5. Negative peak allows escape

Take $`\sigma=(S-\eta)\epsilon^{2/3}`$. Use $`y=d\varphi`$, $w=y+y^2/4$ and $z=(w,0)$. For $d>0$ small,
```math
 \mathcal A(z)=-A\epsilon^2+\sigma B d^2/2-Dd^3+o(\epsilon^2+d^3)
```
as $`d,\epsilon\to0`$. Indeed the quadratic cross term caused by $y^2/4$ is $`O((\sqrt\epsilon+|\sigma|)d^3)`$ by section 3, with the remaining change $O(d^4)$. The same estimate includes $d=0$. The leading part is bounded above by $`-c_1(\epsilon^2+d^3)`$ for some $`c_1>0`$. Divide by $`\epsilon^2`$ and put $`v=d/\epsilon^{2/3}`$. The cubic has strictly negative maximum for $`v\ge0`$ and negative leading coefficient. Hence for a sufficiently small fixed $`d_0>0`$ the action is strictly negative throughout $`0\le d\le d_0`$ for all sufficiently late starts.

For $`d\ge d_0`$ use exactly the [explicit bent-sine deformation](diameter.md#3-why-longer-segments-fail) with $H=ww'/2$. The only change in the final estimate is an additional term $`O(\sqrt\epsilon)w^2`$ because $`\lambda\le\mu+O(\sqrt\epsilon)`$ and the change of $`O(\sqrt\epsilon)w^3`$ can be absorbed in the strict cubic margin. This is harmless uniformly. In the interior $`w+(y')^2/w\ge c_2 d_0`$ for $`0\lt d_0<1`$, with fixed $`c_2>0`$. In fact where $`\varphi`$ is bounded below, $`w\ge d\varphi`$, and near either endpoint $`|\varphi'|`$ is uniformly bounded below, giving $`(y')^2/w\ge c_3d/(1+d)`$. Thus the deformation is timelike on this half-line.

For clarity we give the continuous joining of the two constructions. For $`0\le d\le d_0`$ prescribe $`E=-\beta s_d(t)`$ with $`s_d`$ positive of integral one. Interpolate $`s_d`$ linearly in $`d/d_0`$ between the normalized densities $-E$ of the actual clock and the explicit path at $`d_0`$. These densities exist since both are timelike. At $`\beta=0`$ the final height is negative. For small positive $`\beta`$ its derivative in $`\beta`$ is bounded above and below by fixed positive constants. Indeed the derivative equation has forcing $`s_d`$ and a bounded linear coefficient since the height stays $`O(\epsilon^2+d_0^2+\beta)`$ by the same integral estimate as in section 2. There is a unique small $`\beta>0`$ giving final height zero by the intermediate value theorem. It depends continuously on $d$, and agrees at the ends with the original slack integrals, both $`O(\epsilon^2+d_0^2)`$. This gives a continuous timelike family from the actual path to unbounded midpoint radius. The [compactness test](diamond.md#1-a-compactness-test) excludes global hyperbolicity and finishes the proof of the expansion.

## 6. Alternation at exactly the limiting fraction

Put $`r=-C/2+i\Omega`$ and write $`y=x_0-x_*`$. By the [radial expansion](subleading.md#3-the-expansion-and-the-two-rates), on bounded intervals
```math
 y(t)=Y_0\exp(rt)+\overline{Y_0}\exp(\bar r t)+O(\epsilon),\qquad
 Y_0=\alpha\epsilon^{1/2-i\Omega/C}
```
for a fixed complex constant $`\alpha`$. This also holds after one differentiation. One can use an integrable error $`O(\epsilon\exp(-Ct/2))`$ on the whole forward tail. Indeed $`e(t)=\epsilon\exp(-Ct)(1+O(\sqrt\epsilon))`$ uniformly by $e'=-ce$, $`c-C=O(\sqrt e)`$ and $c>1$ late. Substitution into the radial expansion gives the stated error.

Since $`c-C=a_* y/2+O(\epsilon)`$ by the constraint, differentiation gives
```math
 V-\Omega^2=D_1 y+3a_* y'/4+O(\epsilon),\qquad
 D_1=l+Cn+3a_*m/2-Ca_*/4>0 .
```
Here $`D_1>0`$ follows from $`l\ge9m`$ and $`a_*<0`$. The contribution proportional to $`Y_0`$ in $`P_1`$ is nonzero if $`\alpha\ne0`$, since
```math
 \int_0^{L_*}\exp(rt)\sin^2(\Omega t)\,dt
 =\frac{2\Omega^2(\exp(rL_*)-1)}{r(r^2+4\Omega^2)} .
```
Thus $`L_{\max}-L_*`$ takes both signs arbitrarily late if $`\alpha\ne0`$.

For the proper-time ratio let $`R_{\min}=\Delta(\xi_0+L_{\max})/\Delta(\xi_0)`$, using the supremum even if it is not attained. Then
```math
 \log R_{\min}+C L_*=
 2\Re(\mathcal B Y_0)
 +\frac{C L_* S}{2\Omega^2}\epsilon^{2/3}+o(\epsilon^{2/3}),
```
```math
 \mathcal B=\frac{C(\exp(rL_*)-1)}{r}
 \left(\frac{2(D_1+3a_*r/4)}{r^2+4\Omega^2}
             -\frac{a_*}{2(C-r)}\right).
```
Indeed $`\Delta(t)=\int_t^\infty e(v)\,dv`$ in translated coordinates. Expand $`e(v)=\epsilon\exp(-Cv)\exp(-\int_0^v(c-C))`$ to first order using the integrable error above. The mode $`Y_0\exp(rt)`$ contributes $`-a_* C (\exp(rL_*)-1)Y_0/(2r(C-r))`$ to the log ratio at fixed $`L_*`$. Moving the endpoint to $`L_{\max}`$ contributes $`-C(L_{\max}-L_*)+O(\epsilon)`$. Together these give the formula.

The parenthesis in $`\mathcal B`$ cannot vanish. Clearing denominators gives $`4(C-r)(D_1+3a_*r/4)-a_*(r^2+4\Omega^2)`$. Use $`r^2=-Cr-\mu_*`$. The coefficient of $r$ is $`-4D_1+7a_*C<0`$, and the other term is real. Thus the imaginary part is nonzero. The oscillatory term changes sign infinitely often and dominates the two-thirds power along its crests and troughs. In particular the exact ratio $`\exp(-CL_*)`$ is alternately possible and impossible. The oscillating case occurs, for example, for sufficiently strong pure waves as shown by the [null scaling argument](subleading.md#3-the-expansion-and-the-two-rates).

If $`\alpha=0`$, the nonoscillating correction is decisive. Eventually the supremal span is strictly below $`L_*`$ and the infimum of remaining fractions strictly above $`\exp(-CL_*)`$. No existence assertion for this exceptional launch is needed.

## 7. The first focusing event always comes too late

The answer becomes simpler if the segment is set by a physical event. Release an infinitesimal cloud of freely falling particles from the starting point. Let $`L_{\rm foc}`$ be the span in $`\xi`$ to the **first** subsequent conjugate event, where the cloud first focuses in at least one direction. Then
```math
 \boxed{\displaystyle
 L_{\rm foc}-L_{\max}=\frac{L_* S}{2\Omega^2}\epsilon^{2/3}
                         +o(\epsilon^{2/3}) .}
```
Thus every sufficiently late such segment fails the global hyperbolicity test, even though the two spans have the same limit. In actual proper time the interval **between the cutoff and the focus** is asymptotic to
```math
 \frac{L_* S}{2\Omega^2}\exp(-C L_*)\epsilon^{5/3}.
```
Indeed the proper-time rate throughout that short gap is asymptotic to $`\epsilon\exp(-C L_*)`$.

To see the span formula, specialize [the Jacobi equations](focus.md#2-the-three-tidal-equations) to the shared node. The formulas use only local derivatives and thus extend to the entire sums here by convergence with derivatives. With our notation the radial, transverse and third components $R,Y,N$ satisfy
```math
 \begin{aligned}
 R''+cR'+\mu R+eaN/2&=0,\\
 Y''+cY'-\nu Y&=0,\\
 N''+cN'+e^2 N/2+ea R/2&=0 .
 \end{aligned}
```
Indeed $Q=0$, the angular one-form numerator is $(j,0)$ and the angular rotation vanishes. The radial entry of the scaled tidal block is $k+a^2/2$, and subtracting this from its trace $(W-1)^2/2$ gives $`-\nu`$.

Take zero initial positions and the three unit coordinate initial derivatives in $t$. The change from proper-time derivatives is one common positive factor. The determinant of the three position columns first vanishes near $`L_*`$. At the limit the equations decouple. The radial solution is $`\exp(-Ct/2)\sin(\Omega t)/\Omega`$, while the other two are positive for $t>0$ by their constant-coefficient equations. The first zero away from launch is simple. The matrices converge with one derivative on compact intervals by continuous dependence, and are $`t\mathbf1+O(t^2)`$ uniformly near zero. This proves existence and uniqueness of the first crossing near $`L_*`$.

Dropping the coupling $ea/2$ changes the determinant and its derivative by $`O(\epsilon)`$ on bounded intervals by the integral equations and Gronwall's inequality. Thus the zero shifts by at most $`O(\epsilon)`$. Without coupling the radial variable $`u=\sqrt b R`$ obeys $u''+Vu=0$. With $u(0)=0,u'(0)=1$, variation of constants at $`L_*`$ gives
```math
 u(L_*)=-\frac1{\Omega^2}\int_0^{L_*}
              (V-\Omega^2)\sin^2(\Omega t)\,dt+O(\epsilon).
```
In the integral one can replace $u(t)$ by $`\sin(\Omega t)/\Omega`$ because both its error and $`V-\Omega^2`$ are $`O(\sqrt\epsilon)`$. As $`u'(L_*)=-1+O(\sqrt\epsilon)`$, the zero is at $`L_*-L_* P_1/(2\Omega^2)+O(\epsilon)`$. Subtracting section 1 proves the formula. The oscillation cancels in this comparison.

## 8. How many regions does a long experiment need?

Fix a sufficiently late starting point. Partition the clock path from there down to remaining proper time $`\delta`$ into closed consecutive segments. Require each segment to lie in one globally hyperbolic open subset. Count segments, allowing a fresh choice of region each time. The minimum count satisfies
```math
 N(\delta)=\frac{\Omega}{\pi C}\log(1/\delta)+O(1)
 \qquad (\delta\downarrow0)
```
in fixed time units. This is a count of consecutive intervals, with no restriction on reusing regions. It is not a count of different open sets in an arbitrary cover.

Indeed the total log-coordinate span is $`C^{-1}\log(1/\delta)+O(1)`$ since $c-C$ is integrable, $e'=-ce$ and $`\Delta/e\to1/C`$. Section 1 gives $`|L_{\max}-L_*|\le B_0\sqrt e`$ at each late start for some constant $`B_0`$. In any partition, the intervals longer than $`L_*`$ have starting points spaced by at least $`L_*`$. Hence their total excess above $`L_*`$ is bounded by a convergent geometric sum since $e$ decays exponentially. Conversely, taking successive lengths $`L_*-2B_0\sqrt e`$ at their respective starts, shortened at the last step, gives admissible intervals of lengths at least $`L_*/2`$ except possibly the last one. Their total shortfall from $`L_*`$ is bounded by the same argument. These two bounds prove the count.

## 9. Distinguishing mixtures with the same lifetime and leading tides

There is an application beyond positive profiles. Take the [four-mode family with matched lifetime](impostor.md#2-a-scaling-that-matches-actual-lifetimes), fixing the pure reference and its sufficiently small scale. Allow sufficiently small $`\theta\ge0`$. Then the limiting fraction is unchanged, but
```math
 \lim_{\Delta_{\rm start}\downarrow0}
 \frac{\tau_{\rm foc}-\tau_{\rm cut}}{\Delta_{\rm start}^{5/3}}
 =C^{5/3}\exp(-CL_*)\frac{L_* S}{2\Omega^2}
```
is **strictly increasing** with $`\theta`$. Here $`\tau_{\rm cut}`$ is the proper time at the supremal endpoint. This distinguishes the mixtures using a geometric quantity that depends on the continuation. It is not a local detector prescription.

To justify extending the proof, center separately at each limiting orbit and write $`v=x-x_*`$. Then
```math
 j(x_*+v)=J\exp(q_0 v)+\theta\sum_{i=0}^3 v_i\exp(q_i v),
 \qquad
 \sum_i\frac{v_i}{1-q_i z}=\frac{z^3}{\prod_i(1-q_i z)}.
```
The rational identity follows by partial fractions. Thus every Taylor coefficient in $v$ of the perturbation is nonnegative, the first three vanish, and the third derivative increases by $`\theta`$. Consequently $`J,m,n,C,\Omega`$ are fixed while $l$ increases by $`\theta`$. The actual clock converges by the matched launch proof, and the local expansion only uses smoothness, convergence and the same stable eigenvalues. All local estimates used above therefore hold.

The global step needing a check is [escape to arbitrarily large radius](diameter.md#3-why-longer-segments-fail). Fix $`\theta>0`$. The first four derivatives of $j$ are strictly positive for $`v\ge0`$ by the coefficient identity, hence also on a slightly extended half-line $`v\ge-\delta`$. At $`x_*`$ we have $`k>4j_x`$ since $`q_0+C>4`$, and for all $`0\le p\le2`$,
```math
 j_{xxx}+p j_{xx}-3(j_{xx}+p j_x)
 =(q_0-3)(n+p m)+\theta>0 .
```
These strict inequalities persist at every sufficiently late $`x_0`$, uniformly in $p$. By monotonicity of the third and second derivatives to the right of $`x_0`$, Taylor's theorem gives for all $`w\ge0`$
```math
 R_j+p R_P\ge (j_{xx}+p j_x)(w^2+w^3)/2
```
with derivatives evaluated at $`x_0`$. Take $p=c$ for the first cubic bound. For $`w\le1`$ take $p=c-w/2$ and add $`j_xw^3/4`$ to both sides to obtain the bound for $`R_j+cR_P-wR_{P,3}/2`$. Also $`R_{P,3}\ge0`$. This suffices for the entire escape argument. The pure case already holds by positivity.

Section 7 and $`\epsilon/\Delta_{\rm start}\to C`$ now give the formula. Only $l$ changes in $D$, with a strictly positive multiplier. Thus $D$ and $S$ increase strictly. This test need not distinguish profiles also matched through the third derivative, and the argument does not cover negative $`\theta`$.

Run **python3 -I -B metric/check_cutoff.py** for [rational checks](check_cutoff.py) and [results](cutoff_results.txt). The confinement and deformation arguments above establish the asymptotic claims.
