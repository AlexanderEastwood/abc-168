# Separating two incoming waves by moving sideways

Suppose two independent gravitational shear pulses reach the observer at exactly the same time from opposite sides. Each has two freely varying polarizations. **A freely falling observer with nonzero angular momentum can separate all four functions locally from a single Ricci history.** An observer initially at rest in the homogeneous coordinates can have exactly the same Ricci history for two different assignments of waves to sides.

These conclusions concern a fixed calibrated preparation. The background constants, launch slice, setting, axes and observer data are given in the same coordinates for the comparison. The [one-front calibration](drift.md) does not address simultaneous first arrivals. We use ideal histories of the full Ricci tensor in a parallel frame, including the mixed components. Constants in the stability estimate can depend badly on the velocity and the background. No laboratory sensitivity is asserted.

## 1. Two incoming intervals

Use the [two-component initial shear](pulse.md#1-data-and-conventions) and null coordinates $u=t-Z$, $v=t+Z$. At the contact event $(u_*,v_*)$ of the observer assume $u_*+v_*>0$. The initial slice is $u=-v$. Its data are homogeneous for $-u_*\le Z\le v_*$. The additional angular expansions on the two sides are the trace-free symmetric matrices
$$
S_+(v)=S(v),\quad v\ge v_*,
\qquad S_-(u)=S(-u),\quad u\ge u_* .
$$
Both vanish smoothly at their respective edges. Neither sign nor polarization is fixed. Assume periodic copies do not enter the initial interval under consideration. Take any smooth regular solution from the launch to the crossing and a short time beyond it. The one-sided regularity condition on the Ricci inverse and the angular spectral gap hold near this contact by continuity. In fact the proof will only use the gap.

Compare two such pulses, using the first observer trajectory $u_1(s),v_1(s)$ as reference, with $s=0$ at contact. Both functions are strictly increasing. On a sufficiently short fixed interval $0\le s\le s_0$ define
$$
B(s)=|\Delta S_+(v_1(s))|+|\Delta S_-(u_1(s))|,\qquad
D(s)=\int_0^s B(r)\,dr .
$$
The comparison is between pulses in a smooth neighborhood with uniform bounds on the fields and their first two derivatives and on the observer and spectral margins. If the observer has nonzero angular momentum, then
$$
\sup_{0\le s\le s_0} B(s)
\le C\|\Delta\Pi\|_{C^1[0,s_0]}
\le C'\|\Delta\mathrm{Ric}\|_{C^1[0,s_0]} .
$$
Here $\Pi$ is the spectral projector onto the angular plane of the two highest mixed Ricci eigenvalues. The first inequality shows that the projector alone is sufficient under this calibration.

## 2. Separating the two characteristic terms

We give the details because the two characteristic coordinates on the moving clock need not be known in advance. For each fixed $s$, work in the past triangle $u\le u_1(s)$, $v\le v_1(s)$, $u+v\ge0$. Write $b_+(v)=|\Delta S_+(v)|$ and $b_-(u)=|\Delta S_-(u)|$ with zero extension where appropriate. Along the full initial line the difference in shear at coordinate $Z$ has norm $b(Z)=b_+(Z)+b_-(-Z)$. Its integral in the triangle is $O(D(s))$ by the positive bounds on both coordinate speeds.

For $Y=(A,h,\chi)$ use [the reduced difference equations](pulse.md#2-a-characteristic-estimate) for $Z_Y=\Delta Y$. Throughout the triangle they give
$$
|Z_Y|\le C D(s),\quad
|(Z_Y)_u|\le C(b(-u)+D(s)),\quad
|(Z_Y)_v|\le C(b(v)+D(s)).
$$
Indeed the second integration in that argument uses only the integral of the initial differences. Start the first integration on $v=-u$, with no prescribed side data. More explicitly, integrate the supremum of $|(Z_Y)_v|$ on each constant-$v$ segment from $v=-u_1(s)$ up to the current value to define $N(v)$. This bounds $|Z_Y|$. Integrating the $u$ derivative along $v$ gives $|(Z_Y)_u|\le C(b(-u)+N(v))$. Integrating the $v$ derivative along $u$ now gives $|(Z_Y)_v|\le C(b(v)+D(s)+N(v))$. Hence $N\le C D(s)$.

The two direct terms at the observer are obtained by variation of constants separately along the two null directions. The transport in $u$ of $(h_v,\chi_v)$ starts with $(a_i^2\Delta S(v),0)$ on $u=-v$. Neither equation contains $A_v$. The error is $O(D(s))$ because the term $b(-u)$ integrates to this order. The interchanged statement holds for transport in $v$ of $(h_u,\chi_u)$. As $s$ decreases to zero, the two transports approach homogeneous transports along the two edges. Both send $(a_i^2 E,0)$ to $(a_i a_* E,0)$ for **every** trace-free symmetric $E$ by the [isotropic transport calculation](edge.md#2-why-the-initial-shear-dominates-at-first-contact).

Observer positions, velocities and transported frames in translated coordinates differ by $O(D(s))$ at equal proper times. This follows from the geodesic and transport equations, as their forcing differences along the reference curve are bounded by $C(B(s)+D(s))$. Evaluate the second solution at its own observer using the bounded derivatives on a common neighborhood. We obtain
$$
\begin{aligned}
\Delta h_v&=a_i a_*\Delta S_+(v_1(s))+o(1)B(s)+O(D(s)),\\
\Delta h_u&=a_i a_*\Delta S_-(u_1(s))+o(1)B(s)+O(D(s)).
\end{aligned}
$$
The little-oh terms here are norm bounds with coefficients tending uniformly to zero in the indicated smooth neighborhood.

Take the angular velocity $W=\Pi T$, angular orthonormal pair $F_j$, and normalized future base null pair $n_+=l\partial_v$, $n_-=k\partial_u$ as in [the moving observer argument](pulse.md#5-motion-around-the-torus-removes-the-zero-condition). Continue their labels from the prescribed initial frame. The projector and its derivative give both
$$
-2g((\nabla_T\Pi)F_j,n_+)=l h_v(W,F_j),\qquad
-2g((\nabla_T\Pi)F_j,n_-)=k h_u(W,F_j).
$$
In the measured parallel frame, differences on the left are at most a constant times the $C^1$ difference of the projector histories. This uses continuous dependence of projected frame transport on $\Pi$ and its derivative. On the right all observer factors agree to $O(D(s))$ in coordinates. Each trace-free matrix $E$ in two dimensions satisfies $|E W|^2=\tfrac12\operatorname{tr}(E^2)|W|^2$ in the translation axes. Since $W$ is nonzero, the pair of contractions detects both components of each direct term. Shrink $s_0$ to absorb the little-oh terms. Then $B(s)\le C(\|\Delta\Pi\|_{C^1}+D(s))$ and Gronwall gives the result.

The nonzero angular velocity requirement is necessary for this projector-only measurement. Along a base geodesic the angular and base planes are parallel for every pulse, so the projector record is constant. A separate counterexample below covers even a full Ricci record at a stationary center.

## 3. Exact failure for a stationary center

On the initial cover put the comoving observer at $Z=0$. Place the pulse edges at $Z=\pm d$ and choose
$$
S(Z)=\epsilon\, f(Z)D,\qquad
D=\operatorname{diag}(1,-1),\qquad f(-Z)=-f(Z),
$$
where $f$ is smooth and zero on $[-d,d]$. Use a nonzero pulse outside this interval. The combination of $Z\mapsto-Z$ with a quarter turn of the angular axes preserves all metric data. The angular quarter turn shifts the Clifford angle by $\pi/2$, equivalent to a target isometry interchanging the two phase circles and sending $\chi$ to $\pi/2-\chi$. The reduced solutions therefore respect this symmetry by uniqueness. This argument is local on the cover even if the quarter turn does not preserve the global lattice.

The central observer remains at rest in the spatial coordinates. At its location $h$ is scalar and $\chi=\pi/4$, so $\chi_t=0$. The mixed base-angular Ricci entries vanish, and so does the $tZ$ entry by reflection symmetry with the quarter turn. Reversing $\epsilon$ merely reflects $Z$. This reflects the longitudinal member of the parallel tetrad, leaving **every Ricci component unchanged** along the observer. Thus the two assignments to the labelled sides cannot be distinguished. This pair is interchanged by relabelling the sides, so it does not establish inequivalence under arbitrary diffeomorphisms.

Even if side exchange is allowed, compare the pulses to the homogeneous zero input. Smooth dependence on $\epsilon$ on a compact regular domain and the evenness just proved give a $C^1$ Ricci change of order at most $\epsilon^2$ for a pulse of size $|\epsilon|$. Smooth dependence follows from the [reduced integral equation](remote.md#3-the-travelling-response) iterated on bounded short intervals, followed by the observer equations. Hence the moving observer's linear stability bound cannot hold uniformly at this stationary preparation.

Run `python3 -I -B metric/check_both.py` for [checks](check_both.py) and [recorded results](both_results.txt). The characteristic estimates and symmetry argument are analytical.
