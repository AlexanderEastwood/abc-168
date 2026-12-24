# One relative phase changes what can be imitated locally

**Result.** With the same five levels and 36 real setting functions as the [metric model](README.md), adding a specific relative phase makes the detector capable of reproducing a generic real-analytic $`S(U(2)\times U(3))`$ connection on a neighborhood in four dimensions. The earlier rule fails this test. The new term uses the resting split, respects the arithmetic symmetry and vanishes along the previous constant-metric interference experiment.

This is a theorem about **programming geometric transport**. The settings are free control functions in this theorem. We do not impose the separate wave equation of the earlier study. We show explicitly below why enforcing those equations would change the conclusion.

## 1. The extra rule

Use the previous notation. Write $`D=\mathrm{diag}(3,3,-2,-2,-2)`$, $`P_0`$ for the resting two-plane, and $M$ for the upper two-by-two block of $h$ in the fixed reference basis. Set

```math
f=-\frac{\mathrm{tr}M}{3\sqrt{\det M}},\qquad
r=-\frac{\log\det M}{12},\qquad
A_c=A+c\,iD f\,dr .
```

Here $r$ denotes this observable on settings, distinct from the local coordinate used to factor frames in the earlier dimension count. The functions are real analytic since $M$ is positive. Both are invariant under the original constant $`U(2)\times U(3)`$ acting on the reference split. The generator $iD$ is central in the block algebra and traceless. In the reference basis the added term is $`ci(5P-2I)f\,dr`$, with $P$ the current $h$-orthogonal projector. In the adapted frame it is anti-Hermitian, so the two band transports preserve inner products and their paired determinant. The original joint branch action is untouched. Constant $h$ gives $dr=0$, preserving all the original measurement loops, their 12 generators and their [path records](../joint/interferometer.md).

The curvature changes by $`ciD\,df\wedge dr`$. There is no independent one-form to prescribe. The phase law and the distinction between the reference coarse and fine sectors are assumptions. At $c=0$ one setting function is invisible. We will see that **any nonzero $c$** suffices at a suitable setting. The linear response coefficient is not predicted.

**Where the construction starts matters.** If $M$ is proportional to the identity, $df=0$. At the fully symmetric resting metric the extra area term vanishes, and the rank argument below cannot start there. We use an anisotropic prepared setting. The law remains equivariant under the original block rotations. General left translations of $g$ need not preserve this added interaction.

## 2. A rank certificate

Take $`g_0=\mathrm{diag}(1/2,1,1,1,2)`$ so $`M=\mathrm{diag}(4,1)`$. Identify a tangent to the setting space with a pair $(H,Y)$ at $`g_0`$ by $`g^{-1}\delta g=H+iY`$ modulo a block anti-Hermitian term. The differentials of the diagonal entries of $M$ are $`-8H_{11},-2H_{22}`$. Thus

```math
df=(H_{11}-H_{22})/2,\qquad dr=(H_{11}+H_{22})/6.
```

Denote the curvature on two setting tangents by

```math
B_c(v,w)=\pi([Y_v,Y_w]-[H_v,H_w])
+ciD\,[df(v)dr(w)-df(w)dr(v)] .
```

Given three setting tangents $`v_1,v_2,v_3`$, stack the real linear maps $`w\mapsto B_c(v_i,w)`$ for the first $j$ of them to form $`T_j`$. The exact [certificate](check_local.py) lists three such vectors and checks the ranks by integer elimination modulo 101.

| Coefficient | $`T_1`$ | $`T_2`$ | $`T_3`$ |
|---|---:|---:|---:|
| 0 | 12 | 24 | 35 |
| 1 | 12 | 24 | 36 |

The fourth diagonal coordinate of each test vector is zero, so $`dr(v_i)=0`$. The three pairwise curvature values are identical for both rows. Only one column of the stacked map changes, the column for $(H,Y)=(D,0)$, and it is zero at $c=0$. The determinant of $`T_3`$ therefore scales exactly as $c$, proving the rank statement for every nonzero $c$. In particular the modified rule changes a genuine curvature response and cannot be removed by a frame choice.

In the script's zero-based column order the first minor uses columns $0,1,2,3,4,6,7,8,11,12,13,14$, the second the first 24 columns, and the third all 36. At $c=1$ their **integer** determinants are $4608$, $-9704186880$ and $2276133803016192$. For the same flag the last determinant is exactly $`2276133803016192\,c`$. This result gives no uniform bound on the required derivatives or neighborhood size as $c$ tends to zero.

## 3. Which targets are included?

Fix $`c\ne0`$ and a base point with an initial frame and four coordinates. Let $a$ be a real-analytic target connection with the paired block group and $F$ its curvature. We first realize the three values $`(F_{12},F_{13},F_{23})`$ at that point. They need to lie in a nonempty open dense subset of the 36-dimensional space of triples. The other three values are unrestricted.

To see this, start with $`v_1`$ in the certificate. Solve $`T_1 v_2=F_{12}`$ using an invertible 12-column minor, holding the remaining entries of $`v_2`$ at their certificate values. Next use a 24-column minor of $`T_2`$ to solve $`T_2 v_3=(F_{13},F_{23})`$ in the same way. Choose these minors nonzero at the certificate triple. This gives rational functions of the target components. Require the denominators and $`\det T_3`$ to be nonzero. Clearing denominators excludes only polynomial zero sets, and the [listed example](local_results.txt) proves the remaining set is nonempty. Finally solve $`T_3 v_4=(F_{14},F_{24},F_{34})`$ uniquely.

The condition is sufficient and depends on this choice of chart and initial frame. The all-zero spatial triple fails this test because every $`v_i`$ would belong to the kernel of $`T_3`$. That does not imply impossibility for flat connections. A constant setting already realizes zero. No claim covers all exceptional triples. The open set for $c=1$ works for any nonzero $c$ by dividing only the $D$ components of the chosen tangents by $c$. This leaves the original bracket unaffected and compensates the coefficient in the area term.

There is a physically important exception to the rank test. If the three curvature values are multiples of one Lie algebra element at the point, the corresponding scalar two-form on three axes has a null vector $b$. Then $`\sum_i b_i v_i`$ would lie in the kernel of $`T_3`$. If the sum itself vanishes, the three block rows of $`T_3`$ are dependent. Either way the required determinant vanishes. A [separate explicit construction](plane.md) handles arbitrary smooth potentials rotating one internal plane, even where the field is zero.

## 4. From one point to analytic connections on a neighborhood

Use a local analytic section of the setting space near the chosen frame, with connection form $`\alpha`$ and curvature $`B_c`$. We seek a setting map $q(x)$ and a block frame $u(x)$ such that

```math
b_i=u^{-1}\alpha_q(\partial_iq)u+u^{-1}\partial_i u=a_i .
```

Fix $q(0)$ to the chosen setting and $u(0)=I$. Build the solution successively in one, two, three and four coordinates, setting all higher coordinates to zero at each stage. On the first axis choose an analytic setting curve of initial tangent $`v_1`$ and integrate the frame equation below. To extend from $k-1$ to $k$ coordinates, solve

```math
B_c(\partial_j q,\partial_k q)=u F_{jk}u^{-1}\quad(1\le j\lt k),
\qquad
\partial_k u=u a_k-\alpha_q(\partial_k q)u .
```

The first equations are linear in $`\partial_k q`$, with the full-row-rank minor just constructed at the origin. Hold any free components of $`\partial_k q`$ constant in chart coordinates at their chosen initial values. The resulting right-hand sides are analytic in $x,q,u$ and the earlier spatial derivatives of $q$ on a small neighborhood. The second equation is tangent to the frame group and can be written in analytic group coordinates. These are first-order Cauchy–Kowalevski systems solved for the new derivatives, with analytic data on $x^k=0$ from the previous step. Shrink the neighborhood as needed. Construction preserves the prescribed first derivatives at the origin.

The frame equation enforces $`b_k=a_k`$. The curvature equations then imply for each $`j\lt k`$

```math
\partial_k(b_j-a_j)+[a_k,b_j-a_j]=0 .
```

The initial difference vanishes by induction, so all earlier equations persist. This proves local equality of the connections, including their transports on every sufficiently small path. The argument adapts the local universal-connection method discussed in [Schlafly, sections 3–4](https://msp.org/pjm/1982/98-1/pjm-v98-n1-p15-s.pdf). It uses a paired block group, a noncompact space of settings and the specific central phase above.

For background on earlier universal constructions see [Massamba and Thompson](https://arxiv.org/abs/math/0311198). Universality of suitable larger connection models is established mathematics. Priority for this particular dimension and comparison law has not been established.

## 5. A spatial snapshot works even without the extra phase

The original law $c=0$ can match **every** analytic connection locally in three dimensions. Here is why the exceptional-set issue disappears. In the [zero-curvature certificate](check_geometry.py) take the first two tangent vectors $v,w$. They satisfy $`B_0(v,w)=0`$. The maps stacked for $v$ and then for $v,w$ have exact ranks 12 and 24 by the [additional check](local_results.txt).

For any $`F_{12}`$ solve $`B_0(v,z)=F_{12}`$. Use $`v_1=v`$ and $`v_2=z+\lambda w`$. This preserves the desired value. A 24-column minor for $`T_2(v,z+\lambda w)`$ is polynomial in $`\lambda`$ with nonzero coefficient of degree 12, given by the corresponding minor for $v,w$. Choose $`\lambda`$ away from its finitely many roots. Now solve for $`v_3`$ to match $`F_{13},F_{23}`$ and apply section 4 with only three axes. There are no further rank requirements. This includes a flat target.

One can even choose the metric model's initial spatial profile to be the resulting analytic setting map on a time slice and specify any analytic velocity. The wave equation then evolves the settings. This argument makes **no promise about the time evolution of the imitated connection**. Across four dimensions the [derivative count](README.md#5-a-restriction-that-survives-over-a-region) rules out generic profiles. Thus the spatial-versus-spacetime distinction is sharp for this law. It presupposes the number of base coordinates and gives no selection rule for nature's dimension.

## 6. What the theorem costs

**Functional dimension.** In a fixed pullback model with $s$ unconstrained scalar setting functions and 12 frame functions, target coefficients through order $k$ number $`48\binom{k+4}{4}`$. Source coefficients number at most $`(s+12)\binom{k+5}{4}`$. If $`s<36`$, the latter is eventually smaller. No such analytic model can realize an open set of arbitrary local connection data. This argument also works for dependence on any fixed finite number of derivatives. The 36-setting construction reaches that lower bound for the stated generic analytic problem. This does not minimize the physical dimension of the Hilbert space or the effort of programming the controls.

**Dynamical restriction.** If the 36 settings must solve the earlier wave equations, only their initial profiles and velocities are free. Even allowing all their derivatives through order $k+1$, the count is at most

```math
36\left[\binom{k+4}{3}+\binom{k+3}{3}\right]+12\binom{k+5}{4}.
```

At large $k$ its leading term is only one quarter of the unrestricted target count. Thus this added phase cannot by itself turn that sigma model into a theory of arbitrary connection fields. Neither count decides the separate question of matching solutions of the Yang–Mills equations, which have restrictions of their own.

**What an experiment measures.** A locally programmed connection and a target field with identical transport produce the same ideal holonomies and path interference on that patch. To tell them apart one needs additional information, for example a dynamical response to a specified disturbance, limits on the accessible settings, or global topology. The construction specifies no gravitational law and no mechanism by which nature would program the detector.

For an explicit test on a solution of the detector equations, see the [two-arm phase comparison](signal.md).

Run **python3 geometry/check_local.py** from the repository root. The code checks the scalar differentials, the rank certificate and the witness triple. The extension to a neighborhood is the analytic argument in sections 3 and 4.
