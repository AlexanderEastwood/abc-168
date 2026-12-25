# A cost minimum with two different state updates

[Exact checks](check_partition.py) · [Results](partition_results.txt)

Keep the [energy-conserving detector](conservation.md), assume $[G,P_1]=0$, and impose **separate** conservation of data and detector energy at every time. This holds automatically under total conservation throughout when data energy is scalar. Also require $[Q_i,F]=0$. The initial detector state is pure and may be coherent across energies. The readout is freely chosen subject to that commutation.

Write $W$ for the total blank probability on detector energies of multiplicity one in the entire detector space and $C=1-W$. Assign each simple energy to one of the two readout labels. Let $s_i$ be the total weight assigned to $i$, and define
```math
 m=\min |s_0-s_1|
```
over all assignments. At each simple energy the output is forced to the assigned label independently of the data. This follows from commutation and conservation of the norm in that block. Hence the worst error is at least $(W+m)/2$. A calibrated measurement with $\epsilon<1/2$ is possible **exactly** when
```math
 \epsilon\ge(W+m)/2 .
```
In particular a fully nondegenerate detector cannot do better than a random guess. In the rest of the proof suppose the criterion holds, so $C>0$.

## Minimum for a fixed feasible assignment

An assignment is feasible if both $s_i\le\epsilon$. Define
```math
 \eta_i=(\epsilon-s_{1-i})/C,\quad
 \delta_i=\arcsin\sqrt{\eta_i},\quad D'=\pi/2-\delta_0-\delta_1.
```
Here $\eta_0+\eta_1=(2\epsilon-W)/C<1$ so $D'>0$. Then the attainable minimum is
```math
 TA=Cpq(D')^2 .
```
At every such optimum the unnormalized operation on a data density matrix $\rho$ for outcome $i$ is
```math
 \mathcal I_i(\rho)=s_i\rho+C K_i\rho K_i,\qquad
 K_i=\sqrt{1-\eta_i}\,P_i+\sqrt{\eta_{1-i}}\,P_{1-i}.
```

Indeed restrict the path to the direct sum of degenerate detector energies and normalize the projected blank by $1/\sqrt C$. The worst error allowed in branch $i$ for this problem is $\eta_i$. Contributions to the cost add by orthogonality, and this part has weight $C$. For the normalized blank the angle bound of [the binary proof](action.md) uses $h_i=(\theta_i-\delta_i)_+$, giving $h_0+h_1\ge D'$. The same completed square forces $h_0=pD'$ and $h_1=qD'$ at equality. The projections of the blank on the two readout ranges are then both nonzero. The same equality argument fixes the correct and wrong amplitudes to $\cos\delta_i$ and $\sin\delta_i$ with unchanged data.

To achieve equality choose in **each occupied degenerate block** an orthogonal companion to its normalized blank. Choose the readout at angles $\theta_0=\delta_0+pD'$ and $\theta_1=\delta_1+qD'$ and rotate the two branches towards their corresponding outcomes by $pD'$ and $qD'$ respectively at constant speeds. This respects both conservation laws. Keep the simple blocks stationary, which equality requires since the lower bound exhausts the cost. Tracing out the detector after projection adds the contributions of orthogonal energy blocks, yielding the formula. Both labels have nonzero readout ranges by construction.

## Choosing the assignment

The best assignments minimize $|s_0-s_1|$. Indeed, for fixed $z=\eta_0+\eta_1<1$ maximize $\arcsin\sqrt x+\arcsin\sqrt{z-x}$ on $[0,z]$. The sum is symmetric and strictly increasing on $0\lt x\lt z/2$ since $x(1-x)<(z-x)(1-z+x)$. The case $z=0$ forces exact balance. Thus every most balanced partition is optimal.

**Example.** Use one simple energy of weight $1/4$, one double energy of weight $3/4$, and $\epsilon=1/4$. Both simple-level assignments minimize the motion. They give the same probability for each outcome on every input. Yet if the simple level gives label zero, then $(\eta_0,\eta_1)=(1/3,0)$ and the off-diagonal block $P_0\rho P_1$ of the unnormalized output for label zero has multiplier $1/4$. If the simple level gives label one, the multiplier is $\sqrt3/4$. These differ on coherent input despite the same probabilities. Summing over labels conceals this difference. The separate conservation assumption is essential to this proof. Energy exchange could mix the blocks.

## Exactly when do optimal state updates differ?

Suppose the calibration is feasible. If $m=0$, every minimizing assignment has $s_0=s_1=W/2$, so the formula fixes the conditional operations. For $m>0$ there are exactly **two** optimal instruments. Indeed the two possible pairs of totals are $(a,b)$ and $(b,a)$ with $a>b$, since exchanging labels is allowed. Both give the same answer probabilities on all inputs. Write
```math
 u=(\epsilon-b)/C,\quad v=(\epsilon-a)/C,\quad
 z=\sqrt{u(1-v)}+\sqrt{v(1-u)}.
```
Here $u>v$ and $0\lt z<1$ since $z=\sin(\delta_0+\delta_1)$ and $0<\delta_0+\delta_1<\pi/2$. On $P_0\rho P_1$ the two unnormalized operations for answer zero multiply the input by $a+C\sqrt{v(1-u)}$ and $b+C\sqrt{u(1-v)}$. Their difference is
```math
 C(u-v)(1-1/z)<0.
```
The multipliers for answer one are interchanged, so discarding the answer conceals the difference.

In the example with one simple level, take $G$ scalar. Choose one unit vector $x_i$ in each branch and prepare $(x_0+x_1)/\sqrt2$. Answer zero occurs half the time. Conditional on that answer, the expectation of $|x_0\rangle\langle x_1|+|x_1\rangle\langle x_0|$ is $1/2$ for the first assignment and $\sqrt3/2$ for the other.

Whenever the constrained calibration is feasible, $m\le 2\epsilon-W<1-W=C$. Thus the [signed weight condition](conservation.md) for a readout allowed to mix energies holds. Its construction conserves the two energies separately. Allowing that readout restores the pure minimum and the unique conditional operations. For $W>0$ this minimum is strictly below the commuting readout optimum.

## Which pattern is visible?

The [interactive comparison](https://abc-168.awake-rose-7336.chatgpt.site/#sameanswer) uses these two assignments. The paths correspond to $x_0,x_1$. On input $(x_0+x_1)/\sqrt2$ each answer occurs with probability $1/2$. In trials with answer zero, let $V$ be the expectation just computed. Recombining the paths by projecting onto $(x_0+e^{i\phi}x_1)/\sqrt2$ gives detection probability
```math
 \frac{1+V\cos\phi}{2},\qquad
 V_A=\frac12,\qquad V_B=\frac{\sqrt3}{2}.
```
Conditioning on answer one exchanges these two visibilities. Keeping all trials averages them to $(1+\sqrt3)/4$ in both cases. The two detectors are equally accurate at 75 percent on either definite path. These are predictions of the specified finite model. The joint measurement goal, energy restriction and cost were imposed.
