# When minimizing the motion selects the measurement

[Exact sample checks](check_action.py) · [Output](action_results.txt) · [Counterexample with fixed readout](fast.md)

Calibration specifies which question to answer. Can a separate principle determine how much the detector changes the data? In a binary experiment a minimum mean squared speed gives a unique answer on the prepared inputs, even with a tolerance for readout errors.

**Where the result stops.** This theorem gives the readout basis complete freedom and imposes no conservation law. If the detector must also conserve energy, even the cheapest perfectly repeatable measurement can have [different conditional outputs](exchange.md#perfect-answers-can-conceal-different-data-changes). If the detector starts in a [mixed state](mixed.md), reaching the minimum can require more room. The [many-answer theorem](multiread.md) treats additional outcomes. A [single mean error budget](bayes.md) changes how errors are allocated.

## Experiment and cost

Take complementary nonzero orthogonal projectors $P_0,P_1$ on a data space of dimension $d$. Write $p=\operatorname{rank}(P_1)/d$ and $q=1-p$. For antisymmetric exchange of two four-component spins this gives $p=6/16=3/8$. Prepare a qubit in a fixed unit vector $b$, so $Jx=x\otimes b$. Let $U(0)=I$, $\dot U=-iHU$ with a self-adjoint generator, and fix $T>0$. Allow piecewise smooth unitary paths. Choose any orthonormal readout basis $a_0,a_1$. Every unit vector $x$ in the range of $P_i$ must give outcome $i$ with probability at least $1-\epsilon$, where $0\le\epsilon<1/2$. We impose no prior condition on the returned data.

Define
```math
 A=\frac1d\int_0^T\|H(t)U(t)J\|_{\mathrm{HS}}^2\,dt,
 \qquad \delta=\arcsin\sqrt\epsilon,\qquad D=\pi/2-2\delta .
```
This cost uses the mean second moment of the generator on the evolving, initially blank subspace. It counts phase motion. It is an added design principle, with $\hbar=1$.

**Minimum and equality.** The minimum is $pqD^2/T$. For every minimizer, phase the basis vectors to make $\langle a_i,b\rangle$ real positive. The entire action on prepared inputs is then
```math
 U(t)Jx=\sum_{i=0}^1 P_i x\otimes
 \left[\cos u_i(t)\,a_i+\sin u_i(t)\,a_{1-i}\right],
 \qquad
 u_i(t)=\delta+(1-t/T)\alpha_i,
 \qquad(\alpha_0,\alpha_1)=(pD,qD).
```
The choice of orthogonal direction to $b$ including its phase is free. The conditioned operation before normalization is
```math
 K_i=\sqrt{1-\epsilon}\,P_i+\sqrt\epsilon\,P_{1-i}.
```
These positive operators are the square roots of the effects $K_i^* K_i$. At zero error this is the [Lüders projection rule](https://arxiv.org/pdf/quant-ph/0403007v2#page=3). Specifically a density matrix $\rho$ gives unnormalized conditional state $K_i\rho K_i^*$, with trace equal to the probability of that outcome. At positive error it allows a noisy record without any additional rotation within either eigenspace. Superpositions can still become entangled with the pointer. Discarding the pointer multiplies off-diagonal blocks by $2\sqrt{\epsilon(1-\epsilon)}$. Full joint evolution is reversible.

**Two paths.** In the [interactive example](https://abc-168.awake-rose-7336.chatgpt.site/#readout), use one state for each path and start with equal amplitudes. After ignoring the pointer the two diagonal entries of the density matrix are $1/2$ and both off-diagonal entries equal $V/2$, where $V=2\sqrt{\epsilon(1-\epsilon)}$. The probability of projecting onto $(|0\rangle+e^{i\phi}|1\rangle)/\sqrt2$ is $(1+V\cos\phi)/2$. At 90 percent correct path guesses the interference visibility is 60 percent. This comparison assumes ideal recombination and no discarded trials.

## Proof

Put $\theta_i=\arccos |\langle a_i,b\rangle|$, so $\theta_0+\theta_1=\pi/2$. For a unit input $x$ from branch $i$, let $\psi(t)=U(t)Jx$. The norms of its final two pointer components in order $i,1-i$ are $\cos v,\sin v$ for $0\le v\le\delta$. By Cauchy–Schwarz,
```math
 \operatorname{Re}\langle\psi(0),\psi(T)\rangle
 \le\cos(\theta_i-v)\le \cos h_i,\qquad h_i=(\theta_i-\delta)_+ .
```
View the complex unit sphere as a real unit sphere. The curve length is at least the angle between its endpoints, as in the [sphere argument](fast.md#a-clock-dependent-interaction-cannot-beat-this-time). Thus $T\int\|\dot\psi\|^2\,dt\ge h_i^2$. Averaging in an orthonormal basis adapted to the two branches gives
```math
 TA\ge qh_0^2+ph_1^2
 =pq(h_0+h_1)^2+(qh_0-ph_1)^2\ge pqD^2.
```
Equality requires $h_0=pD$, $h_1=qD$, both strictly positive. Therefore both blank components are nonzero and each $\theta_i$ is strictly between $\delta$ and $\pi/2$. Every basis input saturates its distance bound. The terminal angle requires $v=\delta$ and every nonzero pointer component must be a positive multiple of $x$ in the chosen phases. The unique minimizing path is the shorter great-circle arc at constant speed. Linearity gives the formula on the whole prepared space.

Conversely choose a basis at these angles from $b$ and use opposite real plane rotations on the two branches, through angles $pDt/T$ and $qDt/T$. These extend the stated motion to a unitary and commute with every data symmetry commuting with $P_1$ when the pointer is trivial under the symmetry. Thus imposing that symmetry does not raise the cost.

## How sensitive is the conclusion?

* With the worst-case cost $A_{\mathrm{op}}=\int_0^T\|H(t)U(t)J\|_{\mathrm{op}}^2\,dt$ the bound is $TA_{\mathrm{op}}\ge\max_i h_i^2\ge D^2/4$. Equality forces $h_0=h_1=D/2$. All inputs in each branch then saturate their individual bounds. Opposite equal rotations attain this value. The instrument is unchanged, but now the blank bisects the readout axes. The same proof applies with the full operator norm of $H(t)$.
* For the mean cost put $e=TA-pqD^2$ and suppose $e<\min(p,q)^2D^2$. Then both $h_i>0$, since a zero would cost at least $\min(p,q)D^2$ in total. So both $h_i=\theta_i-\delta$ and $h_0+h_1=D$ exactly. The completed square gives $|h_i-\alpha_i|\le\sqrt e$. For the actual readout basis let $F x=\sum_i P_i x\otimes (\cos\delta\,a_i+\sin\delta\,a_{1-i})$. One has
```math
 \frac1d\|U(T)J-F\|_{\mathrm{HS}}^2
 \le\frac{e\cos\delta}{\sin(\delta+\min(p,q)D-\sqrt e)} .
```
Indeed for a basis input in branch $i$, write $Jx=c_iFx+s_i x\otimes a_{1-i}$ with $c_i=\cos\theta_i/\cos\delta>0$ and $s_i=\sin h_i/\cos\delta>0$. The wrong component has norm at most $\sin\delta$. Hence
```math
 c_i\|\psi(T)-Fx\|^2\le 2\big(\cos h_i-\operatorname{Re}\langle Jx,\psi(T)\rangle\big)
 \le T\int_0^T\|\dot\psi\|^2\,dt-h_i^2 ,
```
where $2(\cos h_i-\cos w)\le w^2-h_i^2$ for endpoint angle $w\ge h_i$. Average and use $\cos\theta_i=\sin\theta_{1-i}$. This is a mean-square statement only.

## Which physical inputs matter?

The phase convention for the energy origin can be removed. Write $\rho_t=U(t)JJ^*U(t)^*/d$ and replace the integrand in $A$ by
```math
 \operatorname{tr}(\rho_t H^2)-\operatorname{tr}(\rho_t H)^2.
```
Multiplying $U(t)$ by $\exp(i\int_0^t\operatorname{tr}(\rho_s H(s))\,ds)$ subtracts the mean energy from its generator, reducing this cost to the previous one for the rephased motion. The minimizing rotations already have zero mean generator. The instrument therefore stays the same, with one common phase now free along the path. Subtracting the mean **separately for each input** would be a different criterion and could leave relative phases free.

For the two four-component spin factors in the [jointly controlled device](fast.md), an exact readout moves the two branches by $3\pi/16$ and $5\pi/16$ under the mean cost. A worst-case bound $\|H\|\le g$ allows exact readout in $\pi/(4g)$ with a freely chosen basis, since $TA_{\rm op}\le g^2T^2$ and equal rotations attain equality. The [fixed blank as one outcome](fast.md) instead requires $\pi/(2g)$ and permits different returned data even at optimum. The arithmetic cycle projector in the independent example has $p=1/3$ and gives the same conditional rule with different angles.

The mean cost constrains the evolution only on the blank inputs. For instance, right-compose the minimizing path with any unitary path starting at identity and fixing the prepared subspace pointwise. In the unrestricted time-dependent problem the cost and measurement are identical. For a **time-independent** generator and fixed optimizing basis the prepared trajectories do fix the entire generator in this two-level model. Their derivatives at zero fix its action on $x\otimes b$. Second derivatives determine its action on the first derivatives, which span the orthogonal pointer copy since both rotation speeds are nonzero.

The rule does not choose the observable, the distribution of inputs, the cost, the clock or the microscopic Hamiltonian outside the prepared subspace. A readout basis fixed in advance with the blank itself as one outcome changes the proof. At zero error the opposite branch must travel through a right angle, and its returned data need no longer be unique. The argument derives neither an individual random outcome nor a spacetime equation.

The projection rule and control by shortest paths have a long history. For related work on a different feedback problem see [Jacobs, Wang and Wiseman](https://arxiv.org/abs/1211.1724). No priority claim is made here. The finite checks exercise the cost algebra and the spin example. The statement for all unitary paths uses the proof above.
