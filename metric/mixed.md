# How much room does a mixed detector need?

[Exact examples](check_mixed.py) · [Output](mixed_results.txt) · [Pure detector and cost](action.md)

A detector may begin with uncertainty about its internal state. If that state has rank $r$, the lowest cost from the pure binary experiment is attainable precisely when **each answer has at least $r$ available pointer dimensions**. With a freely chosen projective readout the total threshold is $2r$. The selected operation on the data is unchanged. A smaller detector can sometimes give perfectly correct answers, at a higher cost and with unavoidable changes to the data.

## What counts as a resource

Use two complementary data projectors $P_i$ with ranks $d_i>0$ on a space of dimension $d$. Set $p_i=d_i/d$. The pointer has dimension $m$, initial density matrix $B$ independent of the data, support $S$ of dimension $r$, and complementary orthogonal outcome projectors $Q_i$ of prescribed ranks $m_i$. Their orientation is free. There is no auxiliary system accessible to the dynamics. Require the correct answer with probability at least $1-\epsilon$ on each pure input in the corresponding data subspace, with $0\le\epsilon<1/2$. This is averaged over the initial pointer state. For a joint unitary path $U$ starting at identity with generator $H$ use the same mean squared speed,
```math
 A=\int_0^T\operatorname{tr}\big[H(t)^2 U(t)(I/d\otimes B)U(t)^*\big]dt.
```
The clock, question, calibration requirement and cost are imposed. No conservation law or additional control restriction is assumed.

## Sharp cost threshold

Let $\delta=\arcsin\sqrt\epsilon$ and $D=\pi/2-2\delta$. Then
```math
 TA\ge p_0p_1D^2.
```
Purify $B$ to a unit vector $b$ in the pointer times an inaccessible reference space. Replace $U,H,Q_i$ by their tensor products with the reference identity. The cost and calibration constraints are unchanged. The [unit sphere proof](action.md#proof) applies with $\cos\theta_i=\|Q_i b\|$ and $\theta_0+\theta_1=\pi/2$. Indeed the two orthogonal final components have norms $\cos v,\sin v$ for $0\le v\le\delta$. Cauchy–Schwarz against the corresponding initial components gives the same lower bound $(\theta_i-\delta)_+$ on each traveled angle, even when the pointer sectors are degenerate.

Equality requires $\theta_i=\delta+p_{1-i}D$, strictly between $\delta$ and $\pi/2$. Each nonzero final component is a positive multiple of its initial projection. Thus for every $x\in\operatorname{ran}P_i$,
```math
 U(T)(x\otimes b)=x\otimes(\cos\delta\,a_i+\sin\delta\,a_{1-i}),
 \qquad a_j=Q_jb/\cos\theta_j .
```
Since $a_0,a_1$ are fixed orthonormal vectors, conditioning on outcome $i$ gives the unnormalized data state $K_i\rho K_i^*$ with $K_i=\cos\delta\,P_i+\sin\delta\,P_{1-i}$. The inaccessible reference cannot distinguish different data inputs yielding the same outcome in this formula.

Expand $b=\sum_{j=1}^r\sqrt{\lambda_j}w_j\otimes f_j$ in orthonormal eigenvectors $w_j$ for the positive eigenvalues of $B$ and orthonormal reference vectors $f_j$. Equating coefficients shows that the **physical** unitary acts on $x\otimes w$ for any $w\in S$ as $x\otimes L_iw$ with
```math
 L_i=\frac{\cos\delta}{\cos\theta_i}Q_i+
      \frac{\sin\delta}{\sin\theta_i}Q_{1-i}.
```
The two coefficients are strictly above and below one respectively. Since $L_i$ is isometric on $S$, for each $w\in S$,
```math
 \|Q_i w\|^2=\cos^2\theta_i\,\|w\|^2.
```
Consequently $Q_i$ embeds $S$ up to scale and $m_i\ge r$ for both answers.

Conversely, when both ranks suffice choose orthonormal pairs $a_{0j},a_{1j}$ in mutually orthogonal planes so that $w_j=\cos\theta_0\,a_{0j}+\cos\theta_1\,a_{1j}$. This takes one extra orthogonal vector per $w_j$ from $S^\perp$. Put each $a_{ij}$ in the pointer sector for answer $i$ and fill any remaining dimensions arbitrarily. In every plane use the two branch-controlled rotations from the pure detector proof. They attain the bound for every eigenvector at once, and commute with any data controls preserving the two branches, given trivial pointer action.

## A positive penalty for missing dimensions

Order $\lambda_1\ge\cdots\ge\lambda_r>0$ and set $b_i=\sum_{j>m_i}\lambda_j$ with empty sum zero. For the excess $e=TA-p_0p_1D^2$ put $M=\min(p_0,p_1)D$, $s=\sin(\delta+M/2)$. Then
```math
 e\ge\min\left\{M^2/4,\ \frac{s}{\cos\delta}
  \left(1-\frac{\sin\delta}{s}\right)^2\sum_i p_i b_i\right\}.
```
Suppose $e\lt M^2/4$. The [stability proof](action.md#how-sensitive-is-the-conclusion) on the purification gives $\theta_i\ge\delta+M/2$ and a mean squared endpoint error at most $e\cos\delta/s$ relative to the stated target with the actual $a_j$. The proof only uses orthogonal component bounds, so arbitrary ranks are allowed. For one unit input $x$ in branch $i$ the squared error is
```math
 \sum_j\lambda_j\|R_iw_j\|^2,\qquad
 R_iw=U(T)(x\otimes w)-x\otimes L_iw,
```
with $L_i$ now formed from the actual angles. On $S\cap\ker Q_i$ the reverse triangle inequality gives $\|R_iw\|\ge(1-\sin\delta/s)\|w\|$. This subspace has dimension at least $r-m_i$. Hence $R_i^*R_i$ on $S$ has at least $r-m_i$ eigenvalues at least $(1-\sin\delta/s)^2$ by the min-max principle. The weight of $B$ on any such spectral subspace is at least $b_i$, by expanding its projection in the eigenbasis of $B$ and assigning the required trace to the smallest weights first. Averaging over the data gives the bound. It is strictly positive at fixed deficient spectrum, with no claim that the penalty is optimal.

## Perfect answers with a smaller pointer

Exact calibration alone is possible precisely when $d_i r\le d m_i$ for each $i$. Positivity of the eigenweights requires the unitary to send $\operatorname{ran}P_i\otimes S$ into the full data space times $\operatorname{ran}Q_i$. The dimensions suffice since the two targets are orthogonal, so these isometries extend to a unitary and a finite-dimensional unitary admits a smooth path from identity. If calibration must also be repeatable with a fresh pointer, the target must instead lie in $\operatorname{ran}P_i\otimes\operatorname{ran}Q_i$, forcing $r\le m_i$. The rotation construction suffices.

There is a sharp cost when $B=I/m$. Exact feasibility forces $m_i/m=p_i$ by summing the dimension constraints. In this case
```math
 \min TA=\frac{\pi^2}{4}(1-\textstyle\sum_i p_i^2).
```
Every basis state of block $P_i\otimes Q_j$ with $j\ne i$ must end orthogonal to itself, requiring an angle at least $\pi/2$. Such states constitute the fraction $1-\sum_i p_i^2$ of the uniformly weighted basis. Hold matched blocks fixed and rotate each mismatched block into its transposed partner through a right angle at constant speed using paired bases. Their dimensions $d_i m_j=d_jm_i$ agree. This proves the formula, even for any finite number of nonzero outcomes.

In the binary case this is **twice** the pure cost at zero error. Every minimizer fixes matched blocks pointwise since no cost remains for them. Mismatched inputs with data label $i$ must therefore end in the opposite data branch since their output pointer label must be $i$ and the matched block is already occupied. Measuring the data again gives the original answer with probability exactly $p_i$. For a maximally mixed two-state detector and equal data ranks the first answer is perfect and the second agrees only half the time. Information survives in the joint system.

## Interpolating between clean and fully mixed

Suppose $B$ is uniform on its rank-$`r`$ support and calibration is exact. Keep $r\le m$, freely oriented readout at fixed ranks, and no conservation constraint. Exact calibration still requires $d_i r\le d m_i$ for both labels. Set $h_i=\max(0,r-m_i)$. Then
```math
 TA\ge \frac{\pi^2}{4}\left(p_0p_1+\frac{p_0^2h_0+p_1^2h_1}{r}\right).
```
There is a path attaining this lower bound if and only if $d_0h_0=d_1h_1$. This includes equal data ranks with equal pointer ranks for every support dimension.

Choose an orthonormal basis of $S$ diagonalizing the compression of $Q_0$ to $S$, hence also that of $Q_1$. The $Q_i$ projections of distinct basis vectors are orthogonal. For a basis vector $w$ define $\cos\theta=\|Q_0 w\|$ with $0\le\theta\le\pi/2$. Exact calibration applies to each basis vector separately. Its mean squared angular travel is at least
```math
 p_0\theta^2+p_1(\pi/2-\theta)^2
 =p_0p_1\pi^2/4+(\theta-p_1\pi/2)^2.
```
For each $i$ there are at least $h_i$ basis vectors with $Q_iw=0$. These add $p_i^2\pi^2/4$ each above the baseline. Averaging proves the bound. Equality requires exactly $h_i$ of each kind and all remaining $l=r-h_0-h_1$ basis vectors at the interior optimum $\theta=p_1\pi/2$.

For necessity suppose equality holds, and take any $i$ with $h_i>0$. Write $j=1-i$. The $d_i h_i$ basis inputs from data branch $i$ whose pointer lies in $\ker Q_i$ must each move along a constant-speed right angle arc from the input $y$ to an endpoint $z$ in pointer sector $i$. Every other input in branch $i$ ends at its normalized projection to this sector by Cauchy–Schwarz equality. These other endpoints fill all of $P_i\otimes Q_i$ since $r-h_i=m_i$. Therefore $z$ has data in branch $j$.

Now consider inputs from branch $j$ with the $l$ interior pointer vectors. Their unique shortest arcs stay in branch $j$, and at intermediate times their pointer components in sector $i$ are nonzero multiples of the respective $Q_iw$. They are orthogonal to $y$ by their data label and to the moving combination of $y$ and $z$ by unitarity. Therefore $z$ is orthogonal to every such branch-$`j`$ projection. This leaves at most $d_j(m_i-l)=d_jh_j$ dimensions for the $d_i h_i$ orthonormal endpoints $z$. Applying the inequality to both labels gives the required balance.

Conversely, assign $h_i$ vectors of $S$ wholly to sector $1-i$ for each $i$, and use the pure optimum on $l$ orthogonal planes for the rest. There is space because sector $i$ needs $h_{1-i}+l=r-h_i\le m_i$ directions. Keep correctly aligned inputs fixed. Pair up the two kinds of wrongly aligned inputs, of equal dimensions by balance, and exchange them by simultaneous constant-speed right angle rotations. The independent interior and aligned parts attain their respective lower bounds.

When some $h_i>0$ these exact measurements cannot be repeatable with the same fresh blank. See also the [separate threshold with a conserved quantity](exchange.md).
