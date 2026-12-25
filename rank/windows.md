# Where the lower envelope is visible

In the notation of the [envelope calculation](extremes.md) put $r_*=\sqrt{B/A}$ and $c=227r_*/2$. On any full-rank lattice $\Lambda$, for every function $W(R)\to\infty$,
```math
 \lim_{R\to\infty}
 \min_{k\in\Lambda,\,R\le N\le R+W(R)}
 \frac{\kappa(k)^4}{N^6}=4AB .
```
For a **fixed positive width** $W$, there is an exact threshold. For $v=v_\pm=(\sqrt{2},\pm15,0)$ define
```math
 J_v=\{m\in\mathbb R:\ m h_3\in\mathbb Z \text{ for every } h\in\Lambda^* \text{ with } h\cdot v=0\} .
```
The dual here uses integer pairings without a factor of $2\pi$. This closed additive subgroup is $\mathbb R$, $d_v\mathbb Z$ with $0\lt d_v<\infty$, or $\{0\}$. In the first and last cases set $d_v=0$ and $d_v=\infty$ respectively. Indeed, if there is a nonzero constraint on $m$, the subgroup lies in a discrete cyclic group. Define a minimum over an empty window to be infinity. Then the same convergence holds exactly when
```math
 W\ge \min(d_{v_+},d_{v_-}).
```
Almost every rotation of any fixed lattice has threshold zero. For the aligned integer lattice it is one, since $h_3$ ranges over the integers. The infinite threshold also occurs. Take a lattice with basis
```math
 v_+,\quad v_-,\quad e_3+\sqrt2(v_++v_-).
```
For either sign the dual vectors perpendicular to that direction have third components ranging over $\mathbb Z+\sqrt2\mathbb Z$. Thus $J_v=\{0\}$ for both signs. No fixed width suffices, even though every diverging width does.

## Windows that grow arbitrarily slowly

For a fixed vector $w$ and $\epsilon>0$, every real number differs by $O_\epsilon(1)$ from some integer $j$ with $\mathrm{dist}(jw,\Lambda)<\epsilon$. Indeed finitely many integer multiples of $w$ modulo $\Lambda$ form an $\epsilon$-net of their compact orbit closure. Round to the nearest integer and subtract an index from this net.

Set $M=R+\min(\sqrt R,W(R)/2)$. Apply the bounded-gap fact separately to $v_+$ and $e_3$ to find
```math
 q=\sqrt{r_* M}+O_\epsilon(1),\qquad m=M+O_\epsilon(1),\qquad
 k=qv_++me_3+O(\epsilon)\in\Lambda .
```
Then $N=M+O_\epsilon(1)$ lies in the window for all large $R$. For $n=k_3$ we have $q^2/n\to r_*$ and $(225k_1^2-2k_2^2)/\sqrt n=O(\epsilon)$. The squared mismatch term in the envelope proof contributes at most $O(\epsilon^2)$ to $\kappa^2/N^3$ in the limit. For an explicit diagonal limit take tolerances $\epsilon_j\downarrow0$. For each choose increasing cutoffs $R_j\to\infty$ so that for every $R\ge R_j$ the bounded offsets fit in the window and the ratio $q^2/n$ is within $\epsilon_j$ of $r_*$. On $[R_j,R_{j+1})$ use tolerance $\epsilon_j$. The mismatch divided by $\sqrt n$ then tends to zero. The opposite inequality already holds on all real waves.

## Fixed windows

Suppose first that $d_v\le W$ for some sign. Take a smooth nonnegative bump on $\mathbb R^3/\Lambda$ supported inside the $\epsilon/2$ ball about zero, of integral one for normalized volume. Convolve it with its reflection to obtain $f$, supported in the $\epsilon$ ball. Its Fourier coefficients are nonnegative, absolutely summable by repeated integration by parts, and the constant coefficient is one. For $M\in J_v$ and $q_0\in\mathbb R$,
```math
 \frac1T\int_0^T f((q_0+s)v+M e_3)\,ds
 \longrightarrow \sum_{h\in\Lambda^*,\,h\cdot v=0}\widehat f(h)\ge1 .
```
The convergence is uniform in both offsets. Nonresonant frequencies average to zero uniformly term by term, and resonant characters are identically one on the indicated paths. Hence for some $q=q_0+O_\epsilon(1)$ there is $k=qv+Me_3+O(\epsilon)$ in the lattice. Choose $M\in J_v$ in $[R-c,R+W-c]$. To cover even the case of equality in the width bound, move the predicted length $M+c$ into $[R+3\epsilon,R+W-3\epsilon]$ by a signed shift $u$ of magnitude at most $3\epsilon$. Take $q_0=\sqrt{2(c+u)M/227}$. Then
```math
 \|qv+Me_3\|=M+c+u+o(1)
```
as $R\to\infty$ at fixed sufficiently small $\epsilon$. Since $k$ differs from that vector by less than $\epsilon$, the window contains $N$. Now $q^2/k_3=r_*+O(\epsilon)+o(1)$ and the same mismatch bound holds. As above take $\epsilon_j\downarrow0$, with $6\epsilon_j\lt W$. Increase $R_j$ so every length error denoted $o(1)$ is below $\epsilon_j$ for $R\ge R_j$, and likewise for the vanishing error in the ratio. Using $\epsilon_j$ on the successive intervals gives the limiting equality conditions. A fixed nonzero dual vector of a randomly rotated lattice has probability zero of being perpendicular to $v_+$, and there are countably many to consider.

Conversely suppose $W<\min(d_{v_+},d_{v_-})$. Choose $a>0$ small enough that $a+W<\min(d_{v_+},d_{v_-})$. Thus $[a,a+W]$ misses both subgroups since neither has a positive member below its spacing. Pick integers $L_j\to\infty$ with $L_j e_3$ approaching the lattice, using the bounded-gap property. If convergence held on all windows, we could take $N_j\in[L_j+c+a,L_j+c+a+W]$ with the normalized quantity approaching its minimum. Change the overall sign of the frequencies so that $n=k_3>0$. By the equality conditions, $k_1^2/n\to2r_*$, $k_2^2/n\to225r_*$ and $225k_1^2-2k_2^2=o(\sqrt{n})$. Factoring this difference and passing to a subsequence gives $k=qv+ne_3+o(1)$ for real $q$ and one fixed sign. Also $N_j=n+c+o(1)$, so along a further subsequence $n-L_j$ tends to some $m\in[a,a+W]$. For every $h\in\Lambda^*$ orthogonal to $v$, the pairing $h\cdot(k-L_j e_3)$ approaches $m h_3$ and has distance tending to zero from the integers. Thus $m\in J_v$, a contradiction.
