# What changes if only the average error matters?

[Reproducible examples](check_bayes.py) · [Results](bayes_results.txt) · [Binary experiment](action.md)

For unequal prior probabilities and a positive error budget below the cost-free threshold, the optimal detector makes fewer mistakes on the more common answer. Requiring the same accuracy on every input would select a different measurement.

Use the pure blank, free orthogonal readout, fixed time and mean squared speed of the [many-answer experiment](multiread.md). Take two data branches with positive probabilities $q,p$ summing to one in order $0,1$, and conditional states $\rho_i$ supported on all of $P_i$. Use these same weights in the cost and in the error. Let $e_i$ be the wrong-answer probability for $\rho_i$. Require just
```math
 q e_0+p e_1\le\eta,\qquad 0\le\eta<\min(p,q).
```
For $\eta\ge\min(p,q)$ one can put the blank entirely in the more probable pointer range and stay still.

## Minimum and conditional operations

The optimum and the unique pair of conditional errors are
```math
 \begin{aligned}
 TA_{\min}&=pqD^2,\qquad D=\arccos\sqrt{\frac{\eta(1-\eta)}{pq}},\\
 e_0&=\frac{\eta(p-\eta)}{q(1-2\eta)},\qquad
 e_1=\frac{\eta(q-\eta)}{p(1-2\eta)} .
 \end{aligned}
```
At every minimum, **each** pure input in branch $i$ has error $e_i$. The unnormalized conditional state for answer $i$ and input $Z$ is $K_i Z K_i^*$ with
```math
 K_i=\sqrt{1-e_i}\,P_i+\sqrt{e_{1-i}}\,P_{1-i}.
```

For example $q=2/3$, $p=1/3$, $\eta=1/6$ give errors $1/16$ and $3/8$. Discarding the pointer multiplies the off-diagonal data blocks by $\sqrt{5/8}$. Requiring equal errors of $1/6$ gives only $\sqrt{5/9}$ at the minimum for that different requirement. The larger retained coherence in the first experiment comes with a less reliable answer on the rarer input.

## Proof by purifying each branch

Take a purification $x_i$ of $\rho_i$ with an untouched reference. Concretely, sum the orthonormal eigenvectors with coefficients equal to the square roots of their positive eigenvalues and append mutually orthogonal reference labels. The norm squared of the wrong pointer component is exactly $e_i$ and the path's squared speed equals the branch contribution to the mean before multiplying by its prior.

Put $\delta_i=\arcsin\sqrt{e_i}$, $W=\delta_0+\delta_1$. Since $e_0+e_1\le\eta/\min(p,q)<1$, we have $W<\pi/2$. The two pointer angles $\theta_i=\arccos\|Q_i b\|$ sum to $\pi/2$. Applying the [sphere bound](action.md#proof) to the purifications gives, with $h_i=(\theta_i-\delta_i)_+$,
```math
 TA\ge qh_0^2+ph_1^2\ge pq(h_0+h_1)^2\ge pq(\pi/2-W)^2 .
```
Write $z=q e_0+p e_1$. Squaring the angle addition formula and collecting terms gives the identity
```math
 z(1-z)-pq\sin^2 W
 =\left(q\sqrt{e_0(1-e_0)}-p\sqrt{e_1(1-e_1)}\right)^2.
```
Consequently $pq\sin^2 W\le z(1-z)\le\eta(1-\eta)$ and $W\le\pi/2-D$. Equality requires $z=\eta$ and a zero square. With $u=q e_0$, $v=p e_1$, these conditions read
```math
 u+v=\eta,\qquad u(q-u)=v(p-v).
```
Substitution gives $u(1-2\eta)=\eta(p-\eta)$, yielding exactly the displayed errors. Both are nonnegative, and their weighted mean $\eta<\min(p,q)$ guarantees their sum is less than one. Hence these values attain the upper bound on $W$.

Choose the readout orientation with $\theta_0=\delta_0+pD$ and $\theta_1=\delta_1+qD$. The controlled rotations through $pD$ and $qD$ toward the respective answers at constant speeds attain equality. Conversely the completed square forces exactly these angles, strictly between zero and $\pi/2$. The two Cauchy–Schwarz equalities for each purified input force its endpoint to be
```math
 x_i\otimes\left(\sqrt{1-e_i}\,a_i+\sqrt{e_i}\,a_{1-i}\right),
 \qquad a_i=Q_i b/\|Q_i b\|.
```
Equating the coefficients of the untouched reference labels gives the same pointer state and unchanged data on each eigenvector of $\rho_i$ in its support. Linearity establishes the conditional operations on arbitrary data inputs. Finally the overlap of the two pointer states is $\sin W=\sqrt{\eta(1-\eta)/(pq)}$, giving the stated coherence factors.

The relation between pointer overlap and optimal error coincides with the two pure state discrimination formula, for example [equation 27 at dimension one](https://arxiv.org/pdf/quant-ph/0403124#page=4). Here the optimization includes the motion creating those two pointer states. In particular a single **average** error bound and a bound for **every** input need not select the same conditional operations.
