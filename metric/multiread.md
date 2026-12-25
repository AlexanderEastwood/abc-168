# What if the detector has many answers?

[Binary case](action.md) · [Exact examples](check_multiread.py) · [Results](multiread_results.txt)

For a pure blank and a freely oriented projective readout, the minimum squared speed selects a unique conditional state rule for any finite number of answers. The rule at **zero error** is projection. With at least three answers and **positive error**, changing the input weights generally changes the selected measurement. A symmetry of the whole apparatus can remove that dependence.

## Which problem is minimized?

Use the binary note’s finite spaces, fixed time $T$, preparation $Jx=x\otimes b$, piecewise smooth joint motion $U$ starting at identity and generator $H$. Take $m\ge2$ nonzero orthogonal data projections $P_i$ summing to identity and positive probabilities $p_i$ summing to one. On branch $i$ use a density matrix $\rho_i$ with support exactly $P_i$. Put
```math
 \rho=\sum_i p_i\rho_i,\qquad
 A=\int_0^T\|H(t)U(t)J\rho^{1/2}\|_{\rm HS}^2\,dt .
```
The maximally mixed data input is a special case. There are $m$ nonzero orthogonal pointer projections $Q_i$ summing to identity. Their ranks can be prescribed. Their orientation relative to $b$ is free. Require probability at least $1-\epsilon$ of answer $i$ for every unit input in $P_i$, where $0\le\epsilon<1-1/m$ and $\delta=\arcsin\sqrt\epsilon$.

## The solution

There is exactly one probability vector $s$ with $0\lt s_i<1-\epsilon$ such that, writing $\theta_i=\arccos\sqrt{s_i}$, the following quantities are equal for all $i$.
```math
 p_i\frac{2(\theta_i-\delta)}{\sin(2\theta_i)} .
```
At every minimum $\|Q_i b\|^2=s_i$ and $TA=\sum_i p_i(\theta_i-\delta)^2$. The unnormalized conditional state for input $Z$ and answer $j$ is $K_j Z K_j^*$ with
```math
 \boxed{K_j=\sqrt{1-\epsilon}\,P_j+
 \sqrt\epsilon\sum_{i\ne j}\sqrt{\frac{s_j}{1-s_i}}\,P_i.}
```
In particular each $K_j$ is the positive square root of its effect. Increasing the dimension of a pointer subspace cannot lower the optimum. This establishes uniqueness of the conditional operations. Pointer coordinates and motion outside the prepared subspace can still vary.

## Proof

For a candidate blank distribution $s_i=\|Q_i b\|^2$, the [sphere bound](action.md#proof) with pointer components $Q_i$ and $I-Q_i$ applies to each eigenvector of $\rho_i$. Thus
```math
 TA\ge\sum_i p_i f(s_i),\qquad
 f(s)=(\arccos\sqrt s-\delta)_+^2 .
```
Every probability vector occurs by orienting the readout subspaces. On $0\lt s<1-\epsilon$ put $\theta=\arccos\sqrt s$. Then
```math
 f'(s)=\frac{-2(\theta-\delta)}{\sin 2\theta},\qquad
 f''(s)=2\frac{\sin 2\theta-2(\theta-\delta)\cos 2\theta}{\sin^3 2\theta}>0.
```
The numerator inside the fraction starts at $\sin 2\delta$ when $\theta=\delta$ and has derivative $4(\theta-\delta)\sin 2\theta>0$. The function is convex, joining the flat part with zero slope when $\delta>0$. Its right slope at zero is negative infinity. The continuous objective attains a minimum on the simplex. No coordinate can vanish, since transferring a little mass to it from a positive coordinate would improve the value. No coordinate can reach or exceed $1-\epsilon$ either. For $\delta>0$ its marginal cost would vanish while some other coordinate lies strictly below that level, and for $\delta=0$ positivity excludes a unit coordinate. Strict convexity in the remaining region gives uniqueness, and equal marginal derivatives give precisely the displayed equations.

Put $a_i=Q_i b/\sqrt{s_i}$ and $c_i=(I-Q_i)b/\sqrt{1-s_i}$. At equality each eigenvector $x$ of $\rho_i$ in its support attains its own distance bound, since all weights are positive. The two Cauchy–Schwarz equalities for the correct and wrong subspaces force the endpoint to be $x\otimes(\cos\delta\,a_i+\sin\delta\,c_i)$. The path is the shorter great-circle arc traversed at constant speed. Conversely rotate the pointer in the real plane of $a_i,c_i$ by $\theta_i-\delta$ toward $a_i$ on data branch $i$, extending each rotation complex linearly and by identity on the orthogonal complement. This time-independent controlled rotation attains the lower bound. Expanding $c_i$ in the other $a_j$ gives the asserted $K_j$ by linearity, including when $Q_j$ has rank greater than one.

## What chooses the error pattern?

* For the integrated squared operator norm on prepared inputs the optimum multiplied by $T$ is $(\arccos(1/\sqrt m)-\delta)^2$. The smallest $s_i$ is at most $1/m$, so the largest individual bound forces this value. Equal masses attain it with the same controlled rotations. At optimum every input in each branch must saturate the bound, giving the formula with $s_i=1/m$.
* When $m\ge3$ and $\epsilon>0$, the ratio of the probabilities of wrong answers $j,k$ on a third branch is $s_j/s_k$. Hence the instrument recovers the entire vector $s$, and under the unrestricted mean cost the marginal equations then recover the priors. For example $m=3$, $\epsilon=1/4$ and priors proportional to $(4,\sqrt3,\sqrt3)$ give $s=(1/2,1/4,1/4)$. On branch two the wrong answers one and three have probabilities $1/6$ and $1/12$. Equal priors instead give $1/8$ each.
* Suppose controls permute the $P_i$ transitively, the pointer moves by the same label permutations on the $Q_i$, and the blank is invariant. Then the $s_i$ must be equal even with unequal priors. This is a constrained problem. It is realized with the standard permutation pointer and uniform blank. Both $a_i$ and $c_i$ transform by relabeling and every angle is equal. Consequently the controlled motion commutes with the simultaneous action and reaches the constrained lower bound for any priors. The same construction works for any prescribed action by label permutations when the priors are uniform, without needing transitivity.

## A comparison with arithmetic records

A [local detector chain](localread.md) tests which physical restrictions make the cost grow. A separate [covariance calculation](orbit448.md) counts occupied energies when the measuring apparatus transforms with the controls.

Use as distinct data branches the direction summaries from the [independent](cost.md) or [overlapping](overlap.md) controls. Their permutations can also act on a pointer with one basis vector per summary. Uniform branch weights suffice. For $m=8^n$ independent summary values or $m=8^k$ values from a choice of $k$ retained types, at zero error,
```math
 T A_{\min}=\arccos^2(1/\sqrt m)<\pi^2/4,
 \qquad w=\tfrac32\log_2 m .
```
The first cost stays bounded for growing $m$ while the second grows without bound. The first permits arbitrary joint Hamiltonians and an increasingly large pointer. The second is the unit-equilateral shared-index target value in [arithmetic tensor geometry](https://github.com/openai/math/blob/main/preprints/Arithmetic-tensor-geometry-December-11-2026/build/main.tex#L175-L204). The two costs concern distinct tasks. No conversion of one into an energy, causal speed or gravity law follows. The case $m=1$ is trivial.

For context, [Fung and Chau](https://arxiv.org/pdf/1402.5025) study time and energy costs of implementing quantum measurements. The cost here integrates squared speed on the evolving prepared inputs. No priority claim is made. The [average-error variant](bayes.md) changes the calibration criterion. The [mixed detector](mixed.md) and [conservation](exchange.md) results change the available resources.
