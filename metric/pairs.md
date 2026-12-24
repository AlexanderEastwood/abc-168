# Two paths with no absolute phase calibration

If the outgoing spins are discarded and **each particle** picks up a fresh unobserved independent uniform relative phase, the [path readout](discard.md) contains no information about the motion. Averaging kills every off-diagonal path entry. The diagonal is unchanged by the field even with entangled inputs and quantum memory.

Change just one assumption. Let **two particles at a time** have the same unknown relative phase. The phases may change arbitrarily between pairs. The motion becomes readable, even if the phases are never measured. With no other noise the ideal precision exponent returns.

This is an application of the familiar protection against common phase noise in [differential interferometry](https://arxiv.org/abs/1409.1703). The result below concerns sharp precision for the two prescribed null-wave profiles with extra independent path markers.

## 1. Pair model

Use the [discarded-spin experiment](discard.md). A call now uses two distinguishable particles simultaneously on the same pair of arms $U,V$ with no operation between them. On each particle path label 1 also acquires the same unknown factor $`e^{i\psi}`$ relative to label 0. Each particle has a separate inaccessible marker with real overlap $`\rho`$. All outgoing spins are discarded. The path registers remain available. Entanglement, memory and classically adaptive arm selection between calls are allowed. The input and output apparatus can coherently prepare and compare the two path strings $01,10$. This still requires control of their relative phase in the apparatus.

With $N$ passages let $`M=\lfloor N/2\rfloor\ge1`$ and $`\lambda=\rho^2`$. Under the same frame and repeatability conditions, the minimax root-mean-square error for the profile value, including worst case over unknown phase sequences, has order

```math
\boxed{
\left[\min\left\{1,\max\left\{\frac1M,
\sqrt{\frac{1-\lambda^2}{M\lambda^2}}\right\}\right\}\right]^{s/(s+2+r)}
}.
```

At $`\lambda=0`$ take the bracket as one. In particular the low-visibility consistency condition becomes $`N\rho^4\to\infty`$. For example with $`\rho=N^{-1/3}`$ the calibrated single-particle model allows consistency, while the unknown pair-phase model does not.

## 2. How to read the signal

Use the two-dimensional space with basis $`|01\rangle,|10\rangle`$. Both states acquire $`e^{i\psi}`$. This common factor disappears, and the overlap of their product markers is $`\lambda`$. Put $`G=U^\dagger V=tI+i v\cdot\sigma`$ as in [the single-particle proof](discard.md). The relative operator on the two input spins is

```math
(U\otimes V)^\dagger(V\otimes U)=G\otimes G^\dagger .
```

Restrict to the [short comparisons](spins.md) with $`t\ge1/2`$. Prepare an equal superposition of the two path strings. Three spin choices suffice.

* With two independent maximally mixed spins the logical $X$ mean is $`\lambda t^2`$. At low visibility use this instead of $`\rho t`$. Divide by the estimated or known $`\lambda`$, clip to $[1/4,1]$ and take the square root.
* With the first spin along a source axis $n$ and the second maximally mixed, the logical $Y$ mean is $`\lambda t(n\cdot v)`$. For $`\lambda\ge1/4`$ this measures a vector parallel to $v$ with multiplier at least $1/8$. The direction estimate from three axes and its fourth-moment bound therefore still work.
* With opposite pure directions $n,-n$, the multiplier on the logical $10$ matrix entry is $`\lambda z^2`$ where $`z=t+i n\cdot v`$. Two complementary path strings across $k$ pairs now give $`(\lambda z^2)^k`$. Run the [dyadic phase procedure](discard.md) for $`2\arg z`$ modulo $`2\pi`$. Its visibility defect from spin misalignment is $`1-|z|^2=|n\times v|^2`$, with the same mean-square order as before. Apply the function $`\theta\mapsto|\cos(\theta/2)|`$, Lipschitz on the circle. Its value at the true doubled phase differs from $t$ by at most $`1-|z|`$.

If the overlap is unknown, the identical-arm calibration in the logical basis has minus probability $`(1-\lambda)/2`$. The [adaptive pilot proof](discard.md) and its bounds apply with $`\lambda`$ in place of $`\rho`$, since the changes in the three estimates only affect constants. The entire construction is independent of the common phase in every pair.

## 3. Why more general preparations cannot do better

Average over independent uniform common phases, one per pair. Worst-case mean-square risk is at least this average. The phase average removes coherences between subspaces with different numbers of path labels equal to 1. The zero and two subspaces each have only one path string. On either, the spins are unitarily transported and traced out, giving a field-independent output.

The remaining subspace with a single 1 is exactly the [two-label channel](discard.md) with four-dimensional input spin, unitaries $`U\otimes V,V\otimes U`$ and marker overlap $`\lambda`$. A common frame change acts on the two spins together. If the arm perturbations in the two-input comparison are bounded by $`\Delta`$, the tensor products differ by at most $`2\Delta`$ by telescoping. The marker compression bound only used operator norms and works in any spin dimension. One can purify the phase-averaged channel by copying the number of 1s to an inaccessible flag, taking identical dilations on the field-independent branches, and using that compression on the remaining branch. The cross product of the isometries is block diagonal and the bound is unchanged. The same adaptive testing lower bound follows with $M$ calls and visibility $`\lambda`$.

The same conclusion holds for independent uniform common phases plus an extra independent random phase difference within each pair whose mean complex exponential is a real $`c\in[0,1]`$. Assume these differences are independent across pairs and of the common phases and markers. In the surviving two-label channel the multiplier becomes $`\lambda=c\rho^2`$ and every other branch stays field independent. The result uses this effective $`\lambda`$ throughout.

## 4. Reproduction

Run `python3 -I -B metric/check_pairs.py` for [path and marker identities](check_pairs.py) and see the [saved checks](pairs_results.txt). These are conditional effects of correlated phase noise. They do not establish that a real detector realizes those noise correlations.
