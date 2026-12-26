# Prime-power projection energies and the known Farey graph spectrum

**Priority remains open.** Two published treatments of the same graph spectrum give the required rank after a short reduction. The specific step worth documenting is how a cyclic lag and a constant-direction correction convert the graph calculation into a minimum feature count for quadratic image measurements.

## The quantity under review

Take an odd prime $p$, integers $r\ge0$, $s\ge1$, $N=p^{r+s}$ and $h=p^r$. For every primitive pair $v$ on the periodic grid $(\mathbb Z/N)^2$, set

$$
P_v(t)=\sum_{v\cdot x=t} I(x),\qquad E_v(I)=\sum_{t\bmod N}(P_v(t+h)-P_v(t))^2.
$$

A unit factor in $h$ simply permutes the family. Write $D_j=(p+1)p^{j-1}$, $H_j=(p-1)p^{j-1}/2$ for $j\ge1$ and $H_0=1$. The dimension over the reals is

$$
R_{r,s}=D_{r+s}+\sum_{k=1}^{s}D_{r+k}(H_k-H_{k-1})
=p^r\left(\frac{(p-1)(p^{2s-1}+1)}{2}+D_s-D_1\right).
$$

This counts scalar features with an exact fixed linear decoder for every input. The features themselves may be arbitrary functions. A basis attains the minimum, and any fixed linear decoder puts all output functions in the span of its input features. The same count holds on binary images. No storage, timing or nonlinear decoding bound follows.

## Where the graph result enters

The graph on primitive pairs modulo sign over $\mathbb Z/p^s$ has adjacency $A_s$ given by determinant $\pm1$. Its real rank $\rho_s$ follows by counting nonzero multiplicities in [Nica, Lemma 8.1 and Remark 8.2, pp. 15–18](https://arxiv.org/pdf/1505.05034v2#page=15). Another derivation in [Stanier, *Regular coverings and parallel products of Farey maps*, Theorem 1.3](https://www.iam.fmph.uniba.sk/amuc/ojs/index.php/amuc/article/download/1723/916/) gives the recursion. For prime powers we use the recursion only at $s\ge2$. At $s=1$ the adjacency is invertible, including $p=3$ where the graph is $K_4$. For $s\ge2$ the new zero multiplicity is $(p-1)|V_{s-1}|$, in addition to old zero modes. Since $|V_j|=(p^2-1)p^{2j-2}/2$,

$$
\rho_s=\rho_{s-1}+p(p-1)|V_{s-1}|=\frac{(p-1)(p^{2s-1}+1)}2.
$$

The reduction below is our deduction from that spectrum. The graph calculation determines a rank. It does not by itself specify a subset of the raw scores that generates the others over the integers.

1. Expanding $E_v$ gives the even displacement kernel $K_v(z)=2[ v\cdot z=0]-[v\cdot z=h]-[v\cdot z=-h]$. A singleton recovers $K_v(0)$. Subtract the singleton energies from a two-pixel energy to obtain $2K_v(z)$ for $z\ne0$. Thus the kernel and function ranks agree.
2. At $r=0$, rotate the primitive displacement columns by a quarter turn and identify opposite signs. The matrix becomes $2Z-A_s$ with $Z$ the same-direction indicator. On functions constant along each projective direction, $Z=H_s I$. Adjacency sums one value per direction with a different reduction modulo $p$. Its eigenvalues there are $p^s,-p^{s-1}$ and possibly zero, with rank $D_1$. The shift by $2H_s$ makes this entire $D_s$-dimensional part invertible. On its orthogonal complement $Z=0$ and adjacency preserves that complement by symmetry. Nonprimitive columns are constant on directions and add no rank. This gives $\rho_s+D_s-D_1$.
3. For general $r$, group normals by projective direction modulo $p^{r+1}$. Across two groups the determinant has valuation $e\le r$. Each pair of fiber equations with offsets in $\{0,\pm h\}$ then has exactly $p^e$ solutions by elementary row reduction using a unit pivot. The kernel weights sum to zero, so the groups are orthogonal on the full displacement grid. An invertible coordinate change takes any group to the one represented by $a(1,p^{r+1}b)$ with $a$ a unit. Only displacements $(p^r x,y)$ contribute. Dividing by $p^r$ gives precisely the lag-one block $a(1,pb)$ modulo $p^s$, up to repeated rows and columns. There are $D_{r+1}$ groups instead of $D_1$, yielding the factor $p^r$.

At $N=343$, $h=7$, this is $7(1032+56-8)=7560$.

## Adjacent literature and limits

- [Kingston and Svalbe, §§3.2 and 4.1, Eqs. 8, 10 and 13](https://openresearch-repository.anu.edu.au/server/api/core/bitstreams/59ae7ab2-cb00-4d5b-82fc-52f263f6a130/content#page=5) treat periodic Fourier slicing, convolution and shared frequencies. We apply these identities to the periodic energy using the multiplier $2-2\cos(2\pi at/p^s)$ for scalar lag $t$ and frequency $a$. The support of its nontrivial even character components follows from [Nica, Lemmas 9.1–9.2](https://arxiv.org/pdf/1505.05034v2#page=19). In our application, a nontrivial even character of conductor $p^k$ sees exactly $a=p^{s-k}u$ for a unit $u$, accounting for directions modulo $p^{r+k}$. This application of the character sums and the resulting count of directions are our deductions.
- [Stolk and Batenburg, Theorem 4.2](https://arxiv.org/abs/0906.0711) count dependencies of discrete tomographic line sums on a nonperiodic lattice. Their setting and linear observables differ from the periodic quadratic scores here.
- Searches covered Platonic and Farey graph spectra, periodic Radon transforms, autocorrelation, prime-power incidence rank, Calderbank and local-field inversion. We did not locate the precise lagged energy rank or the binary decoder statement in these sources. A significant gap is [Kingston’s orthogonal prime-power transform](https://doi.org/10.1016/j.sigpro.2005.09.024), checked at [abstract level only](https://research.monash.edu/en/publications/orthogonal-discrete-radon-transform-over-pn-x-pn-images/). The search cannot establish priority. In particular, the graph spectrum already accounts for the contrast rank. A closer question for future comparison is whether the [specific integer basis](Keep.lean) and its [recursive proof](Recursive.lean) occur in equivalent form elsewhere.

## Executable falsification tests

Run `python3 -IB -S stress.py` using Python 3.9+ and compare with [stress.txt](stress.txt). The [script](stress.py) computes cyclic two-pixel histograms and uses exact integer elimination over the rationals. It builds every primitive row for all 40 nonzero lags up to reversal on sides 3, 5, 7, 9, 11, 25 and 27. For each valuation it checks equality of row sets and calculates rank once. All agree. Eleven further cases use one representative block and the proved group count. The $343$ result checks a rank of 135 per block across 56 congruent blocks. This last check uses a single block. A [separate certificate](whole.md) checks the full side-81, lag-three problem with both a nonunit lag and positive nullity.

Dropping primitivity raises the measured ranks from 12 to 16 at $(N,h)=(9,3)$, 60 to 72 at $(25,5)$ and 108 to 148 at $(27,3)$. Substituting 15 for a prime at lag one predicts 112 instead of 96. At $p=2$ even the first unit group has a self-opposite class. Naively rounding down the odd-prime half counts fails at sides 4 and 8.
