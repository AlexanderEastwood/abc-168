# How much follows from earlier results?

**Priority is open.** We did not locate an earlier statement of this exact 343-square, lag-seven energy rank or this specific 672-entry decoder. Both fit closely with established mathematics. In particular the count can be recovered from a known graph spectrum using the two reductions below. The contribution documented here is the precise problem, explicit reconstruction and [machine-checked minimum](Main.lean).

## Projection redundancy and consistency

Andrew Kingston studied orthogonal, nonredundant projection data for prime-power image sizes in [Signal Processing 86 (2006), 2040–2050](https://doi.org/10.1016/j.sigpro.2005.09.024). Our access to this paper was limited to the abstract and bibliographic information. Kingston and Imants Svalbe give projection, Fourier-slice and cyclic-convolution identities and analyze repeated sampling in [Image and Vision Computing 25 (2007), pp. 1620–1630, Sections 3–4](https://doi.org/10.1016/j.imavis.2006.03.002).

In particular, let $A(z)=\sum_x I(x)I(x+z)$ be the cyclic autocorrelation. Expanding the score and applying projection to $A$ gives $E_h(v)=2(P_v^A(0)-P_v^A(h))$. Summing bins over congruence classes explains why the lag-sum contrasts descend to coarser directions. This part follows directly from familiar projection algebra. Counting redundancy in all linear projections alone does not determine the rank after retaining only the selected contrasts.

Stolk and Batenburg study dependencies among discrete tomographic line sums on a different, nonperiodic grid in [SIAM Journal on Discrete Mathematics 24 (2010), Theorem 4.2](https://arxiv.org/abs/0906.0711). That paper provides useful context for a complete dependency description.

## A graph-spectrum route to the same number

The following calculation is our comparison with earlier work. The Lean proof uses line sums and avoids these spectral assumptions.

**From lag seven to lag one.** A score is represented by the even displacement kernel

$$
K_{d,h}(z)=2[\,d\cdot z=0\,]-[\,d\cdot z=h\,]-[\,d\cdot z=-h\,].
$$

Here brackets denote indicators. Polarization on one and two lit pixels identifies the rank of the functions with the rank of these kernels. Form the real Gram matrix by summing products of kernel values over all displacements. When normalized directions agree exactly, the entry is $343(4+2[h=h'])$ with lags represented up to sign. For different directions agreeing modulo 49, it is $49(4+2[h\equiv\pm h'\bmod49])$. All other off-group entries vanish. Indeed the two fiber equations either have one intersection, or have seven or 49 intersections for offsets agreeing modulo the same divisor and zero otherwise. When the divisor is seven, all offsets agree and the weights sum to zero.

Each of the 56 diagonal blocks has seven directions and 21 lags per direction. For side 49 and lag one there are eight such blocks, indexed instead by direction modulo seven. Their entries have the same pattern with 343 replaced by 49, 49 replaced by seven, and the lag labels divided by seven. The larger Gram matrix therefore consists of seven copies of the smaller one, each multiplied by seven. The rank scales by seven.

**The graph at side 49.** Rotate displacement columns by a quarter turn so the dot product becomes a determinant. Keep primitive columns up to sign first. For the resulting square matrix write

$$
K_{\mathrm{prim}}=2Z-P,\qquad
Z_{xy}=[\det(x,y)=0],\qquad P_{xy}=[\det(x,y)=\pm1].
$$

All congruences here are modulo 49. The operator $P$ is the even determinant-one operator in [Bogdan Nica, Unimodular graphs and Eisenstein sums, Lemma 8.1 and Remark 8.2, pp. 15–18](https://arxiv.org/pdf/1505.05034v2#page=15). The two signs arise by identifying a primitive vector with its negative. For residue field size seven and length two, the eigenvalue $49$ occurs once, $7\sqrt{7}$ and $-7\sqrt{7}$ each occur eight times, $7$ occurs 504 times and $-7$ occurs 511 times. The last multiplicity includes the extra seven in Remark 8.2. Thus $P$ has rank $1+16+504+511=1032$.

Split the 1,176 vertices into 56 directions, each with 21 unsigned scalars. On functions constant within each direction, $Z$ acts as $21I$. On that space $P$ has a single unit entry between any two directions distinct modulo seven and zero otherwise, since the determinant condition fixes the scalar up to sign. This is a complete eight-partite graph with seven vertices per part, with eigenvalues $49,-7,0$ of multiplicities $1,7,48$. Its rank is eight. Since 42 is absent from this spectrum, $42I-P$ is invertible on this 56-dimensional space. Both $Z$ and $P$ are symmetric and preserve it, so they also preserve its orthogonal complement.

On the orthogonal complement $Z$ vanishes, and $P$ has rank $1032-8$. Nonprimitive displacement columns have no hits at determinant $\pm1$ and are constant along directions. They add no rank because that whole space is already in the column span. Repeated sign columns add none either. The score rank is consequently

$$
7\big(56+1032-8\big)=7560.
$$

The published graph result concerns $P$. The score kernel on primitive columns is $2Z-P$. The changes of lag, domain and zero-fiber contribution are necessary. It would be misleading to describe 7,560 as a newly discovered graph spectrum.

## Search limits

The review included periodic Radon transforms over prime powers, projection autocorrelation, discrete tomography consistency, finite-ring incidence operators, graph spectra, multiresolution and ridge functions. Some papers were accessible only in part. Different terminology or an equivalent general theorem could give closer prior work. The exact theorem and the public evidence can be evaluated independently of priority.
