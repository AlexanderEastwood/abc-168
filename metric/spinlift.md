# Can the triangle direction supply the missing spinor sign?

**Eight possible directions suffice. They are also the smallest usable summary of the 168 states under the rules below.** This is a joint symmetry result. We use the [chosen rotation action](densehopf.md) on the Hopf four-sphere. When lifted to spinors, two commuting operations can disagree by a minus sign if their order is reversed. No choice of constant complex phases fixes this. Allow the phases to depend on the direction of the triangle modulo seven and the minus sign cancels exactly.

This result also limits a selection argument. Neither the finer direction modulo 49 nor the scale of the triple is needed to solve this problem. The criterion does not single out the 168-state record. The spinor here is internal to the five-dimensional rotation space. We have not derived a spacetime spinor or a dynamical gauge field.

## 1. The sign in a reversible comparison

Use the presentation from [the triangle action](densehopf.md#1-an-exact-presentation-in-the-triangle-convention). Write $S=A^{-1}B$ and $D=B^{-1}C$. Read products from right to left, so $SD$ applies $D$ first. The defining relations are
```math
 S^2=D^2=1,\qquad SD=DS,\qquad DAD=A^{-1}.
```
On integer pairs before the overall sign is discarded, $S$ exchanges $u,v$ and $D$ negates $u$. **Here $SD=-DS$.** The difference disappears on triples because every entry of the triangle map is quadratic.

The same sign occurs on the internal spinor. Use Hermitian Clifford matrices $`\Gamma_i`$ in four complex dimensions with $`\Gamma_i\Gamma_j+\Gamma_j\Gamma_i=2\delta_{ij}I`$. For instance take the Pauli matrices $X,Y,Z$ and the five matrices $`X\otimes I,Y\otimes I,Z\otimes X,Z\otimes Y,Z\otimes Z`$. A rotation in plane $ij$ lifts to
```math
 R_{ij}^{\rm spin}(\theta)=\cos(\theta/2)I-\sin(\theta/2)\Gamma_i\Gamma_j .
```
Conjugation rotates the vector matrices by the indicated angle, by the Clifford relation. For background see [Woit on spin representations](https://www.math.columbia.edu/~woit/LieGroups-2012/spinors.pdf#page=1). We use generators squaring to $+I$.

Use the [outer-child rotations](densehopf.md#2-a-rational-assignment-with-dense-image) $U,V,W$ for $A,S,D$. Lift $U$ by multiplying the two half-angle rotations in planes 12 and 34. Lifts of the two half turns are
```math
 \widetilde V=\tfrac12(\Gamma_1-\Gamma_5)(\Gamma_2-\Gamma_4),
 \qquad \widetilde W=\Gamma_2\Gamma_4 .
```
Indeed each product negates the two corresponding orthogonal directions by conjugation and fixes their complement. Both lifts square to $-I$. Conjugation by $`\widetilde W`$ fixes the first factor in $`\widetilde V`$ and negates the second. Consequently
```math
 \widetilde W\widetilde V=-\widetilde V\widetilde W,\qquad
 \widetilde W\widetilde U\widetilde W^{-1}=\widetilde U^{-1}.
```
The second identity follows from flipping axes 2 and 4. Scalar phases can change the squares but cannot change the anticommutation. In fact any other unitary implementing the same vector rotation by conjugation differs by a scalar. The five displayed Pauli products generate both individual Pauli algebras and hence all complex four-by-four matrices, whose commutant is scalar.

Consider two coherent paths implementing $SD$ and $DS$, with reversible access to the moves. The arithmetic and ordinary rotation outputs agree. With fixed lifts and ordinary permutations of the record the spinor outputs have opposite signs, for every input. This relative sign swaps the constructive and destructive ports of an ideal balanced recombination with calibrated path phases. An isolated spinor’s overall sign is unobservable. This calculation compares two ordered circuits. It does not assert that the matrices supply the coherent paths or the inverses physically.

## 2. A joint action with no sign ambiguity

Write $r=[u:v]$ for the coarse pair direction modulo seven, $t=v/u$ with infinity allowed. The direction is already determined by the [triple modulo seven](../arithmetic/README.md). Write $`\chi`$ for the quadratic character of nonzero residues, equal to $+1$ on $1,2,4$ and $-1$ on $3,5,6$. Define
```math
 s(t)=\begin{cases}\chi(t)&t\ne0,\infty,\\1&t=0,\infty,\end{cases}
 \qquad
 d(t)=\begin{cases}1&t=\infty,\\-1&t\ne\infty.\end{cases}
```
On the basis record $r$ tensored with an arbitrary spinor $`\psi`$ make the following changes. The record moves as usual in every case.
```math
 \begin{aligned}
 A&:(r,\psi)\longmapsto (Ar,\widetilde U\psi),\\
 S&:(r,\psi)\longmapsto (Sr,i\,s(t)\widetilde V\psi),\\
 D&:(r,\psi)\longmapsto (Dr,i\,d(t)\widetilde W\psi).
 \end{aligned}
```
Extend linearly. These are unitary because they permute the records and apply unitaries on each summand. They define the original three moves by $B=AS,C=ASD$. The same formulas work on the full 168 states by reading $t$ from the record.

One way to find the signs is to attach to a nonzero pair the quadratic character of its first nonzero entry, using $u$ first. The attached sign changes under overall negation since $-1$ is a nonsquare. Taking the ratio after and before a move gives precisely $1,s(t),d(t)$, independently of the pair representative.

Indeed $s(1/t)=s(t)$, $d(-t)=d(t)$ and $d(t+2)=d(t)$. The factors $i$ repair the two negative squares. For $DAD$ the two factors of $i$ give $-1$, while $d(t)d(2-t)=1$ and $`\widetilde W=-\widetilde W^{-1}`$, giving precisely the lift of $A^{-1}$. The crucial comparison is
```math
 d(t)s(-t)=-s(t)d(1/t).
```
For a finite nonzero $t$ use $`\chi(-t)=-\chi(t)`$. At zero and infinity the two $d$ values are opposite. This sign cancels the Clifford sign, so the two joint operations **commute exactly**. Every defining relation now holds. In the same ideal recombination the two joint outputs agree. This is a consequence of changing the controlled operations. Reading the register is unnecessary. Rephasing the record basis alone conjugates both circuits by the same unitary and cannot change their relative sign.

The phases $i$ enlarge the allowed operators from pure Spin lifts to complex unitary lifts. If only either sign of a Spin lift were allowed, the square of $S$ would still fail at any record fixed by $S$, including the 168-state record from $(u,v)=(1,1)$. The extra phase freedom is essential.

## 3. Minimality among summaries of the 168 states

Require that all three moves act on the summary, so equal summaries always give equal summaries after each move. Allow arbitrary scalar phases controlled by this summary, without extra memory, leaving the same prescribed vector rotations. A one-value summary would give constant phases and is impossible by section 1.

Every nonconstant such summary already determines the coarse direction. Here is a short proof independent of the assumption about retaining the triple in the [earlier classification](../arithmetic/README.md#all-branch-compatible-refinements-at-one-odd-prime). On pairs modulo 49 use the full group $G$ of matrices of determinant $`\pm1`$ there. It is transitive. To see why the full group acts here, the record specifies the pair modulo seven up to common sign and the primitive line modulo 49. Both update under any such matrix. The powers of $A$ give every lower shear because two is a unit. The swap $S$ supplies the upper shears by conjugation and has determinant minus one. The two shear families generate the determinant-one subgroup by [row reduction](../arithmetic/README.md#all-branch-compatible-refinements-at-one-odd-prime). Thus the three moves suffice. As the set is finite, forward compatibility also gives compatibility with inverses. Let $H$ be the stabilizer of the summary of the record of the first coordinate vector $`e_1`$. It contains every upper shear, and the reflection $`\mathrm{diag}(1,-1)`$.

If $`g\in H`$ sends $`e_1`$ to $(a,c)$ with $c$ a unit, an upper shear sends that pair to $(0,c)$. Thus $H$ contains an element taking the first axis to the second. Conjugating the upper shears by it gives all lower shears. Indeed the conjugate fixes the second vector and has determinant one, and there are 49 distinct conjugates. The two shear groups generate the determinant-one subgroup. Together with the reflection this gives $H=G$, making the summary constant. Otherwise every $`g\in H`$ preserves the first line modulo seven. Two records with equal summaries can be written as $`g_1e_1,g_2e_1`$ with $`g_2^{-1}g_1\in H`$, so their coarse lines agree.

There are eight such lines. This proves minimality and uniqueness of the smallest summary up to relabeling. The minimum is relative to this arithmetic action, these vector rotations and phase-only control.

## 4. Why this sign test does not pick seven

For any odd prime $p$, ask for the same construction on the $p+1$ coarse directions using **signs after the constant factors $i$**. It works exactly when $`p\equiv3\pmod4`$. In this case the same character formula works. If $`p\equiv1\pmod4`$, take a square root $t$ of $-1$. Then $St=Dt$. The involution equations require each sign to agree at $t$ and that common image. Their products in the two orders necessarily agree, so they cannot cancel the Clifford sign. The criterion on the prime follows from cyclicity of the nonzero residues. This last obstruction concerns the specified sign convention, with arbitrary complex phases outside its scope.

[The sharing problem](cost.md) extends the minimality argument to many records and gives the wire cost under arithmetic tensor geometry.

Run **python3 -I -B metric/check_spinlift.py** for the [checks](check_spinlift.py) and [output](spinlift_results.txt).
