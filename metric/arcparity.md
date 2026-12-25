# Conserving energy at the end can be easier than conserving it throughout

[Exact checks](check_arcparity.py) · [Results](arcparity_results.txt)

Use the [many-answer cost](multiread.md) with $m$ equally weighted branches, a pure blank $b$ and $0\le\epsilon<1-1/m$. Use the [additive energy](conservation.md) $G\otimes I+I\otimes F$ and suppose $G$ commutes with all data labels. The detector energy $F$ has simple spectrum. We allow the pointer projections to mix energies freely. The distinction below applies to the coupling, with the cost of any further readout left out.

**If conservation is required at every time, the free minimum can be reached on some such detector exactly for even $m$.** With only endpoint conservation every number of answers is possible on a suitable detector.

**Sharper counts.** For eight labels the [exact minimum](levels.md) is fourteen occupied energies. Requiring the controls to act covariantly on the whole motion gives [28 occupied levels for one address and 448 for two](orbit448.md). A [stability argument](robustodd.md) handles approximate conservation. The simple-spectrum results allow the final readout to mix energies.

## The obstruction

For the uniform optimum put $a_i=\sqrt m Q_i b$ and
```math
 c_i=\frac{\sqrt m\,a_i-b}{\sqrt{m-1}} .
```
These unit vectors $c_i$ are orthogonal to $b$ and sum to zero. The optimal branch motion takes the blank along $b\cos u+c_i\sin u$, with $u$ increasing linearly from zero to $\arccos(1/\sqrt m)-\arcsin\sqrt\epsilon>0$. In branch $i$ choose a data energy eigenvector. The data remain unchanged, so conservation of the total energy distribution requires the modulus of each detector energy component to be constant throughout that arc. In an energy basis this forces
```math
 |c_i(e)|=|b(e)|,\qquad
 \operatorname{Re}(\overline{b(e)}c_i(e))=0 .
```
Indeed differentiate the squared modulus once and twice at zero. Thus on every occupied energy $c_i(e)=\mathrm{i}\sigma_i(e)b(e)$, where $\mathrm{i}=\sqrt{-1}$ and $\sigma_i(e)=\pm1$. Their sum must vanish, requiring equally many signs of each kind.

## Even numbers of answers

Use one distinct energy per balanced list $\sigma\in\{-1,1\}^m$ with zero sum. Let the blank have equal positive components and set $c_i(\sigma)=\mathrm{i}\sigma_i b(\sigma)$. Every sign has mean zero by negation symmetry. Each distinct pair has mean product $-1/(m-1)$ by squaring the zero sum and using permutation symmetry. Therefore
```math
 a_i=\frac{b+\sqrt{m-1}\,c_i}{\sqrt m}
```
are orthonormal and sum to $\sqrt m\,b$. Use them as pointer directions, distributing unused dimensions among the pointer projections. On branch $i$ multiply the energy components by $\exp(\mathrm{i}\sigma_i u)$, which realizes the optimal paths with conservation throughout.

## Endpoint conservation allows every number of answers

Put $\gamma=\arccos(1/\sqrt m)-\arcsin\sqrt\epsilon$. Choose a list of $m$ complex numbers of modulus one with sum $m\cos\gamma$. For even $m$ use equal counts of $\exp(\pm\mathrm{i}\gamma)$. For odd $m$ include a single one and use equal counts of $\exp(\pm\mathrm{i}\alpha)$ with
```math
 \cos\alpha=\frac{m\cos\gamma-1}{m-1}.
```
Index distinct simple energies by permutations of that list, with equal positive blank amplitudes. Write $z_i(e)$ for entry $i$ at energy $e$, and $y_i(e)=z_i(e)b(e)$. By permutation symmetry $\langle b,y_i\rangle=\cos\gamma$. Define
```math
 c_i=(y_i-b\cos\gamma)/\sin\gamma .
```
These are unit vectors orthogonal to $b$, summing to zero. Their pairwise inner products are equal for distinct indices by the same symmetry, hence $-1/(m-1)$. Thus $a_i=(b+\sqrt{m-1}\,c_i)/\sqrt m$ give an orthonormal readout family, and the minimizing arcs end at $y_i$. The diagonal unitary $D_i$ with entries $z_i(e)$ sends $b$ to $y_i$. Although it may act differently from the minimizing rotation on other inputs, the adjustment below implements this conserving endpoint at no extra cost on the prepared space.

## Three answers with only endpoint conservation

Take three energies, $b=(1,1,1)/\sqrt3$ and let $a_i$ be the three cyclic shifts of
```math
 \frac{\exp(-\mathrm{i}\pi/6)}{\sqrt3}
 (1,1,\exp(2 \mathrm{i}\pi/3)).
```
The cyclic shifts are orthonormal since the three cube roots of unity sum to zero. They sum to $\sqrt3\, b$. Hence the blank has the required equal projections for the readout in this basis. Each $a_i$ has the same component moduli as $b$. A diagonal unitary $D_i$ thus sends $b$ to $a_i$.

For perfect measurement let $R_i(t)$ be the minimizing plane rotation in branch $i$. Then $R_i(T)^*D_i$ fixes $b$. Take a smooth path from identity to this unitary fixing $b$ throughout by exponentiating a skew-adjoint logarithm on its orthogonal complement. Right-compose $R_i(t)$ with this path. The prepared trajectory and its cost are unchanged, and the resulting endpoint is $D_i$. The controlled endpoint therefore conserves total energy. The same correction works in the previous general construction with $R_i$ ending at $y_i$ on the prepared input. The three-answer obstruction shows that no free minimizer in that example can conserve energy throughout.

## Powers of two from the record experiment

For $m=8^k$ with $k\ge1$, label the answers by binary vectors of length $3k$. These include the summary counts in the [arithmetic comparison](multiread.md#a-comparison-with-arithmetic-records). No covariance requirement on the generator is imposed here.

With conservation throughout, $2(m-1)$ simple energies suffice. Use signs
```math
 \sigma_i(a,b')=(-1)^{a\cdot i+b'}
```
on equally weighted levels indexed by nonzero binary vectors $a$ and bits $b'$. Each list is balanced by translation in a coordinate where $a$ is nonzero. The extra bit makes each sign average zero. For $i\ne j$ the sum of $(-1)^{a\cdot(i+j)}$ over all $a$ is zero by the same translation argument, so the mean product over the nonzero vectors is $-1/(m-1)$, as required.

A detector with only $m$ levels cannot work under conservation throughout. If there were only $m$, the $a_i$ would be columns of a unitary matrix. In the energy basis the entries have the form
```math
 a_i(e)=b(e)\big(1+\mathrm{i}\sqrt{m-1}\,\sigma_i(e)\big)/\sqrt m.
```
Row norms force $|b(e)|^2=1/m$. Orthogonality of distinct rows requires their sign lists to have dot product $-m/(m-1)$ by taking the real part after removing the common row factors. This cannot be an integer.

With only endpoint conservation and zero error, $m$ levels do suffice. Use uniform positive blank amplitudes. For the columns $a_i$ take the $3k$-fold tensor product of
```math
 \frac{\exp(-\mathrm{i}\pi/4)}{\sqrt2}
 \begin{pmatrix}1&\mathrm{i}\\\mathrm{i}&1\end{pmatrix}.
```
This unitary has constant entry modulus and row and column sums one. All three properties persist under tensor products. The same diagonal endpoint construction therefore applies.

In fact for $m=8^k$ with $k\ge1$ at least $m+3$ **occupied** simple energies are necessary for conservation throughout. Pick an occupied sign list $x$ and let $Z=x\cdot\sigma(e)$ for energy sampled with probability $|b(e)|^2$. The mean signs vanish by $\langle b,c_i\rangle=0$. The pair moments are $-1/(m-1)$ by the tangent inner products. Since $x$ is balanced,
```math
 \mathbb E Z=0,\qquad \mathbb E Z^2=m^2/(m-1).
```
Two balanced lists differ at an even number of positions. Hence $Z$ is a multiple of four and $Z(Z+4)\ge0$. The mass at $x$ contributes $m(m+4)$ times that mass to the expectation, so each list has weight at most $m/((m-1)(m+4))$. The reciprocal rounds up to $m+3$. The construction uses $2(m-1)$ levels. These bounds use an unrestricted final readout in a specified measurement problem. A physical detector size does not follow from the arithmetic alone.
