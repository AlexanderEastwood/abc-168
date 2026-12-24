# Can three powers identify the whole recurrence?

Suppose we can identify three allowed powers of the [nonuniform curl](early.md#1-what-is-counted), $2,16,98$. How much do they tell us, even without measuring the spatial frequencies?

* On the primitive square Clifford torus, if $`1/4\lt Kp<5/8`$, these powers force the ratio $Kp=1/2$ and an axial boost of squared length $1/p$. The two endpoints admit exactly the same **entire** power sequence with different frequency labels.
* A much wider range still forces the entire power sequence up to rescaling of the spatial labels. There is a sharp cutoff for this implication.
* Without any coupling bound, even infinitely many scattered **neighboring pairs** from that sequence force the whole sequence, with the same rescaling ambiguity.

The data here concern allowed orders in one fixed chart. For example, one can compare leading orders of separate profiles in a fixed model. Resolving multiple powers within one profile requires a specified transverse coordinate.

## 1. What is invisible to a record of powers

Write $S=Kp$, $`a=p|\eta|^2`$, and $`N=|w|^2`$ for the squared length of the primitive integer frequency direction. Set
```math
A=\frac{a}{2N},\qquad B=\frac{S}{N}.
```
Here $A,B$ denote positive scalar ratios. The [mode equation](early.md#1-what-is-counted) is
```math
m^2=Aq^2-B,\qquad q=j+1\ge2,\qquad m\ge1.
```
Let $`(q_n,2h_n)^\top=T^n(1,0)^\top`$, using the [middle recurrence](ladder.md#1-the-same-integer-matrix). Thus $`q_n=1,3,17,99,577,\ldots`$ and $`h_n=0,1,6,35,204,\ldots`$.

For **every** positive integer $r$, the choice
```math
A=B=r^2/8
```
gives exactly $`(q,m)=(q_n,r h_n)`$ for $`n\ge1`$. Indeed $(2m/r)^2=(q^2-1)/2$ has reduced denominator dividing two. A rational square has square denominator, so $2m/r$ is an integer. The equation $q^2-2(2m/r)^2=1$ now gives the full list by descent, and the converse follows by substitution.

For $r=2$ the label pair advances by $T$. For $r=1$ it advances by $`\left(\begin{smallmatrix}3&8\\1&3\end{smallmatrix}\right)`$ in the same convention. More generally the two entries off the diagonal are $8/r$ and $r$. This acts on the indicated sequence even when the matrix does not preserve all integer vectors.

## 2. Three observations and a sharp cutoff

Suppose $q=3,17,99$ occur with positive integer labels $x,y,z$. If
```math
0\lt B<7533/8,
```
then **necessarily** $A=B=x^2/8$. To see why this reduces to a small finite proof, put $t=8A$ and $b=8B$. The three equations give
```math
y^2-x^2=35t,\qquad z^2-x^2=1224t,\qquad b=9t-8x^2 .
```
Since 35 and 1224 are coprime, $t$ and $b$ are integers. Furthermore
```math
(3y-17x)(3y+17x)=35b .
```
For $`1\le b\le7533`$ the first factor is positive, hence $`34x+1\le35\cdot7533`$. The following enumeration includes the boundary.

1. Loop over positive $x$ satisfying this bound and positive $y$ with $`289x^2<9y^2\le289x^2+35\cdot7533`$.
2. Keep integral $t=(y^2-x^2)/35$. Test if $x^2+1224t$ is a square by integer square root.
3. There are 16,248 candidate pairs, 1,162 with integral $t$. The square test gives 86 rows with $y=6x$ and one exception.

When $y=6x$, $t=b=x^2$, as required. The exception is
```math
(x,y,z)=(3,172,1017),\qquad t=845,\quad b=7533.
```
It fails the next power since $`(845\cdot577^2-7533)/8=35164684`$ lies strictly between $5929^2$ and $5930^2$. All positive $A,B$ used here can be realized along an axis by taking $N=1$, $S=B$ and $a=2A$ with the [positive couplings](early.md#3-the-exact-interval-and-its-limits). Thus the cutoff is sharp. This is an exhaustive integer check, with no assumption of bounded frequencies beyond what follows from the cutoff.

If $`1/4\lt S<5/8`$, then $B=S/N$ is below the cutoff. We have $8S=Nr^2$ strictly between 2 and 5. A primitive sum of two squares can be neither 3 nor 4. Hence $N=1$, $r=2$, $S=1/2$ and $a=1$. At $S=1/4$ take $w=(1,1)$ and at $S=5/8$ take $w=(1,2)$, both with $r=1$ and $a=2S$. These yield all the same powers.

## 3. Infinitely many neighboring pairs

Now impose no bound on $A,B$. Suppose that for infinitely many indices $n$, both $`X=q_n`$ and $`Y=q_{n+1}`$ occur, with labels $x,y$. The indices need not be consecutive among themselves. The recurrence gives $X^2+Y^2-6XY=-8$. The integer $L=x^2+y^2-6xy$ satisfies
```math
\begin{aligned}
L-(16B-8A)&=6(AXY-3B-xy)\\
&=\frac{48B(B-A)}{AXY-3B+xy}
\end{aligned}
```
for large $n$. The second identity follows by multiplying by the conjugate factor and using the two mode equations. The denominator tends to infinity. A convergent sequence of integers is eventually constant, so $B=A$ since $B>0$.

Then $`x=\sqrt{8A}\,h_n`$ and $`y=\sqrt{8A}\,h_{n+1}`$. Consecutive $`h_n`$ are coprime by $`h_{n+2}=6h_{n+1}-h_n`$ with initial values 0 and 1. Thus $`\sqrt{8A}`$ is an integer. Section 1 gives the full spectrum. For [arbitrary sparse matches](sparse.md) a separate argument gives a periodic spacing theorem.

Run `python3 -I -B metric/check_spectrum.py` for [exact checks](check_spectrum.py) and [results](spectrum_results.txt).
