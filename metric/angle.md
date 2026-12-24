# An exact angle from one gauge block

In the [remote torus experiment](remote.md), the angle can also be read without a pulse calibration. Use either labelled gauge block. The observation requires the two marked angular axes and gauge comparisons between neighboring points. The model and preparation are the same as before.

## 1. An amplitude-independent identity

For $`i,j\in\{x,y\}`$ define

```math
M_{ij}=\langle D_i F_{xy},F_{tj}\rangle .
```

Here $`D_i`$ is the gauge derivative of the displayed matrix component in fixed translated coordinate axes, with **no spacetime Christoffel terms**. This uses an extra frame convention. The inner product is $`-\mathrm{tr}`$ on one block. The two real numbers

```math
(M_{xx}-M_{yy},\ M_{xy}+M_{yx})
=\chi_t\sin(2\chi)\,(\sin 2\theta,\cos 2\theta)
```

determine the line of $`(\sin 2\theta,\cos 2\theta)`$ whenever the prefactor is nonzero. This gives exactly $`\theta`$ modulo $`\pi/2`$, independently of the sign or magnitude of the prefactor. The identity also holds with any chosen base direction in place of $`\partial_t`$ and the corresponding directional derivative of $`\chi`$.

To derive it, use the [two-phase setting](remote.md#1-the-experiment). In the orthogonal complex planes let $`A=e^{i\sqrt2 X}`$ and $`B=e^{i\sqrt2 Y}`$, so $`\Phi=\cos\chi\,A+\sin\chi\,B`$. Use the orthonormal target tangent vectors

```math
T_1=iA,\qquad T_2=iB,\qquad N=\sin\chi\,A-\cos\chi\,B .
```

The derivatives of the setting in the $X,Y,t$ directions are $`\sqrt2\cos\chi\, T_1`$, $`\sqrt2\sin\chi\,T_2`$, and $`-\chi_t N`$. Also

```math
\nabla_X T_1=-\sqrt2\sin\chi\,N,\qquad
\nabla_Y T_2=\sqrt2\cos\chi\,N,\qquad
\nabla_X T_2=\nabla_Y T_1=0 .
```

Write $`\mathcal B`$ for the parallel curvature map of one block. Then $`F_{xy}=F_{XY}=\sin(2\chi)\mathcal B(T_1\wedge T_2)`$. Its two derivatives follow from the last display. All bivectors used lie in a common three-plane, so the [block inner products](winding.md#2-which-part-of-the-curvature-does-gravity-see) are half the ordinary bivector products. In the original axes this gives

```math
M=\chi_t\sin(2\chi)\, R_\theta^\top
\begin{pmatrix}0&\sin^2\chi\\ \cos^2\chi&0\end{pmatrix} R_\theta .
```

Taking the indicated combinations proves the result. This part is exact for the ansatz at any time.

## 2. Why the remote signal turns on

At $`\tau_*>2,\zeta=0`$, the [travelling response](remote.md#3-the-travelling-response) gives

```math
\chi_t=-\epsilon_0\delta^2 c\,G_\tau(\tau_*,0)\cos 2\theta
 +O_{C^1(\theta)}(|\epsilon_0|\delta^3),\qquad
G_\tau(\tau_*,0)=\frac{\tau_*}{4}\int p(u)\,du>0 .
```

For $`\theta=\pi/4`$ the change $`y\mapsto-y`$ interchanges $X,Y$. Interchanging the two target components at the same time preserves the initial data. Uniqueness forces $`\chi=\pi/4`$ everywhere for that angle, since $`\chi`$ depends only on the base coordinates. The same holds for all angles congruent to $`\pi/4`$ modulo $`\pi/2`$.

These exact zeros of $`\chi_t`$ are the simple zeros of the leading cosine. After dividing by the known scale for purposes of the proof, the error and its first angular derivative tend uniformly to zero. Away from small neighborhoods of the cosine zeros its sign cannot cancel the leading term. In each neighborhood the derivative of the scaled response has fixed nonzero sign. Thus these are the only zeros for sufficiently small finite $`\delta`$ and bounded nonzero $`\epsilon_0`$. Also $`\sin(2\chi)`$ stays close to one.

In the [compact examples](torus.md#4-compact-spatial-slices-and-the-spin-signs), equal absolute components of the winding vector would imply $`2m^2=D_0^2`$ for nonzero integers, impossible. Thus every admissible compact angle gives a nonzero pair. The raw signal has size comparable to $`|\epsilon_0|\delta^2|\cos 2\theta|`$ with constants depending on the chosen experiment. Near a diagonal angle, determining the line from noisy data can require high precision. On a fixed compact period $`D_0`$, the integer norm gives $`|\cos2\theta|=|n_1^2-n_2^2|/D_0^2\ge 1/D_0`$, since the absolute components differ by at least one and their sum is at least $`D_0`$.

## 3. A purely electric alternative at a single point

Even neighboring comparisons can be dispensed with if the electric components are known precisely enough. In either block the same three-plane identity gives

```math
2\langle F_{ti},F_{tj}\rangle
=\chi_t^2 P_{ij},\qquad
P=R_\theta^\top\mathrm{diag}(2\cos^2\chi,2\sin^2\chi)R_\theta .
```

Consequently

```math
(\langle F_{tx},F_{tx}\rangle-\langle F_{ty},F_{ty}\rangle,
 -2\langle F_{tx},F_{ty}\rangle)
=\chi_t^2\cos 2\chi\,(\cos 2\theta,\sin 2\theta).
```

This reads the same line with the two entries exchanged. The simple-zero argument of section 2 applies also to $`\chi-\pi/4`$, using $G>0$ in place of $`G_\tau>0`$. Hence $`\cos 2\chi`$ is nonzero at the chosen event for every allowed compact angle. No gauge derivatives are required. The price is a much smaller signal of order $`|\epsilon_0|^3\delta^7|\cos 2\theta|^3`$. Both tests use the marked angular axes.

Run `python3 -I -B metric/check_angle.py` for [exact algebraic checks](check_angle.py). The [recorded results](angle_results.txt) cover both signs of the derivative and rational angular frames.
