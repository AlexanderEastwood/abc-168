# A sharp third-order reality test for anisotropic Bianchi I perturbations in chiral determinant gravity

**Alexander Eastwood** · Preprint · Version 1 · 24 December 2026 · [DOI 10.5281/zenodo.25620692](https://doi.org/10.5281/zenodo.25620692)

[Read the PDF](Bianchi-I-rank-26.pdf) · [LaTeX](Bianchi-I-rank-26.tex) · [BibTeX](Bianchi-I-rank-26.bib) · [Archived files](https://zenodo.org/records/25620692) · [Run the checks](../rank/covariant519/README.md) · [Prior work](../rank/covariant519/PRIOR-WORK.md)

## What the test resolves

An anisotropic universe in this model can change over time. Does it also admit small spatial ripples? Theorem 1 tests a single nonzero real Fourier mode at a time. On the specified positive diagonal anisotropic backgrounds, all the initial data that survive the test describe coordinate or internal frame changes. In the paired Fourier description the constraints have complex rank 26 on 36 components, leaving ten gauge directions.

The test differentiates the metric reality condition at **one event**. Order zero includes the undifferentiated condition and spatial constraints. For the same background with normalized entries $(1/2,1,2)$, Table 1 gives these cumulative ranks.

| Normalized wave covector | Order 0 | Order 1 | Order 2 | Order 3 |
|---|---:|---:|---:|---:|
| $(1,2,3)$ | 20 | **26** | 26 | 26 |
| $(6,10,9)$ | 20 | 25 | **26** | 26 |
| $(0,8,0)$ | 20 | 24 | 25 | **26** |

In the last row, order two leaves eleven directions. Only ten are gauge. The third derivative eliminates the extra direction. Section 4 proves that the third derivative is required exactly when the covector lies in a single eigenspace, including a repeated eigenspace.

The preprint treats the determinant specialization of [Krasnov and Mitsou, Eq. (5.19)](https://arxiv.org/pdf/2012.05706v2#page=21). The zero mode and the isotropic background are outside the theorem. The order here counts time derivatives of a linearized constraint. Asking whether the same disturbance extends to second order in its amplitude is a separate nonlinear problem. This AI-assisted preprint has not been peer reviewed. The DOI identifies this version and does not establish priority.

## A worked example

This calculation was added to the repository after version 1. It specializes the perturbation in §4.1 and uses the same normalized time derivative. The archived paper and checks remain unchanged.

For $b>0$ with $b\ne1$, set $D=\operatorname{diag}(1/b,b,1)$ and $p=(0,0,z)$ with $z\ne0$. Let $E_{ij}$ denote the elementary matrix with a single one at position $(i,j)$. Take the initial data in the two Fourier sectors $s=\pm1$ to be

```math
U_s=E_{22},\qquad
V_s=\operatorname{diag}(0,b(2-b),b)+s b z E_{21}.
```

The spatial constraints hold and the two normalized metric variations agree at $q=\operatorname{diag}(1/b,b(2-b),b+1)$. Write $F=q_+-q_-$. The first nonzero derivative is

```math
F=F'=F''=0,\qquad
F'''=-8z(b-1)^2(E_{12}+E_{21}).
```

To see this from the paper, use $A=1/b$, $B=b$ in §4.1. Then $\theta=0$, $\eta=-(b-1)^2/b$ and $T=4(b-1)^4/b^2$. Divide the paper’s perturbation by $\eta$ to make $L_{22}=1$. Equation (4.2) gives $2bzT/\eta=-8z(b-1)^2$. For example, at $b=2$ the off-diagonal residual is simply $-8z$.

For fixed $z$, this family’s residual vanishes quadratically as $b$ approaches 1. That describes this particular choice of data. It gives no lower bound on the residual for other perturbations. At $b=1$ the division by $\eta$ is invalid, and whether a linearized mode extends to an exact solution is a separate question.

The [standalone SymPy calculation](../rank/axial_example.py) evolves both sectors through order three using Eqs. (2.5) and (3.2). It checks every entry of each derivative, keeping $b$ and $z$ symbolic. It uses no saved rank matrix.

## Reproduction and citation

From the repository root, with Python 3.12 and assertions enabled, run the following in an environment with the [pinned dependencies](../rank/covariant519/requirements.txt).

```sh
python -I rank/covariant519/replay.py
python -I rank/axial_example.py
```

The first command replays the ten archived checks. The second verifies the worked example above. The preprint cites the [exact supplement revision](https://github.com/AlexanderEastwood/abc-168/tree/19fea863734cf718ee23fa2437068afd0e426ac1/rank/covariant519).

Cite [version 1](https://doi.org/10.5281/zenodo.25620692) for the theorem. The [Zenodo license notice](https://zenodo.org/records/25620692/files/LICENSES.txt) assigns CC BY 4.0 to the archived text, LaTeX and other original non-software material, and MIT to the archived Python scripts. These terms apply to the specified deposit. Other projects in this repository are outside that notice.
