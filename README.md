# The Riesz maximum principle through dimension fifteen and weighted null forms

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0, 31 December 2026

[Paper](https://ghoulrabbit.github.io/weighted-riesz-maximum-principle/paper.pdf) · [Repository PDF](paper.pdf) · [Source](paper.tex) · [Paper page](https://ghoulrabbit.github.io/weighted-riesz-maximum-principle/) · [Version 1.0](https://github.com/GhoulRabbit/weighted-riesz-maximum-principle/tree/v1.0)

[polynomials.py](polynomials.py) · [verification.txt](verification.txt) · [verify.py](verify.py)

The [Eiderman–Nazarov maximum principle, Conjecture 1.1](https://arxiv.org/abs/1701.04500), asks whether the size of a Riesz field on the support of its source controls its size everywhere. Theorem 1.1 settles the remaining integer orders in dimensions 12 through 15 and order six in dimension 16. With the [earlier results](https://github.com/paatai/nazarov-problems/blob/e23e0bd2c9e121f2f431ff42e945a4b6193aad20/paper/riesz-max-principle-integers/main.tex#L66-L99), this gives every integer order $1\le s<d\le15$.

## New ranges

| Ambient dimension $d$ | Integer order $n$ |
|---|---|
| 12 | 6 |
| 13 | 5 to 8 |
| 14 | 5 to 9 |
| 15 | 5 to 10 |
| 16 | 6 |

For all seventeen pairs there are common constants $C<\infty$ and $\epsilon>0$ such that for $n\le s<n+\epsilon$ and any nonnegative continuous density of compact support $d\mu=\rho\,dx$,

$$
\sup_{x\in\mathbb R^d,\ r>0}r^{-s}\mu(B(x,r))
+\sup_{x\in\mathbb R^d}|R^s\mu(x)|
\le C\sup_{x\in\mathrm{supp}\,\mu}|R^s\mu(x)|.
$$

Here $R^s\mu(x)=\int (x-y)|x-y|^{-s-1}\,d\mu(y)$.

For $n<s<n+\epsilon$, Theorem 5.1 excludes nonzero reflectionless measures of $s$-growth. This answers [Question 1.2(a) of Jaye and Nazarov](https://arxiv.org/abs/1507.08329) in the same open right neighborhoods. The lengths of the neighborhoods are qualitative.

## Weighted triangle kernels

The lists of remaining cases in [N047](https://github.com/paatai/nazarov-problems/blob/e23e0bd2c9e121f2f431ff42e945a4b6193aad20/problems/N047-maximum-principle-for-riesz-transforms-below-cod/problem.tex#L270-L279) and [N052](https://github.com/paatai/nazarov-problems/blob/e23e0bd2c9e121f2f431ff42e945a4b6193aad20/problems/N052-classification-of-reflectionless-measures-for-th/problem.tex#L499-L508) start with order six in dimension twelve. There the radial multiplier changes sign at low frequencies. Proposition 1.2 corrects the sign using kernels whose sum over a triangle's vertices vanishes. Their radial integral is zero at every fixed angle. This additional identity controls the first spherical harmonic and cancels a boundary contribution when the measure tends to a plane.

The calculation requires five direct pairs. Restriction to a hyperplane and passage to a product with one-dimensional Lebesgue measure give the other twelve.

## Reproducing the certificate

Use Python 3.12 with assertions enabled. Install the dependency in a fresh environment and run the verifier from this directory.

```sh
python -m pip install python-flint==0.9.0
python -B verify.py
```

For a single direct pair append its integer order, for example `python -B verify.py 6`. The verifier uses exact rational polynomials in the angular and high-frequency ranges and Arb enclosures at 95 bits in the remaining rectangles. These calculations are part of the proof. The paper supplies the analytic arguments. No Lean formalization is included.

Compile `paper.tex` with XeLaTeX, Times New Roman and TeX Gyre Termes Math installed. Repeat until the references stabilize.

## 十五维及以下的里斯变换最大值原理与加权零形式

原题清单从十二维六阶起留下空缺。这篇补齐了十二至十五维的全部剩余整数阶，另解出十六维六阶。新增的 17 组维数与阶数共用一个右邻域长度和最大值估计常数。在这些开右邻域内，满足相应增长条件的无反射测度都为零。

## Citation

Zirun Nie. The Riesz maximum principle through dimension fifteen and weighted null forms. Preprint, version 1.0, 31 December 2026. https://github.com/GhoulRabbit/weighted-riesz-maximum-principle/tree/v1.0

[Citation file](CITATION.cff) · [File checksums](SHA256SUMS)

```bibtex
@unpublished{Nie2026WeightedRiesz,
  author = {Nie, Zirun},
  title = {The {Riesz} maximum principle through dimension fifteen and weighted null forms},
  year = {2026},
  note = {Preprint, version 1.0, 31 December 2026},
  url = {https://github.com/GhoulRabbit/weighted-riesz-maximum-principle/tree/v1.0}
}
```
