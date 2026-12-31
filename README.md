# The Riesz maximum principle up to order five and codimension five

Zirun Nie · Qiuzhen College, Tsinghua University · Version 2.0, 31 December 2026

[Paper](https://ghoulrabbit.github.io/weighted-riesz-maximum-principle/paper.pdf) · [Repository PDF](paper.pdf) · [Source](paper.tex) · [Paper page](https://ghoulrabbit.github.io/weighted-riesz-maximum-principle/) · [Version 2.0](https://github.com/GhoulRabbit/weighted-riesz-maximum-principle/tree/v2.0) · [Version 1.0](https://github.com/GhoulRabbit/weighted-riesz-maximum-principle/tree/v1.0)

We prove the Eiderman–Nazarov maximum principle at orders four and five and at codimensions four and five in every dimension. The results also cover all integer orders through dimension fifteen and order six in dimension sixteen. Each new case includes a right neighborhood and excludes nonzero reflectionless measures in its interior.

## Problem and results

Does the maximum principle for Riesz transforms hold in every dimension at integer order or codimension at most five? What happens for order six in dimension twelve and all integer orders through dimension fifteen? Can nonzero reflectionless measures of s-growth exist just above these orders?

Theorems 6.1 and 6.2 establish the maximum principle and density estimate at orders four and five in all dimensions, uniformly on a right neighborhood in each fixed dimension. In the open right neighborhoods there are no nonzero reflectionless measures of the corresponding growth.

Theorem 7.1 treats the complementary orders d−5 and d−4 in every dimension d ≥ 16. A weighted Fourier duality in a continuously varying dimension and restriction of angular kernels give the conclusion without further numerical estimates.

Theorem 1.1 covers (d,n) = (12,6), all 13 ≤ d ≤ 15 with 5 ≤ n ≤ d−5, and (16,6). Together with prior results this gives the maximum principle for every integer 1 ≤ s &lt; d ≤ 15.

For these seventeen pairs and some common ε &gt; 0, when n ≤ s &lt; n+ε both the growth sup μ(B(x,r))/rˢ and the supremum of the Riesz field are bounded by a constant times its supremum on the support, for every nonnegative continuous density of compact support.

Theorem 5.1 answers Jaye and Nazarov’s Question 1.2(a) for n &lt; s &lt; n+ε in these seventeen cases. Every reflectionless measure of s-growth vanishes.

A family of weighted triangle kernels restores positivity at low frequencies. Each kernel sums to zero over the vertices and has zero radial integral at every angle strictly between zero and π. The second identity also cancels a boundary term in the flat limit.

## 阶数或余维数至多为五的里斯变换最大值原理

修订版证明了任意维数的四阶、五阶及余维四、五的最大值原理。结合已有定理，阶数或余维数至多为五的所有正整数阶均已覆盖。第一版还补齐了十二至十五维的全部整数空缺和十六维六阶。对文中各组参数，在整数及其右侧一段区间上，密度和全空间最大值都由支撑上的场强上界控制。在开右邻域内，具有相应增长的无反射测度必为零。常数与区间长度可随维数改变。

## Problem sources and related work

- [Eiderman and Nazarov, On the maximum principle for the Riesz transform, Conjecture 1.1](https://arxiv.org/abs/1701.04500)
- [Jaye and Nazarov, Reflectionless measures for Calderón–Zygmund operators II, Question 1.2(a)](https://arxiv.org/abs/1507.08329)
- [Ivanisvili (curator), N047, remaining cases for the maximum principle](https://github.com/paatai/nazarov-problems/blob/e23e0bd2c9e121f2f431ff42e945a4b6193aad20/problems/N047-maximum-principle-for-riesz-transforms-below-cod/problem.tex#L270-L279)
- [Ivanisvili (curator), N052, classification of reflectionless measures](https://github.com/paatai/nazarov-problems/blob/e23e0bd2c9e121f2f431ff42e945a4b6193aad20/problems/N052-classification-of-reflectionless-measures-for-th/problem.tex#L499-L508)
- [Ivanisvili (curator), The maximum principle for Riesz transforms of integer order, Theorems 1–3](https://github.com/paatai/nazarov-problems/blob/e23e0bd2c9e121f2f431ff42e945a4b6193aad20/paper/riesz-max-principle-integers/main.tex#L66-L99)
- [Ivanisvili (curator), Reflectionless measures for Riesz transforms of dimension slightly larger than an integer](https://github.com/paatai/nazarov-problems/blob/e23e0bd2c9e121f2f431ff42e945a4b6193aad20/paper/reflectionless-near-integers/main.tex)
- [Ivanisvili (curator), Square functions, Riesz transforms and all odd kernels of dimension greater than one, Theorems 1.3 and 1.4](https://github.com/paatai/nazarov-problems/blob/a7b4b231b377a2ed7438bb72c4836aa875566f9f/paper/square-function-riesz-all-odd-kernels/main.tex#L133-L147)

## Supplementary files

- [polynomials.py](polynomials.py)
- [verification.txt](verification.txt)
- [verify.py](verify.py)
- [verify5.py](verify5.py)

## Verification

The five direct pairs are checked with rational polynomials and 95-bit Arb interval arithmetic. Section 6 uses exact polynomial inequalities and 86-bit Arb intervals for the all-dimensional coefficient comparison. Section 7 is analytic. No Lean formalization is included.

## Search terms

- Eiderman Nazarov maximum principle Riesz transforms integer order six dimension twelve
- Riesz transform maximum principle all integer orders through dimension fifteen
- Jaye Nazarov reflectionless measures noninteger near integers Riesz transform
- 里斯变换 最大值原理 整数阶 十二维 六阶 无反射测度
- Riesz transform maximum principle fourth fifth order all dimensions
- Riesz maximum principle codimension four five weighted Fourier duality
- 里斯变换 最大值原理 余维 四 五 无反射测度

## Citation

Zirun Nie. The Riesz maximum principle up to order five and codimension five. Preprint, version 2.0, 31 December 2026. https://github.com/GhoulRabbit/weighted-riesz-maximum-principle/tree/v2.0

[Citation file](CITATION.cff) · [File checksums](SHA256SUMS)

```bibtex
@misc{Nie2026WeightedRieszMaximumPrinciple,
  author = {Nie, Zirun},
  title = {{The Riesz maximum principle up to order five and codimension five}},
  year = {2026},
  note = {Preprint, version 2.0},
  url = {https://github.com/GhoulRabbit/weighted-riesz-maximum-principle/tree/v2.0}
}
```
