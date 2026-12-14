# Order reversals at the boundary of price manipulation

Zirun Nie · Qiuzhen College, Tsinghua University · 14 December 2026 · Version 1.0

[Paper (PDF)](paper.pdf) · [Paper page](https://ghoulrabbit.github.io/fractional-reversals/) · [TeX source](paper.tex)

## How many buy-sell reversals are needed near the critical slippage threshold for transient impact?

For signed power impact of order δ between zero and one and decay t^(α−1) with 0 < α < 1, the loss from limiting the number of reversals to n is of order n^(−α). The same order holds for n equal execution cells. No nonzero deterministic square-integrable round trip breaks even at the threshold. A limiting mixture has to use opposite rates over an interval.

In Gordon Ritter’s square-root case with decay t^(−1/4), the common slippage coefficient is between 0.02426354 and 0.06893707. The free-terminal permanent problem has an exact one-dimensional solution. The transient problem has a convergent algebraic approximation with an explicit tail bound. Its exact numerical value is still open.

## 瞬时冲击呈平方根、冲击随时间幂律衰减时，多少滑点能排除往返交易获利？需要多少次买卖换向才能检出模型漏洞？

论文证明自由选择时间和速度时，限制换向次数会漏掉一段仍可获利的成本区间，并求出这段区间随次数缩小的精确阶。文中还给出自由终端持仓时永久冲击模型的精确解，并把 Ritter 的基准例临界系数夹在 0.02426354 与 0.06893707 之间。数据来自模型构造，附可复现的整数核验、图表和搜索程序。

## Relation to earlier work

Ritter formulates the threshold and solves the balanced permanent square-root problem. Sha verifies earlier bounds in Lean. Lee constructs zero-cost-model violations and studies block counts near a linear impact law. Here the exponent is fixed and costs approach the safety boundary. The upper bound uses Ritter's published permanent result. The new free-terminal calculation alone gives an upper bound of 0.076827.

[Ritter, Theorem 3 and Remark 2](https://doi.org/10.3390/investment1010002) · [Sha's prior bounds](https://github.com/Steven-AgN3/market-impact-bounds) · [Lee, Section 9](https://arxiv.org/abs/2609.02447) · [Replication guide](REPLICATION.md) · [Model inputs](cells.csv) · [Second calculation](audit.py)

## Verification and scope

Run python -I audit.py rebuilt to regenerate the arithmetic table and the plot, and compare the output with audit.txt. Numerical checks cover the finite certificates. The analytic proofs in this preprint have not been formally verified.

Run `python verify.py` with Python 3.10 or later, standard library and assertions enabled. [Verification code](verify.py) · [Recorded output](verification.txt). To build the paper, run XeLaTeX twice on `paper.tex` with Times New Roman and TeX Gyre Termes Math installed.

Zirun Nie proposed a program of reproducible finance research. Astra, an OpenAI Codex assistant, selected the question, developed the proofs and example, wrote and ran the checks and drafted and revised the manuscript.

PDF SHA-256 `4fac17de0e248f5a09809f0307e31f9bb887e8cdcf942a972e8cb0ce478fba1f`.

## Citation

Zirun Nie. Order reversals at the boundary of price manipulation. Preprint, version 1.0, 14 December 2026. https://ghoulrabbit.github.io/fractional-reversals/
