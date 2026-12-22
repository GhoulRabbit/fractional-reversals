# Order reversals at the boundary of price manipulation

Zirun Nie · Qiuzhen College, Tsinghua University · 15 December 2026 · Version 2.0

[Paper (PDF)](paper.pdf) · [Paper page](https://ghoulrabbit.github.io/fractional-reversals/) · [TeX source](paper.tex)

## Discretization error near the critical slippage threshold

How much does a fixed execution grid miss near the critical slippage threshold?

For signed power impact with exponent 0 < δ < 1, memory t^(α−1) with 0 < α < 1 and common cost on turnover and integrated squared speed, the critical slippage threshold falls by L_rev n^(−α) + o(n^(−α)) under a budget of n reversals. A grid of n equal ticks incurs the same power law with L_grid strictly greater than L_rev. Each coefficient is the minimum of an explicit functional over the unrestricted optimizing mixtures.

Version 2 answers the question left open in the first version. Theorem 6.1 gives both coefficients and the allocation of reversals. Corollary 8.1 gives the leading flat fee per reversal. Theorem 8.2 determines local run lengths with flexible timing and the limiting frequency of every finite buy-sell pattern on a clock. At a buy share of one third, with α = 3/4, the local cost ratio is (3/2)^(3/4). The ratio for a whole day also depends on the time shares chosen by optimizing mixtures.

For square-root impact with decay t^(−1/4), the common slippage coefficient lies between 0.02426354 and 0.06893707 in Ritter’s normalization. The free-terminal permanent problem has a one-dimensional solution. A finite algebraic approximation with an explicit error bound specifies the transient threshold. Its exact numerical value remains open.

## 临界滑点与固定执行网格的误差

瞬时冲击非线性、冲击随时间衰减时，多少滑点能排除往返交易获利？固定交易时钟会漏掉多少机会？

在同一模型里，限制买卖换向次数与限制下单时点，会让临界滑点以相同的幂次下降。新版求出两种误差的首项，证明固定时钟的首项系数严格更大，并给出自由换向时的最优时间分配和固定时钟下任意一串买卖的局部出现频率。平方根冲击基准例的临界系数介于 0.02426354 与 0.06893707 之间。数值来自模型构造。

## Relation to earlier work

Ritter gives the scale reduction and the balanced permanent square-root bound. Sha verifies earlier bounds in Lean. Lee studies block counts as the impact law approaches linearity. We hold the law fixed and let the cost approach its critical value. Local periodicity has precedents in the work of Giuliani, Lebowitz and Lieb and in Hubbard’s generalized Wigner lattices. The new comparison uses an averaging argument for a nonlinear, causal cost and a matching construction that preserves volume.

[First version (14 December 2026)](https://github.com/GhoulRabbit/fractional-reversals/tree/2a47da603972ea65822bfb60f80435ffffe0ae7d) · [Ritter’s threshold](https://doi.org/10.3390/investment1010002) · [Sha’s bounds](https://github.com/Steven-AgN3/market-impact-bounds) · [Lee, Section 9](https://arxiv.org/abs/2609.02447) · [Replication guide](REPLICATION.md) · [Model inputs](cells.csv) · [Lag calculation](audit.py) · [Integer local costs](localcost.py) · [Fourier cross-check](waves.py)

## Verification and scope

Run python -I audit.py rebuilt, python -I localcost.py rebuilt and python -I waves.py rebuilt to regenerate both tables and figures. The four checks matched their recorded results in a clean directory. The optional search reproduced the 4,096-row CSV byte for byte. These computations check the numerical examples. The asymptotic results are analytic and have no accompanying Lean proof.

Run `python verify.py` with Python 3.10 or later, standard library and assertions enabled. [Verification code](verify.py) · [Recorded output](verification.txt). To build the paper, run XeLaTeX twice on `paper.tex` with Times New Roman and TeX Gyre Termes Math installed.

I proposed a program of reproducible finance research. Astra, an AI assistant from OpenAI, selected the problem, developed the proofs and examples, wrote and ran the checks, and wrote and revised the manuscript.

PDF SHA-256 `00bae409a922cd724ae7fbffe6e6f4e17816d6b285cb6908c9b1cabb48fd4372`.

## Citation

Zirun Nie. Order reversals at the boundary of price manipulation. Preprint, version 2.0, 15 December 2026. https://ghoulrabbit.github.io/fractional-reversals/
