# Reproducing the bounds on reversal costs

All inputs are generated from the normalized model in the paper. No proprietary feeds, live order records, return forecasts or network calls are needed. The motivating parameters come from [Ritter, Theorem 3 and Remark 2](https://doi.org/10.3390/investment1010002). Section 11 uses the published balanced permanent bound from his Proposition 3 and Appendix A. A second, slightly wider upper bound uses only the free-terminal estimate proved here.

## Integer certificates and Fourier checks

In an empty folder containing the archive contents, run

```text
python -I verify.py
python -I audit.py rebuilt
python -I localcost.py rebuilt
python -I waves.py rebuilt
xelatex -no-shell-escape -halt-on-error paper.tex
xelatex -no-shell-escape -halt-on-error paper.tex
```

Use Python 3.10 or later with assertions enabled. All four checks use only the standard library. The checked environment used CPython 3.12.14. XeLaTeX requires Times New Roman, TeX Gyre Termes Math, TikZ, unicode-math, microtype, booktabs, geometry, needspace and the usual AMS packages. The compiled article already contains the figures and tables.

* Compare the numeric output to `verification.txt`, `audit.txt`, `localcost.txt` and `waves.txt`, in that order. Line endings may differ across operating systems. With the argument `rebuilt`, the second program writes `moments.tex` and `grid.tex` under that folder. The third writes `localrows.tex`, and the fourth reads the supplied `localcost.txt` and writes `localplot.tex`. Compare those with the supplied sources or place the copies beside the paper before recompiling. Without an argument these checks only print the results.
* The first program works with outward rounding on a fixed decimal lattice. It bisects the parameter interval for the open permanent cost, checks both upper bounds and accumulates rational coefficients for each distinct fourth root in the two-rate example. The 16- and 256-cell checks group consecutive rows into distributions with several atoms, keeping all four moments. They are lower tests by the full cell optimization in Section 9. The 4,096-cell calculation is the one used in the article.
* The second program recomputes the correction to row 4007 as a rational number, forms lag correlations via base-256 integer polynomial products, checks selected lags by direct multiplication and encloses each kernel weight. It calculates both profits for the matched inventories and generates the deterministic grid table. Its square-root inputs are rounded to within 10^(-24). The error bound uses the integrated unit kernel 16/21. The smooth lines in the illustration join a subset of cell centers. All numerical comparisons use the complete series.
* In Section 6 the experiment uses seven rational buy shares. The third script uses the integer fourth roots of powers with scale 10^23 and 262,144 lags, with an explicit bound on the infinite remainder. The widths of the reported intervals include outward rounding to nine places. Each such check certifies the five-place rounding in Table 1. For share k/m the single-run comparison dilates the period from two to m. This multiplies the cost by (m/2)^(3/4).
* The fourth script evaluates the Fourier series instead, grouping frequencies by their residues modulo the length of a word. In each group it sums 8,192 terms then approximates the tail by an integral with a half-step correction. This floating-point check also tests every nonconstant labelled binary cycle of lengths 2 through 12 against both lower bounds, and tests equality on the clock against the balanced-count condition. Tolerance is 10^(-11). Figure 1 joins these Fourier evaluations at multiples of 1/240. Last digits and plot text may vary with the math library.
* All four programs were written by the same assistant. They cover finite certificates and cross-checks. The proof of the asymptotic laws is analytic. The plots use model quantities and do not estimate a trading opportunity in observed markets.

## Inputs

Each of 4,096 rows of `cells.csv` contains three integer fields a, b and p. Divide each by 100,000,000. Square the first and take minus the square of the second to obtain rates. The third field is the positive-rate fraction before exact volume correction. The correction and the row number are specified in Section 11. In the integer comparison the corrected fractions have a common denominator R. The raw vectors U and X have units R S^2 and R S, the raw cost sums units R S^4 and R S^2, where S is 100,000,000. Grouping g cells replaces R by gR in the final normalized lag formula.

SHA-256 for the supplied CSV with LF endings

```text
911f1dec79f0a3324d635355329ef965210e93777cee8f112f5b46673957094a
```

## Optional discovery run

Only `search.py` uses third-party packages. Run it in a separate directory with the supplied `requirements.txt`. In the original environment the BLAS and OpenMP thread counts were one. The search creates `trial.csv` in the working directory and refuses to overwrite it. Test a result with `python -I verify.py trial.csv`. This will reject any candidate that misses the advertised lower test or fails the feasibility checks. Float optimizers on other libraries or platforms may give different candidates. No optimizer output is used as a proof of maximality.

The search starts from positive fractions 0.99 through the first 88 percent of the clock, then 0.01. Its magnitude coordinates are the square roots of the rate magnitudes. It balances the two sides at every objective evaluation, optimizes the negative scale-free quotient by L-BFGS-B, rescales to equal cost moments and splits each cell in two for the next resolution. The starting values do not restrict the space in the theorems.
