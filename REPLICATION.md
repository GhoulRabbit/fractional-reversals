# Reproducing the bounds on reversal costs

All inputs are generated from the normalized model in the paper. No proprietary feeds, live order records, return forecasts or network calls are needed. The motivating parameters come from [Ritter, Theorem 3 and Remark 2](https://doi.org/10.3390/investment1010002). Section 8 uses the published balanced permanent bound from his Proposition 3 and Appendix A. A second, slightly wider upper bound uses only the free-terminal estimate proved here.

## Integer checks

In an empty folder containing the archive contents, run

```text
python -I verify.py
python -I audit.py rebuilt
xelatex -no-shell-escape -halt-on-error paper.tex
xelatex -no-shell-escape -halt-on-error paper.tex
```

Use Python 3.10 or later with assertions enabled. Both programs use only the standard library. The checked environment used CPython 3.12.14. XeLaTeX requires Times New Roman, TeX Gyre Termes Math, TikZ, unicode-math, microtype, booktabs, geometry, needspace and the usual AMS packages. The compiled article already contains the figure and table.

* Compare the numeric output to `verification.txt` and `audit.txt`. Line endings may differ across operating systems. With the argument `rebuilt`, the second program also writes `moments.tex` and `grid.tex` under that folder. Compare those with the supplied sources or place the copies beside the paper before recompiling. Without an argument the audit writes only to standard output.
* The first program works with outward rounding on a fixed decimal lattice. It bisects the parameter interval for the open permanent cost, checks both upper bounds and accumulates rational coefficients for each distinct fourth root in the two-rate example. The 16- and 256-cell checks group consecutive rows into distributions with several atoms, keeping all four moments. They are lower tests by the full cell optimization in Section 6. The 4,096-cell calculation is the one used in the article.
* The second program recomputes the correction to row 4007 as a rational number, forms lag correlations via base-256 integer polynomial products, checks selected lags by direct multiplication and encloses each kernel weight. It calculates both profits for the matched inventories and generates the deterministic grid table. Its square-root inputs are rounded to within 10^(-24). The error bound uses the integrated unit kernel 16/21. The smooth lines in the illustration join a subset of cell centers. All numerical comparisons use the complete series.
* The two programs were written by the same assistant. They check finite parts of the argument. They do not validate the entire functional-analytic proof or establish numerical optimality.

## Inputs

Each of 4,096 rows of `cells.csv` contains three integer fields a, b and p. Divide each by 100,000,000. Square the first and take minus the square of the second to obtain rates. The third field is the positive-rate fraction before exact volume correction. The correction and the row number are specified in Section 8. In the integer comparison the corrected fractions have a common denominator R. The raw vectors U and X have units R S^2 and R S, the raw cost sums units R S^4 and R S^2, where S is 100,000,000. Grouping g cells replaces R by gR in the final normalized lag formula.

SHA-256 for the supplied CSV with LF endings

```text
911f1dec79f0a3324d635355329ef965210e93777cee8f112f5b46673957094a
```

## Optional discovery run

Only `search.py` uses third-party packages. Run it in a separate directory with the supplied `requirements.txt`. In the original environment the BLAS and OpenMP thread counts were one. The search creates `trial.csv` in the working directory and refuses to overwrite it. Test a result with `python -I verify.py trial.csv`. This will reject any candidate that misses the advertised lower test or fails the feasibility checks. Float optimizers on other libraries or platforms may give different candidates. No optimizer output is used as a proof of maximality.

The search starts from positive fractions 0.99 through the first 88 percent of the clock, then 0.01. Its magnitude coordinates are the square roots of the rate magnitudes. It balances the two sides at every objective evaluation, optimizes the negative scale-free quotient by L-BFGS-B, rescales to equal cost moments and splits each cell in two for the next resolution. The starting values do not restrict the space in the theorems.
