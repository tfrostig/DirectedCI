# Simulation notes

This archive uses the interval procedures in DirectedCI 0.3.0.9000. The scripts and caches supersede the earlier 1,000-replicate analysis for Figures S3, S4, S9 and S10. The plain forest plots are included. Use this archive for exact replication.

Run the commands in the parent README from the DirectedCI root with R 4.6, the locked environment and a C++ compiler. The plot workflow uses cached results. The full workflow rebuilds both numerical grids and both Monte Carlo studies. The two original scalar simulation entry points are reserved for the fast smoke test.

## Design

- The 168 selection configurations cross p of 20 and 50, four assigned fractions, three AR(1) correlations and seven effect sizes. Figures S3, S4 and S10 use correlation 0.7. S10 reuses the corresponding S3 cells. Each replicate uses independent Gaussian innovations in the stationary AR(1) recursion. The first round(p times fraction) coordinates receive the common mean. All methods share the same selected observations.
- The 161 effect sizes for S9 range from −4 to 4 by 0.05. At each value, each replicate generates one marginal normal observation and one conditional observation by inverse CDF sampling. Methods within each setting share these observations.
- Every configuration uses 2,000,000 replicates. Seeds equal 20261228 plus the row number of the design in design.R, with the single-effect grid following the 168 selection configurations. Separate streams are used even for identical all-null models. Only aggregate statistics are saved.
- The compiled code evaluates marginal intervals from the package cutoffs. For conditional limits it uses cubic splines fitted separately between regime boundaries at the two selection cutoffs. The grid is refined until the largest observed midpoint error is below 2e-9. This is an empirical numerical check. It does not bound the error between every pair of points. The grid covers selected absolute observations up to 14 and the code stops for larger values.
- The selection study uses zero FCR contribution for empty selections. mFCR is a ratio of totals. Its Monte Carlo standard error uses the replicate-level variance of misses minus the estimated ratio times the number selected. Sign rates average only over replicates with selected nonzero means. The WSD and SSD columns record weak and strict correct-sign rates. Length and signed minimum average within and then across nonempty selections.

## Checks

Run these optional checks from reproducibility/full with Rcpp installed. Run the full simulation first to generate the interpolation tables required by validation.R and verify_fcr.R.

~~~sh
Rscript validation.R
Rscript verify_fcr.R
Rscript stats.R
~~~

The first compares small samples in all 329 settings with direct package interval calls on the same observations. It writes the maximum absolute discrepancies for each setting to direct_check.csv. The second checks all two million draws for selected settings of Figure S3 independently in R using the original acceptance regions. The third reports comparisons from selection.csv and methods.csv. Standard errors in these files are on the same scale as their estimates.

Run `python3 independent_fcr.py` with NumPy and SciPy for a separate Gaussian quadrature check. It uses no R code or simulation draws. It reports the standard, MP and DP+ FCRs in that order for four consecutive signals of size ±3 among 20 coordinates and three correlations, plus a sensitivity check with evenly spaced signals.
