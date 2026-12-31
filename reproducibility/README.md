# Reproducibility materials

This directory documents the computational evidence for the manuscript "Direction-Preferring Confidence Intervals." It is separate from the installable `DirectedCI` R package while using the package implementation as its computational core.

## Data provenance

No individual participant data are included or required. The application analyses use aggregate endpoint estimates and confidence limits transcribed from published trial results:

- VITAL: Manson et al. (2019), https://doi.org/10.1056/NEJMoa1811403
- SURPASS-CVOT: Nicholls et al. (2025), https://doi.org/10.1056/NEJMoa2505928

The corresponding machine-readable files are:

- `data/vital_secondary_outcomes.csv`
- `data/surpass_cvot_ratio_endpoints.csv`
- `data/surpass_cvot_difference_endpoints.csv`

The GWAS example uses the 14 published summary records in `Simulations and Figures/Real Examples/GWAS/gwas_heart.csv` (Aouizerat et al., https://doi.org/10.1186/1471-2261-11-29). We use the two-sided absolute threshold `qnorm(1 - 0.05/(2*319222))` with 14 selections. This is an illustration using selected estimates. The unselected test statistics are unavailable.

The CSV files reproduce the aggregate values used by the canonical application scripts under `Simulations and Figures/Real Examples/`.

## Data dictionary

### VITAL

- `index`: display order used in the analysis.
- `name`: endpoint label.
- `y`: reported hazard ratio.
- `lower`, `upper`: reported 95% confidence limits.
- `source_doi`: DOI of the source publication.

### SURPASS-CVOT ratio endpoints

- `name`: endpoint label.
- `HR`: reported hazard ratio.
- `CI_lower`, `CI_upper`: reported confidence limits.
- `source_doi`: DOI of the source publication.

### SURPASS-CVOT difference endpoints

- `name`: endpoint label.
- `estimate`: reported between-group difference.
- `CI_lower`, `CI_upper`: reported confidence limits.
- `pref_neg`: whether lower values define the prespecified preferred direction.
- `source_doi`: DOI of the source publication.

## Reproduce the paper

Download and extract the [full DirectedCI 0.4.0 source archive](https://github.com/tfrostig/DirectedCI/archive/refs/tags/v0.4.0.zip). Release v0.3.0 predates the endpoint corrections. Restore the environment from the repository root, then install the local package and run the checks. In R, install renv if needed and run `renv::restore()`.

```sh
R CMD INSTALL .
Rscript reproducibility/check_data.R
Rscript reproducibility/run_reproduction.R slow plot
Rscript reproducibility/check_results.R
Rscript -e 'testthat::test_local(".")'
Rscript validation/run_validation.R
```

The plot command regenerates the 16 paper figures from the checked-in simulation results, recomputes all applications and writes their CSVs next to the corresponding scripts. The numerical validation command also refreshes the copies under `validation/generated/manuscript_assets`. The legacy equation registry uses the earlier manuscript snapshot in `context`. For the current figure list use [the figure map](figures.md). The older notebooks, `_legacy` scripts and `simulation_result_100.csv` are historical only.

For a complete simulation run use the following commands. This replaces cached results. The default worker count is four, with serial execution on Windows. Set DIRECTEDCI_CORES to change it. Each of the 168 selection settings and 161 single-effect settings uses 2,000,000 replicates. Each setting has its own seed, independent of the number of workers. Full simulation requires Rcpp and a C++ compiler. See [the simulation notes](full/README.md).

```sh
Rscript reproducibility/run_reproduction.R slow all
Rscript reproducibility/check_results.R
```

For a smoke test, `Rscript reproducibility/run_reproduction.R fast all` runs small simulations under `tmp/fast-reproduction`. These estimates are unsuitable for inference. The full-result checks use the production caches.

## Interpretation

- For each interval, equality at an open endpoint is a miss. A lower limit of zero gives a weak positive determination and gives a strict one only if zero is excluded. Reverse the signs for a negative determination.
- FCR averages per-replicate error proportions, with zero for empty selections. mFCR divides total misses by total selections. Its standard error uses the replicate-level ratio influence function.
- WSD and SSD average the weak and strict correct-sign fractions among selected nonzero coordinates within eligible replicates. The signed minimum is the point of the interval closure nearest zero. Null-only settings have no sign rate.
- VITAL and SURPASS-CVOT use log-width standard errors for ratio estimates and ordinary widths for differences. For SURPASS-CVOT, select from the 12 key secondary endpoints in Table 2 of Nicholls et al. using the published 95% intervals. Two hazard ratio intervals exclude one and five difference intervals exclude zero. The myocardial infarction interval includes one. All seven endpoints use the same BY error level of 7 × 0.05 / 12. Standard errors enter the interval calculations after selection.
- Table S1 comes from `gwas_summary.csv` in the GWAS folder. The strict count uses zero membership, while the column named above counts positive numerical lower limits. The old cutoff sensitivity uses `gwas_previous_cutoff.csv`.

The code is distributed under the MIT licence. Cite the primary reports when using their aggregate data.
