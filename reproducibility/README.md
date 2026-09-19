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

## Software environment

The package metadata are in `DESCRIPTION`; the complete development and manuscript environment, including `dplyr`, `tidyr`, `ggplot2`, and `ggh4x`, is recorded in `renv.lock`. From the repository root, restore that environment before reproducing manuscript figures:

```r
install.packages("renv")
renv::restore()
```

Install the local package before running the manuscript workflow:

```sh
R CMD INSTALL .
```

## Reproduction workflow

Run the fast workflow from the repository root:

```sh
Rscript reproducibility/check_data.R
Rscript reproducibility/run_reproduction.R fast all
```

The first command validates the aggregate inputs. The second runs every canonical figure script and writes `validation/generated/reproduction_results.csv`. Use `slow` instead of `fast` for the full simulation settings. Use `plot` instead of `all` to regenerate figures from the included cached simulation results without rerunning the simulations:

```sh
Rscript reproducibility/run_reproduction.R fast plot
```

Numerical and mathematical validation can be run separately:

```sh
Rscript validation/run_validation.R
```

Package tests and a CRAN-style package check are run with:

```sh
Rscript -e 'testthat::test_local(".")'
R CMD build .
R CMD check --as-cran DirectedCI_0.3.0.tar.gz
```

## Expected outputs

The figure scripts write PDFs within their respective directories under `Simulations and Figures/`. Cached simulation results are included so that the plot-only workflow does not require a long simulation run. Validation outputs and checksums are stored under `validation/generated/`.

## Licensing and citation

The DirectedCI code is distributed under the MIT license. The source publications retain their respective rights. Users of these aggregate values should cite the original VITAL and SURPASS-CVOT publications listed above.
