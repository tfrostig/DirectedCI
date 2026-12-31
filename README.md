# DirectedCI

Direction-Preferring Confidence Intervals for Normal Means

## Overview

`DirectedCI` implements direction-preferring confidence intervals for location parameters under normal models. The package provides both **marginal (unconditional)** and **conditional** confidence intervals using three methods:

- **Direction Preferring (DP)**: Asymmetric CIs that allocate more coverage probability to the preferred direction
- **Modified Pratt (MP)**: Alternative asymmetric CIs based on Pratt's approach
- **Shortest**: Standard symmetric CIs (for comparison)

These methods are based on acceptance-region inversion. The acceptance regions and their exact inversions have nominal coverage. For backward compatibility, the public two-bound DP functions return the convex hull when an exact inversion is disconnected; that hull has at least nominal coverage and can be conservative. Validation artifacts report both representations.

## Repository layout

The repository supports two related uses without mixing their build paths:

- `R/`, `man/`, `tests/`, and `vignettes/` contain the installable R package.
- `reproducibility/` contains the data dictionary, machine-readable aggregate application data, and the manuscript reproduction entry point.
- `Simulations and Figures/` contains the canonical simulation and figure scripts used by the manuscript workflow.
- `validation/` contains numerical, mathematical, and manuscript-to-code validation artifacts.

[DirectedCI 0.4.0](https://github.com/tfrostig/DirectedCI/releases/tag/v0.4.0) preserves open endpoints in the simulation scores and revises the application analyses. The files in `context/` and `papers/` are historical. Start with [`reproducibility/README.md`](reproducibility/README.md) to reproduce the manuscript analyses. The reproducibility directories are excluded from the R package tarball through `.Rbuildignore`, so package installation remains lightweight.

## Installation

The package is currently available via GitHub. Install using `devtools` or `remotes`:

```r
# Install devtools if not already installed
install.packages("devtools")

# Install DirectedCI from GitHub
devtools::install_github("tfrostig/DirectedCI", ref = "v0.4.0")
```

Or using `remotes`:

```r
install.packages("remotes")
remotes::install_github("tfrostig/DirectedCI", ref = "v0.4.0")
```

## Quick Start

```r
library(DirectedCI)

# Example: Observed estimate with standard error
y <- 3.0    # Point estimate
sd <- 1.0   # Standard error
alpha <- 0.05

# ----- Marginal (Unconditional) CIs -----

# Shortest (symmetric) CI
shortest_marginal_ci_wrapper(y = y, sd = sd, alpha = alpha)

# Direction-Preferring CI (prefer positive direction)
direction_preferring_marginal_ci(
  y = y, sd = sd, r = 1.5, alpha = alpha, direction = "positive"
)

# Modified Pratt CI
modified_pratt_marginal_ci(
  y = y, sd = sd, r = 1.3, alpha = alpha, direction = "positive"
)

# ----- Conditional CIs (requires |y/sd| > ct) -----

ct <- qnorm(1 - alpha/2)  # Critical value (~1.96)

# Only valid when observation is significant: |y/sd| > ct
# In this example: |3.0/1.0| = 3.0 > 1.96 ✓

# Shortest Conditional CI
shortest_conditional_ci_wrapper(y = y, sd = sd, ct = ct, alpha = alpha)

# Direction-Preferring Conditional CI
direction_preferring_conditional_ci(
  y = y, sd = sd, ct = ct, r = 1.3, alpha = alpha, direction = "positive"
)

# Modified Pratt Conditional CI
modified_pratt_conditional_ci(
  y = y, sd = sd, ct = ct, r = 1.3, alpha = alpha, direction = "positive"
)
```

## Main Functions

### User-Friendly Wrappers

These functions handle standardization and return CIs on the original scale:

| Function | Description |
|----------|-------------|
| `direction_preferring_marginal_ci()` | Marginal DP CI |
| `direction_preferring_conditional_ci()` | Conditional DP CI |
| `modified_pratt_marginal_ci()` | Marginal MP CI |
| `modified_pratt_conditional_ci()` | Conditional MP CI |
| `shortest_marginal_ci_wrapper()` | Marginal shortest CI |
| `shortest_conditional_ci_wrapper()` | Conditional shortest CI |

### Internal Z-Scale Functions

For advanced users working on the standardized scale (Y ~ N(θ, 1)):

| Function | Description |
|----------|-------------|
| `dp_marginal_ci()` / `dn_marginal_ci()` | DP marginal CI (positive/negative) |
| `dp_conditional_ci()` / `dn_conditional_ci()` | DP conditional CI (positive/negative) |
| `mp_marginal_ci()` | MP marginal CI |
| `mp_conditional_ci()` | MP conditional CI |
| `shortest_marginal_ci()` | Shortest marginal CI |
| `shortest_conditional_ci()` | Shortest conditional CI |

### Plotting Functions

| Function | Description |
|----------|-------------|
| `plot_ci_comparison()` | Compare multiple CI methods in a forest plot |
| `plot_conditional_ar()` | Visualize conditional acceptance regions |

## Parameters

- **y**: Observed estimate
- **sd**: Standard error of the estimate
- **alpha**: Significance level (default: 0.05)
- **r**: Inflation factor for asymmetry (r >= 1; larger = more asymmetry)
- **ct**: Critical value for conditional CIs (typically `qnorm(1 - alpha/2)`)
- **direction**: Preferred direction (`"positive"` or `"negative"`)

## Return Value

By default, CI functions return a numeric vector of length 2: `c(lower, upper)`. Pass `details = TRUE` to retain endpoint topology, the reference value, reference/zero inclusion, and the sign-determination state. An open endpoint at zero is represented numerically by exactly zero and distinguished by its closure flag.

```r
ci <- direction_preferring_marginal_ci(y = 3, sd = 1, r = 1.5, direction = "positive")
lower_bound <- ci[1]
upper_bound <- ci[2]

details <- dp_marginal_ci(y = 1.8, r_l = 1.3, details = TRUE)
details[c("lower", "upper", "lower_closed", "upper_closed",
          "zero_included", "sign_determination")]
```

Inflation uses `r = L_asymmetric / L_standard >= 1`. Authoritative conversions are available through `epsilon_from_r_marginal()`, `r_from_epsilon_marginal()`, `epsilon_from_r_conditional()`, and `r_from_epsilon_conditional()`. They support vector inputs and the boundary mappings `r = 1` to `epsilon = alpha / 2` and `r = Inf` to `epsilon = 0`.

All scalar inputs are validated. Conditional CI functions require finite `y` and `ct`, `ct > 0`, and `abs(y) > ct`; observations in the selection gap are rejected.

## Example: Meta-Analysis with Selection

```r
library(DirectedCI)

# Load example data
dat <- metadat::dat.konstantopoulos2011

# Select significant studies
z_scores <- dat$yi / sqrt(dat$vi)
alpha <- 0.05
ct <- qnorm(1 - alpha/2)
significant <- which(abs(z_scores) > ct)

# Compute conditional CIs for significant studies
for (i in significant) {
  ci <- direction_preferring_conditional_ci(
    y = dat$yi[i],
    sd = sqrt(dat$vi[i]),
    ct = ct,
    r = 1.3,
    alpha = alpha,
    direction = "positive"
  )
  cat(sprintf("Study %d: [%.3f, %.3f]\n", i, ci[1], ci[2]))
}
```

## Vignette

For an introduction and a worked example using the Konstantopoulos (2011)
dataset, see the package vignette:

```r
vignette("getting-started", package = "DirectedCI")
```

## License

MIT License

## Issues and Contributions

- Report bugs: [GitHub Issues](https://github.com/tfrostig/DirectedCI/issues)
- Repository: [https://github.com/tfrostig/DirectedCI](https://github.com/tfrostig/DirectedCI)
