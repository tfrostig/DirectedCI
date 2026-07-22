## Canonical color / label / linetype mappings shared by every figure.
## Sourced from per-figure scripts; never run standalone.
##
## Colors and labels follow the Manson_Analysis.Rmd reference figures so that
## every paper figure uses the same palette.

method_colors <- c(
  # Marginal / unadjusted family
  "Standard"            = "#d7191c",   # raw 95% CI, no multiplicity adjustment
  "Unadjusted"          = "#d7191c",   # alias
  "Bonferroni"          = "gray50",
  # BY-adjusted family
  "BY Unadjusted"       = "#2b83ba",
  "BY DP+"              = "#2b83ba",
  "BY DP-"              = "#00CED1",
  "BY MP"               = "#abdda4",
  # Conditional family
  "Conditional DP+"     = "#000000",
  "Conditional DP-"     = "#000000",
  "Conditional Unadjusted" = "#fdae61",
  "Conditional MP"      = "#5e4fa2",
  # Other
  "One-Sided"           = "#000000",
  "Conditional One-Sided" = "#000000",
  "FCR"                 = "grey",
  # Generic family labels (for plots that don't specify direction)
  "DP+"                 = "#2b83ba",
  "DP-"                 = "#1a5276",
  "MP"                  = "#abdda4",
  "BY"                  = "#984EA3"
)

# Display order for legends (most-common first)
method_levels <- c(
  "Standard", "Bonferroni",
  "BY Unadjusted", "BY DP+", "BY DP-", "BY MP",
  "Conditional Unadjusted", "Conditional DP+", "Conditional DP-", "Conditional MP",
  "Unadjusted", "DP+", "DP-", "MP", "BY", "One-Sided"
)

setting_linetypes <- c(
  "Conditional"  = "solid",
  "BY Adjusted"  = "twodash",
  "Bonferroni"   = "dotdash"
)
