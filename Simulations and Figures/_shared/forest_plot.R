## Forest-plot helper used by Real Examples (SURPASS, GWAS, Manson §5.2-style).
## Sourced; never run standalone.

#' Build a tidy CI table of the BY-Adjusted and Conditional families.
#'
#' Output rows: one per (label × type). `type` values are the user-visible
#' method names: "Standard", "BY Unadjusted", "BY DP+/-", "BY MP",
#' "Conditional Unadjusted", "Conditional DP+/-", "Conditional MP".
#'
#' @param estimates Numeric vector of point estimates (original scale).
#' @param ses Standard errors (same length).
#' @param labels Endpoint / SNP names.
#' @param m Total tests for adjustment (BY uses alpha * k / m, Bonferroni alpha/m).
#' @param alpha Significance level.
#' @param direction "positive" or "negative".
#' @param r Inflation factor.
#' @param ct Selection threshold on z-scale.
#' @param k Number selected.
compute_ci_set <- function(estimates, ses, labels,
                            m, alpha = 0.05,
                            direction = c("positive", "negative"),
                            r = 1.3, ct = NULL, k = NULL) {
  direction <- match.arg(direction)
  dp_label  <- if (direction == "positive") "DP+" else "DP-"

  if (is.null(ct)) ct <- qnorm(1 - alpha / m)
  z_stats  <- estimates / ses
  selected <- abs(z_stats) > ct
  if (is.null(k)) k <- sum(selected)
  alpha_by <- alpha * k / m

  safe <- function(expr) tryCatch(expr, error = function(e) c(NA_real_, NA_real_))
  row_  <- function(label, type, y, lwr, upr, sel, stat, se) {
    data.frame(label = label, type = type,
               mean = y, lower = lwr, upper = upr,
               selected = sel, stat = stat, se = se,
               stringsAsFactors = FALSE)
  }

  rows <- list()
  for (i in seq_along(estimates)) {
    y <- estimates[i]; s <- ses[i]; lab <- labels[i]
    sel <- selected[i]; st <- z_stats[i]

    by_un <- safe(shortest_marginal_ci_wrapper(y, sd = s, alpha = alpha_by))
    by_dp <- safe(direction_preferring_marginal_ci(y, sd = s, r = r,
                                                   alpha = alpha_by,
                                                   direction = direction))
    by_mp <- safe(modified_pratt_marginal_ci(y, sd = s, r = r,
                                             alpha = alpha_by,
                                             direction = direction))
    rows[[length(rows) + 1]] <- row_(lab, "Standard",
                                      y, y + qnorm(alpha/2)*s, y - qnorm(alpha/2)*s,
                                      sel, st, s)
    rows[[length(rows) + 1]] <- row_(lab, "BY Unadjusted", y, by_un[1], by_un[2], sel, st, s)
    rows[[length(rows) + 1]] <- row_(lab, paste0("BY ", dp_label),
                                      y, by_dp[1], by_dp[2], sel, st, s)
    rows[[length(rows) + 1]] <- row_(lab, "BY MP",  y, by_mp[1], by_mp[2], sel, st, s)

    if (sel) {
      cd_un <- safe(shortest_conditional_ci_wrapper(y, sd = s, ct = ct, alpha = alpha))
      cd_dp <- safe(direction_preferring_conditional_ci(y, sd = s, ct = ct, r = r,
                                                         alpha = alpha,
                                                         direction = direction))
      cd_mp <- safe(modified_pratt_conditional_ci(y, sd = s, ct = ct, r = r,
                                                  alpha = alpha,
                                                  direction = direction))
      rows[[length(rows) + 1]] <- row_(lab, "Conditional Unadjusted",
                                        y, cd_un[1], cd_un[2], sel, st, s)
      rows[[length(rows) + 1]] <- row_(lab, paste0("Conditional ", dp_label),
                                        y, cd_dp[1], cd_dp[2], sel, st, s)
      rows[[length(rows) + 1]] <- row_(lab, "Conditional MP",
                                        y, cd_mp[1], cd_mp[2], sel, st, s)
    }
  }
  do.call(rbind, rows)
}

#' Render a horizontal forest plot of CIs (Manson §5.2 style).
#'
#' One panel, no faceting. Methods dodged vertically per label. Square points
#' for point estimates, horizontal errorbars for CIs.
#'
#' @param ci_set Output of compute_ci_set (or any df with label/type/mean/lower/upper).
#' @param method_levels_use Optional ordered vector of `type` values to keep & order.
#' @param x_label Label for the value axis.
#' @param ref_line Reference value (NULL to omit).
#' @param dodge_width Width passed to position_dodge.
forest_plot <- function(ci_set, method_levels_use = NULL,
                         x_label = "Estimate", ref_line = NULL,
                         dodge_width = 0.6, point_size = 3) {
  if (!is.null(method_levels_use)) {
    ci_set <- dplyr::filter(ci_set, type %in% method_levels_use)
    ci_set$type <- factor(ci_set$type, levels = method_levels_use)
  } else {
    keep <- intersect(method_levels, unique(ci_set$type))
    ci_set$type <- factor(ci_set$type, levels = keep)
  }
  ci_set$label <- factor(ci_set$label,
                          levels = ci_set %>%
                            dplyr::group_by(label) %>%
                            dplyr::summarise(s = mean(stat, na.rm = TRUE),
                                             .groups = "drop") %>%
                            dplyr::arrange(s) %>%
                            dplyr::pull(label))

  pos <- ggplot2::position_dodge(width = dodge_width)
  p <- ggplot2::ggplot(ci_set,
                       ggplot2::aes(y = label, x = mean, color = type)) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = lower, xmax = upper),
                            position = pos, linewidth = 0.9, width = 0.3,
                            orientation = "y") +
    ggplot2::geom_point(position = pos, size = point_size, shape = 15) +
    ggplot2::scale_color_manual(values = method_colors, name = "") +
    ggplot2::labs(x = x_label, y = "") +
    theme_paper() +
    ggplot2::theme(plot.title = ggplot2::element_text(face = "bold"),
                   panel.grid.minor = ggplot2::element_blank())

  if (!is.null(ref_line)) {
    p <- p + ggplot2::geom_vline(xintercept = ref_line,
                                  linetype = "dashed", color = "gray50",
                                  linewidth = 0.5)
  }
  p
}

#' Build long-format CI table for the two-facet (BY | Conditional) forest plot.
#'
#' Three methods per facet: Standard, MP, DP+/DP-. The Conditional facet rows
#' for non-selected endpoints are returned as NA (caller can drop them).
#'
#' @param k Number selected across the full BY family.
#'
#' @return data.frame with columns: label, mean_z, se, selected, setting,
#'   family ("Standard"/"MP"/"DP+"/"DP-"), type (full prefixed name),
#'   lower, upper.
compute_two_facet_long <- function(estimates, ses, labels,
                                    m, alpha = 0.05,
                                    direction = c("positive", "negative"),
                                    r = 1.3, ct = NULL, k = NULL) {
  direction <- match.arg(direction)
  dp_label  <- if (direction == "positive") "DP+" else "DP-"
  cond_dp   <- if (direction == "positive") dp_conditional_ci else dn_conditional_ci
  marg_dp   <- if (direction == "positive") dp_marginal_ci    else dn_marginal_ci
  marg_dp_args <- if (direction == "positive") "r_l" else "r_l"

  if (is.null(ct)) ct <- qnorm(1 - alpha / m)
  z_stats   <- estimates / ses
  selected  <- abs(z_stats) > ct
  R         <- if (is.null(k)) sum(selected) else k
  by_alpha  <- (R / m) * alpha

  safe_ci <- function(expr) tryCatch(expr, error = function(e) c(NA_real_, NA_real_))

  rows <- list()
  for (i in seq_along(estimates)) {
    z   <- z_stats[i]; se <- ses[i]; lab <- labels[i]; sel <- selected[i]

    # BY-adjusted family: alpha_corrected = alpha * R / m
    by_st <- safe_ci(shortest_marginal_ci(z, alpha = by_alpha))
    by_mp <- safe_ci(mp_marginal_ci(z, r = r, alpha = by_alpha))
    by_dp <- safe_ci(marg_dp(z, r_l = r, alpha = by_alpha))

    # Conditional family — only meaningful for selected
    if (sel) {
      cd_st <- safe_ci(shortest_conditional_ci(z, ct = ct, alpha = alpha))
      cd_mp <- safe_ci(mp_conditional_ci(z, ct = ct, r = r, alpha = alpha))
      cd_dp <- safe_ci(cond_dp(z, ct = ct, r = r, alpha = alpha))
    } else {
      cd_st <- cd_mp <- cd_dp <- c(NA_real_, NA_real_)
    }

    add <- function(setting, family, type, lwr, upr) {
      data.frame(label = lab, mean_z = z, se = se, selected = sel,
                 setting = setting, family = family, type = type,
                 lower = lwr, upper = upr, stringsAsFactors = FALSE)
    }

    rows[[length(rows) + 1]] <- dplyr::bind_rows(
      add("BY Adjusted CIs",  "Standard", "BY Standard",          by_st[1], by_st[2]),
      add("BY Adjusted CIs",  "MP",       "BY MP",                by_mp[1], by_mp[2]),
      add("BY Adjusted CIs",  dp_label,   paste0("BY ", dp_label), by_dp[1], by_dp[2]),
      add("Conditional CIs",  "Standard", "Conditional Shortest", cd_st[1], cd_st[2]),
      add("Conditional CIs",  "MP",       "Conditional MP",       cd_mp[1], cd_mp[2]),
      add("Conditional CIs",  dp_label,   paste0("Conditional ", dp_label), cd_dp[1], cd_dp[2])
    )
  }

  attr_out <- list(R = R, ct = ct, by_alpha = by_alpha, direction = direction)
  out <- dplyr::bind_rows(rows)
  attr(out, "info") <- attr_out
  out
}

#' Render the two-facet forest plot.
#'
#' @param df Long-format data with columns from compute_two_facet_long().
#'   Caller is expected to have transformed lower/upper/mean_z to the desired
#'   x-axis scale and stored as columns `x`, `xmin`, `xmax`.
#' @param dp_label "DP+" or "DP-".
#' @param ref_line x-coord of the dashed reference line.
#' @param x_label x-axis label.
#' @param x_trans optional ggplot2 scale transform name (e.g. "log").
#' @param x_breaks optional numeric breaks for the x-axis.
forest_two_facet <- function(df, dp_label,
                              ref_line = NULL,
                              x_label = "Estimate",
                              x_trans = NULL,
                              x_breaks = ggplot2::waiver()) {
  family_levels <- c("Standard", "MP", dp_label)
  family_colors <- c(Standard = "#d7191c", MP = "#abdda4")
  family_colors[[dp_label]] <- "#2b83ba"

  df$family  <- factor(df$family,  levels = family_levels)
  df$setting <- factor(df$setting,
                        levels = c("BY Adjusted CIs", "Conditional CIs"),
                        ordered = TRUE)
  df         <- dplyr::filter(df, !(is.na(xmin) & is.na(xmax)))

  p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = label, color = family)) +
    ggplot2::geom_errorbar(ggplot2::aes(xmin = xmin, xmax = xmax),
                            position = ggplot2::position_dodge(width = 0.7),
                            linewidth = 0.7, width = 0.4, orientation = "y") +
    ggplot2::geom_point(position = ggplot2::position_dodge(width = 0.7),
                         size = 2.2, shape = 15) +
    ggplot2::facet_grid(. ~ setting) +
    ggplot2::scale_color_manual(name = "Method", values = family_colors,
                                  breaks = family_levels) +
    ggplot2::labs(x = x_label, y = "") +
    theme_paper() +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                    legend.position  = "bottom")

  if (!is.null(ref_line)) {
    p <- p + ggplot2::geom_vline(xintercept = ref_line,
                                  linetype = "dashed", color = "gray50",
                                  linewidth = 0.5)
  }
  if (!is.null(x_trans)) {
    p <- p + ggplot2::scale_x_continuous(trans = x_trans, breaks = x_breaks)
  } else if (!inherits(x_breaks, "waiver")) {
    p <- p + ggplot2::scale_x_continuous(breaks = x_breaks)
  }
  p
}
