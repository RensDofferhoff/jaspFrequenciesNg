# Thin Vega-Lite v6 chart wrappers delegating to `jaspGraphsNg`.

#' Categorical bar chart with optional sanitized CI error bars via `jaspGraphsNg::jg_bar_plot`.
.plot_bar_ci <- function(categories, values, ci_lower = NULL, ci_upper = NULL,
                         x_label = "Factor", y_label = "Observed Counts",
                         ci_level = 0.95, width = 460L, height = 300L) {
  cats <- as.character(categories)
  vals <- as.numeric(values)
  has_err <- !is.null(ci_lower) && !is.null(ci_upper)
  lo <- if (has_err) {
    v <- as.numeric(ci_lower); ifelse(is.finite(v), v, vals)
  } else NULL
  hi <- if (has_err) {
    v <- as.numeric(ci_upper); ifelse(is.finite(v), v, vals)
  } else NULL
  jaspGraphsNg::jg_bar_plot(
    groups         = cats,
    estimates      = vals,
    ci_lower       = lo,
    ci_upper       = hi,
    group_order    = cats,
    group_label    = x_label,
    value_label    = y_label,
    interval_label = if (has_err) sprintf("%d%% CI", as.integer(round(ci_level * 100))) else "",
    fix_zero       = TRUE,
    width          = width,
    height         = height
  )
}

#' Posterior-only density chart (`jg_marginal_posterior`) with optional JASP BF pizza header.
.plot_posterior_with_bf_header <- function(x, density, bf10 = NULL, log_bf10 = NULL,
                                           median = NULL, ci_lower = NULL, ci_upper = NULL,
                                           ci_level = 0.95, parameter_label = "Log Odds Ratio",
                                           hypothesis = "two-sided", bf_type = "BF10",
                                           show_pizza = TRUE, median_prefix = "median",
                                           width = 480L, height = 300L) {
  main_chart <- jaspGraphsNg::jg_marginal_posterior(
    x               = x,
    density         = density,
    point_estimate  = median,
    point_label     = "Posterior Median",
    ci_lower        = ci_lower,
    ci_upper        = ci_upper,
    ci_level        = ci_level,
    zero_line       = TRUE,
    reference_value = 0.0,
    parameter_label = parameter_label,
    y_label         = "Density",
    width           = width,
    height          = height
  )
  if (!isTRUE(show_pizza) || is.null(bf10) || !is.finite(bf10)) return(main_chart)

  hyp <- jaspBayesNg::jb_normalize_hypothesis(hypothesis)
  sym <- jaspGraphsNg::jg_bf_symbol(bf_type, hyp)
  lines_text <- sprintf(
    "%s = %s  (%s)", sym,
    jaspGraphsNg::jg_format_bf_text(bf10, bf_type, log_bf10 = log_bf10),
    jaspGraphsNg::jg_jeffreys_evidence_label(bf10, hyp)
  )
  if (identical(bf_type, "BF10")) {
    lines_text <- c(lines_text, sprintf(
      "%s = %s", jaspGraphsNg::jg_bf_symbol("BF01", hyp),
      jaspGraphsNg::jg_format_bf_text(bf10, "BF01", log_bf10 = log_bf10)
    ))
  }
  if (!is.null(median) && is.finite(median)) {
    if (!is.null(ci_lower) && !is.null(ci_upper) && is.finite(ci_lower) && is.finite(ci_upper)) {
      lines_text <- c(lines_text, sprintf(
        "%s = %.3f, %d%% CI: [%.3f, %.3f]",
        median_prefix, as.numeric(median), as.integer(round(ci_level * 100)),
        as.numeric(ci_lower), as.numeric(ci_upper)
      ))
    } else {
      lines_text <- c(lines_text, sprintf("%s = %.3f", median_prefix, as.numeric(median)))
    }
  }

  text_df <- data.frame(
    line = lines_text,
    row  = seq.int(0L, length.out = length(lines_text)),
    stringsAsFactors = FALSE
  )
  summary_txt <- jaspGraphsNg::vl_chart(text_df) |>
    jaspGraphsNg::vl_mark_text(align = "left", baseline = "middle", fontSize = 11) |>
    jaspGraphsNg::vl_encode(
      x    = jaspGraphsNg::vl_value(6),
      y    = jaspGraphsNg::vl_o("row", axis = NULL),
      text = jaspGraphsNg::vl_text("line")
    ) |>
    jaspGraphsNg::vl_properties(width = max(180L, as.integer(width) - 190L),
                                height = max(64L, length(lines_text) * 18L))
  pizza <- jaspGraphsNg::jg_bf_pizza(bf10, hypothesis = hyp, size = 76L)
  header <- jaspGraphsNg::vl_hconcat(summary_txt, pizza, spacing = 12L) |>
    jaspGraphsNg::vl_resolve_scale(color = "independent")
  jaspGraphsNg::vl_vconcat(header, main_chart, spacing = 6L) |>
    jaspGraphsNg::vl_resolve_scale(color = "independent")
}
