# Native theme-free Vega-Lite v6 plots for `jaspFrequenciesNg` via `jaspGraphsNg`.

#' Binomial descriptives plot (proportion + CI error bars + dashed test-value reference line).
.plot_binom_descriptives <- function(levels, props, ci_lo, ci_hi, test_value,
                                     var_label, ci_level = 0.95,
                                     width = 420L, height = 300L) {
  ci_pct <- as.integer(round(ci_level * 100))
  y_title <- sprintf("Proportion (%d%% CI)", ci_pct)
  x_title <- as.character(var_label)[1L]
  df <- data.frame(
    level = as.character(levels),
    prop  = as.numeric(props),
    lo    = as.numeric(ci_lo),
    hi    = as.numeric(ci_hi),
    stringsAsFactors = FALSE
  )
  ref_df <- data.frame(y = as.numeric(test_value)[1L])
  y_scale <- jaspGraphsNg::vl_scale(domain = c(0.0, 1.0))
  x_enc <- jaspGraphsNg::vl_n("level", title = x_title, sort = as.character(levels))

  ref_rule <- jaspGraphsNg::vl_chart(ref_df) |>
    jaspGraphsNg::vl_mark_rule(strokeDash = c(5, 4), opacity = 0.65, strokeWidth = 1.2) |>
    jaspGraphsNg::vl_encode(y = jaspGraphsNg::vl_q("y", title = y_title, scale = y_scale))

  err <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_errorbar(ticks = list(size = 12), rule = list(strokeWidth = 1.5)) |>
    jaspGraphsNg::vl_encode(
      x  = x_enc,
      y  = jaspGraphsNg::vl_q("lo", title = y_title, scale = y_scale),
      y2 = jaspGraphsNg::vl_field("hi")
    )

  pts <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 85) |>
    jaspGraphsNg::vl_encode(
      x = x_enc,
      y = jaspGraphsNg::vl_q("prop", title = y_title, scale = y_scale),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("level:N", title = x_title),
        jaspGraphsNg::vl_tooltip("prop:Q", format = ".3f", title = "Proportion"),
        jaspGraphsNg::vl_tooltip("lo:Q", format = ".3f", title = sprintf("%d%% CI Lower", ci_pct)),
        jaspGraphsNg::vl_tooltip("hi:Q", format = ".3f", title = sprintf("%d%% CI Upper", ci_pct))
      )
    )

  jaspGraphsNg::vl_layer(ref_rule, err, pts) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

.freq_summary_header <- function(lines, bf10, hypothesis = "two-sided", show_pizza = TRUE, width = 480L) {
  text_df <- data.frame(
    line = as.character(lines),
    row  = seq.int(0L, length.out = length(lines)),
    stringsAsFactors = FALSE
  )
  text_width <- if (isTRUE(show_pizza)) max(180L, as.integer(width) - 190L) else as.integer(width)
  summary <- jaspGraphsNg::vl_chart(text_df) |>
    jaspGraphsNg::vl_mark_text(align = "left", baseline = "middle", fontSize = 11) |>
    jaspGraphsNg::vl_encode(
      x    = jaspGraphsNg::vl_value(6),
      y    = jaspGraphsNg::vl_o("row", axis = NULL),
      text = jaspGraphsNg::vl_n("line")
    ) |>
    jaspGraphsNg::vl_properties(width = text_width, height = max(64L, length(lines) * 18L))

  if (!isTRUE(show_pizza) || is.null(bf10) || !is.finite(bf10)) return(summary)
  pizza <- jaspGraphsNg::jg_bf_pizza(bf10, hypothesis = hypothesis, size = 76L)
  jaspGraphsNg::vl_hconcat(summary, pizza, spacing = 12L) |>
    jaspGraphsNg::vl_resolve_scale(color = "independent")
}

#' Prior & Posterior plot for Binomial / Log-Odds / AB test with arbitrary null point `null_x`.
.plot_prior_posterior_at <- function(x, prior_density = NULL, posterior_density,
                                     bf10 = NULL, log_bf10 = NULL,
                                     null_x = 0.0,
                                     prior_at_null = NULL, posterior_at_null = NULL,
                                     median = NULL, ci_lower = NULL, ci_upper = NULL,
                                     ci_level = 0.95,
                                     parameter_label = "Population proportion \u03b8",
                                     hypothesis = c("two-sided", "greater", "less"),
                                     bf_type = c("BF10", "BF01", "LogBF10"),
                                     show_pizza = TRUE,
                                     show_savage_dickey = TRUE,
                                     show_cri = TRUE,
                                     median_prefix = "median",
                                     width = 480L, height = 300L) {
  hypothesis <- match.arg(hypothesis)
  bf_type <- match.arg(bf_type)
  x_arr <- as.numeric(x)
  post_arr <- as.numeric(posterior_density)
  has_prior <- !is.null(prior_density) && length(prior_density) == length(x_arr)

  if (has_prior) {
    prior_arr <- as.numeric(prior_density)
    curves_df <- data.frame(
      x       = c(x_arr, x_arr),
      density = c(prior_arr, post_arr),
      curve   = c(rep("Prior", length(x_arr)), rep("Posterior", length(x_arr))),
      stringsAsFactors = FALSE
    )
    max_y <- max(c(prior_arr, post_arr, 1e-9), na.rm = TRUE)
    curve_dom <- c("Posterior", "Prior")
  } else {
    curves_df <- data.frame(
      x       = x_arr,
      density = post_arr,
      curve   = rep("Posterior", length(x_arr)),
      stringsAsFactors = FALSE
    )
    max_y <- max(c(post_arr, 1e-9), na.rm = TRUE)
    curve_dom <- c("Posterior")
  }

  y_top <- max_y * if (isTRUE(show_cri) && !is.null(ci_lower) && !is.null(ci_upper)) 1.22 else 1.10
  y_scale <- jaspGraphsNg::vl_scale(domain = c(0.0, y_top))
  col_enc <- jaspGraphsNg::vl_n("curve", title = NULL, sort = curve_dom, legend = jaspGraphsNg::vl_legend(title = NULL))

  enc_args <- list(
    x = jaspGraphsNg::vl_q("x", title = parameter_label, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
    y = jaspGraphsNg::vl_q("density", title = "Density", scale = y_scale),
    color = col_enc,
    tooltip = list(
      jaspGraphsNg::vl_tooltip("curve:N", title = "Distribution"),
      jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = parameter_label),
      jaspGraphsNg::vl_tooltip("density:Q", format = ".4f", title = "Density")
    )
  )
  if (has_prior) {
    enc_args$strokeDash <- jaspGraphsNg::vl_n(
      "curve",
      title = NULL,
      sort  = curve_dom,
      scale = jaspGraphsNg::vl_scale(
        domain = c("Posterior", "Prior"),
        range  = I(list(I(list(1, 0)), I(list(6, 4))))
      )
    )
  }

  lines <- do.call(
    jaspGraphsNg::vl_encode,
    c(list(jaspGraphsNg::vl_chart(curves_df) |> jaspGraphsNg::vl_mark_line(strokeWidth = 2.0)), enc_args)
  )
  layers <- list(lines)

  if (isTRUE(show_savage_dickey) && has_prior && !is.null(null_x) && is.finite(null_x)) {
    p0 <- prior_at_null
    q0 <- posterior_at_null
    if (is.null(p0) && min(x_arr) <= null_x && max(x_arr) >= null_x) p0 <- stats::approx(x_arr, prior_arr, xout = null_x)$y
    if (is.null(q0) && min(x_arr) <= null_x && max(x_arr) >= null_x) q0 <- stats::approx(x_arr, post_arr, xout = null_x)$y
    if (!is.null(p0) && !is.null(q0) && is.finite(p0) && is.finite(q0)) {
      sd_df <- data.frame(
        x       = c(null_x, null_x),
        density = c(p0, q0),
        point   = c("Prior at H0", "Posterior at H0"),
        stringsAsFactors = FALSE
      )
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(sd_df) |>
        jaspGraphsNg::vl_mark_point(size = 75, filled = TRUE, strokeWidth = 1.5) |>
        jaspGraphsNg::vl_encode(
          x     = jaspGraphsNg::vl_q("x", title = parameter_label, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
          y     = jaspGraphsNg::vl_q("density", title = "Density", scale = y_scale),
          shape = jaspGraphsNg::vl_n("point", legend = NULL),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("point:N", title = "Savage\u2013Dickey"),
            jaspGraphsNg::vl_tooltip("density:Q", format = ".4f", title = "Density")
          )
        )
    }
  }

  if (isTRUE(show_cri) && !is.null(ci_lower) && !is.null(ci_upper) && is.finite(ci_lower) && is.finite(ci_upper)) {
    bar_y <- max_y * 1.12
    ci_pct <- as.integer(round(ci_level * 100))
    ci_df <- data.frame(lo = as.numeric(ci_lower), hi = as.numeric(ci_upper), y = bar_y)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ci_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0) |>
      jaspGraphsNg::vl_encode(
        x  = jaspGraphsNg::vl_q("lo", title = parameter_label, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        x2 = jaspGraphsNg::vl_field("hi"),
        y  = jaspGraphsNg::vl_q("y", title = "Density", scale = y_scale)
      )

    ticks_df <- data.frame(
      x     = c(as.numeric(ci_lower), as.numeric(ci_upper)),
      y     = c(bar_y, bar_y),
      label = c(sprintf("%d%% CI Lower", ci_pct), sprintf("%d%% CI Upper", ci_pct)),
      stringsAsFactors = FALSE
    )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ticks_df) |>
      jaspGraphsNg::vl_mark_tick(thickness = 2.0, size = 10, orient = "vertical") |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", title = parameter_label, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
        y = jaspGraphsNg::vl_q("y", title = "Density", scale = y_scale),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("label:N"),
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "Value")
        )
      )

    if (!is.null(median) && is.finite(median)) {
      med_df <- data.frame(x = as.numeric(median), y = bar_y, label = "Posterior Median", stringsAsFactors = FALSE)
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(med_df) |>
        jaspGraphsNg::vl_mark_point(filled = TRUE, size = 65) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = parameter_label, scale = jaspGraphsNg::vl_scale(zero = FALSE)),
          y = jaspGraphsNg::vl_q("y", title = "Density", scale = y_scale),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("label:N"),
            jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "Median")
          )
        )
    }
  }

  main_chart <- jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))

  if (!isTRUE(show_pizza) && (is.null(bf10) || !is.finite(bf10)) && is.null(median)) {
    return(main_chart)
  }

  lines_text <- character(0)
  if (!is.null(bf10) && is.finite(bf10)) {
    sym <- jaspGraphsNg::jg_bf_symbol(bf_type, hypothesis)
    lines_text <- c(lines_text, sprintf(
      "%s = %s  (%s)", sym,
      jaspGraphsNg::jg_format_bf_text(bf10, bf_type, log_bf10 = log_bf10),
      jaspGraphsNg::jg_jeffreys_evidence_label(bf10, hypothesis)
    ))
    if (bf_type == "BF10") {
      lines_text <- c(lines_text, sprintf(
        "%s = %s", jaspGraphsNg::jg_bf_symbol("BF01", hypothesis),
        jaspGraphsNg::jg_format_bf_text(bf10, "BF01", log_bf10 = log_bf10)
      ))
    }
  }
  if (!is.null(median) && is.finite(median)) {
    if (!is.null(ci_lower) && !is.null(ci_upper) && is.finite(ci_lower) && is.finite(ci_upper)) {
      ci_pct <- as.integer(round(ci_level * 100))
      lines_text <- c(lines_text, sprintf(
        "%s = %.3f, %d%% CI: [%.3f, %.3f]",
        median_prefix, as.numeric(median), ci_pct, as.numeric(ci_lower), as.numeric(ci_upper)
      ))
    } else {
      lines_text <- c(lines_text, sprintf("%s = %.3f", median_prefix, as.numeric(median)))
    }
  }

  if (length(lines_text) == 0L || !isTRUE(show_pizza)) return(main_chart)
  header <- .freq_summary_header(lines_text, bf10 = bf10, hypothesis = hypothesis, show_pizza = show_pizza, width = width)
  jaspGraphsNg::vl_vconcat(header, main_chart, spacing = 6L) |>
    jaspGraphsNg::vl_resolve_scale(color = "independent", shape = "independent", strokeDash = "independent")
}

#' Categorical bar chart with optional CI error bars and optional stacked remaining capacity.
.plot_category_bars <- function(categories, values,
                                ci_lower = NULL, ci_upper = NULL,
                                totals = NULL,
                                x_label = "Factor", y_label = "Observed Counts",
                                ci_level = 0.95,
                                width = 460L, height = 300L) {
  cats <- as.character(categories)
  vals <- as.numeric(values)
  has_err <- !is.null(ci_lower) && !is.null(ci_upper)
  has_tot <- !is.null(totals) && length(totals) == length(vals)

  if (has_tot) {
    rem <- pmax(0, as.numeric(totals) - vals)
    df <- data.frame(
      category = c(cats, cats),
      part     = c(rep("Successes", length(cats)), rep("Remaining", length(cats))),
      val      = c(vals, rem),
      total    = c(as.numeric(totals), as.numeric(totals)),
      stringsAsFactors = FALSE
    )
    return(
      jaspGraphsNg::vl_chart(df) |>
        jaspGraphsNg::vl_mark_bar() |>
        jaspGraphsNg::vl_encode(
          y     = jaspGraphsNg::vl_n("category", title = x_label, sort = cats),
          x     = jaspGraphsNg::vl_q("val", title = y_label, stack = "zero"),
          color = jaspGraphsNg::vl_n("part", title = NULL, sort = c("Successes", "Remaining")),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("category:N", title = x_label),
            jaspGraphsNg::vl_tooltip("part:N", title = "Category"),
            jaspGraphsNg::vl_tooltip("val:Q", format = ".3f", title = "Count"),
            jaspGraphsNg::vl_tooltip("total:Q", format = ".0f", title = "Sample Size")
          )
        ) |>
        jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
    )
  }

  df <- data.frame(category = cats, val = vals, stringsAsFactors = FALSE)
  y_enc <- jaspGraphsNg::vl_n("category", title = x_label, sort = cats)
  x_scale <- jaspGraphsNg::vl_scale(zero = TRUE)
  tt <- list(
    jaspGraphsNg::vl_tooltip("category:N", title = x_label),
    jaspGraphsNg::vl_tooltip("val:Q", format = ".3f", title = y_label)
  )
  if (has_err) {
    ci_lo <- as.numeric(ci_lower)
    ci_hi <- as.numeric(ci_upper)
    ci_lo[!is.finite(ci_lo)] <- vals[!is.finite(ci_lo)]
    ci_hi[!is.finite(ci_hi)] <- vals[!is.finite(ci_hi)]
    df$ci_lo <- ci_lo
    df$ci_hi <- ci_hi
    ci_pct <- as.integer(round(ci_level * 100))
    tt <- c(tt, list(
      jaspGraphsNg::vl_tooltip("ci_lo:Q", format = ".3f", title = sprintf("%d%% CI Lower", ci_pct)),
      jaspGraphsNg::vl_tooltip("ci_hi:Q", format = ".3f", title = sprintf("%d%% CI Upper", ci_pct))
    ))
  }

  bars <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_bar(opacity = 0.85) |>
    jaspGraphsNg::vl_encode(
      y       = y_enc,
      x       = jaspGraphsNg::vl_q("val", title = y_label, scale = x_scale),
      tooltip = tt
    )

  if (!has_err) {
    return(bars |> jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height)))
  }

  err <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_errorbar(ticks = list(size = 12), rule = list(strokeWidth = 1.5)) |>
    jaspGraphsNg::vl_encode(
      y  = y_enc,
      x  = jaspGraphsNg::vl_q("ci_lo", title = y_label, scale = x_scale),
      x2 = jaspGraphsNg::vl_field("ci_hi")
    )

  jaspGraphsNg::vl_layer(bars, err) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

#' Multi-series sequential posterior probability plot.
.plot_sequential_probs <- function(step, prob, model,
                                   x_title = "n", y_title = "Posterior Probability",
                                   legend_title = "Model",
                                   width = 480L, height = 300L) {
  df <- data.frame(
    step  = as.numeric(step),
    prob  = as.numeric(prob),
    model = as.character(model),
    stringsAsFactors = FALSE
  )
  mod_ord <- unique(df$model)
  col_enc <- jaspGraphsNg::vl_n("model", title = legend_title, sort = mod_ord,
                                legend = jaspGraphsNg::vl_legend(title = legend_title))
  y_scale <- jaspGraphsNg::vl_scale(domain = c(0.0, 1.0))

  lines <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("step", title = x_title),
      y     = jaspGraphsNg::vl_q("prob", title = y_title, scale = y_scale),
      color = col_enc
    )

  pts <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_point(filled = TRUE, size = 55) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("step", title = x_title),
      y     = jaspGraphsNg::vl_q("prob", title = y_title, scale = y_scale),
      color = col_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("model:N", title = legend_title),
        jaspGraphsNg::vl_tooltip("step:Q", title = x_title),
        jaspGraphsNg::vl_tooltip("prob:Q", format = ".3f", title = y_title)
      )
    )

  jaspGraphsNg::vl_layer(lines, pts) |>
    jaspGraphsNg::vl_resolve_scale(color = "shared") |>
    jaspGraphsNg::vl_resolve_legend(color = "shared") |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

#' 2D Heatmap for A/B Test Bayes Factor Robustness Check (`mu_psi` x `sigma_psi`).
.plot_ab_robustness_heatmap <- function(mu_vals, sigma_vals, bf_vals, bf_label = "BF10",
                                        width = 480L, height = 320L) {
  mu_r <- round(as.numeric(mu_vals), 6L)
  sg_r <- round(as.numeric(sigma_vals), 6L)
  bf_n <- as.numeric(bf_vals)
  mu_u <- sort(unique(mu_r))
  sg_u <- sort(unique(sg_r), decreasing = TRUE)
  if (length(mu_u) == 0L || length(sg_u) == 0L) {
    stop("Robustness heatmap requires non-empty mu and sigma grids.", call. = FALSE)
  }

  fmt_ticks <- function(vals) {
    cand <- sprintf("%.2f", vals)
    if (length(unique(cand)) == length(vals)) cand else sprintf("%.3g", vals)
  }
  mu_labels <- fmt_ticks(mu_u)
  sg_labels <- fmt_ticks(sg_u)

  mat <- matrix(NA_real_, nrow = length(sg_u), ncol = length(mu_u))
  for (i in seq_along(bf_n)) {
    mi <- match(mu_r[i], mu_u)
    si <- match(sg_r[i], sg_u)
    bv <- bf_n[i]
    if (!is.na(mi) && !is.na(si) && is.finite(bv) && bv > 0) {
      mat[si, mi] <- bv
    }
  }

  jaspGraphsNg::jg_heatmap(
    row_labels      = sg_labels,
    col_labels      = mu_labels,
    values          = mat,
    value_label     = bf_label,
    x_label         = "Prior mean \u03bc\u03c8",
    y_label         = "Prior SD \u03c3\u03c8",
    annotate        = (length(sg_u) <= 10L && length(mu_u) <= 10L),
    value_format    = ".2f",
    color_scheme    = "redblue",
    domain_mid      = 1.0,
    log_scale       = TRUE,
    auto_text_color = TRUE,
    width           = as.integer(width),
    height          = as.integer(height)
  )
}

#' Posterior density plot for a single bounded/unbounded quantity (e.g., Cramer's V or prior-only curve).
.plot_single_density <- function(x, density, x_label, curve_label = "Posterior",
                                 median = NULL, ci_lower = NULL, ci_upper = NULL,
                                 ci_level = 0.95,
                                 width = 440L, height = 280L) {
  df <- data.frame(
    x       = as.numeric(x),
    density = as.numeric(density),
    curve   = rep(as.character(curve_label)[1L], length(x)),
    stringsAsFactors = FALSE
  )
  max_y <- max(c(df$density, 1e-9), na.rm = TRUE)
  has_cri <- !is.null(ci_lower) && !is.null(ci_upper) && is.finite(ci_lower) && is.finite(ci_upper)
  y_top <- max_y * if (has_cri) 1.22 else 1.10
  y_scale <- jaspGraphsNg::vl_scale(domain = c(0.0, y_top))
  x_scale <- jaspGraphsNg::vl_scale(zero = FALSE)

  line <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale),
      y = jaspGraphsNg::vl_q("density", title = "Density", scale = y_scale),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_label),
        jaspGraphsNg::vl_tooltip("density:Q", format = ".4f", title = sprintf("%s Density", as.character(curve_label)[1L]))
      )
    )
  if (!has_cri) {
    return(line |> jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height)))
  }
  layers <- list(line)

  if (has_cri) {
    bar_y <- max_y * 1.12
    ci_pct <- as.integer(round(ci_level * 100))
    ci_df <- data.frame(lo = as.numeric(ci_lower), hi = as.numeric(ci_upper), y = bar_y)
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ci_df) |>
      jaspGraphsNg::vl_mark_rule(strokeWidth = 2.0) |>
      jaspGraphsNg::vl_encode(
        x  = jaspGraphsNg::vl_q("lo", title = x_label, scale = x_scale),
        x2 = jaspGraphsNg::vl_field("hi"),
        y  = jaspGraphsNg::vl_q("y", title = "Density", scale = y_scale)
      )
    ticks_df <- data.frame(
      x     = c(as.numeric(ci_lower), as.numeric(ci_upper)),
      y     = c(bar_y, bar_y),
      label = c(sprintf("%d%% CI Lower", ci_pct), sprintf("%d%% CI Upper", ci_pct)),
      stringsAsFactors = FALSE
    )
    layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(ticks_df) |>
      jaspGraphsNg::vl_mark_tick(thickness = 2.0, size = 10, orient = "vertical") |>
      jaspGraphsNg::vl_encode(
        x = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale),
        y = jaspGraphsNg::vl_q("y", title = "Density", scale = y_scale),
        tooltip = list(
          jaspGraphsNg::vl_tooltip("label:N"),
          jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "Value")
        )
      )
    if (!is.null(median) && is.finite(median)) {
      med_df <- data.frame(x = as.numeric(median), y = bar_y, label = "Posterior Median", stringsAsFactors = FALSE)
      layers[[length(layers) + 1L]] <- jaspGraphsNg::vl_chart(med_df) |>
        jaspGraphsNg::vl_mark_point(filled = TRUE, size = 65) |>
        jaspGraphsNg::vl_encode(
          x = jaspGraphsNg::vl_q("x", title = x_label, scale = x_scale),
          y = jaspGraphsNg::vl_q("y", title = "Density", scale = y_scale),
          tooltip = list(
            jaspGraphsNg::vl_tooltip("label:N"),
            jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = "Median")
          )
        )
    }
  }

  jaspGraphsNg::vl_layer(layers) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}
