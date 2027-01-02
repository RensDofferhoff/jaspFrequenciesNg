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

.fmt_ab_ticks <- function(vals) {
  cand2 <- sprintf("%.2f", vals)
  if (length(unique(cand2)) == length(vals)) return(cand2)
  cand3 <- sprintf("%.3g", vals)
  if (length(unique(cand3)) == length(vals)) return(cand3)
  as.character(vals)
}

#' 2D Bayesian A/B Test robustness heatmap with consistent `log10(BF)` color and cell semantics.
.plot_ab_robustness_heatmap <- function(mu_vals, sigma_vals, log_bf_vals,
                                        bf_label = "BF10",
                                        width = 480L, height = 320L) {
  mu_r <- round(as.numeric(mu_vals), 6L)
  sg_r <- round(as.numeric(sigma_vals), 6L)
  lbf_n <- as.numeric(log_bf_vals)
  mu_u <- sort(unique(mu_r))
  sg_u <- sort(unique(sg_r), decreasing = TRUE)
  if (length(mu_u) == 0L || length(sg_u) == 0L) {
    stop("Robustness heatmap requires non-empty mu and sigma grids.", call. = FALSE)
  }

  mu_labels <- .fmt_ab_ticks(mu_u)
  sg_labels <- .fmt_ab_ticks(sg_u)
  nr <- length(sg_u)
  nc <- length(mu_u)
  inv_ln10 <- 1.0 / log(10.0)
  log10_mat <- matrix(NA_real_, nrow = nr, ncol = nc)
  bf_mat    <- matrix(NA_real_, nrow = nr, ncol = nc)
  for (i in seq_along(lbf_n)) {
    mi <- match(mu_r[i], mu_u)
    si <- match(sg_r[i], sg_u)
    lv <- lbf_n[i]
    if (!is.na(mi) && !is.na(si) && is.finite(lv)) {
      log10_mat[si, mi] <- lv * inv_ln10
      bf_mat[si, mi]    <- exp(max(-700.0, min(700.0, lv)))
    }
  }

  fin <- log10_mat[is.finite(log10_mat)]
  if (length(fin) > 0L) {
    d_lo <- min(fin); d_hi <- max(fin)
  } else {
    d_lo <- -1.0; d_hi <- 1.0
  }
  scale_args <- list(scheme = "redblue")
  eff_mid <- NULL
  if (length(fin) > 0L && d_lo < 0.0 && d_hi > 0.0) {
    scale_args$domainMid <- 0.0
    eff_mid <- 0.0
  }

  tile_txt_col <- function(pv) {
    span <- d_hi - d_lo
    if (!is.finite(pv) || !is.finite(span) || span <= 0.0) return("#0f172a")
    if (!is.null(eff_mid)) {
      half <- max(abs(d_hi - eff_mid), abs(eff_mid - d_lo), 1e-12)
      if (pv < eff_mid) {
        return(if ((eff_mid - pv) / half >= 0.58) "#ffffff" else "#0f172a")
      }
      return(if ((pv - eff_mid) / half >= 0.72) "#ffffff" else "#0f172a")
    }
    rel <- (pv - d_lo) / span
    if (rel >= 0.65) "#ffffff" else "#0f172a"
  }

  n_tot <- nr * nc
  row_v <- character(n_tot); col_v <- character(n_tot)
  pv_v  <- numeric(n_tot);   bv_v  <- numeric(n_tot)
  txt_v <- character(n_tot); tc_v  <- character(n_tot)
  k <- 1L
  for (ri in seq_len(nr)) {
    for (ci in seq_len(nc)) {
      pv <- log10_mat[ri, ci]
      bv <- bf_mat[ri, ci]
      row_v[k] <- sg_labels[ri]
      col_v[k] <- mu_labels[ci]
      if (is.finite(pv)) {
        pv_v[k]  <- pv
        bv_v[k]  <- if (is.finite(bv)) bv else NA_real_
        txt_v[k] <- sprintf("%.2f", pv)
        tc_v[k]  <- tile_txt_col(pv)
      } else {
        pv_v[k]  <- NA_real_
        bv_v[k]  <- NA_real_
        txt_v[k] <- ""
        tc_v[k]  <- "#0f172a"
      }
      k <- k + 1L
    }
  }
  df <- data.frame(
    row = row_v, col = col_v, plot_val = pv_v, bf_val = bv_v,
    text = txt_v, text_color = tc_v, stringsAsFactors = FALSE
  )

  bf_lbl  <- jaspNg::jasp_decode(as.character(bf_label)[1L])
  c_title <- sprintf("log\u2081\u2080(%s)", bf_lbl)
  x_enc <- jaspGraphsNg::vl_n("col", title = "Prior mean \u03bc\u03c8", sort = as.list(mu_labels))
  y_enc <- jaspGraphsNg::vl_n("row", title = "Prior SD \u03c3\u03c8", sort = as.list(sg_labels))

  tiles <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_rect() |>
    jaspGraphsNg::vl_encode(
      x     = x_enc,
      y     = y_enc,
      color = jaspGraphsNg::vl_q(
        "plot_val",
        title  = c_title,
        scale  = do.call(jaspGraphsNg::vl_scale, scale_args),
        legend = jaspGraphsNg::vl_legend(title = c_title, titlePadding = 10)
      ),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("row:N", title = "Prior SD \u03c3\u03c8"),
        jaspGraphsNg::vl_tooltip("col:N", title = "Prior mean \u03bc\u03c8"),
        jaspGraphsNg::vl_tooltip("plot_val:Q", format = ".2f", title = c_title),
        jaspGraphsNg::vl_tooltip("bf_val:Q", format = ".2f", title = bf_lbl)
      )
    )

  if (nr > 10L || nc > 10L) {
    return(tiles |> jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height)))
  }

  labels <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_text(baseline = "middle", fontSize = 11, fontWeight = "bold") |>
    jaspGraphsNg::vl_encode(
      x     = x_enc,
      y     = y_enc,
      text  = jaspGraphsNg::vl_text("text"),
      color = jaspGraphsNg::vl_field("text_color", type = "nominal", scale = NULL, legend = NULL)
    )
  jaspGraphsNg::vl_layer(tiles, labels) |>
    jaspGraphsNg::vl_resolve_scale(color = "independent") |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

#' Theme-free Vega-Lite v6 shaded prior density curve extending cleanly across `x_domain`.
.plot_ab_prior_density <- function(x_grid, y_grid, x_label = "Odds Ratio",
                                   x_domain = NULL, width = 480L, height = 300L) {
  x_arr <- as.numeric(x_grid)
  y_arr <- as.numeric(y_grid)
  ok <- is.finite(x_arr) & is.finite(y_arr)
  x_arr <- x_arr[ok]
  y_arr <- y_arr[ok]
  y_max <- if (length(y_arr) > 0L) max(y_arr, na.rm = TRUE) else 1.0
  if (!is.finite(y_max) || y_max <= 0.0) y_max <- 1.0
  x_lbl <- jaspNg::jasp_decode(as.character(x_label)[1L])
  x_scale <- if (!is.null(x_domain) && length(x_domain) == 2L && all(is.finite(as.numeric(x_domain)))) {
    jaspGraphsNg::vl_scale(domain = as.numeric(x_domain), nice = FALSE, zero = FALSE)
  } else {
    jaspGraphsNg::vl_scale(zero = FALSE)
  }
  y_scale <- jaspGraphsNg::vl_scale(domain = c(0.0, max(y_max * 1.10, 1e-9)))
  df <- data.frame(x = x_arr, density = y_arr)

  area_layer <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_area(opacity = 0.22, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", title = x_lbl, scale = x_scale),
      y = jaspGraphsNg::vl_q("density", title = "Density", scale = y_scale)
    )
  line_layer <- jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0, clip = TRUE) |>
    jaspGraphsNg::vl_encode(
      x = jaspGraphsNg::vl_q("x", title = x_lbl, scale = x_scale),
      y = jaspGraphsNg::vl_q("density", title = "Density", scale = y_scale),
      tooltip = list(
        jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_lbl),
        jaspGraphsNg::vl_tooltip("density:Q", format = ".4f", title = "Prior Density")
      )
    )
  jaspGraphsNg::vl_layer(area_layer, line_layer) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}
