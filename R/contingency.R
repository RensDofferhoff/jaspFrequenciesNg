# ContingencyTables and ContingencyTablesBayesian (`jaspFrequenciesNg`).

ContingencyTablesOptions <- jaspNg::jasp_options(
  rows                                = jaspNg::opt_vars(default = character(0)),
  columns                             = jaspNg::opt_vars(default = character(0)),
  counts                              = jaspNg::opt_var(default = ""),
  layers                              = jaspNg::opt_list(default = list()),
  chi_squared                         = jaspNg::opt_bool(default = TRUE),
  chi_squared_continuity_correction   = jaspNg::opt_bool(default = FALSE),
  mc_nemar_chi_squared                = jaspNg::opt_bool(default = FALSE),
  mc_nemar_chi_squared_continuity_correction = jaspNg::opt_bool(default = FALSE),
  likelihood_ratio                    = jaspNg::opt_bool(default = FALSE),
  vovk_sellke                         = jaspNg::opt_bool(default = FALSE),
  odds_ratio                          = jaspNg::opt_bool(default = FALSE),
  odds_ratio_as_log_odds              = jaspNg::opt_bool(default = TRUE),
  odds_ratio_ci_level                 = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  odds_ratio_alternative              = jaspNg::opt_enum(c("twoSided", "greater", "less"), default = "twoSided"),
  contingency_coefficient             = jaspNg::opt_bool(default = FALSE),
  phi_and_cramers_v                   = jaspNg::opt_bool(default = FALSE),
  lambda                              = jaspNg::opt_bool(default = FALSE),
  uncertainty_coefficient             = jaspNg::opt_bool(default = FALSE),
  gamma                               = jaspNg::opt_bool(default = FALSE),
  somers_d                            = jaspNg::opt_bool(default = FALSE),
  kendalls_tau_b                      = jaspNg::opt_bool(default = FALSE),
  kendalls_tau_c                      = jaspNg::opt_bool(default = FALSE),
  by_interval_eta                     = jaspNg::opt_bool(default = FALSE),
  cochran_and_mantel                  = jaspNg::opt_bool(default = FALSE),
  test_odds_ratio_equals              = jaspNg::opt_number(default = 1.0, min = 1e-9),
  counts_observed                     = jaspNg::opt_bool(default = TRUE),
  counts_expected                     = jaspNg::opt_bool(default = FALSE),
  counts_hidden_small_counts          = jaspNg::opt_bool(default = FALSE),
  counts_hidden_small_counts_threshold = jaspNg::opt_int(default = 5L, min = 0L),
  z_test_column_comparison            = jaspNg::opt_bool(default = FALSE),
  z_test_adjusted_p_values            = jaspNg::opt_bool(default = FALSE),
  residuals_unstandardized            = jaspNg::opt_bool(default = FALSE),
  residuals_pearson                   = jaspNg::opt_bool(default = FALSE),
  residuals_standardized              = jaspNg::opt_bool(default = FALSE),
  percentages_row                     = jaspNg::opt_bool(default = FALSE),
  percentages_column                  = jaspNg::opt_bool(default = FALSE),
  percentages_total                   = jaspNg::opt_bool(default = FALSE),
  margin_show_totals                  = jaspNg::opt_bool(default = TRUE),
  row_order                           = jaspNg::opt_enum(c("ascending", "descending"), default = "ascending"),
  column_order                        = jaspNg::opt_enum(c("ascending", "descending"), default = "ascending"),
  plot_width                          = jaspNg::opt_int(default = 480L, min = 50L, max = 4000L),
  plot_height                         = jaspNg::opt_int(default = 320L, min = 50L, max = 4000L)
)

ContingencyTablesBayesianOptions <- jaspNg::jasp_options(
  rows                                    = jaspNg::opt_vars(default = character(0)),
  columns                                 = jaspNg::opt_vars(default = character(0)),
  counts                                  = jaspNg::opt_var(default = ""),
  layers                                  = jaspNg::opt_list(default = list()),
  sampling_model                          = jaspNg::opt_enum(
    c("poisson", "jointMultinomial", "independentMultinomialRowsFixed",
      "independentMultinomialColumnsFixed", "hypergeometric"),
    default = "independentMultinomialRowsFixed"
  ),
  odds_ratio                              = jaspNg::opt_bool(default = FALSE),
  odds_ratio_ci_level                     = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  cramers_v                               = jaspNg::opt_bool(default = FALSE),
  cramers_v_ci_level                      = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  alternative                             = jaspNg::opt_enum(c("twoSided", "greater", "less"), default = "twoSided"),
  posterior_odds_ratio_plot               = jaspNg::opt_bool(default = FALSE),
  posterior_odds_ratio_plot_additional_info = jaspNg::opt_bool(default = TRUE),
  cramers_v_plot                          = jaspNg::opt_bool(default = FALSE),
  bayes_factor_type                       = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
  prior_concentration                     = jaspNg::opt_number(default = 1.0, min = 1.0),
  counts_observed                         = jaspNg::opt_bool(default = TRUE),
  counts_expected                         = jaspNg::opt_bool(default = FALSE),
  residuals_unstandardized                = jaspNg::opt_bool(default = FALSE),
  residuals_pearson                       = jaspNg::opt_bool(default = FALSE),
  residuals_standardized                  = jaspNg::opt_bool(default = FALSE),
  percentages_row                         = jaspNg::opt_bool(default = FALSE),
  percentages_column                      = jaspNg::opt_bool(default = FALSE),
  percentages_total                       = jaspNg::opt_bool(default = FALSE),
  margin_show_totals                      = jaspNg::opt_bool(default = TRUE),
  row_order                               = jaspNg::opt_enum(c("ascending", "descending"), default = "ascending"),
  column_order                            = jaspNg::opt_enum(c("ascending", "descending"), default = "ascending"),
  set_seed                                = jaspNg::opt_bool(default = FALSE),
  seed                                    = jaspNg::opt_int(default = 1L),
  plot_width                              = jaspNg::opt_int(default = 320L, min = 50L, max = 4000L),
  plot_height                             = jaspNg::opt_int(default = 240L, min = 50L, max = 4000L)
)

.gk_gamma <- function(x, level = 0.95) {
  n <- nrow(x); m <- ncol(x)
  pi_c <- pi_d <- matrix(0, nrow = n, ncol = m)
  rx <- row(x); cx <- col(x)
  for (i in seq_len(n)) {
    for (j in seq_len(m)) {
      pi_c[i, j] <- sum(x[rx < i & cx < j]) + sum(x[rx > i & cx > j])
      pi_d[i, j] <- sum(x[rx < i & cx > j]) + sum(x[rx > i & cx < j])
    }
  }
  C <- sum(pi_c * x) / 2
  D <- sum(pi_d * x) / 2
  psi <- 2 * (D * pi_c - C * pi_d) / (C + D)^2
  sigma2 <- sum(x * psi^2) - sum(x * psi)^2
  gamma <- (C - D) / (C + D)
  z <- stats::qnorm(1 - (1 - level) / 2)
  ci <- z * sqrt(max(0, sigma2)) * c(-1, 1) + gamma
  list(gamma = gamma, sigma = sqrt(max(0, sigma2)),
       ci = c(max(ci[1L], -1), min(ci[2L], 1)), C = C, D = D)
}

.ct_build_strata <- function(sub, row_var, col_var, cnt_var, layer_vars, row_desc, col_desc) {
  # Build layer combinations (+ Total)
  if (length(layer_vars) == 0L) {
    strata <- list(list(layer_vals = list(), df = sub))
  } else {
    lvl_lists <- lapply(layer_vars, function(lv) {
      f <- .to_factor(sub[[lv]])
      c(levels(f), "")
    })
    grid <- do.call(expand.grid, c(lvl_lists, list(stringsAsFactors = FALSE)))
    names(grid) <- layer_vars
    strata <- vector("list", nrow(grid))
    for (r in seq_len(nrow(grid))) {
      mask <- rep(TRUE, nrow(sub))
      lvals <- list()
      for (lv in layer_vars) {
        val <- grid[[lv]][r]
        lvals[[lv]] <- if (nzchar(val)) val else "Total"
        if (nzchar(val)) {
          mask <- mask & !is.na(sub[[lv]]) & (as.character(sub[[lv]]) == val)
        }
      }
      strata[[r]] <- list(layer_vals = lvals, df = sub[mask, , drop = FALSE])
    }
  }

  row_lvls_all <- levels(.to_factor(sub[[row_var]]))
  col_lvls_all <- levels(.to_factor(sub[[col_var]]))
  if (isTRUE(row_desc)) row_lvls_all <- rev(row_lvls_all)
  if (isTRUE(col_desc)) col_lvls_all <- rev(col_lvls_all)

  for (si in seq_along(strata)) {
    sdf <- strata[[si]]$df
    if (nrow(sdf) == 0L) {
      mat <- matrix(0, nrow = length(row_lvls_all), ncol = length(col_lvls_all),
                    dimnames = list(row_lvls_all, col_lvls_all))
    } else {
      rf <- factor(as.character(sdf[[row_var]]), levels = row_lvls_all)
      cf <- factor(as.character(sdf[[col_var]]), levels = col_lvls_all)
      if (!nzchar(cnt_var)) {
        tbl <- table(rf, cf)
        mat <- matrix(as.numeric(tbl), nrow = nrow(tbl), ncol = ncol(tbl), dimnames = dimnames(tbl))
      } else {
        mat <- tapply(as.numeric(sdf[[cnt_var]]), list(rf, cf), sum)
        mat[is.na(mat)] <- 0
        dimnames(mat) <- list(row_lvls_all, col_lvls_all)
      }
    }
    strata[[si]]$mat <- mat
    strata[[si]]$df  <- NULL
  }
  list(strata = strata, row_lvls = row_lvls_all, col_lvls = col_lvls_all)
}

.ct_emit_main_table <- function(report, tbl_id, strata_info, row_disp, col_disp, layer_disps,
                                counts_fp, opts) {
  show_obs  <- isTRUE(opts$counts_observed)
  show_exp  <- isTRUE(opts$counts_expected)
  show_rpct <- isTRUE(opts$percentages_row)
  show_cpct <- isTRUE(opts$percentages_column)
  show_tpct <- isTRUE(opts$percentages_total)
  show_ru   <- isTRUE(opts$residuals_unstandardized)
  show_rp   <- isTRUE(opts$residuals_pearson)
  show_rs   <- isTRUE(opts$residuals_standardized)

  active_metrics <- c(
    if (show_obs)  "counts",
    if (show_exp)  "expected",
    if (show_rpct) "row_pct",
    if (show_cpct) "col_pct",
    if (show_tpct) "tot_pct",
    if (show_ru)   "res_unstd",
    if (show_rp)   "res_pearson",
    if (show_rs)   "res_std"
  )
  if (length(active_metrics) == 0L) return(invisible(NULL))

  metric_lbl <- c(
    counts      = "Count",
    expected    = "Expected count",
    row_pct     = "% within row",
    col_pct     = "% within column",
    tot_pct     = "% of total",
    res_unstd   = "Unstandardized residuals",
    res_pearson = "Pearson residuals",
    res_std     = "Standardized residuals"
  )

  col_lvls <- strata_info$col_lvls
  col_keys <- paste0("c_", seq_along(col_lvls))
  layer_keys <- if (length(layer_disps) > 0L) paste0("lay_", seq_along(layer_disps)) else character(0)

  cols <- list()
  for (li in seq_along(layer_disps)) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col(layer_keys[li], layer_disps[li], "string")
  }
  cols[[length(cols) + 1L]] <- jaspNg::jasp_col("row_level", row_disp, "string")
  if (length(active_metrics) > 1L) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("metric", "", "string")
  }
  max_tot <- max(vapply(strata_info$strata, function(st) sum(st$mat), numeric(1L)), 0)
  obs_only_int <- identical(active_metrics, "counts") && !counts_fp && !isTRUE(opts$counts_hidden_small_counts) &&
    is.finite(max_tot) && max_tot <= .Machine$integer.max
  for (ci in seq_along(col_lvls)) {
    ctype <- if (isTRUE(opts$counts_hidden_small_counts) && show_obs && length(active_metrics) == 1L) "string"
             else if (obs_only_int) "int" else "number"
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col(col_keys[ci], col_lvls[ci], ctype, overtitle = col_disp)
  }
  if (isTRUE(opts$margin_show_totals)) {
    tot_type <- if (obs_only_int) "int" else "number"
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("total", "Total", tot_type)
  }

  hide_small <- isTRUE(opts$counts_hidden_small_counts)
  hide_thr <- as.numeric(opts$counts_hidden_small_counts_threshold %||% 5)

  rows <- list()
  for (st in strata_info$strata) {
    mat <- st$mat
    chi <- tryCatch(suppressWarnings(stats::chisq.test(mat, correct = FALSE)), error = function(e) NULL)
    exp_m  <- if (!is.null(chi)) chi$expected else matrix(NA_real_, nrow(mat), ncol(mat))
    rpct_m <- tryCatch(prop.table(mat, 1L), error = function(e) matrix(NA_real_, nrow(mat), ncol(mat)))
    cpct_m <- tryCatch(prop.table(mat, 2L), error = function(e) matrix(NA_real_, nrow(mat), ncol(mat)))
    tpct_m <- tryCatch(prop.table(mat), error = function(e) matrix(NA_real_, nrow(mat), ncol(mat)))
    ru_m   <- mat - exp_m
    rp_m   <- if (!is.null(chi)) chi$residuals else matrix(NA_real_, nrow(mat), ncol(mat))
    rs_m   <- if (!is.null(chi)) chi$stdres else matrix(NA_real_, nrow(mat), ncol(mat))

    add_layer <- function(r) {
      for (li in seq_along(layer_disps)) {
        r[[layer_keys[li]]] <- st$layer_vals[[li]]
      }
      r
    }

    r_tot <- rowSums(mat)
    c_tot <- colSums(mat)
    g_tot <- sum(mat)

    for (ri in seq_len(nrow(mat))) {
      rlv <- rownames(mat)[ri]
      for (mk in active_metrics) {
        row_obj <- add_layer(list(row_level = rlv))
        if (length(active_metrics) > 1L) row_obj$metric <- metric_lbl[[mk]]

        vals_vec <- switch(mk,
          counts      = as.numeric(mat[ri, ]),
          expected    = as.numeric(exp_m[ri, ]),
          row_pct     = as.numeric(rpct_m[ri, ]),
          col_pct     = as.numeric(cpct_m[ri, ]),
          tot_pct     = as.numeric(tpct_m[ri, ]),
          res_unstd   = as.numeric(ru_m[ri, ]),
          res_pearson = as.numeric(rp_m[ri, ]),
          res_std     = as.numeric(rs_m[ri, ])
        )
        for (ci in seq_along(col_keys)) {
          if (mk == "counts" && hide_small && is.finite(vals_vec[ci]) && vals_vec[ci] > 0 && vals_vec[ci] < hide_thr) {
            row_obj[[col_keys[ci]]] <- if (length(active_metrics) == 1L) sprintf("< %d", as.integer(hide_thr)) else NA_real_
          } else if (mk == "counts" && obs_only_int) {
            row_obj[[col_keys[ci]]] <- as.integer(vals_vec[ci])
          } else {
            row_obj[[col_keys[ci]]] <- vals_vec[ci]
          }
        }
        if (isTRUE(opts$margin_show_totals)) {
          tval <- switch(mk,
            counts      = if (obs_only_int) as.integer(r_tot[ri]) else r_tot[ri],
            expected    = sum(exp_m[ri, ]),
            row_pct     = sum(rpct_m[ri, ]),
            col_pct     = if (g_tot > 0) r_tot[ri] / g_tot else NA_real_,
            tot_pct     = if (g_tot > 0) r_tot[ri] / g_tot else NA_real_,
            res_unstd   = NULL,
            res_pearson = NULL,
            res_std     = NULL
          )
          row_obj$total <- tval
        }
        rows[[length(rows) + 1L]] <- row_obj
      }
    }

    if (isTRUE(opts$margin_show_totals)) {
      for (mk in active_metrics[active_metrics %in% c("counts", "expected", "row_pct", "col_pct", "tot_pct")]) {
        row_obj <- add_layer(list(row_level = "Total"))
        if (length(active_metrics) > 1L) row_obj$metric <- metric_lbl[[mk]]
        vals_vec <- switch(mk,
          counts   = as.numeric(c_tot),
          expected = colSums(exp_m),
          row_pct  = if (g_tot > 0) c_tot / g_tot else rep(NA_real_, ncol(mat)),
          col_pct  = colSums(cpct_m),
          tot_pct  = colSums(tpct_m)
        )
        for (ci in seq_along(col_keys)) {
          row_obj[[col_keys[ci]]] <- if (mk == "counts" && obs_only_int) as.integer(vals_vec[ci]) else vals_vec[ci]
        }
        row_obj$total <- switch(mk,
          counts   = if (obs_only_int) as.integer(g_tot) else g_tot,
          expected = sum(exp_m),
          row_pct  = if (g_tot > 0) 1.0 else NA_real_,
          col_pct  = if (g_tot > 0) 1.0 else NA_real_,
          tot_pct  = if (g_tot > 0) 1.0 else NA_real_
        )
        rows[[length(rows) + 1L]] <- row_obj
      }
    }
  }

  fn <- if (length(active_metrics) == 1L) .make_fn(paste0("Each cell displays: ", metric_lbl[[active_metrics[1L]]])) else NULL
  report$table(tbl_id, sprintf("Contingency Tables (%s \u00d7 %s)", row_disp, col_disp), cols, rows, footnotes = fn)
}

.ct_chisq_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(mat) {
    chi <- tryCatch(suppressWarnings(stats::chisq.test(mat, correct = FALSE)), error = function(e) NULL)
    is_2x2 <- all(dim(mat) == 2L)
    chi_cc <- if (is_2x2) tryCatch(suppressWarnings(stats::chisq.test(mat, correct = TRUE)), error = function(e) NULL) else NULL
    mcnemar <- if (is_2x2) tryCatch(suppressWarnings(stats::mcnemar.test(mat, correct = FALSE)), error = function(e) NULL) else NULL
    mcnemar_cc <- if (is_2x2) tryCatch(suppressWarnings(stats::mcnemar.test(mat, correct = TRUE)), error = function(e) NULL) else NULL
    assoc <- tryCatch(vcd::assocstats(mat), error = function(e) NULL)
    list(chi = chi, chi_cc = chi_cc, mcnemar = mcnemar, mcnemar_cc = mcnemar_cc, assoc = assoc, n = sum(mat))
  }

.ct_or_vcd_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(mat, or_ci_lvl) {
    tryCatch({
      o <- vcd::oddsratio(mat)
      ci <- stats::confint(o, level = or_ci_lvl)
      c(unname(as.numeric(o$coefficients)), ci[1L], ci[2L])
    }, error = function(e) c(NaN, NA_real_, NA_real_))
  }

.ct_fisher_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(mat, or_ci_lvl, alt_r) {
    tryCatch({
      ft <- stats::fisher.test(mat, conf.level = or_ci_lvl, alternative = alt_r)
      c(unname(as.numeric(ft$estimate)), as.numeric(ft$conf.int[1L]), as.numeric(ft$conf.int[2L]), as.numeric(ft$p.value))
    }, error = function(e) c(NaN, NA_real_, NA_real_, NA_real_))
  }

.ct_gamma_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(mat) {
    tryCatch(.gk_gamma(mat), error = function(e) list(gamma = NaN, sigma = NaN, ci = c(NaN, NaN), C = NA_real_, D = NA_real_))
  }

.ct_kendall_b_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(mat) {
    kt <- tryCatch({
      cd <- as.data.frame(stats::ftable(mat))
      v1 <- rep(as.numeric(cd[, 1L]), times = cd$Freq)
      v2 <- rep(as.numeric(cd[, 2L]), times = cd$Freq)
      stats::cor.test(v1, v2, method = "kendall")
    }, error = function(e) NULL)
    if (is.null(kt)) return(NULL)
    list(
      estimate  = unname(as.numeric(kt$estimate)),
      statistic = unname(as.numeric(kt$statistic)),
      p.value   = as.numeric(kt$p.value)
    )
  }

.ct_mantelhaen_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(arr) {
    mh <- tryCatch(stats::mantelhaen.test(arr), error = function(e) NULL)
    if (is.null(mh)) return(NULL)
    list(
      statistic = unname(as.numeric(mh$statistic)),
      parameter = unname(as.integer(mh$parameter)),
      p.value   = as.numeric(mh$p.value)
    )
  }

.ct_bayes_fit_impl <- function(mat, sampling_model, prior_concentration, seed_val) {
  sample_type <- switch(sampling_model,
    poisson = "poisson",
    jointMultinomial = "jointMulti",
    independentMultinomialRowsFixed = "indepMulti",
    independentMultinomialColumnsFixed = "indepMulti",
    hypergeometric = "hypergeom"
  )
  fixed_margin <- switch(sampling_model,
    independentMultinomialRowsFixed = "rows",
    independentMultinomialColumnsFixed = "cols",
    NULL
  )
  if (any(!is.finite(mat)) || any(mat < 0) || any(mat > .Machine$integer.max) || sum(mat) > .Machine$integer.max) {
    jaspNg::jasp_validation_error("Counts exceed maximum supported integer value for Bayesian Contingency Tables.")
  }
  mat_clean <- unname(matrix(as.integer(round(mat)), nrow = nrow(mat), ncol = ncol(mat)))
  bf_obj <- BayesFactor::contingencyTableBF(
    mat_clean,
    sampleType         = sample_type,
    priorConcentration = prior_concentration,
    fixedMargin        = fixed_margin
  )
  lbf10 <- as.numeric(bf_obj@bayesFactor$bf)
  post_samples <- NULL
  if (!identical(sampling_model, "hypergeometric")) {
    post_samples <- if (!is.null(seed_val)) {
      jaspNg::jasp_with_seed(seed_val, BayesFactor::posterior(bf_obj, iterations = 10000L))
    } else {
      BayesFactor::posterior(bf_obj, iterations = 10000L)
    }
  }
  list(lbf10 = lbf10, bf10 = jaspBayesNg::jb_safe_exp(lbf10), post_samples = post_samples, dim = dim(mat_clean),
       yr = rowSums(mat_clean), yc = colSums(mat_clean), n = sum(mat_clean))
}

.ct_bayes_fit_step <- jaspNg::jasp_step(cache = "always") %jasp%
  function(mat, sampling_model, prior_concentration, seed_val) {
    .ct_bayes_fit_impl(mat, sampling_model, prior_concentration, seed_val)
  }

.ct_bayes_fit <- function(mat, sampling_model, prior_concentration, seed_val) {
  if (identical(sampling_model, "hypergeometric")) {
    .ct_bayes_fit_step(mat, sampling_model, prior_concentration, NULL)
  } else if (!is.null(seed_val)) {
    .ct_bayes_fit_step(mat, sampling_model, prior_concentration, seed_val)
  } else {
    .ct_bayes_fit_impl(mat, sampling_model, prior_concentration, NULL)
  }
}

.ct_bayes_cramers_v_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(fit_res, sampling_model) {
    ch <- fit_res$post_samples
    if (is.null(ch)) return(NULL)
    I <- fit_res$dim[1L]; J <- fit_res$dim[2L]
    k <- min(I, J); N <- fit_res$n
    yr <- fit_res$yr; yc <- fit_res$yc

    chi2_of <- function(mat_2d) {
      # Exact match to Classic contingencytablesbayesian.R (which calls chisq.test(matrix(data, I)))
      suppressWarnings(unname(stats::chisq.test(mat_2d)$statistic))
    }

    if (identical(sampling_model, "poisson")) {
      lam <- as.matrix(ch)
      n_draw <- nrow(lam)
      cv <- numeric(n_draw)
      sum_l <- rowSums(lam)
      for (i in seq_len(n_draw)) {
        if ((i %% 1000L) == 0L) jaspNg::jasp_check_cancelled()
        m <- matrix(lam[i, ], nrow = I, ncol = J)
        cv[i] <- sqrt(chi2_of(m) / (sum_l[i] * (k - 1)))
      }
    } else if (identical(sampling_model, "jointMultinomial")) {
      th <- as.matrix(ch)
      n_draw <- nrow(th)
      cv <- numeric(n_draw)
      for (i in seq_len(n_draw)) {
        if ((i %% 1000L) == 0L) jaspNg::jasp_check_cancelled()
        m <- matrix(th[i, ] * N, nrow = I, ncol = J)
        cv[i] <- sqrt(chi2_of(m) / (N * (k - 1)))
      }
    } else {
      idx <- grep("omega", colnames(ch))
      th <- as.matrix(ch[, idx, drop = FALSE])
      n_draw <- nrow(th)
      cv <- numeric(n_draw)
      for (i in seq_len(n_draw)) {
        if ((i %% 1000L) == 0L) jaspNg::jasp_check_cancelled()
        m <- if (identical(sampling_model, "independentMultinomialRowsFixed")) {
          yr * matrix(th[i, ], nrow = I, ncol = J)
        } else {
          yc * matrix(th[i, ], nrow = J, ncol = I, byrow = TRUE)
        }
        cv[i] <- sqrt(chi2_of(m) / (N * (k - 1)))
      }
    }
    cv
  }

.ct_bayes_log_or_samples <- function(fit_res, sampling_model) {
  ch <- fit_res$post_samples
  if (is.null(ch)) return(NULL)
  if (sampling_model %in% c("poisson", "jointMultinomial")) {
    df <- as.data.frame(ch)
    lor <- log((df[, 1L] * df[, 4L]) / (df[, 2L] * df[, 3L]))
  } else {
    df <- as.data.frame(ch[, 7L:10L, drop = FALSE])
    lor <- log((df[, 1L] * df[, 4L]) / (df[, 2L] * df[, 3L]))
  }
  lor
}

#' Classical Contingency Tables (`jaspFrequenciesNg`).
#' @export
ContingencyTables <- jaspNg::jasp_analysis(
  "ContingencyTables",
  options = ContingencyTablesOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  row_vars <- opts$rows
  col_vars <- opts$columns
  if (length(row_vars) == 0L || length(col_vars) == 0L) {
    report$callout("hint", "Assign both Rows and Columns to compute Contingency Tables.",
                   level = "info", title = "Contingency Tables")
    return(report)
  }

  layers_parsed <- .parse_layers(opts$layers)
  layer_vars <- unlist(lapply(layers_parsed, `[[`, "variables"), use.names = FALSE)
  layer_vars <- layer_vars[nzchar(layer_vars)]
  cnt_var <- opts$counts

  req <- unique(c(row_vars, col_vars, layer_vars, if (nzchar(cnt_var)) cnt_var))
  sub <- data$select(req)$to_data_frame()
  if (nzchar(cnt_var)) {
    sub[[cnt_var]] <- suppressWarnings(as.numeric(sub[[cnt_var]]))
    if (any(sub[[cnt_var]] < 0, na.rm = TRUE) || any(is.infinite(sub[[cnt_var]]), na.rm = TRUE)) {
      jaspNg::jasp_validation_error("Counts must be finite and non-negative.")
    }
  }
  counts_fp <- nzchar(cnt_var) && any({
    cv_chk <- stats::na.omit(as.numeric(sub[[cnt_var]]))
    cv_chk[is.finite(cv_chk)] != round(cv_chk[is.finite(cv_chk)])
  })
  layer_disps <- vapply(layer_vars, function(v) .disp(data, v), character(1L))
  layer_keys  <- if (length(layer_vars) > 0L) paste0("lay_", seq_along(layer_vars)) else character(0)

  add_layer_cols <- function(cols) {
    for (li in seq_along(layer_disps)) {
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col(layer_keys[li], layer_disps[li], "string")
    }
    cols
  }
  fill_layer_row <- function(r, st) {
    for (li in seq_along(layer_disps)) r[[layer_keys[li]]] <- st$layer_vals[[li]]
    r
  }

  pair_idx <- 0L
  for (rv in row_vars) {
    for (cv in col_vars) {
      pair_idx <- pair_idx + 1L
      r_disp <- .disp(data, rv)
      c_disp <- .disp(data, cv)
      tag <- paste0(pair_idx, "_", .clean_id(r_disp), "_", .clean_id(c_disp))

      pair_cols <- unique(c(rv, cv, layer_vars, if (nzchar(cnt_var)) cnt_var))
      ok <- rep(TRUE, nrow(sub))
      for (pc in pair_cols) ok <- ok & !is.na(sub[[pc]])
      sub_p <- sub[ok, pair_cols, drop = FALSE]
      if (nrow(sub_p) == 0L) {
        jaspNg::jasp_validation_error(sprintf("No complete cases for %s x %s.", r_disp, c_disp))
      }

      st_info <- .ct_build_strata(
        sub_p, rv, cv, cnt_var, layer_vars,
        identical(opts$row_order, "descending"),
        identical(opts$column_order, "descending")
      )
      if (length(st_info$row_lvls) < 2L || length(st_info$col_lvls) < 2L) {
        msg <- sprintf("Both '%s' and '%s' must have at least 2 levels.", r_disp, c_disp)
        oerrs <- list()
        if (length(st_info$row_lvls) < 2L) {
          oerrs[[length(oerrs) + 1L]] <- jaspNg::jasp_option_error("rows", msg, variable = r_disp, code = "min_levels")
        }
        if (length(st_info$col_lvls) < 2L) {
          oerrs[[length(oerrs) + 1L]] <- jaspNg::jasp_option_error("columns", msg, variable = c_disp, code = "min_levels")
        }
        jaspNg::jasp_validation_error(msg, option_errors = oerrs)
      }

      # 1. Main table
      .ct_emit_main_table(report, paste0("main_", tag), st_info, r_disp, c_disp, layer_disps, counts_fp, opts)

      chi_cache <- vector("list", length(st_info$strata))
      get_chi_res <- function(si, mat) {
        if (is.null(chi_cache[[si]])) {
          chi_cache[[si]] <<- .ct_chisq_step(mat)
        }
        chi_cache[[si]]
      }

      # 2. Chi-Squared Tests
      if (isTRUE(opts$chi_squared) || isTRUE(opts$chi_squared_continuity_correction) ||
          isTRUE(opts$mc_nemar_chi_squared) || isTRUE(opts$mc_nemar_chi_squared_continuity_correction) ||
          isTRUE(opts$likelihood_ratio)) {
        cs_cols <- add_layer_cols(list(
          jaspNg::jasp_col("test", "", "string"),
          jaspNg::jasp_col("value", "Value", "number"),
          jaspNg::jasp_col("df", "df", "int"),
          jaspNg::jasp_col("p", "p", "pvalue")
        ))
        if (isTRUE(opts$vovk_sellke)) {
          cs_cols[[length(cs_cols) + 1L]] <- jaspNg::jasp_col("vovk_sellke", "VS-MPR*", "number")
        }
        cs_rows <- list()
        cs_fns <- character(0)
        if (isTRUE(opts$vovk_sellke)) {
          cs_fns <- c(cs_fns, "* Vovk-Sellke Maximum p-Ratio: 1/(-e p log(p)) for p <= 0.37.")
        }
        has_non2x2 <- FALSE
        has_mc_nan <- FALSE
        for (si in seq_along(st_info$strata)) {
          st <- st_info$strata[[si]]
          res <- get_chi_res(si, st$mat)
          is_2x2 <- all(dim(st$mat) == 2L)
          if (!is_2x2) has_non2x2 <- TRUE

          if (isTRUE(opts$chi_squared)) {
            val <- if (!is.null(res$chi)) unname(as.numeric(res$chi$statistic)) else NaN
            dfv <- if (!is.null(res$chi)) unname(as.integer(res$chi$parameter)) else NULL
            pv  <- if (!is.null(res$chi)) unname(as.numeric(res$chi$p.value)) else NULL
            rr <- fill_layer_row(list(test = "\u03a7\u00b2", value = val, df = dfv, p = pv), st)
            if (isTRUE(opts$vovk_sellke)) rr$vovk_sellke <- if (!is.null(pv)) .vovk_sellke_mpr(pv) else NULL
            cs_rows[[length(cs_rows) + 1L]] <- rr
          }
          if (isTRUE(opts$chi_squared_continuity_correction)) {
            val <- if (!is.null(res$chi_cc)) unname(as.numeric(res$chi_cc$statistic)) else NULL
            dfv <- if (!is.null(res$chi_cc)) unname(as.integer(res$chi_cc$parameter)) else NULL
            pv  <- if (!is.null(res$chi_cc)) unname(as.numeric(res$chi_cc$p.value)) else NULL
            rr <- fill_layer_row(list(test = "\u03a7\u00b2 continuity correction", value = val, df = dfv, p = pv), st)
            if (isTRUE(opts$vovk_sellke)) rr$vovk_sellke <- if (!is.null(pv)) .vovk_sellke_mpr(pv) else NULL
            cs_rows[[length(cs_rows) + 1L]] <- rr
          }
          if (isTRUE(opts$mc_nemar_chi_squared)) {
            if (is_2x2) {
              mc_ok <- !is.null(res$mcnemar) && is.finite(unname(as.numeric(res$mcnemar$statistic)))
              if (!mc_ok) has_mc_nan <- TRUE
              val <- if (mc_ok) unname(as.numeric(res$mcnemar$statistic)) else NaN
              dfv <- if (mc_ok) unname(as.integer(res$mcnemar$parameter)) else NULL
              pv  <- if (mc_ok) unname(as.numeric(res$mcnemar$p.value)) else NULL
            } else {
              val <- NULL; dfv <- NULL; pv <- NULL
            }
            rr <- fill_layer_row(list(test = "McNemar's \u03a7\u00b2", value = val, df = dfv, p = pv), st)
            if (isTRUE(opts$vovk_sellke)) rr$vovk_sellke <- if (!is.null(pv)) .vovk_sellke_mpr(pv) else NULL
            cs_rows[[length(cs_rows) + 1L]] <- rr
          }
          if (isTRUE(opts$mc_nemar_chi_squared_continuity_correction)) {
            if (is_2x2) {
              mc_ok <- !is.null(res$mcnemar_cc) && is.finite(unname(as.numeric(res$mcnemar_cc$statistic)))
              if (!mc_ok) has_mc_nan <- TRUE
              val <- if (mc_ok) unname(as.numeric(res$mcnemar_cc$statistic)) else NaN
              dfv <- if (mc_ok) unname(as.integer(res$mcnemar_cc$parameter)) else NULL
              pv  <- if (mc_ok) unname(as.numeric(res$mcnemar_cc$p.value)) else NULL
            } else {
              val <- NULL; dfv <- NULL; pv <- NULL
            }
            rr <- fill_layer_row(list(test = "McNemar's \u03a7\u00b2 continuity correction", value = val, df = dfv, p = pv), st)
            if (isTRUE(opts$vovk_sellke)) rr$vovk_sellke <- if (!is.null(pv)) .vovk_sellke_mpr(pv) else NULL
            cs_rows[[length(cs_rows) + 1L]] <- rr
          }
          if (isTRUE(opts$likelihood_ratio)) {
            val <- if (!is.null(res$assoc)) as.numeric(res$assoc$chisq_tests[1L]) else NaN
            dfv <- if (!is.null(res$assoc)) as.integer(res$assoc$chisq_tests[3L]) else NULL
            pv  <- if (!is.null(res$assoc)) as.numeric(res$assoc$chisq_tests[5L]) else NULL
            rr <- fill_layer_row(list(test = "Likelihood ratio", value = val, df = dfv, p = pv), st)
            if (isTRUE(opts$vovk_sellke)) rr$vovk_sellke <- if (!is.null(pv)) .vovk_sellke_mpr(pv) else NULL
            cs_rows[[length(cs_rows) + 1L]] <- rr
          }
          rn <- fill_layer_row(list(test = "N", value = as.numeric(res$n), df = NULL, p = NULL), st)
          if (isTRUE(opts$vovk_sellke)) rn$vovk_sellke <- NULL
          cs_rows[[length(cs_rows) + 1L]] <- rn
        }
        if (isTRUE(opts$chi_squared_continuity_correction) && has_non2x2) {
          cs_fns <- c(cs_fns, "Continuity correction is available only for 2x2 tables.")
        }
        if ((isTRUE(opts$mc_nemar_chi_squared) || isTRUE(opts$mc_nemar_chi_squared_continuity_correction)) && has_non2x2) {
          cs_fns <- c(cs_fns, "McNemar's test is available only for 2x2 tables.")
        }
        if (has_mc_nan) {
          cs_fns <- c(cs_fns, "McNemar's \u03a7\u00b2 could not be calculated.")
        }
        report$table(paste0("chisq_", tag), sprintf("Chi-Squared Tests (%s \u00d7 %s)", r_disp, c_disp),
                     cs_cols, cs_rows, footnotes = .make_fn(cs_fns))
      }

      # 3. Odds Ratio / Log Odds Ratio
      if (isTRUE(opts$odds_ratio)) {
        or_ci_lvl <- .norm_ci(opts$odds_ratio_ci_level)
        as_log <- isTRUE(opts$odds_ratio_as_log_odds)
        or_title <- if (as_log) "Log Odds Ratio" else "Odds Ratio"
        ov <- sprintf("%g%% Confidence Intervals", 100 * or_ci_lvl)
        or_cols <- add_layer_cols(list(
          jaspNg::jasp_col("test", "", "string"),
          jaspNg::jasp_col("value", "Estimate", "number"),
          jaspNg::jasp_col("low", "Lower", "number", overtitle = ov),
          jaspNg::jasp_col("up", "Upper", "number", overtitle = ov),
          jaspNg::jasp_col("p", "p", "pvalue")
        ))
        or_rows <- list()
        alt_r <- switch(opts$odds_ratio_alternative, greater = "greater", less = "less", "two.sided")
        non2x2 <- FALSE
        for (st in st_info$strata) {
          if (!all(dim(st$mat) == 2L)) {
            non2x2 <- TRUE
            next
          }
          or_raw <- .ct_or_vcd_step(st$mat, or_ci_lvl)
          or_res <- if (as_log) or_raw else exp(or_raw)
          or_rows[[length(or_rows) + 1L]] <- fill_layer_row(list(
            test = or_title, value = or_res[1L], low = or_res[2L], up = or_res[3L], p = NULL
          ), st)

          f_raw <- .ct_fisher_step(st$mat, or_ci_lvl, alt_r)
          f_res <- if (as_log && !is.nan(f_raw[1L])) {
            c(log(f_raw[1L]), log(f_raw[2L]), log(f_raw[3L]), f_raw[4L])
          } else {
            f_raw
          }
          or_rows[[length(or_rows) + 1L]] <- fill_layer_row(list(
            test = "Fisher's exact test", value = f_res[1L], low = f_res[2L], up = f_res[3L], p = f_res[4L]
          ), st)
        }
        if (non2x2 && length(or_rows) == 0L) {
          report$callout(paste0("or_warn_", tag), "Odds ratio is restricted to 2 \u00d7 2 tables.",
                         level = "warning", title = or_title)
        } else if (length(or_rows) > 0L) {
          rl1 <- rownames(st_info$strata[[1L]]$mat)[1L]
          rl2 <- rownames(st_info$strata[[1L]]$mat)[2L]
          cl1 <- colnames(st_info$strata[[1L]]$mat)[1L]
          or_fns <- if (as_log) {
            sprintf("Log odds ratio > 0 indicates '%s' is more likely in '%s'.", cl1, rl1)
          } else {
            sprintf("Odds ratio > 1 indicates '%s' is more likely in '%s'.", cl1, rl1)
          }
          if (!identical(opts$odds_ratio_alternative, "twoSided")) {
            eq_txt <- if (identical(opts$odds_ratio_alternative, "less")) "is less than" else "is greater than"
            or_fns <- c(or_fns, sprintf(
              "For all tests, the alternative hypothesis specifies that group '%s' %s '%s'.",
              rl1, eq_txt, rl2
            ))
          }
          report$table(paste0("odds_", tag), sprintf("%s (%s \u00d7 %s)", or_title, r_disp, c_disp),
                       or_cols, or_rows, footnotes = .make_fn(or_fns))
        }
      }

      # 4. Nominal measures
      if (isTRUE(opts$contingency_coefficient) || isTRUE(opts$phi_and_cramers_v) ||
          isTRUE(opts$lambda) || isTRUE(opts$uncertainty_coefficient)) {
        nom_cols <- add_layer_cols(list(
          jaspNg::jasp_col("measure", "", "string"),
          jaspNg::jasp_col("value", "Value", "number")
        ))
        nom_rows <- list()
        for (si in seq_along(st_info$strata)) {
          st <- st_info$strata[[si]]
          m <- st$mat
          assoc <- if (isTRUE(opts$contingency_coefficient) || isTRUE(opts$phi_and_cramers_v)) {
            get_chi_res(si, m)$assoc
          } else {
            NULL
          }
          if (isTRUE(opts$contingency_coefficient)) {
            nom_rows[[length(nom_rows) + 1L]] <- fill_layer_row(list(
              measure = "Contingency coefficient",
              value = if (!is.null(assoc)) as.numeric(assoc$contingency) else NaN
            ), st)
          }
          if (isTRUE(opts$phi_and_cramers_v)) {
            phi_v <- if (!is.null(assoc) && !is.na(assoc$phi)) {
              det2 <- if (all(dim(m) == 2L)) m[1L, 1L] * m[2L, 2L] - m[1L, 2L] * m[2L, 1L] else 1
              sgn <- if (is.finite(det2) && det2 < 0) -1 else 1
              sgn * as.numeric(assoc$phi)
            } else NaN
            cram_v <- if (!is.null(assoc)) as.numeric(assoc$cramer) else NaN
            nom_rows[[length(nom_rows) + 1L]] <- fill_layer_row(list(measure = "Phi-coefficient", value = phi_v), st)
            nom_rows[[length(nom_rows) + 1L]] <- fill_layer_row(list(measure = "Cramer's V", value = cram_v), st)
          }
          if (isTRUE(opts$lambda)) {
            n <- sum(m); cs <- colSums(m); rs <- rowSums(m)
            rmax <- apply(m, 1L, max); cmax <- apply(m, 2L, max)
            lr <- if (is.finite(n) && (n - max(cs)) > 0) (sum(rmax) - max(cs)) / (n - max(cs)) else NaN
            lc <- if (is.finite(n) && (n - max(rs)) > 0) (sum(cmax) - max(rs)) / (n - max(rs)) else NaN
            ls <- 0.5 * (lr + lc)
            nom_rows[[length(nom_rows) + 1L]] <- fill_layer_row(list(measure = "Lambda (rows)", value = lr), st)
            nom_rows[[length(nom_rows) + 1L]] <- fill_layer_row(list(measure = "Lambda (columns)", value = lc), st)
            nom_rows[[length(nom_rows) + 1L]] <- fill_layer_row(list(measure = "Lambda (symmetric)", value = ls), st)
          }
          if (isTRUE(opts$uncertainty_coefficient)) {
            n <- sum(m)
            if (!is.finite(n) || n <= 0) {
              ur <- NaN; uc <- NaN; us <- NaN
            } else {
              p_rc <- m / n; p_r <- rowSums(m) / n; p_c <- colSums(m) / n
              ent <- function(p) { p <- p[is.finite(p) & p > 0]; if (length(p) == 0L) 0 else -sum(p * log(p)) }
              hr <- ent(p_r); hc <- ent(p_c); hrc <- ent(p_rc)
              mi <- hr + hc - hrc
              ur <- if (is.finite(hr) && hr > 0) mi / hr else NaN
              uc <- if (is.finite(hc) && hc > 0) mi / hc else NaN
              us <- if (is.finite(hr + hc) && (hr + hc) > 0) 2 * mi / (hr + hc) else NaN
            }
            nom_rows[[length(nom_rows) + 1L]] <- fill_layer_row(list(measure = "Uncertainty coefficient (rows)", value = ur), st)
            nom_rows[[length(nom_rows) + 1L]] <- fill_layer_row(list(measure = "Uncertainty coefficient (columns)", value = uc), st)
            nom_rows[[length(nom_rows) + 1L]] <- fill_layer_row(list(measure = "Uncertainty coefficient (symmetric)", value = us), st)
          }
        }
        report$table(paste0("nominal_", tag), sprintf("Nominal (%s \u00d7 %s)", r_disp, c_disp), nom_cols, nom_rows)
      }

      # 5. Ordinal Gamma
      if (isTRUE(opts$gamma)) {
        g_cols <- add_layer_cols(list(
          jaspNg::jasp_col("gamma", "Gamma", "number"),
          jaspNg::jasp_col("se", "Standard Error", "number"),
          jaspNg::jasp_col("low", "Lower", "number", overtitle = "95% Confidence Intervals"),
          jaspNg::jasp_col("up", "Upper", "number", overtitle = "95% Confidence Intervals")
        ))
        g_rows <- lapply(st_info$strata, function(st) {
          gk <- .ct_gamma_step(st$mat)
          fill_layer_row(list(gamma = gk$gamma, se = gk$sigma, low = gk$ci[1L], up = gk$ci[2L]), st)
        })
        report$table(paste0("gamma_", tag), sprintf("Ordinal Gamma (%s \u00d7 %s)", r_disp, c_disp), g_cols, g_rows)
      }

      # 6. Kendall's Tau-b & Tau-c
      if (isTRUE(opts$kendalls_tau_b) || isTRUE(opts$kendalls_tau_c)) {
        kt_cols <- add_layer_cols(list(
          jaspNg::jasp_col("measure", "", "string"),
          jaspNg::jasp_col("value", "Value", "number"),
          jaspNg::jasp_col("z", "Z", "number"),
          jaspNg::jasp_col("p", "p", "pvalue")
        ))
        if (isTRUE(opts$vovk_sellke)) {
          kt_cols[[length(kt_cols) + 1L]] <- jaspNg::jasp_col("vovk_sellke", "VS-MPR*", "number")
        }
        kt_rows <- list()
        for (st in st_info$strata) {
          m <- st$mat
          if (isTRUE(opts$kendalls_tau_b)) {
            kt <- .ct_kendall_b_step(m)
            val <- if (!is.null(kt)) kt$estimate else NaN
            zv  <- if (!is.null(kt)) kt$statistic else NaN
            pv  <- if (!is.null(kt)) kt$p.value else NaN
            rr <- fill_layer_row(list(measure = "Kendall's Tau-b", value = val, z = zv, p = pv), st)
            if (isTRUE(opts$vovk_sellke)) rr$vovk_sellke <- .vovk_sellke_mpr(pv)
            kt_rows[[length(kt_rows) + 1L]] <- rr
          }
          if (isTRUE(opts$kendalls_tau_c)) {
            gk <- .ct_gamma_step(m)
            n <- sum(m); mk <- min(nrow(m), ncol(m))
            tc <- if (n > 0 && mk > 1) 2 * mk * (gk$C - gk$D) / (n^2 * (mk - 1)) else NaN
            rr <- fill_layer_row(list(measure = "Kendall's Tau-c", value = tc, z = NULL, p = NULL), st)
            if (isTRUE(opts$vovk_sellke)) rr$vovk_sellke <- NULL
            kt_rows[[length(kt_rows) + 1L]] <- rr
          }
        }
        report$table(paste0("kendall_", tag), sprintf("Kendall's Tau (%s \u00d7 %s)", r_disp, c_disp), kt_cols, kt_rows)
      }

      # 7. Somers' d
      if (isTRUE(opts$somers_d)) {
        sd_cols <- add_layer_cols(list(
          jaspNg::jasp_col("direction", "", "string"),
          jaspNg::jasp_col("value", "Value", "number")
        ))
        sd_rows <- list()
        for (st in st_info$strata) {
          m <- st$mat
          gk <- .ct_gamma_step(m)
          n <- sum(m); rs <- rowSums(m); cs <- colSums(m)
          dr <- n^2 - sum(rs^2); dc <- n^2 - sum(cs^2)
          d_col_dep <- if (dr > 0) 2 * (gk$C - gk$D) / dr else NaN
          d_row_dep <- if (dc > 0) 2 * (gk$C - gk$D) / dc else NaN
          d_sym     <- if ((dr + dc) > 0) 4 * (gk$C - gk$D) / (dr + dc) else NaN
          sd_rows[[length(sd_rows) + 1L]] <- fill_layer_row(list(direction = "Symmetric", value = d_sym), st)
          sd_rows[[length(sd_rows) + 1L]] <- fill_layer_row(list(direction = paste(r_disp, "dependent"), value = d_row_dep), st)
          sd_rows[[length(sd_rows) + 1L]] <- fill_layer_row(list(direction = paste(c_disp, "dependent"), value = d_col_dep), st)
        }
        report$table(paste0("somersd_", tag), sprintf("Somers' d (%s \u00d7 %s)", r_disp, c_disp), sd_cols, sd_rows)
      }

      # 8. Nominal by interval Eta
      if (isTRUE(opts$by_interval_eta)) {
        eta_cols <- add_layer_cols(list(
          jaspNg::jasp_col("direction", "", "string"),
          jaspNg::jasp_col("value", "Eta", "number")
        ))
        eta_rows <- list()
        for (st in st_info$strata) {
          cd <- as.data.frame(stats::ftable(st$mat))
          x_r <- rep(seq_len(nrow(st$mat)), times = colSums(t(st$mat)))
          # Exact ANOVA R^2 on numeric indices
          v1 <- rep(as.numeric(cd[, 1L]), times = cd$Freq)
          v2 <- rep(as.numeric(cd[, 2L]), times = cd$Freq)
          eta_fn <- function(num_v, grp_v) {
            if (length(num_v) < 2L || stats::var(num_v) == 0) return(NaN)
            fit <- stats::aov(num_v ~ factor(grp_v))
            ss <- summary(fit)[[1L]][["Sum Sq"]]
            sqrt(ss[1L] / sum(ss))
          }
          eta_rows[[length(eta_rows) + 1L]] <- fill_layer_row(list(direction = paste(r_disp, "dependent"), value = eta_fn(v1, v2)), st)
          eta_rows[[length(eta_rows) + 1L]] <- fill_layer_row(list(direction = paste(c_disp, "dependent"), value = eta_fn(v2, v1)), st)
        }
        report$table(paste0("eta_", tag), sprintf("Directional Measures (%s \u00d7 %s)", r_disp, c_disp), eta_cols, eta_rows)
      }

      # 9. Cochran's and Mantel-Haenszel (when layers exist and 2x2)
      if (isTRUE(opts$cochran_and_mantel) && length(layer_vars) > 0L) {
        layer_only <- Filter(function(st) !any(unlist(st$layer_vals) == "Total"), st_info$strata)
        if (length(layer_only) >= 2L && all(dim(layer_only[[1L]]$mat) == 2L)) {
          arr <- array(0, dim = c(2L, 2L, length(layer_only)))
          for (k in seq_along(layer_only)) arr[, , k] <- layer_only[[k]]$mat
          mh <- .ct_mantelhaen_step(arr)
          if (!is.null(mh)) {
            mh_cols <- list(
              jaspNg::jasp_col("test", "", "string"),
              jaspNg::jasp_col("value", "Value", "number"),
              jaspNg::jasp_col("df", "df", "int"),
              jaspNg::jasp_col("p", "p", "pvalue")
            )
            mh_rows <- list(list(
              test  = "Mantel-Haenszel",
              value = mh$statistic,
              df    = mh$parameter,
              p     = mh$p.value
            ))
            report$table(paste0("mantel_", tag), sprintf("Mantel-Haenszel (%s \u00d7 %s)", r_disp, c_disp), mh_cols, mh_rows)
          }
        }
      }
    }
  }

  report
}

#' Bayesian Contingency Tables (`jaspFrequenciesNg`).
#' @export
ContingencyTablesBayesian <- jaspNg::jasp_analysis(
  "ContingencyTablesBayesian",
  options = ContingencyTablesBayesianOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  row_vars <- opts$rows
  col_vars <- opts$columns
  if (length(row_vars) == 0L || length(col_vars) == 0L) {
    report$callout("hint", "Assign both Rows and Columns to compute Bayesian Contingency Tables.",
                   level = "info", title = "Bayesian Contingency Tables")
    return(report)
  }

  layers_parsed <- .parse_layers(opts$layers)
  layer_vars <- unlist(lapply(layers_parsed, `[[`, "variables"), use.names = FALSE)
  layer_vars <- layer_vars[nzchar(layer_vars)]
  cnt_var <- opts$counts

  req <- unique(c(row_vars, col_vars, layer_vars, if (nzchar(cnt_var)) cnt_var))
  sub <- data$select(req)$to_data_frame()
  if (nzchar(cnt_var)) {
    sub[[cnt_var]] <- suppressWarnings(as.numeric(sub[[cnt_var]]))
    if (any(sub[[cnt_var]] < 0, na.rm = TRUE) || any(is.infinite(sub[[cnt_var]]), na.rm = TRUE)) {
      jaspNg::jasp_validation_error("Counts must be finite and non-negative.")
    }
    if (any(sub[[cnt_var]] > .Machine$integer.max, na.rm = TRUE) || sum(sub[[cnt_var]], na.rm = TRUE) > .Machine$integer.max) {
      jaspNg::jasp_validation_error("Counts exceed maximum supported integer value for Bayesian Contingency Tables.")
    }
  }
  counts_fp <- nzchar(cnt_var) && any({
    cv_chk <- stats::na.omit(as.numeric(sub[[cnt_var]]))
    cv_chk[is.finite(cv_chk)] != round(cv_chk[is.finite(cv_chk)])
  })
  layer_disps <- vapply(layer_vars, function(v) .disp(data, v), character(1L))
  layer_keys  <- if (length(layer_vars) > 0L) paste0("lay_", seq_along(layer_vars)) else character(0)

  add_layer_cols <- function(cols) {
    for (li in seq_along(layer_disps)) {
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col(layer_keys[li], layer_disps[li], "string")
    }
    cols
  }
  fill_layer_row <- function(r, st) {
    for (li in seq_along(layer_disps)) r[[layer_keys[li]]] <- st$layer_vals[[li]]
    r
  }

  bf_type <- opts$bayes_factor_type
  bf_sym <- .bf_col_label(bf_type, opts$alternative)
  hyp_jg <- if (identical(opts$alternative, "greater")) "greater"
            else if (identical(opts$alternative, "less")) "less"
            else "two-sided"
  samp_lbl <- switch(opts$sampling_model,
    poisson = "Poisson",
    jointMultinomial = "Joint multinomial",
    independentMultinomialRowsFixed = "Independent multinomial",
    independentMultinomialColumnsFixed = "Independent multinomial",
    hypergeometric = "Hypergeometric"
  )

  pair_idx <- 0L
  for (rv in row_vars) {
    for (cv in col_vars) {
      pair_idx <- pair_idx + 1L
      r_disp <- .disp(data, rv)
      c_disp <- .disp(data, cv)
      tag <- paste0(pair_idx, "_", .clean_id(r_disp), "_", .clean_id(c_disp))

      pair_cols <- unique(c(rv, cv, layer_vars, if (nzchar(cnt_var)) cnt_var))
      ok <- rep(TRUE, nrow(sub))
      for (pc in pair_cols) ok <- ok & !is.na(sub[[pc]])
      sub_p <- sub[ok, pair_cols, drop = FALSE]
      if (nrow(sub_p) == 0L) {
        jaspNg::jasp_validation_error(sprintf("No complete cases for %s x %s.", r_disp, c_disp))
      }

      st_info <- .ct_build_strata(
        sub_p, rv, cv, cnt_var, layer_vars,
        identical(opts$row_order, "descending"),
        identical(opts$column_order, "descending")
      )
      if (length(st_info$row_lvls) < 2L || length(st_info$col_lvls) < 2L) {
        msg <- sprintf("Both '%s' and '%s' must have at least 2 levels.", r_disp, c_disp)
        oerrs <- list()
        if (length(st_info$row_lvls) < 2L) {
          oerrs[[length(oerrs) + 1L]] <- jaspNg::jasp_option_error("rows", msg, variable = r_disp, code = "min_levels")
        }
        if (length(st_info$col_lvls) < 2L) {
          oerrs[[length(oerrs) + 1L]] <- jaspNg::jasp_option_error("columns", msg, variable = c_disp, code = "min_levels")
        }
        jaspNg::jasp_validation_error(msg, option_errors = oerrs)
      }

      # 1. Main table
      .ct_emit_main_table(report, paste0("main_", tag), st_info, r_disp, c_disp, layer_disps, counts_fp, opts)

      # Fit BayesFactor per stratum (cached via step when seeded/deterministic)
      seed_val <- .norm_seed(opts$set_seed, opts$seed)
      fits <- lapply(st_info$strata, function(st) {
        fit <- .ct_bayes_fit(st$mat, opts$sampling_model, opts$prior_concentration, seed_val)
        lbf <- fit$lbf10
        bf10 <- fit$bf10
        if (!identical(opts$sampling_model, "hypergeometric") &&
            opts$alternative %in% c("greater", "less") &&
            all(dim(st$mat) == 2L)) {
          # Exact deterministic one-sided posterior probability via independent Beta
          # marginals under Gunel & Dickey (1974) prior concentration a >= 1
          # (avoids finite MCMC zero-collapse on extreme opposing tails).
          m_cnt <- matrix(as.numeric(as.integer(round(st$mat))), nrow = 2L, ncol = 2L)
          a_pr  <- as.numeric(opts$prior_concentration)
          n11 <- m_cnt[1L, 1L]; n12 <- m_cnt[1L, 2L]
          n21 <- m_cnt[2L, 1L]; n22 <- m_cnt[2L, 2L]
          log_prop <- if (identical(opts$sampling_model, "independentMultinomialColumnsFixed")) {
            if (identical(opts$alternative, "greater")) {
              jaspBayesNg::jb_beta_gt_prob_log(n11 + a_pr, n21 + a_pr, n12 + a_pr, n22 + a_pr)
            } else {
              jaspBayesNg::jb_beta_gt_prob_log(n12 + a_pr, n22 + a_pr, n11 + a_pr, n21 + a_pr)
            }
          } else {
            if (identical(opts$alternative, "greater")) {
              jaspBayesNg::jb_beta_gt_prob_log(n11 + a_pr, n12 + a_pr, n21 + a_pr, n22 + a_pr)
            } else {
              jaspBayesNg::jb_beta_gt_prob_log(n21 + a_pr, n22 + a_pr, n11 + a_pr, n12 + a_pr)
            }
          }
          lbf <- lbf + log_prop - log(0.5)
          bf10 <- jaspBayesNg::jb_safe_exp(lbf)
        }
        fit$bf10_adj <- bf10
        fit$lbf10_adj <- lbf
        fit
      })

      # 2. BF Table
      bf_cols <- add_layer_cols(list(
        jaspNg::jasp_col("test", "", "string"),
        jaspNg::jasp_col("value", "Value", "number")
      ))
      bf_rows <- list()
      for (si in seq_along(st_info$strata)) {
        st <- st_info$strata[[si]]
        ft <- fits[[si]]
        bf_rows[[length(bf_rows) + 1L]] <- fill_layer_row(list(
          test  = paste(bf_sym, samp_lbl),
          value = .recode_bf(ft$bf10_adj, bf_type, log_bf10 = ft$lbf10_adj)
        ), st)
        bf_rows[[length(bf_rows) + 1L]] <- fill_layer_row(list(
          test  = "N",
          value = as.numeric(ft$n)
        ), st)
      }
      bf_fns <- character(0)
      has_non2x2_bf <- any(vapply(st_info$strata, function(st) !all(dim(st$mat) == 2L), logical(1L)))
      if (has_non2x2_bf) {
        bf_fns <- c(bf_fns, if (identical(opts$sampling_model, "hypergeometric")) {
          "Hypergeometric contingency tables test restricted to 2 \u00d7 2 tables."
        } else {
          "Proportion test restricted to 2 \u00d7 2 tables."
        })
      } else if (!identical(opts$sampling_model, "hypergeometric")) {
        if (identical(opts$sampling_model, "independentMultinomialColumnsFixed")) {
          gp1 <- st_info$col_lvls[1L]
          gp2 <- st_info$col_lvls[2L]
        } else {
          gp1 <- st_info$row_lvls[1L]
          gp2 <- st_info$row_lvls[2L]
        }
        eq_txt <- switch(opts$alternative,
          greater = "is greater than",
          less    = "is less than",
          "is not equal to"
        )
        bf_fns <- c(bf_fns, sprintf(
          "For all tests, the alternative hypothesis specifies that group %s %s %s.",
          gp1, eq_txt, gp2
        ))
      }
      report$table(paste0("bf_", tag), sprintf("Bayesian Contingency Tables Tests (%s \u00d7 %s)", r_disp, c_disp),
                   bf_cols, bf_rows, footnotes = .make_fn(bf_fns))

      # 3. Log Odds Ratio table + plot (2x2 only)
      if (isTRUE(opts$odds_ratio) || isTRUE(opts$posterior_odds_ratio_plot)) {
        or_ci_lvl <- .norm_ci(opts$odds_ratio_ci_level)
        ov <- sprintf("%g%% Credible Interval", 100 * or_ci_lvl)
        or_cols <- add_layer_cols(list(
          jaspNg::jasp_col("value", "Log Odds Ratio", "number"),
          jaspNg::jasp_col("low", "Lower", "number", overtitle = ov),
          jaspNg::jasp_col("up", "Upper", "number", overtitle = ov)
        ))
        or_rows <- list()
        for (si in seq_along(st_info$strata)) {
          st <- st_info$strata[[si]]
          ft <- fits[[si]]
          if (!all(dim(st$mat) == 2L) || identical(opts$sampling_model, "hypergeometric")) next
          lor <- .ct_bayes_log_or_samples(ft, opts$sampling_model)
          m_lor <- mean(lor); s_lor <- stats::sd(lor)
          lo_p <- (1 - or_ci_lvl) / 2; hi_p <- 1 - lo_p
          qs <- if (identical(opts$alternative, "twoSided")) {
            stats::qnorm(c(lo_p, 0.5, hi_p), m_lor, s_lor)
          } else if (identical(opts$alternative, "greater")) {
            ra <- stats::pnorm(0, m_lor, s_lor, lower.tail = FALSE)
            la <- 1 - ra
            stats::qnorm(la + ra * c(lo_p, 0.5, hi_p), m_lor, s_lor)
          } else {
            la <- stats::pnorm(0, m_lor, s_lor, lower.tail = TRUE)
            stats::qnorm(la * c(lo_p, 0.5, hi_p), m_lor, s_lor)
          }
          if (isTRUE(opts$odds_ratio)) {
            or_rows[[length(or_rows) + 1L]] <- fill_layer_row(list(
              value = qs[2L], low = qs[1L], up = qs[3L]
            ), st)
          }
          if (isTRUE(opts$posterior_odds_ratio_plot) && is.finite(ft$bf10_adj)) {
            xlim <- if (identical(opts$alternative, "twoSided")) {
              stats::quantile(lor, probs = c(0.002, 0.998))
            } else if (identical(opts$alternative, "greater")) {
              c(0, max(2, stats::quantile(lor, probs = 0.998)))
            } else {
              c(min(-2, stats::quantile(lor, probs = 0.002)), 0)
            }
            xx <- seq(xlim[1L], xlim[2L], length.out = 300L)
            dens <- if (identical(opts$alternative, "twoSided")) {
              stats::dnorm(xx, m_lor, s_lor)
            } else if (identical(opts$alternative, "greater")) {
              ifelse(xx >= 0, stats::dnorm(xx, m_lor, s_lor) / stats::pnorm(0, m_lor, s_lor, lower.tail = FALSE), 0)
            } else {
              ifelse(xx <= 0, stats::dnorm(xx, m_lor, s_lor) / stats::pnorm(0, m_lor, s_lor, lower.tail = TRUE), 0)
            }
            spec_or <- .plot_prior_posterior_at(
              x = xx, prior_density = NULL, posterior_density = dens,
              bf10 = ft$bf10_adj, log_bf10 = ft$lbf10_adj,
              null_x = 0.0, median = qs[2L], ci_lower = qs[1L], ci_upper = qs[3L],
              ci_level = or_ci_lvl, parameter_label = "Log Odds Ratio",
              hypothesis = hyp_jg, bf_type = bf_type,
              show_pizza = isTRUE(opts$posterior_odds_ratio_plot_additional_info),
              show_savage_dickey = FALSE,
              show_cri = TRUE,
              median_prefix = "median Log OR",
              width = opts$plot_width, height = opts$plot_height
            )
            report$plot(paste0("plots/log_or_", tag, "_", si),
                        sprintf("Log Odds Ratio \u2014 %s \u00d7 %s", r_disp, c_disp),
                        spec_or, width = opts$plot_width, height = opts$plot_height)
          }
        }
        if (isTRUE(opts$odds_ratio) && length(or_rows) > 0L) {
          report$table(paste0("log_odds_", tag), sprintf("Log Odds Ratio (%s \u00d7 %s)", r_disp, c_disp),
                       or_cols, or_rows)
        }
      }

      # 4. Cramer's V table + plot
      if ((isTRUE(opts$cramers_v) || isTRUE(opts$cramers_v_plot)) && !identical(opts$sampling_model, "hypergeometric")) {
        cv_ci_lvl <- .norm_ci(opts$cramers_v_ci_level)
        ov <- sprintf("%g%% Credible Interval", 100 * cv_ci_lvl)
        cv_cols <- add_layer_cols(list(
          jaspNg::jasp_col("value", "Cramer's V", "number"),
          jaspNg::jasp_col("low", "Lower", "number", overtitle = ov),
          jaspNg::jasp_col("up", "Upper", "number", overtitle = ov)
        ))
        cv_rows <- list()
        for (si in seq_along(st_info$strata)) {
          st <- st_info$strata[[si]]
          ft <- fits[[si]]
          cvs <- .ct_bayes_cramers_v_step(ft, opts$sampling_model)
          if (is.null(cvs)) next
          lo_p <- (1 - cv_ci_lvl) / 2
          med_v <- stats::median(cvs, na.rm = TRUE)
          lo_v  <- unname(stats::quantile(cvs, probs = lo_p, na.rm = TRUE))
          hi_v  <- unname(stats::quantile(cvs, probs = 1 - lo_p, na.rm = TRUE))
          if (isTRUE(opts$cramers_v)) {
            cv_rows[[length(cv_rows) + 1L]] <- fill_layer_row(list(value = med_v, low = lo_v, up = hi_v), st)
          }
          if (isTRUE(opts$cramers_v_plot)) {
            kd <- stats::density(cvs[is.finite(cvs)], from = 0, to = 1, n = 200L)
            spec_cv <- .plot_single_density(
              x = kd$x, density = kd$y, x_label = "Cramer's V", curve_label = "Posterior",
              median = med_v, ci_lower = lo_v, ci_upper = hi_v, ci_level = cv_ci_lvl,
              width = opts$plot_width, height = opts$plot_height
            )
            report$plot(paste0("plots/cramers_v_", tag, "_", si),
                        sprintf("Cramer's V \u2014 %s \u00d7 %s", r_disp, c_disp),
                        spec_cv, width = opts$plot_width, height = opts$plot_height)
          }
        }
        if (isTRUE(opts$cramers_v) && length(cv_rows) > 0L) {
          report$table(paste0("cramers_v_", tag), sprintf("Cramer's V (%s \u00d7 %s)", r_disp, c_disp),
                       cv_cols, cv_rows)
        }
      }
    }
  }

  report
}
