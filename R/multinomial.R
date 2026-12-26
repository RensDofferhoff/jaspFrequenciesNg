# MultinomialTest and MultinomialTestBayesian (`jaspFrequenciesNg`).

MultinomialTestOptions <- jaspNg::jasp_options(
  factor                     = jaspNg::opt_var(default = ""),
  count                      = jaspNg::opt_var(default = ""),
  expected_count             = jaspNg::opt_var(default = ""),
  test_values                = jaspNg::opt_enum(c("equal", "custom"), default = "equal"),
  test_values_custom         = jaspNg::opt_list(default = list()),
  descriptives_table         = jaspNg::opt_bool(default = FALSE),
  descriptives_table_ci      = jaspNg::opt_bool(default = FALSE),
  descriptives_table_ci_level = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  vovk_sellke                = jaspNg::opt_bool(default = FALSE),
  descriptives_type          = jaspNg::opt_enum(c("counts", "proportions"), default = "counts"),
  descriptives_plot          = jaspNg::opt_bool(default = FALSE),
  descriptives_plot_ci_level = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  plot_width                 = jaspNg::opt_int(default = 480L, min = 50L, max = 4000L),
  plot_height                = jaspNg::opt_int(default = 320L, min = 50L, max = 4000L)
)

MultinomialTestBayesianOptions <- jaspNg::jasp_options(
  factor                     = jaspNg::opt_var(default = ""),
  count                      = jaspNg::opt_var(default = ""),
  expected_count             = jaspNg::opt_var(default = ""),
  test_values                = jaspNg::opt_enum(c("equal", "custom"), default = "equal"),
  test_values_custom         = jaspNg::opt_list(default = list()),
  bayes_factor_type          = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
  descriptives_table         = jaspNg::opt_bool(default = FALSE),
  descriptives_table_ci      = jaspNg::opt_bool(default = FALSE),
  descriptives_table_ci_level = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  descriptives_type          = jaspNg::opt_enum(c("counts", "proportions"), default = "counts"),
  descriptives_plot          = jaspNg::opt_bool(default = FALSE),
  descriptives_plot_ci_level = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  prior_counts               = jaspNg::opt_list(default = list()),
  plot_width                 = jaspNg::opt_int(default = 480L, min = 50L, max = 4000L),
  plot_height                = jaspNg::opt_int(default = 320L, min = 50L, max = 4000L)
)

.multinom_prepare_counts <- function(data, opts) {
  fac_col <- opts$factor
  cnt_col <- opts$count
  exp_col <- opts$expected_count

  if (nzchar(exp_col) && !nzchar(cnt_col)) {
    jaspNg::jasp_validation_error("Expected counts not supported without observed counts.")
  }

  req <- unique(c(fac_col, if (nzchar(cnt_col)) cnt_col, if (nzchar(exp_col)) exp_col))
  sub <- data$select(req)$to_data_frame()

  fac_raw <- sub[[fac_col]]
  keep <- !is.na(fac_raw)
  if (nzchar(cnt_col)) {
    cnt_num <- suppressWarnings(as.numeric(sub[[cnt_col]]))
    keep <- keep & is.finite(cnt_num)
    if (nzchar(exp_col)) {
      exp_num <- suppressWarnings(as.numeric(sub[[exp_col]]))
      keep <- keep & is.finite(exp_num)
    }
  }
  sub <- sub[keep, , drop = FALSE]
  if (nrow(sub) == 0L) {
    jaspNg::jasp_validation_error("No valid observations found.")
  }

  custom_parsed <- .parse_table_widget(opts$test_values_custom)
  prior_parsed  <- if (!is.null(opts$prior_counts)) .parse_table_widget(opts$prior_counts) else list()

  if (nzchar(cnt_col)) {
    fact_chr <- as.character(sub[[fac_col]])
    if (length(unique(fact_chr)) != length(fact_chr)) {
      jaspNg::jasp_validation_error(
        "Invalid counts: each row of the data set must represent a unique level of the factor."
      )
    }
    cnts <- suppressWarnings(as.numeric(sub[[cnt_col]]))
    if (any(cnts < 0) || any(!is.finite(cnts))) {
      jaspNg::jasp_validation_error("Counts must be finite and non-negative.")
    }
    if (any(cnts != round(cnts))) {
      jaspNg::jasp_validation_error("Invalid counts: variable must contain only integer values.")
    }
    if (sum(cnts) <= 0) {
      jaspNg::jasp_validation_error("Invalid counts: less than 1 observation.")
    }
    if (max(cnts) > 1e8) {
      jaspNg::jasp_validation_error("Invalid counts: maximum value exceeded.")
    }

    # Preserve custom widget level order if provided and matching
    ord_ref <- if (length(custom_parsed) > 0L && length(custom_parsed[[1L]]$levels) == length(fact_chr)) {
      custom_parsed[[1L]]$levels
    } else if (length(prior_parsed) > 0L && length(prior_parsed[[1L]]$levels) == length(fact_chr)) {
      prior_parsed[[1L]]$levels
    } else {
      NULL
    }
    if (!is.null(ord_ref)) {
      idx <- match(ord_ref, fact_chr)
      if (!anyNA(idx)) {
        sub <- sub[idx, , drop = FALSE]
        fact_chr <- as.character(sub[[fac_col]])
        cnts <- suppressWarnings(as.numeric(sub[[cnt_col]]))
      }
    }

    counts_vec <- stats::setNames(as.integer(cnts), fact_chr)
    exp_vec <- NULL
    if (nzchar(exp_col)) {
      ev <- suppressWarnings(as.numeric(sub[[exp_col]]))
      if (any(ev < 0) || any(!is.finite(ev)) || sum(ev) <= 0) {
        jaspNg::jasp_validation_error("Expected counts must be finite, non-negative, and sum to > 0.")
      }
      exp_vec <- stats::setNames(ev, fact_chr)
    }
  } else {
    fac <- .to_factor(sub[[fac_col]])
    tbl <- table(fac)
    counts_vec <- stats::setNames(as.integer(tbl), names(tbl))
    exp_vec <- NULL
  }

  nlev <- length(counts_vec)
  if (nlev < 2L) jaspNg::jasp_validation_error("Factor must have at least 2 levels for a multinomial test.")
  if (sum(counts_vec) <= 0L) jaspNg::jasp_validation_error("Total count must be greater than 0.")

  # Build hypotheses list
  hyps <- list()
  if (!nzchar(exp_col) && identical(opts$test_values, "equal")) {
    hyps[["Multinomial"]] <- rep(1 / nlev, nlev)
  } else if (nzchar(exp_col)) {
    hyps[[.disp(data, exp_col)]] <- as.numeric(exp_vec)
  } else {
    if (length(custom_parsed) == 0L) {
      jaspNg::jasp_validation_error("No expected proportions entered.")
    }
    for (i in seq_along(custom_parsed)) {
      item <- custom_parsed[[i]]
      vals <- suppressWarnings(as.numeric(item$values))
      if (length(vals) != nlev || any(!is.finite(vals)) || any(vals < 0)) {
        jaspNg::jasp_validation_error("Expected proportions must match factor levels and be non-negative.")
      }
      if (length(item$levels) == nlev && !identical(item$levels, names(counts_vec))) {
        m <- match(names(counts_vec), item$levels)
        if (!anyNA(m)) vals <- vals[m]
      }
      if (sum(vals) <= 0) vals <- rep(1, nlev)
      hname <- sprintf("H\u2080 (%s)", letters[((i - 1L) %% 26L) + 1L])
      hyps[[hname]] <- vals
    }
  }

  list(
    counts   = counts_vec,
    lvls     = names(counts_vec),
    nlev     = nlev,
    total    = sum(counts_vec),
    hyps     = hyps,
    fac_disp = .disp(data, fac_col)
  )
}

.multinom_chisq_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(counts_vec, h) {
    h <- as.numeric(h)
    warn <- NULL
    csr <- withCallingHandlers(
      stats::chisq.test(x = as.integer(counts_vec), p = h, rescale.p = TRUE, simulate.p.value = FALSE),
      warning = function(w) {
        warn <<- w$message
        invokeRestart("muffleWarning")
      }
    )
    list(
      chisq    = unname(as.numeric(csr$statistic)),
      df       = unname(as.integer(csr$parameter)),
      p        = unname(as.numeric(csr$p.value)),
      expected = as.numeric(csr$expected),
      warn     = warn
    )
  }

.multinom_ci_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(counts_vec, ci_level, scale) {
    n_tot <- sum(counts_vec)
    mult <- if (identical(scale, "counts")) n_tot else 1.0
    lo <- numeric(length(counts_vec))
    hi <- numeric(length(counts_vec))
    for (i in seq_along(counts_vec)) {
      res <- tryCatch(
        stats::binom.test(as.integer(counts_vec[i]), as.integer(n_tot), conf.level = as.numeric(ci_level))$conf.int * mult,
        error = function(e) c(NA_real_, NA_real_)
      )
      lo[i] <- as.numeric(res[1L])
      hi[i] <- as.numeric(res[2L])
    }
    list(lower = lo, upper = hi)
  }

.multinom_bayes_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(counts_vec, h, alphas) {
    n_tot <- sum(counts_vec)
    lbeta_xa <- sum(lgamma(alphas + counts_vec)) - lgamma(sum(alphas + counts_vec))
    lbeta_a  <- sum(lgamma(alphas)) - lgamma(sum(alphas))
    thetas <- as.numeric(h)
    thetas <- thetas / sum(thetas)
    expected <- n_tot * thetas
    if (any(thetas == 0 & counts_vec > 0)) {
      log_bf10 <- Inf
    } else {
      terms <- ifelse(counts_vec == 0, 0.0, counts_vec * log(thetas))
      log_bf10 <- (lbeta_xa - lbeta_a) - sum(terms)
    }
    list(
      bf10     = exp(log_bf10),
      log_bf10 = log_bf10,
      expected = as.numeric(expected)
    )
  }

.build_multinom_desc_table <- function(report, prep, exp_list, opts, is_bayes = FALSE) {
  if (!isTRUE(opts$descriptives_table)) return(invisible(NULL))

  is_cnt <- identical(opts$descriptives_type, "counts")
  obs_type <- if (is_cnt) "int" else "number"
  obs_vals <- if (is_cnt) as.integer(prep$counts) else as.numeric(prep$counts) / prep$total

  cols <- list(
    jaspNg::jasp_col("factor", prep$fac_disp, "string"),
    jaspNg::jasp_col("observed", "Observed", obs_type)
  )
  hnms <- names(exp_list)
  exp_keys <- paste0("exp_", seq_along(hnms))
  if (length(hnms) == 1L) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col(exp_keys[1L], sprintf("Expected: %s", hnms[1L]), "number")
  } else {
    for (i in seq_along(hnms)) {
      cols[[length(cols) + 1L]] <- jaspNg::jasp_col(exp_keys[i], hnms[i], "number", overtitle = "Expected")
    }
  }

  ci_res <- NULL
  fn_texts <- character(0)
  if (isTRUE(opts$descriptives_table_ci)) {
    ci_lvl <- .norm_ci(opts$descriptives_table_ci_level)
    ci_res <- .multinom_ci_step(prep$counts, ci_lvl, opts$descriptives_type)
    ci_kind <- if (is_bayes) "Credible" else "Confidence"
    ov <- sprintf("%g%% %s Interval", 100 * ci_lvl, ci_kind)
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("lower_ci", "Lower", "number", overtitle = ov)
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("upper_ci", "Upper", "number", overtitle = ov)
    fn_texts <- c(fn_texts, if (is_bayes) {
      "Credible intervals are based on independent binomial distributions with flat priors."
    } else {
      "Confidence intervals are based on independent binomial distributions."
    })
  }

  rows <- vector("list", prep$nlev)
  for (r in seq_len(prep$nlev)) {
    row_obj <- list(factor = prep$lvls[r], observed = obs_vals[r])
    for (i in seq_along(hnms)) {
      ev <- exp_list[[hnms[i]]]
      row_obj[[exp_keys[i]]] <- if (is_cnt) ev[r] else ev[r] / prep$total
    }
    if (!is.null(ci_res)) {
      row_obj$lower_ci <- ci_res$lower[r]
      row_obj$upper_ci <- ci_res$upper[r]
    }
    rows[[r]] <- row_obj
  }

  report$table("descriptives", "Descriptives", cols, rows, footnotes = .make_fn(fn_texts))
}

.build_multinom_desc_plot <- function(report, prep, opts) {
  if (!isTRUE(opts$descriptives_plot)) return(invisible(NULL))
  is_cnt <- identical(opts$descriptives_type, "counts")
  obs_vals <- if (is_cnt) as.numeric(prep$counts) else as.numeric(prep$counts) / prep$total
  y_lbl <- if (is_cnt) "Observed Counts" else "Observed Proportions"
  ci_lvl <- .norm_ci(opts$descriptives_plot_ci_level)
  ci_res <- .multinom_ci_step(prep$counts, ci_lvl, opts$descriptives_type)

  spec <- .plot_category_bars(
    categories = prep$lvls,
    values     = obs_vals,
    ci_lower   = ci_res$lower,
    ci_upper   = ci_res$upper,
    x_label    = prep$fac_disp,
    y_label    = y_lbl,
    ci_level   = ci_lvl,
    width      = opts$plot_width,
    height     = opts$plot_height
  )
  report$plot("plots/descriptives", "Descriptives Plot", spec, width = opts$plot_width, height = opts$plot_height)
}

#' Classical Multinomial Test (`jaspFrequenciesNg`).
#' @export
MultinomialTest <- jaspNg::jasp_analysis(
  "MultinomialTest",
  options = MultinomialTestOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  if (!nzchar(opts$factor)) {
    report$callout("hint", "Select a Factor to run the Multinomial Test.", level = "info", title = "Multinomial Test")
    return(report)
  }

  prep <- .multinom_prepare_counts(data, opts)
  res <- stats::setNames(
    lapply(prep$hyps, function(h) .multinom_chisq_step(prep$counts, h)),
    names(prep$hyps)
  )

  cols <- list(
    jaspNg::jasp_col("case", "", "string"),
    jaspNg::jasp_col("chisquare", "\u03c7\u00b2", "number"),
    jaspNg::jasp_col("df", "df", "int"),
    jaspNg::jasp_col("p", "p", "pvalue")
  )
  if (isTRUE(opts$vovk_sellke)) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("vovk_sellke", "VS-MPR*", "number")
  }

  rows <- list()
  fn_texts <- character(0)
  if (isTRUE(opts$vovk_sellke)) {
    fn_texts <- c(fn_texts, "* Vovk-Sellke Maximum p-Ratio: 1/(-e p log(p)) for p <= 0.37 (Sellke, Bayarri, & Berger, 2001).")
  }
  for (nm in names(res)) {
    r <- res[[nm]]
    row_obj <- list(case = nm, chisquare = r$chisq, df = r$df, p = r$p)
    if (isTRUE(opts$vovk_sellke)) row_obj$vovk_sellke <- .vovk_sellke_mpr(r$p)
    rows[[length(rows) + 1L]] <- row_obj
    if (!is.null(r$warn) && nzchar(r$warn)) fn_texts <- c(fn_texts, r$warn)
  }

  report$table("multinomial", "Multinomial Test", cols, rows, footnotes = .make_fn(unique(fn_texts)))

  exp_list <- lapply(res, `[[`, "expected")
  .build_multinom_desc_table(report, prep, exp_list, opts, is_bayes = FALSE)
  .build_multinom_desc_plot(report, prep, opts)

  report
}

#' Bayesian Multinomial Test (`jaspFrequenciesNg`).
#' @export
MultinomialTestBayesian <- jaspNg::jasp_analysis(
  "MultinomialTestBayesian",
  options = MultinomialTestBayesianOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  if (!nzchar(opts$factor)) {
    report$callout("hint", "Select a Factor to run the Bayesian Multinomial Test.",
                   level = "info", title = "Bayesian Multinomial Test")
    return(report)
  }

  prep <- .multinom_prepare_counts(data, opts)

  # Parse Dirichlet prior counts
  prior_parsed <- .parse_table_widget(opts$prior_counts)
  alphas <- rep(1.0, prep$nlev)
  if (length(prior_parsed) > 0L) {
    p0 <- prior_parsed[[1L]]
    vals <- suppressWarnings(as.numeric(p0$values))
    if (length(vals) == prep$nlev) {
      if (length(p0$levels) == prep$nlev && !identical(p0$levels, prep$lvls)) {
        m <- match(prep$lvls, p0$levels)
        if (!anyNA(m)) vals <- vals[m]
      }
      if (all(is.finite(vals)) && all(vals > 0)) {
        alphas <- vals
      } else {
        jaspNg::jasp_validation_error("Dirichlet prior counts must all be positive finite numbers.")
      }
    }
  }

  res <- stats::setNames(
    lapply(prep$hyps, function(h) .multinom_bayes_step(prep$counts, h, alphas)),
    names(prep$hyps)
  )

  bf_type <- opts$bayes_factor_type
  bf_lbl  <- .bf_col_label(bf_type, "twoSided")

  cols <- list(
    jaspNg::jasp_col("case", "", "string"),
    jaspNg::jasp_col("level", "Levels", "int"),
    jaspNg::jasp_col("bf", bf_lbl, "number")
  )
  rows <- lapply(names(res), function(nm) {
    r <- res[[nm]]
    list(
      case  = nm,
      level = as.integer(prep$nlev),
      bf    = .recode_bf(r$bf10, bf_type, log_bf10 = r$log_bf10)
    )
  })
  report$table("multinomial", "Bayesian Multinomial Test", cols, rows)

  exp_list <- lapply(res, `[[`, "expected")
  .build_multinom_desc_table(report, prep, exp_list, opts, is_bayes = TRUE)
  .build_multinom_desc_plot(report, prep, opts)

  report
}
