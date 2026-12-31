# InformedMultinomialTestBayesian and InformedBinomialTestBayesian (`jaspFrequenciesNg`).

InformedMultinomialTestBayesianOptions <- jaspNg::jasp_options(
  factor                            = jaspNg::opt_var(default = ""),
  count                             = jaspNg::opt_var(default = ""),
  bf_comparison                     = jaspNg::opt_enum(c("Null", "encompassing", "Encompassing", "vs"), default = "Null"),
  vs                                = jaspNg::opt_any(default = NULL),
  bf_vs_hypothesis                  = jaspNg::opt_string(default = "Model 1"),
  bayes_factor_type                 = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
  descriptives_table                = jaspNg::opt_bool(default = FALSE),
  descriptives_plot                 = jaspNg::opt_bool(default = FALSE),
  descriptives_display              = jaspNg::opt_enum(c("counts", "proportions"), default = "counts"),
  posterior_plot                    = jaspNg::opt_bool(default = FALSE),
  posterior_plot_ci_coverage        = jaspNg::opt_ci(default = 0.95),
  sequential_analysis_plot          = jaspNg::opt_bool(default = FALSE),
  sequential_analysis_plot_type     = jaspNg::opt_enum(c("bayesFactor", "posteriorProbability"), default = "bayesFactor"),
  prior_counts                      = jaspNg::opt_list(default = list()),
  prior_model_probability           = jaspNg::opt_list(default = list()),
  models                            = jaspNg::opt_list(default = list()),
  syntax                            = jaspNg::opt_string(default = ""),
  mcmc_burnin                       = jaspNg::opt_int(default = 500L, min = 50L, max = 1000000L),
  mcmc_samples                      = jaspNg::opt_int(default = 10000L, min = 100L, max = 1000000L),
  bridge_samples                    = jaspNg::opt_int(default = 10000L, min = 5L, max = 1000000L),
  set_seed                          = jaspNg::opt_bool(default = FALSE),
  seed                              = jaspNg::opt_int(default = 1L),
  sequential_analysis_number_of_steps = jaspNg::opt_int(default = 10L, min = 0L, max = 100000L),
  include_null_model                = jaspNg::opt_bool(default = TRUE),
  include_encompassing_model        = jaspNg::opt_bool(default = TRUE),
  plot_width                        = jaspNg::opt_int(default = 480L, min = 50L, max = 4000L),
  plot_height                       = jaspNg::opt_int(default = 320L, min = 50L, max = 4000L)
)

InformedBinomialTestBayesianOptions <- jaspNg::jasp_options(
  factor                            = jaspNg::opt_var(default = ""),
  successes                         = jaspNg::opt_var(default = ""),
  sample_size                       = jaspNg::opt_var(default = ""),
  bf_comparison                     = jaspNg::opt_enum(c("Encompassing", "encompassing", "Null", "vs"), default = "Encompassing"),
  vs                                = jaspNg::opt_any(default = NULL),
  bf_vs_hypothesis                  = jaspNg::opt_string(default = "Model 1"),
  bayes_factor_type                 = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
  descriptives_table                = jaspNg::opt_bool(default = FALSE),
  descriptives_plot                 = jaspNg::opt_bool(default = FALSE),
  descriptives_display              = jaspNg::opt_enum(c("counts", "proportions"), default = "counts"),
  posterior_plot                    = jaspNg::opt_bool(default = FALSE),
  posterior_plot_ci_coverage        = jaspNg::opt_ci(default = 0.95),
  sequential_analysis_plot          = jaspNg::opt_bool(default = FALSE),
  sequential_analysis_plot_type     = jaspNg::opt_enum(c("bayesFactor", "posteriorProbability"), default = "bayesFactor"),
  prior_counts                      = jaspNg::opt_list(default = list()),
  prior_model_probability           = jaspNg::opt_list(default = list()),
  models                            = jaspNg::opt_list(default = list()),
  syntax                            = jaspNg::opt_string(default = ""),
  mcmc_burnin                       = jaspNg::opt_int(default = 500L, min = 50L, max = 1000000L),
  mcmc_samples                      = jaspNg::opt_int(default = 5000L, min = 100L, max = 1000000L),
  bridge_samples                    = jaspNg::opt_int(default = 1000L, min = 5L, max = 1000000L),
  set_seed                          = jaspNg::opt_bool(default = FALSE),
  seed                              = jaspNg::opt_int(default = 1L),
  sequential_analysis_number_of_steps = jaspNg::opt_int(default = 10L, min = 0L, max = 100000L),
  include_null_model                = jaspNg::opt_bool(default = TRUE),
  include_encompassing_model        = jaspNg::opt_bool(default = TRUE),
  plot_width                        = jaspNg::opt_int(default = 480L, min = 50L, max = 4000L),
  plot_height                       = jaspNg::opt_int(default = 320L, min = 50L, max = 4000L)
)

.inf_parse_prior_model_probs <- function(raw_pmp) {
  parsed <- .parse_table_widget(raw_pmp)
  if (length(parsed) == 0L) return(numeric(0))
  p0 <- parsed[[1L]]
  if (length(p0$levels) == 0L || length(p0$values) == 0L) return(numeric(0))
  vals <- vapply(seq_along(p0$levels), function(i) {
    v <- jaspNg::jasp_parse_formula_num(
      p0$values[i], default = NA_real_, name = paste0("priorModelProbability[", p0$levels[i], "]")
    )
    if (!is.finite(v) || v <= 0) {
      jaspNg::jasp_validation_error(sprintf(
        "Prior model probability input for '%s' must be a positive number.", p0$levels[i]
      ))
    }
    v
  }, numeric(1L))
  stats::setNames(vals, p0$levels)
}

.inf_select_bf_comparison <- function(opts, active_models) {
  cmp <- tolower(as.character(opts$bf_comparison)[1L])
  if (identical(cmp, "encompassing") && ("Encompassing" %in% active_models)) return("Encompassing")
  if (identical(cmp, "null") && ("Null" %in% active_models)) return("Null")
  if (nzchar(opts$bf_vs_hypothesis) && (opts$bf_vs_hypothesis %in% active_models)) return(opts$bf_vs_hypothesis)
  active_models[1L]
}

.inf_run_bridge <- function(fn, args, seed_val) {
  if (!is.null(seed_val)) args$seed <- as.integer(seed_val)
  jaspNg::jasp_with_sandbox_guards(
    jaspNg::jasp_with_optional_seed(!is.null(seed_val), seed_val, {
      tryCatch(
        do.call(fn, args),
        error = function(e) {
          msg <- conditionMessage(e)
          if (grepl("checkFactorLevelsInOR", msg, fixed = TRUE)) {
            jaspNg::jasp_validation_error(
              "Factor level names in 'Order Restricted Hypotheses' do not match the factor levels in the data."
            )
          }
          jaspNg::jasp_validation_error(msg)
        }
      )
    }),
    single_core = TRUE, null_device = TRUE, quiet = TRUE
  )
}

.inf_mult_fit_impl <- function(counts, hr_str, alphas, lvls, nburnin, niter, maxiter, seed_val) {
  .inf_run_bridge(multibridge::mult_bf_informed, list(
    x = as.numeric(counts), Hr = as.character(hr_str)[1L], a = as.numeric(alphas),
    factor_levels = factor(lvls, levels = lvls), bf_type = "BF0r",
    nburnin = as.integer(nburnin), niter = as.integer(niter), maxiter = as.integer(maxiter)
  ), seed_val)
}

.inf_mult_fit_step <- jaspNg::jasp_step(cache = "always") %jasp%
  function(counts, hr_str, alphas, lvls, nburnin, niter, maxiter, seed_val) {
    .inf_mult_fit_impl(counts, hr_str, alphas, lvls, nburnin, niter, maxiter, seed_val)
  }

.inf_mult_fit <- function(counts, hr_str, alphas, lvls, nburnin, niter, maxiter, seed_val) {
  if (!is.null(seed_val)) .inf_mult_fit_step(counts, hr_str, alphas, lvls, nburnin, niter, maxiter, seed_val)
  else .inf_mult_fit_impl(counts, hr_str, alphas, lvls, nburnin, niter, maxiter, NULL)
}

.inf_binom_fit_impl <- function(succ, size, hr_str, a_vec, b_vec, lvls, nburnin, niter, maxiter, seed_val) {
  .inf_run_bridge(multibridge::binom_bf_informed, list(
    x = as.numeric(succ), n = as.numeric(size), Hr = as.character(hr_str)[1L],
    a = as.numeric(a_vec), b = as.numeric(b_vec),
    factor_levels = factor(lvls, levels = lvls), bf_type = "BF0r",
    nburnin = as.integer(nburnin), niter = as.integer(niter), maxiter = as.integer(maxiter)
  ), seed_val)
}

.inf_binom_fit_step <- jaspNg::jasp_step(cache = "always") %jasp%
  function(succ, size, hr_str, a_vec, b_vec, lvls, nburnin, niter, maxiter, seed_val) {
    .inf_binom_fit_impl(succ, size, hr_str, a_vec, b_vec, lvls, nburnin, niter, maxiter, seed_val)
  }

.inf_binom_fit <- function(succ, size, hr_str, a_vec, b_vec, lvls, nburnin, niter, maxiter, seed_val) {
  if (!is.null(seed_val)) .inf_binom_fit_step(succ, size, hr_str, a_vec, b_vec, lvls, nburnin, niter, maxiter, seed_val)
  else .inf_binom_fit_impl(succ, size, hr_str, a_vec, b_vec, lvls, nburnin, niter, maxiter, NULL)
}

.inf_compute_seq_generic <- function(n_tot, n_steps, lvls, models_parsed, fit_at_step) {
  steps <- if (n_steps == 0L) seq_len(n_tot)
           else unique(round(c(seq.int(0L, n_tot, length.out = as.integer(n_steps)), n_tot)))[-1L]
  steps <- steps[steps >= 1L]
  null_hr <- paste(lvls, collapse = ",")
  out_rows <- list()
  for (st in steps) {
    jaspNg::jasp_check_cancelled()
    m0 <- tryCatch(fit_at_step(st, null_hr), error = function(e) NULL)
    out_rows[[length(out_rows) + 1L]] <- data.frame(
      model   = c("Null", "Encompassing"),
      marglik = if (!is.null(m0)) c(as.numeric(m0$logml[["logmlH0"]]), as.numeric(m0$logml[["logmlHe"]])) else c(NA_real_, NA_real_),
      step    = c(st, st),
      stringsAsFactors = FALSE
    )
    for (md in models_parsed) {
      if (!nzchar(md$syntax)) next
      jaspNg::jasp_check_cancelled()
      mr <- tryCatch(fit_at_step(st, md$syntax), error = function(e) NULL)
      out_rows[[length(out_rows) + 1L]] <- data.frame(
        model   = md$modelName,
        marglik = if (!is.null(mr)) as.numeric(mr$logml[["logmlHr"]]) else NA_real_,
        step    = st,
        stringsAsFactors = FALSE
      )
    }
  }
  do.call(rbind, out_rows)
}

.inf_emit_summary_table <- function(report, type_lbl, m0, rest_fits, pmp_map, opts) {
  get_pmp <- function(nm) if (nm %in% names(pmp_map)) pmp_map[[nm]] else 1.0
  rows_list <- list()

  if (isTRUE(opts$include_null_model)) {
    rows_list[[length(rows_list) + 1L]] <- list(
      model = "Null", marglik = as.numeric(m0$logml[["logmlH0"]]),
      marglik_error = NA_real_, marglik_prec = NA_real_, prior_w = get_pmp("Null")
    )
  }
  if (isTRUE(opts$include_encompassing_model)) {
    rows_list[[length(rows_list) + 1L]] <- list(
      model = "Encompassing", marglik = as.numeric(m0$logml[["logmlHe"]]),
      marglik_error = NA_real_, marglik_prec = NA_real_, prior_w = get_pmp("Encompassing")
    )
  }
  for (rf in rest_fits) {
    if (is.null(rf$model)) next
    bo <- rf$model$bridge_output
    merr <- if (length(bo) > 0L && !is.null(bo[[1L]]$post$error_measures$re2)) {
      as.numeric(bo[[1L]]$post$error_measures$re2)
    } else NA_real_
    mprc <- if (length(bo) > 0L && !is.null(bo[[1L]]$post$error_measures$percentage)) {
      suppressWarnings(as.numeric(gsub("%", "", bo[[1L]]$post$error_measures$percentage, fixed = TRUE)))
    } else NA_real_
    rows_list[[length(rows_list) + 1L]] <- list(
      model = rf$name, marglik = as.numeric(rf$model$logml[["logmlHr"]]),
      marglik_error = merr, marglik_prec = mprc, prior_w = get_pmp(rf$name)
    )
  }

  if (length(rows_list) == 0L) {
    report$callout("hint", "Include at least one hypothesis (Null, Encompassing, or Order Restricted).",
                   level = "info", title = sprintf("Bayesian evaluation of %s order constraints", type_lbl))
    return(invisible(NULL))
  }

  mod_nms <- vapply(rows_list, `[[`, character(1L), "model")
  logmls  <- vapply(rows_list, `[[`, numeric(1L), "marglik")
  priors  <- vapply(rows_list, `[[`, numeric(1L), "prior_w")
  mp <- jaspBayesNg::jb_compute_model_posteriors(logmls, priors)

  cmp_mod <- .inf_select_bf_comparison(opts, mod_nms)
  lbf10 <- logmls - logmls[match(cmp_mod, mod_nms)]
  bfs <- jaspBayesNg::jb_recode_bf(jaspBayesNg::jb_safe_exp(lbf10), opts$bayes_factor_type, log_bf10 = lbf10)

  cols <- list(
    jaspNg::jasp_col("model", "", "string"),
    jaspNg::jasp_col("marglik", "Log marglik", "number"),
    jaspNg::jasp_col("marglik_error", "Error", "number"),
    jaspNg::jasp_col("marglik_prec", "Error %", "number"),
    jaspNg::jasp_col("prior_prob", "P(M)", "number"),
    jaspNg::jasp_col("post_prob", "P(M|Data)", "number"),
    jaspNg::jasp_col("bf_inclusion", "BF\u2098", "number"),
    jaspNg::jasp_col("bf", jaspBayesNg::jb_bf_header(opts$bayes_factor_type, "twoSided"), "number")
  )
  rows <- lapply(seq_along(rows_list), function(i) {
    list(
      model         = mod_nms[i],
      marglik       = logmls[i],
      marglik_error = jaspNg::jasp_cell_num(rows_list[[i]]$marglik_error),
      marglik_prec  = jaspNg::jasp_cell_num(rows_list[[i]]$marglik_prec),
      prior_prob    = mp$prior_probs[i],
      post_prob     = mp$post_probs[i],
      bf_inclusion  = jaspNg::jasp_cell_num(mp$bf_m[i]),
      bf            = bfs[i]
    )
  })

  fns <- sprintf("Model in each row (denoted as '1') is compared to the %s (denoted as 0).", cmp_mod)
  if (length(rest_fits) == 0L || all(!vapply(rest_fits, function(r) !is.null(r$model), logical(1L)))) {
    fns <- c(fns, "Specify informed hypothesis tests in the 'Order Restricted Hypotheses' section.")
  }
  report$table("summary", sprintf("Bayesian evaluation of %s order constraints", type_lbl), cols, rows, footnotes = fns)
}

.inf_emit_sequential_plots <- function(report, seq_df, pmp_map, opts) {
  if (is.null(seq_df) || nrow(seq_df) == 0L) return(invisible(NULL))
  if (!isTRUE(opts$include_null_model)) seq_df <- seq_df[seq_df$model != "Null", , drop = FALSE]
  if (!isTRUE(opts$include_encompassing_model)) seq_df <- seq_df[seq_df$model != "Encompassing", , drop = FALSE]
  mods <- unique(seq_df$model)
  if (length(mods) < 2L) {
    report$callout("seq_hint", "At least two active models are required for sequential analysis.",
                   level = "warning", title = "Sequential analysis")
    return(invisible(NULL))
  }

  if (identical(opts$sequential_analysis_plot_type, "bayesFactor")) {
    cmp_mod <- .inf_select_bf_comparison(opts, mods)
    ref_df <- seq_df[seq_df$model == cmp_mod, , drop = FALSE]
    for (hyp in mods) {
      if (identical(hyp, cmp_mod)) next
      h_df <- seq_df[seq_df$model == hyp, , drop = FALSE]
      lbf <- c(0.0, h_df$marglik - ref_df$marglik)
      steps <- c(0L, as.integer(ref_df$step))
      ok <- is.finite(lbf)
      if (sum(ok) < 2L) next
      spec_sq <- jaspGraphsNg::jg_bf_sequential(
        n          = steps[ok],
        bf10       = jaspBayesNg::jb_safe_exp(lbf[ok]),
        log_bf10   = lbf[ok],
        hypothesis = "two-sided",
        bf_type    = opts$bayes_factor_type,
        show_pizza = TRUE,
        width      = opts$plot_width,
        height     = opts$plot_height
      )
      report$plot(
        jaspNg::jasp_safe_slug_id("plots/sequential", hyp),
        sprintf("Sequential Analysis \u2014 %s vs. %s", hyp, cmp_mod),
        spec_sq, width = opts$plot_width, height = opts$plot_height
      )
    }
  } else {
    priors <- vapply(mods, function(m) if (m %in% names(pmp_map)) pmp_map[[m]] else 1.0, numeric(1L))
    priors <- priors / sum(priors)
    steps_u <- unique(seq_df$step)
    valid_steps <- c(0)
    prob_mat <- matrix(priors, nrow = 1L, ncol = length(mods))
    for (st in steps_u) {
      sub <- seq_df[seq_df$step == st, , drop = FALSE]
      ll <- sub$marglik[match(mods, sub$model)]
      if (any(!is.finite(ll))) next
      valid_steps <- c(valid_steps, st)
      prob_mat <- rbind(prob_mat, jaspBayesNg::jb_compute_php_from_log_bfs(ll, prior_weights = priors))
    }
    spec_sp <- jaspBayesNg::jb_plot_ab_sequential(
      steps        = valid_steps,
      prob_matrix  = prob_mat,
      model_names  = mods,
      width        = opts$plot_width,
      height       = opts$plot_height,
      x_label      = "Observation",
      y_label      = "Posterior probability",
      legend_title = "Model"
    )
    report$plot("plots/sequential_probs", "Sequential Analysis", spec_sp,
                width = opts$plot_width, height = opts$plot_height)
  }
}

#' Informed Bayesian Multinomial Test (`jaspFrequenciesNg`).
#' @export
InformedMultinomialTestBayesian <- jaspNg::jasp_analysis(
  "InformedMultinomialTestBayesian",
  options = InformedMultinomialTestBayesianOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  if (!nzchar(opts$factor)) {
    report$callout("hint", "Select a Factor to run the Informed Bayesian Multinomial Test.",
                   level = "info", title = "Informed Bayesian Multinomial Test")
    return(report)
  }

  fac_col <- opts$factor; cnt_col <- opts$count
  fac_disp <- .disp(data, fac_col)
  sub <- data$select(unique(c(fac_col, if (nzchar(cnt_col)) cnt_col)))$to_data_frame()

  keep <- !is.na(sub[[fac_col]])
  if (nzchar(cnt_col)) {
    sub[[cnt_col]] <- jaspNg::jasp_to_numeric(sub[[cnt_col]])
    keep <- keep & is.finite(sub[[cnt_col]])
  }
  sub <- sub[keep, , drop = FALSE]
  if (nrow(sub) == 0L) jaspNg::jasp_validation_error("No valid observations found.")

  prior_parsed <- .parse_table_widget(opts$prior_counts)
  indiv_chr <- NULL
  if (nzchar(cnt_col)) {
    f_chr <- as.character(sub[[fac_col]])
    if (length(unique(f_chr)) != length(f_chr)) {
      jaspNg::jasp_validation_error("Invalid counts: each row must represent a unique level of the factor.")
    }
    cnts <- sub[[cnt_col]]
    if (any(cnts < 0) || any(cnts != round(cnts)) || sum(cnts) <= 0) {
      jaspNg::jasp_validation_error("Counts must be non-negative integers summing to > 0.")
    }
    if (length(prior_parsed) > 0L && length(prior_parsed[[1L]]$levels) == length(f_chr)) {
      idx <- match(prior_parsed[[1L]]$levels, f_chr)
      if (!anyNA(idx)) {
        sub <- sub[idx, , drop = FALSE]; f_chr <- as.character(sub[[fac_col]]); cnts <- sub[[cnt_col]]
      }
    }
    lvls <- f_chr; counts_vec <- as.numeric(cnts)
  } else {
    f <- jaspNg::jasp_to_factor(sub[[fac_col]])
    indiv_chr <- as.character(f)
    tbl <- table(f)
    lvls <- names(tbl); counts_vec <- as.numeric(tbl)
  }
  nlev <- length(lvls)
  alphas <- .parse_prior_vec(if (length(prior_parsed) > 0L) prior_parsed[[1L]] else NULL, lvls)

  pmp_map <- .inf_parse_prior_model_probs(opts$prior_model_probability)
  models_parsed <- .parse_models_tab(opts$models)
  nburn <- as.integer(opts$mcmc_burnin)
  niter <- as.integer(opts$mcmc_burnin + opts$mcmc_samples)
  maxit <- as.integer(opts$bridge_samples)
  seed_val <- .norm_seed(opts$set_seed, opts$seed)

  m0 <- .inf_mult_fit(counts_vec, paste(lvls, collapse = ","), alphas, lvls, nburn, niter, maxit, seed_val)
  rest_fits <- lapply(models_parsed, function(md) {
    if (!nzchar(md$syntax)) return(list(name = md$modelName, model = NULL))
    list(name = md$modelName, model = .inf_mult_fit(counts_vec, md$syntax, alphas, lvls, nburn, niter, maxit, seed_val))
  })

  .inf_emit_summary_table(report, "multinomial", m0, rest_fits, pmp_map, opts)

  is_cnt <- identical(opts$descriptives_display, "counts")
  obs_vals <- if (is_cnt) counts_vec else counts_vec / sum(counts_vec)
  if (isTRUE(opts$descriptives_table)) {
    d_cols <- list(
      jaspNg::jasp_col("fact", fac_disp, "string"),
      jaspNg::jasp_col("observed", if (is_cnt) "Observed counts" else "Observed proportions",
                       if (is_cnt) "int" else "number")
    )
    d_rows <- lapply(seq_len(nlev), function(i) {
      list(fact = lvls[i], observed = if (is_cnt) as.integer(obs_vals[i]) else obs_vals[i])
    })
    report$table("descriptives", "Descriptives", d_cols, d_rows)
  }

  if (isTRUE(opts$descriptives_plot)) {
    spec_dp <- .plot_bar_ci(
      categories = lvls, values = obs_vals, x_label = fac_disp,
      y_label = if (is_cnt) "Observed Counts" else "Observed Proportions",
      width = opts$plot_width, height = opts$plot_height
    )
    report$plot("plots/descriptives", "Descriptives plot", spec_dp, width = opts$plot_width, height = opts$plot_height)
  }

  if (isTRUE(opts$posterior_plot)) {
    ci_cov <- opts$posterior_plot_ci_coverage
    m0_copy <- m0; m0_copy$cred_level <- ci_cov
    est_df <- summary(m0_copy)[["estimates"]]
    spec_pp <- .plot_bar_ci(
      categories = as.character(est_df$factor_level), values = as.numeric(est_df$median),
      ci_lower = as.numeric(est_df$lower), ci_upper = as.numeric(est_df$upper),
      x_label = fac_disp, y_label = "Estimated Proportions", ci_level = ci_cov,
      width = opts$plot_width, height = opts$plot_height
    )
    report$plot("plots/posterior", "Unrestricted posterior plot", spec_pp,
                width = opts$plot_width, height = opts$plot_height)
  }

  if (isTRUE(opts$sequential_analysis_plot)) {
    if (is.null(indiv_chr)) {
      report$callout("seq_agg", "Sequential analysis requires individual-level observations (no Counts variable).",
                     level = "info", title = "Sequential analysis")
    } else {
      seq_df <- .inf_compute_seq_generic(
        length(indiv_chr), opts$sequential_analysis_number_of_steps, lvls, models_parsed,
        function(st, hr) {
          cnts <- as.numeric(table(factor(indiv_chr[seq_len(st)], levels = lvls)))
          .inf_mult_fit(cnts, hr, alphas, lvls, nburn, niter, maxit, seed_val)
        }
      )
      .inf_emit_sequential_plots(report, seq_df, pmp_map, opts)
    }
  }

  report
}

#' Informed Bayesian Multi-Binomial Test (`jaspFrequenciesNg`).
#' @export
InformedBinomialTestBayesian <- jaspNg::jasp_analysis(
  "InformedBinomialTestBayesian",
  options = InformedBinomialTestBayesianOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  fac_col <- opts$factor; suc_col <- opts$successes; siz_col <- opts$sample_size
  if (!nzchar(fac_col) || !nzchar(suc_col)) {
    report$callout("hint", "Assign Factor and Successes (and optionally Sample Size) to run the Informed Binomial Test.",
                   level = "info", title = "Informed Bayesian Multi-Binomial Test")
    return(report)
  }

  fac_disp <- .disp(data, fac_col)
  sub <- data$select(unique(c(fac_col, suc_col, if (nzchar(siz_col)) siz_col)))$to_data_frame()
  keep <- !is.na(sub[[fac_col]]) & !is.na(sub[[suc_col]])
  if (nzchar(siz_col)) {
    sub[[siz_col]] <- jaspNg::jasp_to_numeric(sub[[siz_col]])
    keep <- keep & is.finite(sub[[siz_col]])
  }
  sub <- sub[keep, , drop = FALSE]
  if (nrow(sub) == 0L) jaspNg::jasp_validation_error("No valid observations found.")

  prior_parsed <- .parse_table_widget(opts$prior_counts)
  indiv_fac <- NULL; indiv_succ_bin <- NULL
  if (nzchar(siz_col)) {
    f_chr <- as.character(sub[[fac_col]])
    if (length(unique(f_chr)) != length(f_chr)) {
      jaspNg::jasp_validation_error("Factor must contain unique levels that map successes to sample size.")
    }
    succ_v <- jaspNg::jasp_to_numeric(sub[[suc_col]])
    size_v <- jaspNg::jasp_to_numeric(sub[[siz_col]])
    if (any(!is.finite(succ_v)) || any(succ_v < 0) || any(succ_v != round(succ_v))) {
      jaspNg::jasp_validation_error("Invalid successes: variable must contain only non-negative integer values.")
    }
    if (any(!is.finite(size_v)) || any(size_v <= 0) || any(size_v != round(size_v))) {
      jaspNg::jasp_validation_error("Invalid sample size: variable must contain only positive integer values.")
    }
    if (any(succ_v > size_v)) jaspNg::jasp_validation_error("Sample size must be >= the number of successes.")
    if (length(prior_parsed) > 0L && length(prior_parsed[[1L]]$levels) == length(f_chr)) {
      idx <- match(prior_parsed[[1L]]$levels, f_chr)
      if (!anyNA(idx)) {
        sub <- sub[idx, , drop = FALSE]; f_chr <- as.character(sub[[fac_col]])
        succ_v <- jaspNg::jasp_to_numeric(sub[[suc_col]]); size_v <- jaspNg::jasp_to_numeric(sub[[siz_col]])
      }
    }
    lvls <- f_chr
  } else {
    f <- jaspNg::jasp_to_factor(sub[[fac_col]])
    s_fac <- jaspNg::jasp_to_factor(sub[[suc_col]])
    if (nlevels(s_fac) != 2L) {
      jaspNg::jasp_validation_error(
        "The Successes variable must have exactly two levels when Sample Size is omitted.",
        option = "successes", variable = .disp(data, suc_col)
      )
    }
    lvls <- levels(f)
    tbl <- table(f, s_fac)
    succ_v <- as.numeric(tbl[, 2L]); size_v <- as.numeric(rowSums(tbl))
    indiv_fac <- as.character(f)
    indiv_succ_bin <- as.integer(as.character(s_fac) == levels(s_fac)[2L])
  }
  nlev <- length(lvls)
  a_vec <- .parse_prior_vec(if (length(prior_parsed) >= 1L) prior_parsed[[1L]] else NULL, lvls)
  b_vec <- .parse_prior_vec(if (length(prior_parsed) >= 2L) prior_parsed[[2L]] else NULL, lvls)

  pmp_map <- .inf_parse_prior_model_probs(opts$prior_model_probability)
  models_parsed <- .parse_models_tab(opts$models)
  nburn <- as.integer(opts$mcmc_burnin)
  niter <- as.integer(opts$mcmc_burnin + opts$mcmc_samples)
  maxit <- as.integer(opts$bridge_samples)
  seed_val <- .norm_seed(opts$set_seed, opts$seed)

  m0 <- .inf_binom_fit(succ_v, size_v, paste(lvls, collapse = ","), a_vec, b_vec, lvls, nburn, niter, maxit, seed_val)
  rest_fits <- lapply(models_parsed, function(md) {
    if (!nzchar(md$syntax)) return(list(name = md$modelName, model = NULL))
    list(name = md$modelName, model = .inf_binom_fit(succ_v, size_v, md$syntax, a_vec, b_vec, lvls, nburn, niter, maxit, seed_val))
  })

  .inf_emit_summary_table(report, "binomial", m0, rest_fits, pmp_map, opts)

  is_cnt <- identical(opts$descriptives_display, "counts")
  obs_vals <- if (is_cnt) succ_v else succ_v / size_v
  if (isTRUE(opts$descriptives_table)) {
    d_cols <- list(
      jaspNg::jasp_col("fact", fac_disp, "string"),
      jaspNg::jasp_col("observed", if (is_cnt) "Observed counts" else "Observed proportions",
                       if (is_cnt) "int" else "number"),
      jaspNg::jasp_col("size", "Sample size", "int")
    )
    d_rows <- lapply(seq_len(nlev), function(i) {
      list(fact = lvls[i], observed = if (is_cnt) as.integer(obs_vals[i]) else obs_vals[i], size = as.integer(size_v[i]))
    })
    report$table("descriptives", "Descriptives", d_cols, d_rows)
  }

  if (isTRUE(opts$descriptives_plot)) {
    spec_dp <- if (is_cnt) {
      rem <- pmax(0, as.numeric(size_v) - obs_vals)
      jaspGraphsNg::jg_frequency_bar(
        categories     = c(lvls, lvls),
        counts         = c(obs_vals, rem),
        groups         = c(rep("Successes", nlev), rep("Remaining", nlev)),
        category_order = lvls,
        group_order    = c("Successes", "Remaining"),
        category_label = fac_disp,
        y_label        = "Observed Counts",
        group_label    = "Category",
        position       = "stack",
        width          = opts$plot_width,
        height         = opts$plot_height
      )
    } else {
      .plot_bar_ci(
        categories = lvls, values = obs_vals, x_label = fac_disp,
        y_label = "Observed Proportions", width = opts$plot_width, height = opts$plot_height
      )
    }
    report$plot("plots/descriptives", "Descriptives plot", spec_dp, width = opts$plot_width, height = opts$plot_height)
  }

  if (isTRUE(opts$posterior_plot)) {
    ci_cov <- opts$posterior_plot_ci_coverage
    fail_v <- size_v - succ_v
    est_p  <- (a_vec + succ_v) / (a_vec + succ_v + b_vec + fail_v)
    lo_p   <- stats::qbeta((1 - ci_cov) / 2, shape1 = a_vec + succ_v, shape2 = b_vec + fail_v)
    hi_p   <- stats::qbeta(1 - (1 - ci_cov) / 2, shape1 = a_vec + succ_v, shape2 = b_vec + fail_v)
    spec_pp <- .plot_bar_ci(
      categories = lvls, values = est_p, ci_lower = lo_p, ci_upper = hi_p,
      x_label = fac_disp, y_label = "Estimated Proportions", ci_level = ci_cov,
      width = opts$plot_width, height = opts$plot_height
    )
    report$plot("plots/posterior", "Unrestricted posterior plot", spec_pp,
                width = opts$plot_width, height = opts$plot_height)
  }

  if (isTRUE(opts$sequential_analysis_plot)) {
    if (is.null(indiv_fac)) {
      report$callout("seq_agg", "Sequential analysis requires individual-level observations (omit Sample Size).",
                     level = "info", title = "Sequential analysis")
    } else {
      seq_df <- .inf_compute_seq_generic(
        length(indiv_fac), opts$sequential_analysis_number_of_steps, lvls, models_parsed,
        function(st, hr) {
          f_sub <- factor(indiv_fac[seq_len(st)], levels = lvls)
          s_sub <- indiv_succ_bin[seq_len(st)]
          sv <- as.numeric(tapply(s_sub, f_sub, sum)); sv[is.na(sv)] <- 0
          .inf_binom_fit(sv, as.numeric(table(f_sub)), hr, a_vec, b_vec, lvls, nburn, niter, maxit, seed_val)
        }
      )
      .inf_emit_sequential_plots(report, seq_df, pmp_map, opts)
    }
  }

  report
}
