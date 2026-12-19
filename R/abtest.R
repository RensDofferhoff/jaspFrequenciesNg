# Bayesian A/B Test (`jaspFrequenciesNg`).

ABTestBayesianOptions <- jaspNg::jasp_options(
  y1                               = jaspNg::opt_var(default = ""),
  n1                               = jaspNg::opt_var(default = ""),
  y2                               = jaspNg::opt_var(default = ""),
  n2                               = jaspNg::opt_var(default = ""),
  bayes_factor_type                = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
  normal_prior_mean                = jaspNg::opt_number(default = 0.0),
  normal_prior_sd                  = jaspNg::opt_number(default = 1.0, min = 1e-6),
  descriptives_table               = jaspNg::opt_bool(default = FALSE),
  prior_posterior_plot             = jaspNg::opt_bool(default = FALSE),
  prior_posterior_plot_type        = jaspNg::opt_enum(
    c("logOddsRatio", "oddsRatio", "relativeRisk", "absoluteRisk", "p1P2"),
    default = "logOddsRatio"
  ),
  bf_sequential_plot               = jaspNg::opt_bool(default = FALSE),
  prior_plot                       = jaspNg::opt_bool(default = FALSE),
  prior_plot_type                  = jaspNg::opt_enum(
    c("logOddsRatio", "oddsRatio", "relativeRisk", "absoluteRisk", "p1P2", "p1", "p2"),
    default = "logOddsRatio"
  ),
  bf_robustness_plot               = jaspNg::opt_bool(default = FALSE),
  bf_robustness_plot_type          = jaspNg::opt_enum(
    c("BF10", "BF+0", "BF-0", "BF01", "BF0+", "BF0-"),
    default = "BF10"
  ),
  bayes_factor_order               = jaspNg::opt_enum(c("bestModelTop", "nullModelTop"), default = "bestModelTop"),
  prior_model_probability_equal    = jaspNg::opt_number(default = 0.5, min = 0.0, max = 1.0),
  prior_model_probability_greater  = jaspNg::opt_number(default = 0.25, min = 0.0, max = 1.0),
  prior_model_probability_less     = jaspNg::opt_number(default = 0.25, min = 0.0, max = 1.0),
  prior_model_probability_two_sided = jaspNg::opt_number(default = 0.0, min = 0.0, max = 1.0),
  samples                          = jaspNg::opt_int(default = 10000L, min = 100L, max = 1000000L),
  set_seed                         = jaspNg::opt_bool(default = FALSE),
  seed                             = jaspNg::opt_int(default = 1L),
  bf_robustness_plot_steps_prior_mean  = jaspNg::opt_int(default = 5L, min = 3L, max = 100L),
  bf_robustness_plot_steps_prior_sd    = jaspNg::opt_int(default = 5L, min = 3L, max = 100L),
  bf_robustness_plot_lower_prior_mean  = jaspNg::opt_number(default = -0.5),
  bf_robustness_plot_upper_prior_mean  = jaspNg::opt_number(default = 0.5),
  bf_robustness_plot_lower_prior_sd    = jaspNg::opt_number(default = 0.1, min = 1e-6),
  bf_robustness_plot_upper_prior_sd    = jaspNg::opt_number(default = 1.0, min = 1e-6),
  plot_width                       = jaspNg::opt_int(default = 480L, min = 50L, max = 4000L),
  plot_height                      = jaspNg::opt_int(default = 320L, min = 50L, max = 4000L)
)

.ab_fit_impl <- function(ab_df, prior_par, prior_prob, nsamples, seed_val) {
  run_call <- function() {
    abtest::ab_test(
      data       = ab_df,
      prior_par  = prior_par,
      prior_prob = prior_prob,
      posterior  = TRUE,
      nsamples   = as.integer(nsamples)
    )
  }
  if (!is.null(seed_val)) {
    jaspNg::jasp_with_seed(seed_val, run_call())
  } else {
    run_call()
  }
}

.ab_fit_step <- jaspNg::jasp_step(cache = "always") %jasp%
  function(ab_df, prior_par, prior_prob, nsamples, seed_val) {
    .ab_fit_impl(ab_df, prior_par, prior_prob, nsamples, seed_val)
  }

.ab_fit <- function(ab_df, prior_par, prior_prob, nsamples, seed_val) {
  if (!is.null(seed_val)) {
    .ab_fit_step(ab_df, prior_par, prior_prob, nsamples, seed_val)
  } else {
    .ab_fit_impl(ab_df, prior_par, prior_prob, nsamples, NULL)
  }
}

.ab_post_curves_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(ab_obj, what) {
    ab_ns <- asNamespace("abtest")
    dprior_fn     <- get("dprior", envir = ab_ns)
    qprior_fn     <- get("qprior", envir = ab_ns)
    dposterior_fn <- get("dposterior", envir = ab_ns)
    qposterior_fn <- get("qposterior", envir = ab_ns)
    fitdist_fn    <- get("fitdist", envir = ab_ns)

    if (identical(what, "p1p2")) {
      fit1 <- fitdist_fn(post_samples = ab_obj$post$H1, what = "p1")
      fit2 <- fitdist_fn(post_samples = ab_obj$post$H1, what = "p2")
      xx <- seq(0.002, 0.998, length.out = 250L)
      pr1 <- dprior_fn(x1 = xx, x2 = NULL, prior_par = ab_obj$input$prior_par, what = "p1", hypothesis = "H1")
      pr2 <- dprior_fn(x1 = xx, x2 = NULL, prior_par = ab_obj$input$prior_par, what = "p2", hypothesis = "H1")
      po1 <- dposterior_fn(x = xx, what = "p1", hypothesis = "H1", fit = fit1)
      po2 <- dposterior_fn(x = xx, what = "p2", hypothesis = "H1", fit = fit2)
      list(xx = xx, pr1 = pr1, po1 = po1, pr2 = pr2, po2 = po2)
    } else {
      fit <- fitdist_fn(post_samples = ab_obj$post$H1, what = what)
      pr_rng <- qprior_fn(p = c(0.05, 0.95), prior_par = ab_obj$input$prior_par, what = what, hypothesis = "H1")
      if (what %in% c("or", "rrisk")) {
        po_rng <- qposterior_fn(p = c(0.002, 0.998), what = what, hypothesis = "H1", fit = fit)
        pr_lo <- pr_rng[1L]
        if (!is.finite(pr_lo) || pr_lo <= 1e-4) pr_lo <- po_rng[1L]
        x_lo <- max(1e-3, min(c(pr_lo, po_rng[1L])))
        x_hi <- max(c(pr_rng[2L], po_rng[2L]))
        xx <- seq(x_lo, x_hi, length.out = 260L)
      } else {
        po_rng <- qposterior_fn(p = c(0.001, 0.999), what = what, hypothesis = "H1", fit = fit)
        xlim <- range(pretty(c(pr_rng, po_rng)))
        xx <- seq(xlim[1L], xlim[2L], length.out = 260L)
      }
      pr_y  <- dprior_fn(x1 = xx, x2 = NULL, prior_par = ab_obj$input$prior_par, what = what, hypothesis = "H1")
      po_y  <- dposterior_fn(x = xx, what = what, hypothesis = "H1", fit = fit)
      ci_lo <- qposterior_fn(p = 0.025, what = what, hypothesis = "H1", fit = fit)
      ci_hi <- qposterior_fn(p = 0.975, what = what, hypothesis = "H1", fit = fit)
      med   <- qposterior_fn(p = 0.5, what = what, hypothesis = "H1", fit = fit)
      list(xx = xx, pr_y = pr_y, po_y = po_y, ci_lo = ci_lo, ci_hi = ci_hi, med = med)
    }
  }

.ab_seq_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(ab_obj) {
    data_in <- ab_obj$input$data
    ntotal <- length(data_in$n1)
    hyps <- names(ab_obj$input$prior_prob)[ab_obj$input$prior_prob > 0]
    compute_seq <- get("compute_ab_seq", envir = asNamespace("abtest"))
    n_vec <- vapply(seq_len(ntotal), function(i) as.numeric(data_in$n1[i] + data_in$n2[i]), numeric(1L))
    out <- vector("list", ntotal)
    for (i in seq_len(ntotal)) {
      if ((i %% 16L) == 0L) jaspNg::jasp_check_cancelled()
      out[[i]] <- compute_seq(i, ab = ab_obj, data = data_in, ntotal = ntotal)
    }
    steps <- numeric(0)
    probs <- numeric(0)
    mods  <- character(0)
    for (h in hyps) {
      vals <- c(as.numeric(ab_obj$input$prior_prob[[h]]), vapply(out, function(o) as.numeric(o$post_prob[[h]]), numeric(1L)))
      steps <- c(steps, c(0, n_vec))
      probs <- c(probs, vals)
      mods  <- c(mods, rep(h, length(vals)))
    }
    list(step = steps, prob = probs, model = mods)
  }

.ab_rob_impl <- function(ab_df, prior_prob, mu_beta, sigma_beta, nsamples,
                         mu_range, sigma_range, mu_steps, sigma_steps, seed_val) {
  run_call <- function() {
    mu_seq <- seq(mu_range[1L], mu_range[2L], length.out = as.integer(mu_steps))
    sg_seq <- seq(sigma_range[1L], sigma_range[2L], length.out = as.integer(sigma_steps))
    grid <- expand.grid(mu_psi = mu_seq, sigma_psi = sg_seq, KEEP.OUT.ATTRS = FALSE)
    n_grid <- nrow(grid)
    lbf10 <- numeric(n_grid)
    lbfp0 <- numeric(n_grid)
    lbfm0 <- numeric(n_grid)
    for (r in seq_len(n_grid)) {
      jaspNg::jasp_check_cancelled()
      pp_i <- list(mu_psi = grid$mu_psi[r], sigma_psi = grid$sigma_psi[r],
                   mu_beta = mu_beta, sigma_beta = sigma_beta)
      fit <- abtest::ab_test(data = ab_df, prior_par = pp_i, prior_prob = prior_prob,
                             nsamples = as.integer(nsamples), posterior = FALSE)
      lbf10[r] <- as.numeric(fit$logbf[["bf10"]])
      lbfp0[r] <- as.numeric(fit$logbf[["bfplus0"]])
      lbfm0[r] <- as.numeric(fit$logbf[["bfminus0"]])
    }
    list(
      mu       = grid$mu_psi,
      sigma    = grid$sigma_psi,
      bf10     = lbf10,
      bfplus0  = lbfp0,
      bfminus0 = lbfm0
    )
  }
  if (!is.null(seed_val)) {
    jaspNg::jasp_with_seed(seed_val, run_call())
  } else {
    run_call()
  }
}

.ab_rob_step <- jaspNg::jasp_step(cache = "always") %jasp%
  function(ab_df, prior_prob, mu_beta, sigma_beta, nsamples,
           mu_range, sigma_range, mu_steps, sigma_steps, seed_val) {
    .ab_rob_impl(ab_df, prior_prob, mu_beta, sigma_beta, nsamples,
                 mu_range, sigma_range, mu_steps, sigma_steps, seed_val)
  }

.ab_rob <- function(ab_df, prior_prob, mu_beta, sigma_beta, nsamples,
                    mu_range, sigma_range, mu_steps, sigma_steps, seed_val) {
  if (!is.null(seed_val)) {
    .ab_rob_step(ab_df, prior_prob, mu_beta, sigma_beta, nsamples,
                 mu_range, sigma_range, mu_steps, sigma_steps, seed_val)
  } else {
    .ab_rob_impl(ab_df, prior_prob, mu_beta, sigma_beta, nsamples,
                 mu_range, sigma_range, mu_steps, sigma_steps, NULL)
  }
}

.ab_what_code <- function(nm) {
  switch(nm,
    logOddsRatio = "logor",
    oddsRatio    = "or",
    relativeRisk = "rrisk",
    absoluteRisk = "arisk",
    p1P2         = "p1p2",
    p1           = "p1",
    p2           = "p2",
    "logor"
  )
}

.ab_what_label <- function(what) {
  switch(what,
    logor = "Log Odds Ratio",
    or    = "Odds Ratio",
    rrisk = "Relative Risk",
    arisk = "Absolute Risk",
    p1p2  = "p1 & p2",
    p1    = "p1",
    p2    = "p2",
    what
  )
}

.ab_plot_p1p2 <- function(xx, y_list, curve_names, x_title = "Probability",
                          width = 480L, height = 300L) {
  dfs <- lapply(seq_along(y_list), function(i) {
    data.frame(x = xx, density = y_list[[i]], curve = curve_names[i], stringsAsFactors = FALSE)
  })
  df <- do.call(rbind, dfs)
  col_enc <- jaspGraphsNg::vl_n("curve", title = NULL, sort = curve_names,
                                legend = jaspGraphsNg::vl_legend(title = NULL))
  jaspGraphsNg::vl_chart(df) |>
    jaspGraphsNg::vl_mark_line(strokeWidth = 2.0) |>
    jaspGraphsNg::vl_encode(
      x     = jaspGraphsNg::vl_q("x", title = x_title, scale = jaspGraphsNg::vl_scale(domain = c(0, 1))),
      y     = jaspGraphsNg::vl_q("density", title = "Density"),
      color = col_enc,
      tooltip = list(
        jaspGraphsNg::vl_tooltip("curve:N", title = "Curve"),
        jaspGraphsNg::vl_tooltip("x:Q", format = ".3f", title = x_title),
        jaspGraphsNg::vl_tooltip("density:Q", format = ".4f", title = "Density")
      )
    ) |>
    jaspGraphsNg::vl_properties(width = as.integer(width), height = as.integer(height))
}

#' Bayesian A/B Test (`jaspFrequenciesNg`).
#' @export
ABTestBayesian <- jaspNg::jasp_analysis(
  "ABTestBayesian",
  options = ABTestBayesianOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  if (!nzchar(opts$y1) || !nzchar(opts$n1) || !nzchar(opts$y2) || !nzchar(opts$n2)) {
    report$callout(
      "hint",
      "Assign Successes and Sample Size for both Group 1 and Group 2 to run the Bayesian A/B Test.",
      level = "info", title = "Bayesian A/B Test"
    )
    return(report)
  }

  req <- unique(c(opts$y1, opts$n1, opts$y2, opts$n2))
  sub <- data$select(req)$to_data_frame()
  ab_df <- data.frame(
    y1 = suppressWarnings(as.numeric(sub[[opts$y1]])),
    n1 = suppressWarnings(as.numeric(sub[[opts$n1]])),
    y2 = suppressWarnings(as.numeric(sub[[opts$y2]])),
    n2 = suppressWarnings(as.numeric(sub[[opts$n2]])),
    stringsAsFactors = FALSE
  )
  ok <- is.finite(ab_df$y1) & is.finite(ab_df$n1) & is.finite(ab_df$y2) & is.finite(ab_df$n2)
  ab_df <- ab_df[ok, , drop = FALSE]
  if (nrow(ab_df) == 0L) jaspNg::jasp_validation_error("No complete observations found for A/B Test.")
  if (any(ab_df$n1 <= 0) || any(ab_df$n2 <= 0) || any(ab_df$y1 < 0) || any(ab_df$y2 < 0) ||
      any(ab_df$y1 > ab_df$n1) || any(ab_df$y2 > ab_df$n2)) {
    jaspNg::jasp_validation_error("Successes must be in [0, n] and sample sizes must be > 0.")
  }

  sum_p <- opts$prior_model_probability_equal + opts$prior_model_probability_greater +
           opts$prior_model_probability_less + opts$prior_model_probability_two_sided
  if (!is.finite(sum_p) || sum_p <= 0) {
    jaspNg::jasp_validation_error("At least one hypothesis must have positive prior model probability.")
  }
  p_eq  <- opts$prior_model_probability_equal / sum_p
  p_gt  <- opts$prior_model_probability_greater / sum_p
  p_lt  <- opts$prior_model_probability_less / sum_p
  p_two <- opts$prior_model_probability_two_sided / sum_p

  prior_par  <- list(mu_psi = opts$normal_prior_mean, sigma_psi = opts$normal_prior_sd, mu_beta = 0, sigma_beta = 1)
  prior_prob <- c("H1" = p_two, "H+" = p_gt, "H-" = p_lt, "H0" = p_eq)

  seed_val <- .norm_seed(opts$set_seed, opts$seed)
  ab_obj <- .ab_fit(ab_df, prior_par, prior_prob, opts$samples, seed_val)

  rows <- list()
  if (p_eq > 0) {
    rows[[length(rows) + 1L]] <- list(
      models = "Log odds ratio = 0", prior_prob = p_eq,
      post_prob = as.numeric(ab_obj$post_prob[["H0"]]), bf10 = 1.0
    )
  }
  if (p_gt > 0) {
    rows[[length(rows) + 1L]] <- list(
      models = "Log odds ratio > 0", prior_prob = p_gt,
      post_prob = as.numeric(ab_obj$post_prob[["H+"]]), bf10 = as.numeric(ab_obj$bf[["bfplus0"]])
    )
  }
  if (p_lt > 0) {
    rows[[length(rows) + 1L]] <- list(
      models = "Log odds ratio < 0", prior_prob = p_lt,
      post_prob = as.numeric(ab_obj$post_prob[["H-"]]), bf10 = as.numeric(ab_obj$bf[["bfminus0"]])
    )
  }
  if (p_two > 0) {
    rows[[length(rows) + 1L]] <- list(
      models = "Log odds ratio \u2260 0", prior_prob = p_two,
      post_prob = as.numeric(ab_obj$post_prob[["H1"]]), bf10 = as.numeric(ab_obj$bf[["bf10"]])
    )
  }

  if (identical(opts$bayes_factor_order, "bestModelTop") && length(rows) > 0L) {
    ord <- order(vapply(rows, `[[`, numeric(1L), "post_prob"), decreasing = TRUE)
    rows <- rows[ord]
    best_bf <- rows[[1L]]$bf10
    if (is.finite(best_bf) && best_bf > 0) {
      for (i in seq_along(rows)) rows[[i]]$bf10 <- rows[[i]]$bf10 / best_bf
    }
  }

  bf_type <- opts$bayes_factor_type
  bf_lbl <- .bf_col_label(bf_type, "twoSided")
  out_rows <- lapply(rows, function(r) {
    list(
      models     = r$models,
      prior_prob = r$prior_prob,
      post_prob  = r$post_prob,
      bf         = .recode_bf(r$bf10, bf_type)
    )
  })

  cols <- list(
    jaspNg::jasp_col("models", "Models", "string"),
    jaspNg::jasp_col("prior_prob", "P(M)", "number"),
    jaspNg::jasp_col("post_prob", "P(M|data)", "number"),
    jaspNg::jasp_col("bf", bf_lbl, "number")
  )
  fn <- .make_fn("A positive log odds ratio means that the success rate in Group 2 is higher than in Group 1.")
  report$table("ab_test", "Bayesian A/B Test", cols, out_rows, footnotes = fn)

  if (isTRUE(opts$descriptives_table)) {
    last_i <- nrow(ab_df)
    desc_cols <- list(
      jaspNg::jasp_col("group", "", "string"),
      jaspNg::jasp_col("counts", "Counts", "int"),
      jaspNg::jasp_col("total", "Total", "int"),
      jaspNg::jasp_col("proportion", "Proportion", "number")
    )
    desc_rows <- list(
      list(group = "Group 1", counts = as.integer(ab_df$y1[last_i]), total = as.integer(ab_df$n1[last_i]),
           proportion = ab_df$y1[last_i] / ab_df$n1[last_i]),
      list(group = "Group 2", counts = as.integer(ab_df$y2[last_i]), total = as.integer(ab_df$n2[last_i]),
           proportion = ab_df$y2[last_i] / ab_df$n2[last_i])
    )
    report$table("descriptives", "Descriptives", desc_cols, desc_rows)
  }

  ab_ns <- asNamespace("abtest")
  dprior_fn     <- get("dprior", envir = ab_ns)
  qprior_fn     <- get("qprior", envir = ab_ns)

  if (isTRUE(opts$prior_posterior_plot)) {
    what <- .ab_what_code(opts$prior_posterior_plot_type)
    curves <- .ab_post_curves_step(ab_obj, what)
    if (identical(what, "p1p2")) {
      spec_pp <- .ab_plot_p1p2(
        curves$xx, list(curves$pr1, curves$po1, curves$pr2, curves$po2),
        c("p1 Prior", "p1 Posterior", "p2 Prior", "p2 Posterior"),
        x_title = "p1 & p2", width = opts$plot_width, height = opts$plot_height
      )
    } else {
      null_x <- if (what %in% c("or", "rrisk")) 1.0 else 0.0
      spec_pp <- .plot_prior_posterior_at(
        x = curves$xx, prior_density = curves$pr_y, posterior_density = curves$po_y,
        bf10 = as.numeric(ab_obj$bf[["bf10"]]),
        null_x = null_x, median = curves$med, ci_lower = curves$ci_lo, ci_upper = curves$ci_hi, ci_level = 0.95,
        parameter_label = .ab_what_label(what),
        hypothesis = "two-sided", bf_type = bf_type,
        show_pizza = TRUE, show_savage_dickey = identical(what, "logor"), show_cri = TRUE,
        width = opts$plot_width, height = opts$plot_height
      )
    }
    report$plot("plots/prior_posterior", "Prior and Posterior", spec_pp,
                width = opts$plot_width, height = opts$plot_height)
  }

  if (isTRUE(opts$bf_sequential_plot)) {
    seq_res <- .ab_seq_step(ab_obj)
    if (length(seq_res$step) >= 2L) {
      spec_seq <- .plot_sequential_probs(
        step = seq_res$step, prob = seq_res$prob, model = seq_res$model,
        x_title = "n", y_title = "Posterior Probability", legend_title = "Hypothesis",
        width = opts$plot_width, height = opts$plot_height
      )
      report$plot("plots/sequential", "Sequential Analysis", spec_seq,
                  width = opts$plot_width, height = opts$plot_height)
    }
  }

  if (isTRUE(opts$bf_robustness_plot)) {
    mu_rng <- c(opts$bf_robustness_plot_lower_prior_mean, opts$bf_robustness_plot_upper_prior_mean)
    sg_rng <- c(opts$bf_robustness_plot_lower_prior_sd, opts$bf_robustness_plot_upper_prior_sd)
    if (mu_rng[1L] >= mu_rng[2L] || sg_rng[1L] >= sg_rng[2L]) {
      jaspNg::jasp_validation_error("Robustness plot lower bounds must be strictly less than upper bounds.")
    }
    rob <- .ab_rob(
      ab_df, prior_prob, 0, 1, opts$samples,
      mu_rng, sg_rng,
      opts$bf_robustness_plot_steps_prior_mean, opts$bf_robustness_plot_steps_prior_sd,
      seed_val
    )
    bftype <- opts$bf_robustness_plot_type
    bf_key <- switch(bftype,
      "BF10" = "bf10", "BF01" = "bf10",
      "BF+0" = "bfplus0", "BF0+" = "bfplus0",
      "BF-0" = "bfminus0", "BF0-" = "bfminus0"
    )
    invert <- bftype %in% c("BF01", "BF0+", "BF0-")
    lbf_vals <- rob[[bf_key]]
    bf_vals <- if (invert) exp(-lbf_vals) else exp(lbf_vals)
    spec_rob <- .plot_ab_robustness_heatmap(
      mu_vals = rob$mu, sigma_vals = rob$sigma, bf_vals = bf_vals,
      bf_label = bftype,
      width = opts$plot_width, height = opts$plot_height
    )
    report$plot("plots/robustness", "Bayes Factor Robustness Check", spec_rob,
                width = opts$plot_width, height = opts$plot_height)
  }

  if (isTRUE(opts$prior_plot)) {
    what <- .ab_what_code(opts$prior_plot_type)
    if (identical(what, "p1p2")) {
      xx <- seq(0.002, 0.998, length.out = 250L)
      pr1 <- dprior_fn(x1 = xx, x2 = NULL, prior_par = prior_par, what = "p1", hypothesis = "H1")
      pr2 <- dprior_fn(x1 = xx, x2 = NULL, prior_par = prior_par, what = "p2", hypothesis = "H1")
      spec_pr <- .ab_plot_p1p2(
        xx, list(pr1, pr2), c("p1 Prior", "p2 Prior"),
        x_title = "p1 & p2", width = opts$plot_width, height = opts$plot_height
      )
    } else {
      if (identical(what, "logor")) {
        xx <- seq(prior_par$mu_psi - 3.5 * prior_par$sigma_psi,
                  prior_par$mu_psi + 3.5 * prior_par$sigma_psi,
                  length.out = 250L)
      } else if (identical(what, "or")) {
        lo <- max(1e-4, exp(prior_par$mu_psi - 2.5 * prior_par$sigma_psi))
        hi <- min(100.0, exp(prior_par$mu_psi + 2.5 * prior_par$sigma_psi))
        xx <- seq(lo, hi, length.out = 250L)
      } else if (what %in% c("p1", "p2")) {
        xx <- seq(0.002, 0.998, length.out = 250L)
      } else if (identical(what, "rrisk")) {
        pr_rng <- qprior_fn(p = c(0.02, 0.98), prior_par = prior_par, what = what, hypothesis = "H1")
        x_lo <- max(1e-3, if (is.finite(pr_rng[1L]) && pr_rng[1L] > 1e-4) pr_rng[1L] else 1e-3)
        x_hi <- max(pr_rng[2L], x_lo + 0.1)
        xx <- seq(x_lo, x_hi, length.out = 250L)
      } else {
        pr_rng <- qprior_fn(p = c(0.01, 0.99), prior_par = prior_par, what = what, hypothesis = "H1")
        xx <- seq(pr_rng[1L], pr_rng[2L], length.out = 250L)
      }
      pr_y <- dprior_fn(x1 = xx, x2 = NULL, prior_par = prior_par, what = what, hypothesis = "H1")
      spec_pr <- .plot_single_density(
        x = xx, density = pr_y, x_label = .ab_what_label(what), curve_label = "Prior",
        width = opts$plot_width, height = opts$plot_height
      )
    }
    report$plot("plots/prior", "Prior", spec_pr, width = opts$plot_width, height = opts$plot_height)
  }

  report
}
