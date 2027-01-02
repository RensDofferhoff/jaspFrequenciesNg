# Bayesian A/B Test (`jaspFrequenciesNg`).

ABTestBayesianOptions <- jaspNg::jasp_options(
  y1                                = jaspNg::opt_var(default = ""),
  n1                                = jaspNg::opt_var(default = ""),
  y2                                = jaspNg::opt_var(default = ""),
  n2                                = jaspNg::opt_var(default = ""),
  bayes_factor_type                 = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
  normal_prior_mean                 = jaspNg::opt_number(default = 0.0),
  normal_prior_sd                   = jaspNg::opt_number(default = 1.0, min = 1e-6),
  descriptives_table                = jaspNg::opt_bool(default = FALSE),
  prior_posterior_plot              = jaspNg::opt_bool(default = FALSE),
  prior_posterior_plot_type         = jaspNg::opt_enum(
    c("logOddsRatio", "oddsRatio", "relativeRisk", "absoluteRisk", "p1P2"),
    default = "logOddsRatio"
  ),
  bf_sequential_plot                = jaspNg::opt_bool(default = FALSE),
  prior_plot                        = jaspNg::opt_bool(default = FALSE),
  prior_plot_type                   = jaspNg::opt_enum(
    c("logOddsRatio", "oddsRatio", "relativeRisk", "absoluteRisk", "p1P2", "p1", "p2"),
    default = "logOddsRatio"
  ),
  bf_robustness_plot                = jaspNg::opt_bool(default = FALSE),
  bf_robustness_plot_type           = jaspNg::opt_enum(
    c("BF10", "BF+0", "BF-0", "BF01", "BF0+", "BF0-"),
    default = "BF10"
  ),
  bayes_factor_order                = jaspNg::opt_enum(c("bestModelTop", "nullModelTop"), default = "bestModelTop"),
  prior_model_probability_equal     = jaspNg::opt_number(default = 0.5, min = 0.0, max = 1.0),
  prior_model_probability_greater   = jaspNg::opt_number(default = 0.25, min = 0.0, max = 1.0),
  prior_model_probability_less      = jaspNg::opt_number(default = 0.25, min = 0.0, max = 1.0),
  prior_model_probability_two_sided = jaspNg::opt_number(default = 0.0, min = 0.0, max = 1.0),
  samples                           = jaspNg::opt_int(default = 10000L, min = 100L, max = 1000000L),
  set_seed                          = jaspNg::opt_bool(default = FALSE),
  seed                              = jaspNg::opt_int(default = 1L),
  bf_robustness_plot_steps_prior_mean = jaspNg::opt_int(default = 5L, min = 3L, max = 100L),
  bf_robustness_plot_steps_prior_sd   = jaspNg::opt_int(default = 5L, min = 3L, max = 100L),
  bf_robustness_plot_lower_prior_mean = jaspNg::opt_number(default = -0.5),
  bf_robustness_plot_upper_prior_mean = jaspNg::opt_number(default = 0.5),
  bf_robustness_plot_lower_prior_sd   = jaspNg::opt_number(default = 0.1, min = 1e-6),
  bf_robustness_plot_upper_prior_sd   = jaspNg::opt_number(default = 1.0, min = 1e-6),
  plot_width                        = jaspNg::opt_int(default = 480L, min = 50L, max = 4000L),
  plot_height                       = jaspNg::opt_int(default = 320L, min = 50L, max = 4000L)
)

.ab_ns_fn <- function(name) get(name, envir = asNamespace("abtest"))

.ab_fit_impl <- function(ab_df, prior_par, prior_prob, nsamples, seed_val) {
  jaspNg::jasp_with_sandbox_guards(
    jaspNg::jasp_with_optional_seed(
      !is.null(seed_val), seed_val,
      abtest::ab_test(
        data       = ab_df,
        prior_par  = prior_par,
        prior_prob = prior_prob,
        posterior  = TRUE,
        nsamples   = as.integer(nsamples)
      )
    ),
    single_core = TRUE, null_device = TRUE
  )
}

.ab_fit_step <- jaspNg::jasp_step(cache = "always") %jasp%
  function(ab_df, prior_par, prior_prob, nsamples, seed_val) {
    .ab_fit_impl(ab_df, prior_par, prior_prob, nsamples, seed_val)
  }

.ab_fit <- function(ab_df, prior_par, prior_prob, nsamples, seed_val) {
  if (!is.null(seed_val)) .ab_fit_step(ab_df, prior_par, prior_prob, nsamples, seed_val)
  else .ab_fit_impl(ab_df, prior_par, prior_prob, nsamples, NULL)
}

.ab_post_curves_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(ab_obj, what) {
    jaspNg::jasp_with_sandbox_guards({
      dprior_fn     <- .ab_ns_fn("dprior")
      qprior_fn     <- .ab_ns_fn("qprior")
      dposterior_fn <- .ab_ns_fn("dposterior")
      qposterior_fn <- .ab_ns_fn("qposterior")
      fitdist_fn    <- .ab_ns_fn("fitdist")

      if (identical(what, "p1p2")) {
        fit1 <- fitdist_fn(post_samples = ab_obj$post$H1, what = "p1")
        fit2 <- fitdist_fn(post_samples = ab_obj$post$H1, what = "p2")
        xx <- seq(0.002, 0.998, length.out = 250L)
        list(
          xx  = xx,
          pr1 = dprior_fn(x1 = xx, x2 = NULL, prior_par = ab_obj$input$prior_par, what = "p1", hypothesis = "H1"),
          pr2 = dprior_fn(x1 = xx, x2 = NULL, prior_par = ab_obj$input$prior_par, what = "p2", hypothesis = "H1"),
          po1 = dposterior_fn(x = xx, what = "p1", hypothesis = "H1", fit = fit1),
          po2 = dposterior_fn(x = xx, what = "p2", hypothesis = "H1", fit = fit2)
        )
      } else {
        fit <- fitdist_fn(post_samples = ab_obj$post$H1, what = what)
        pr_rng <- qprior_fn(p = c(0.05, 0.95), prior_par = ab_obj$input$prior_par, what = what, hypothesis = "H1")
        if (what %in% c("or", "rrisk")) {
          po_rng <- qposterior_fn(p = c(0.002, 0.998), what = what, hypothesis = "H1", fit = fit)
          pr_lo <- if (is.finite(pr_rng[1L]) && pr_rng[1L] > 1e-4) pr_rng[1L] else po_rng[1L]
          xx <- seq(max(1e-3, min(pr_lo, po_rng[1L])), max(pr_rng[2L], po_rng[2L]), length.out = 260L)
        } else {
          po_rng <- qposterior_fn(p = c(0.001, 0.999), what = what, hypothesis = "H1", fit = fit)
          xlim <- range(pretty(c(pr_rng, po_rng)))
          xx <- seq(xlim[1L], xlim[2L], length.out = 260L)
        }
        list(
          xx    = xx,
          pr_y  = dprior_fn(x1 = xx, x2 = NULL, prior_par = ab_obj$input$prior_par, what = what, hypothesis = "H1"),
          po_y  = dposterior_fn(x = xx, what = what, hypothesis = "H1", fit = fit),
          ci_lo = qposterior_fn(p = 0.025, what = what, hypothesis = "H1", fit = fit),
          ci_hi = qposterior_fn(p = 0.975, what = what, hypothesis = "H1", fit = fit),
          med   = qposterior_fn(p = 0.5, what = what, hypothesis = "H1", fit = fit)
        )
      }
    }, single_core = TRUE, null_device = TRUE)
  }

.ab_seq_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(ab_obj) {
    jaspNg::jasp_with_sandbox_guards({
      data_in <- ab_obj$input$data
      ntotal <- length(data_in$n1)
      hyps <- names(ab_obj$input$prior_prob)[ab_obj$input$prior_prob > 0]
      compute_seq <- .ab_ns_fn("compute_ab_seq")
      n_vec <- as.numeric(data_in$n1 + data_in$n2)
      out <- vector("list", ntotal)
      for (i in seq_len(ntotal)) {
        if ((i %% 16L) == 0L) jaspNg::jasp_check_cancelled()
        out[[i]] <- compute_seq(i, ab = ab_obj, data = data_in, ntotal = ntotal)
      }
      probs <- stats::setNames(lapply(hyps, function(h) {
        c(as.numeric(ab_obj$input$prior_prob[[h]]),
          vapply(out, function(o) as.numeric(o$post_prob[[h]]), numeric(1L)))
      }), hyps)
      list(steps = c(0, n_vec), probs = probs, models = hyps)
    }, single_core = TRUE, null_device = TRUE)
  }

.ab_rob_impl <- function(ab_df, prior_prob, mu_beta, sigma_beta, nsamples,
                         mu_range, sigma_range, mu_steps, sigma_steps, seed_val) {
  jaspNg::jasp_with_sandbox_guards(
    jaspNg::jasp_with_optional_seed(!is.null(seed_val), seed_val, {
      mu_seq <- seq(mu_range[1L], mu_range[2L], length.out = as.integer(mu_steps))
      sg_seq <- seq(sigma_range[1L], sigma_range[2L], length.out = as.integer(sigma_steps))
      grid <- expand.grid(mu_psi = mu_seq, sigma_psi = sg_seq, KEEP.OUT.ATTRS = FALSE)
      n_grid <- nrow(grid)
      lbf10 <- numeric(n_grid); lbfp0 <- numeric(n_grid); lbfm0 <- numeric(n_grid)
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
      list(mu = grid$mu_psi, sigma = grid$sigma_psi, bf10 = lbf10, bfplus0 = lbfp0, bfminus0 = lbfm0)
    }),
    single_core = TRUE, null_device = TRUE
  )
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
    logOddsRatio = "logor", oddsRatio = "or", relativeRisk = "rrisk",
    absoluteRisk = "arisk", p1P2 = "p1p2", p1 = "p1", p2 = "p2", "logor"
  )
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
    y1 = jaspNg::jasp_to_numeric(sub[[opts$y1]]),
    n1 = jaspNg::jasp_to_numeric(sub[[opts$n1]]),
    y2 = jaspNg::jasp_to_numeric(sub[[opts$y2]]),
    n2 = jaspNg::jasp_to_numeric(sub[[opts$n2]]),
    stringsAsFactors = FALSE
  )
  ab_df <- ab_df[is.finite(ab_df$y1) & is.finite(ab_df$n1) & is.finite(ab_df$y2) & is.finite(ab_df$n2), , drop = FALSE]
  if (nrow(ab_df) == 0L) jaspNg::jasp_validation_error("No complete observations found for A/B Test.")
  if (any(ab_df$n1 <= 0) || any(ab_df$n2 <= 0) || any(ab_df$y1 < 0) || any(ab_df$y2 < 0) ||
      any(ab_df$y1 > ab_df$n1) || any(ab_df$y2 > ab_df$n2)) {
    jaspNg::jasp_validation_error("Successes must be in [0, n] and sample sizes must be > 0.")
  }

  prior_prob <- tryCatch(
    jaspBayesNg::jb_normalize_ab_model_priors(
      prior_h1      = opts$prior_model_probability_two_sided,
      prior_h_plus  = opts$prior_model_probability_greater,
      prior_h_minus = opts$prior_model_probability_less,
      prior_h0      = opts$prior_model_probability_equal
    ),
    error = function(e) jaspNg::jasp_validation_error(conditionMessage(e))
  )
  prior_par <- list(mu_psi = opts$normal_prior_mean, sigma_psi = opts$normal_prior_sd, mu_beta = 0, sigma_beta = 1)
  seed_val <- .norm_seed(opts$set_seed, opts$seed)
  ab_obj <- .ab_fit(ab_df, prior_par, prior_prob, opts$samples, seed_val)

  bf_type <- opts$bayes_factor_type
  out_rows <- jaspBayesNg::jb_ab_test_rows(
    prior_probs        = prior_prob,
    post_probs         = ab_obj$post_prob,
    log_bfs            = ab_obj$logbf,
    bf_type            = bf_type,
    bayes_factor_order = opts$bayes_factor_order
  )
  cols <- list(
    jaspNg::jasp_col("models", "Models", "string"),
    jaspNg::jasp_col("prior_prob", "P(M)", "number"),
    jaspNg::jasp_col("post_prob", "P(M|data)", "number"),
    jaspNg::jasp_col("bf", jaspBayesNg::jb_bf_header(bf_type, "twoSided"), "number")
  )
  report$table("ab_test", "Bayesian A/B Test", cols, out_rows, footnotes = jaspBayesNg::JB_AB_TEST_FOOTNOTE)

  if (isTRUE(opts$descriptives_table)) {
    last_i <- nrow(ab_df)
    desc_cols <- list(
      jaspNg::jasp_col("group", "", "string"),
      jaspNg::jasp_col("counts", "Counts", "int"),
      jaspNg::jasp_col("total", "Total", "int"),
      jaspNg::jasp_col("proportion", "Proportion", "number")
    )
    desc_rows <- jaspBayesNg::jb_ab_descriptives_rows(
      y1 = ab_df$y1[last_i], n1 = ab_df$n1[last_i],
      y2 = ab_df$y2[last_i], n2 = ab_df$n2[last_i]
    )
    report$table("descriptives", "Descriptives", desc_cols, desc_rows)
  }

  if (isTRUE(opts$prior_posterior_plot)) {
    what <- .ab_what_code(opts$prior_posterior_plot_type)
    curves <- .ab_post_curves_step(ab_obj, what)
    spec_pp <- if (identical(what, "p1p2")) {
      jaspBayesNg::jb_plot_ab_p1p2(
        curves      = list(curves$pr1, curves$po1, curves$pr2, curves$po2),
        x_grid      = curves$xx,
        x_label     = "p1 & p2",
        width       = opts$plot_width,
        height      = opts$plot_height,
        curve_names = c("p1 Prior", "p1 Posterior", "p2 Prior", "p2 Posterior")
      )
    } else {
      jaspBayesNg::jb_plot_ab_prior_posterior(
        x_grid             = curves$xx,
        prior_y            = curves$pr_y,
        post_y             = curves$po_y,
        ci                 = c(curves$ci_lo, curves$ci_hi),
        median_val         = curves$med,
        x_label            = jaspBayesNg::jb_ab_what_label(what),
        width              = opts$plot_width,
        height             = opts$plot_height,
        bf10               = as.numeric(ab_obj$bf[["bf10"]]),
        log_bf10           = as.numeric(ab_obj$logbf[["bf10"]]),
        bf_type            = bf_type,
        null_x             = if (what %in% c("or", "rrisk")) 1.0 else 0.0,
        ci_level           = 0.95,
        show_pizza         = TRUE,
        show_savage_dickey = identical(what, "logor"),
        show_cri           = TRUE
      )
    }
    report$plot("plots/prior_posterior", "Prior and Posterior", spec_pp,
                width = opts$plot_width, height = opts$plot_height)
  }

  if (isTRUE(opts$bf_sequential_plot)) {
    seq_res <- .ab_seq_step(ab_obj)
    if (length(seq_res$steps) >= 2L) {
      spec_seq <- jaspBayesNg::jb_plot_ab_sequential(
        steps        = seq_res$steps,
        prob_matrix  = seq_res$probs,
        model_names  = seq_res$models,
        width        = opts$plot_width,
        height       = opts$plot_height,
        x_label      = "n",
        y_label      = "Posterior Probability",
        legend_title = "Hypothesis"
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
      ab_df, prior_prob, 0, 1, opts$samples, mu_rng, sg_rng,
      opts$bf_robustness_plot_steps_prior_mean, opts$bf_robustness_plot_steps_prior_sd, seed_val
    )
    bftype <- opts$bf_robustness_plot_type
    bf_key <- switch(bftype,
      "BF10" = "bf10", "BF01" = "bf10",
      "BF+0" = "bfplus0", "BF0+" = "bfplus0",
      "BF-0" = "bfminus0", "BF0-" = "bfminus0"
    )
    lbf_vals <- rob[[bf_key]]
    lbf_signed <- if (bftype %in% c("BF01", "BF0+", "BF0-")) -lbf_vals else lbf_vals
    spec_rob <- .plot_ab_robustness_heatmap(
      mu_vals = rob$mu, sigma_vals = rob$sigma, log_bf_vals = lbf_signed,
      bf_label = bftype, width = opts$plot_width, height = opts$plot_height
    )
    report$plot("plots/robustness", "Bayes Factor Robustness Check", spec_rob,
                width = opts$plot_width, height = opts$plot_height)
  }

  if (isTRUE(opts$prior_plot)) {
    what <- .ab_what_code(opts$prior_plot_type)
    spec_pr <- jaspNg::jasp_with_sandbox_guards({
      dprior_fn <- .ab_ns_fn("dprior")
      qprior_fn <- .ab_ns_fn("qprior")
      if (identical(what, "p1p2")) {
        xx <- seq(0.002, 0.998, length.out = 250L)
        jaspBayesNg::jb_plot_ab_p1p2(
          curves = list(
            dprior_fn(x1 = xx, x2 = NULL, prior_par = prior_par, what = "p1", hypothesis = "H1"),
            dprior_fn(x1 = xx, x2 = NULL, prior_par = prior_par, what = "p2", hypothesis = "H1")
          ),
          x_grid = xx, x_label = "p1 & p2",
          width = opts$plot_width, height = opts$plot_height,
          curve_names = c("p1 Prior", "p2 Prior")
        )
      } else if (identical(what, "or")) {
        mu_f <- as.numeric(prior_par$mu_psi)
        sg_f <- as.numeric(prior_par$sigma_psi)
        q_hi <- min(100.0, as.numeric(qprior_fn(p = 0.98, prior_par = prior_par, what = "or", hypothesis = "H1")))
        brks_hi <- jaspGraphsNg::jg_pretty_breaks(0.0, max(q_hi, 1e-3))
        x_hi <- if (length(brks_hi) > 0L) max(brks_hi) else max(q_hi, 1.0)
        q_lo <- exp(mu_f - 3.8 * sg_f)
        x_lo <- if (q_lo <= 0.15 * x_hi) {
          0.0
        } else {
          brks_lo <- jaspGraphsNg::jg_pretty_breaks(q_lo, x_hi)
          max(0.0, if (length(brks_lo) > 0L) min(brks_lo) else q_lo)
        }
        mode_x <- exp(mu_f - sg_f^2)
        left_span <- min(x_hi, max(2.0 * mode_x, 0.20 * x_hi))
        xx <- sort(unique(c(
          seq(x_lo, max(x_lo, left_span), length.out = 120L),
          seq(x_lo, x_hi, length.out = 360L)
        )))
        pr_y <- dprior_fn(x1 = xx, x2 = NULL, prior_par = prior_par, what = "or", hypothesis = "H1")
        pr_y[!is.finite(pr_y)] <- 0.0
        .plot_ab_prior_density(
          x_grid = xx, y_grid = pr_y, x_label = "Odds Ratio",
          x_domain = c(x_lo, x_hi), width = opts$plot_width, height = opts$plot_height
        )
      } else {
        xx <- if (identical(what, "logor")) {
          seq(prior_par$mu_psi - 3.5 * prior_par$sigma_psi, prior_par$mu_psi + 3.5 * prior_par$sigma_psi, length.out = 250L)
        } else if (what %in% c("p1", "p2")) {
          seq(0.002, 0.998, length.out = 250L)
        } else if (identical(what, "rrisk")) {
          pr_rng <- qprior_fn(p = c(0.02, 0.98), prior_par = prior_par, what = what, hypothesis = "H1")
          x_lo <- max(1e-3, if (is.finite(pr_rng[1L]) && pr_rng[1L] > 1e-4) pr_rng[1L] else 1e-3)
          seq(x_lo, max(pr_rng[2L], x_lo + 0.1), length.out = 250L)
        } else {
          pr_rng <- qprior_fn(p = c(0.01, 0.99), prior_par = prior_par, what = what, hypothesis = "H1")
          seq(pr_rng[1L], pr_rng[2L], length.out = 250L)
        }
        pr_y <- dprior_fn(x1 = xx, x2 = NULL, prior_par = prior_par, what = what, hypothesis = "H1")
        jaspBayesNg::jb_plot_ab_prior(
          x_grid = xx, y_grid = pr_y, x_label = jaspBayesNg::jb_ab_what_label(what),
          width = opts$plot_width, height = opts$plot_height
        )
      }
    }, single_core = TRUE, null_device = TRUE)
    report$plot("plots/prior", "Prior", spec_pr, width = opts$plot_width, height = opts$plot_height)
  }

  report
}
