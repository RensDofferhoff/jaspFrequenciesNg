# BinomialTest and BinomialTestBayesian (`jaspFrequenciesNg`).

BinomialTestOptions <- jaspNg::jasp_options(
  variables                  = jaspNg::opt_vars(default = character(0), max_levels = 50L),
  counts                     = jaspNg::opt_var(default = ""),
  test_value                 = jaspNg::opt_any(default = "0.5"),
  alternative                = jaspNg::opt_enum(c("twoSided", "greater", "less"), default = "twoSided"),
  ci                         = jaspNg::opt_bool(default = FALSE),
  ci_level                   = jaspNg::opt_ci(default = 0.95),
  vovk_sellke                = jaspNg::opt_bool(default = FALSE),
  descriptives_plot          = jaspNg::opt_bool(default = FALSE),
  descriptives_plot_ci_level = jaspNg::opt_ci(default = 0.95),
  plot_width                 = jaspNg::opt_int(default = 480L, min = 50L, max = 4000L),
  plot_height                = jaspNg::opt_int(default = 320L, min = 50L, max = 4000L)
)

BinomialTestBayesianOptions <- jaspNg::jasp_options(
  variables                             = jaspNg::opt_vars(default = character(0), max_levels = 50L),
  counts                                = jaspNg::opt_var(default = ""),
  test_value                            = jaspNg::opt_any(default = "0.5"),
  alternative                           = jaspNg::opt_enum(c("twoSided", "greater", "less"), default = "twoSided"),
  prior_a                               = jaspNg::opt_any(default = "1"),
  prior_b                               = jaspNg::opt_any(default = "1"),
  bayes_factor_type                     = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
  prior_posterior_plot                  = jaspNg::opt_bool(default = FALSE),
  prior_posterior_plot_additional_info  = jaspNg::opt_bool(default = TRUE),
  bf_sequential_plot                    = jaspNg::opt_bool(default = FALSE),
  descriptives_plot                     = jaspNg::opt_bool(default = FALSE),
  descriptives_plot_ci_level            = jaspNg::opt_ci(default = 0.95),
  plot_width                            = jaspNg::opt_int(default = 480L, min = 50L, max = 4000L),
  plot_height                           = jaspNg::opt_int(default = 320L, min = 50L, max = 4000L)
)

.binom_test_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(counts, n_tot, test_val, alt_r) {
    res <- stats::binom.test(
      x = as.integer(counts), n = as.integer(n_tot),
      p = as.numeric(test_val), alternative = alt_r
    )
    list(
      counts     = as.integer(counts),
      total      = as.integer(n_tot),
      proportion = as.numeric(counts) / as.numeric(n_tot),
      p          = as.numeric(res$p.value)
    )
  }

.binom_ci_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(counts, n_tot, test_val, alt_r, ci_level) {
    if (identical(alt_r, "two.sided")) {
      ci <- jaspStatsNg::js_proportion_ci(counts, n_tot, conf_level = as.numeric(ci_level), method = "clopper_pearson")
      return(c(ci$lower[1L], ci$upper[1L]))
    }
    res <- stats::binom.test(
      x = as.integer(counts), n = as.integer(n_tot),
      p = as.numeric(test_val), alternative = alt_r, conf.level = as.numeric(ci_level)
    )
    c(as.numeric(res$conf.int[1L]), as.numeric(res$conf.int[2L]))
  }

.binom_bayes_bf <- function(counts, n, theta0, alt, a, b) {
  log_h0 <- (if (theta0 == 0 && counts == 0) 0 else if (theta0 == 0) -Inf else counts * log(theta0)) +
            (if (theta0 == 1 && counts == n) 0 else if (theta0 == 1) -Inf else (n - counts) * log(1 - theta0))
  if (!is.finite(log_h0)) return(list(bf10 = Inf, log_bf10 = Inf))
  if (identical(alt, "twoSided")) {
    log_bf10 <- lbeta(counts + a, n - counts + b) - lbeta(a, b) - log_h0
  } else {
    lower_tail <- identical(alt, "less")
    t1 <- stats::pbeta(theta0, a + counts, b + n - counts, lower.tail = lower_tail, log.p = TRUE) +
          lbeta(a + counts, b + n - counts)
    t2 <- lbeta(a, b) + stats::pbeta(theta0, a, b, lower.tail = lower_tail, log.p = TRUE)
    log_bf10 <- (t1 - t2) - log_h0
  }
  list(bf10 = jaspBayesNg::jb_safe_exp(log_bf10), log_bf10 = log_bf10)
}

.binom_bayes_bf_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(counts, n_tot, theta0, alt, a, b) {
    .binom_bayes_bf(counts, n_tot, theta0, alt, a, b)
  }

.binom_bayes_seq_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(is_level, theta0, alt, a, b) {
    n_tot <- length(is_level)
    bf10 <- numeric(n_tot)
    lbf  <- numeric(n_tot)
    cum_c <- cumsum(as.integer(is_level))
    for (i in seq_len(n_tot)) {
      if ((i %% 64L) == 0L) jaspNg::jasp_check_cancelled()
      r <- .binom_bayes_bf(cum_c[i], i, theta0, alt, a, b)
      bf10[i] <- r$bf10
      lbf[i]  <- r$log_bf10
    }
    list(n = seq_len(n_tot), bf10 = bf10, log_bf10 = lbf)
  }

.binom_bayes_pp_data <- function(counts, n, theta0, alt, a, b, ci_level = 0.95) {
  theta <- if (a == 1 && b == 1) seq(0, 1, length.out = 600L) else seq(0.001, 0.999, length.out = 600L)
  prior <- numeric(length(theta))
  post  <- numeric(length(theta))
  probs <- c((1 - ci_level) / 2, 0.5, 1 - (1 - ci_level) / 2)
  a_p <- a + counts; b_p <- b + n - counts
  if (identical(alt, "twoSided")) {
    post  <- stats::dbeta(theta, a_p, b_p)
    prior <- stats::dbeta(theta, a, b)
    p0 <- stats::dbeta(theta0, a, b)
    q0 <- stats::dbeta(theta0, a_p, b_p)
    qs <- stats::qbeta(probs, a_p, b_p)
  } else {
    is_gt <- identical(alt, "greater")
    idx <- if (is_gt) theta >= theta0 else theta <= theta0
    pr_norm <- stats::pbeta(theta0, a, b, lower.tail = !is_gt)
    po_norm <- stats::pbeta(theta0, a_p, b_p, lower.tail = !is_gt)
    post[idx]  <- stats::dbeta(theta[idx], a_p, b_p) / po_norm
    prior[idx] <- stats::dbeta(theta[idx], a, b) / pr_norm
    p0 <- stats::dbeta(theta0, a, b) / pr_norm
    q0 <- stats::dbeta(theta0, a_p, b_p) / po_norm
    q_probs <- if (is_gt) (1 - po_norm) + po_norm * probs else po_norm * probs
    qs <- stats::qbeta(q_probs, a_p, b_p)
  }
  list(x = theta, prior = prior, post = post, p0 = p0, q0 = q0,
       ci_lo = qs[1L], median = qs[2L], ci_hi = qs[3L])
}

.validate_binom_counts <- function(cnt_raw) {
  cnt_num <- jaspNg::jasp_coerce_numeric(
    cnt_raw, label = "Counts", allow_na = FALSE, allow_inf = FALSE, option = "counts"
  )
  if (any(cnt_num < 0)) jaspNg::jasp_validation_error("Counts must not contain negative values.", option = "counts")
  if (any(cnt_num != round(cnt_num))) {
    jaspNg::jasp_validation_error("Counts must contain only integer values.", option = "counts")
  }
  if (any(cnt_num > .Machine$integer.max) || sum(cnt_num) > .Machine$integer.max) {
    jaspNg::jasp_validation_error("Counts exceed maximum supported integer value.", option = "counts")
  }
  as.integer(round(cnt_num))
}

.validate_binom_inputs <- function(test_val, alt, prior_a = NULL, prior_b = NULL) {
  if (!is.finite(test_val) || test_val < 0 || test_val > 1) {
    jaspNg::jasp_validation_error("Test value must be between 0 and 1.")
  }
  if (test_val == 1 && identical(alt, "greater")) {
    jaspNg::jasp_validation_error("Cannot test the hypothesis that the proportion is greater than 1.")
  }
  if (test_val == 0 && identical(alt, "less")) {
    jaspNg::jasp_validation_error("Cannot test the hypothesis that the proportion is less than 0.")
  }
  if (!is.null(prior_a) && (!is.finite(prior_a) || prior_a <= 0)) {
    jaspNg::jasp_validation_error("Beta prior parameter a must be > 0.")
  }
  if (!is.null(prior_b) && (!is.finite(prior_b) || prior_b <= 0)) {
    jaspNg::jasp_validation_error("Beta prior parameter b must be > 0.")
  }
}

.binom_hyp_footnote <- function(alt, test_str) {
  if (identical(alt, "less")) {
    sprintf("For all tests, the alternative hypothesis specifies that the proportion is less than %s.", test_str)
  } else if (identical(alt, "greater")) {
    sprintf("For all tests, the alternative hypothesis specifies that the proportion is greater than %s.", test_str)
  } else {
    sprintf("Proportions tested against value: %s.", test_str)
  }
}

.binom_prepare_vars <- function(data, vars, cnt_raw_opt, need_seq = FALSE) {
  cnt_var <- cnt_raw_opt %||% ""
  if (!is.character(cnt_var) || length(cnt_var) == 0L) cnt_var <- ""
  cnt_var <- cnt_var[1L]
  req_cols <- unique(c(vars, if (nzchar(cnt_var)) cnt_var))
  sub <- data$select(req_cols)$to_data_frame()
  cnt_int <- if (nzchar(cnt_var)) .validate_binom_counts(sub[[cnt_var]]) else NULL

  lapply(seq_along(vars), function(i) {
    v <- vars[i]
    v_disp <- .disp(data, v)
    vec_raw <- jaspNg::jasp_to_factor(sub[[v]])
    ok_v <- !is.na(vec_raw)
    vec <- droplevels(vec_raw[ok_v])
    lvls <- levels(vec)
    if (length(lvls) == 0L) {
      jaspNg::jasp_validation_error(
        sprintf("Variable '%s' has no valid factor levels.", v_disp),
        option = "variables", variable = v_disp
      )
    }
    if (!is.null(cnt_int)) {
      cnt_v <- cnt_int[ok_v]
      cnt_by_lvl <- stats::setNames(
        vapply(lvls, function(lv) as.integer(sum(cnt_v[vec == lv])), integer(1L)), lvls
      )
      n_tot <- as.integer(sum(cnt_by_lvl))
      if (is.na(n_tot) || n_tot <= 0L) {
        jaspNg::jasp_validation_error(
          sprintf("Variable '%s' has no valid observations.", v_disp),
          option = "variables", variable = v_disp
        )
      }
      seq_chr <- if (isTRUE(need_seq)) rep(as.character(vec), times = cnt_v) else character(0)
    } else {
      n_tot <- length(vec)
      if (n_tot == 0L) {
        jaspNg::jasp_validation_error(
          sprintf("Variable '%s' has no valid factor levels.", v_disp),
          option = "variables", variable = v_disp
        )
      }
      cnt_by_lvl <- stats::setNames(as.integer(vapply(lvls, function(lv) sum(vec == lv), integer(1L))), lvls)
      seq_chr <- if (isTRUE(need_seq)) as.character(vec) else character(0)
    }
    list(idx = i, v_disp = v_disp, lvls = lvls, cnt_by_lvl = cnt_by_lvl, n_tot = n_tot, seq_chr = seq_chr)
  })
}

.binom_emit_descriptives_plots <- function(report, prepared, test_val, plot_ci_lvl, opts) {
  if (!isTRUE(opts$descriptives_plot)) return(invisible(NULL))
  ci_pct <- as.integer(round(plot_ci_lvl * 100))
  for (item in prepared) {
    props <- as.numeric(item$cnt_by_lvl) / as.numeric(item$n_tot)
    ci <- jaspStatsNg::js_proportion_ci(
      item$cnt_by_lvl, item$n_tot, conf_level = plot_ci_lvl, method = "clopper_pearson"
    )
    spec <- jaspGraphsNg::jg_descriptives_interval(
      groups          = item$lvls,
      estimates       = props,
      ci_lower        = ci$lower,
      ci_upper        = ci$upper,
      group_order     = item$lvls,
      group_label     = item$v_disp,
      value_label     = "Proportion",
      interval_label  = sprintf("%d%% CI", ci_pct),
      connect_groups  = FALSE,
      reference_value = test_val,
      width           = opts$plot_width,
      height          = opts$plot_height
    )
    report$plot(
      jaspNg::jasp_safe_slug_id("plots/descriptives", item$v_disp, idx = item$idx),
      sprintf("Descriptives Plot \u2014 %s", item$v_disp),
      spec, width = opts$plot_width, height = opts$plot_height
    )
  }
}

#' Classical Binomial Test (`jaspFrequenciesNg`).
#' @export
BinomialTest <- jaspNg::jasp_analysis(
  "BinomialTest",
  options = BinomialTestOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  vars <- opts$variables
  if (length(vars) == 0L) {
    report$callout("hint", "Select one or more categorical variables to run the Binomial Test.",
                   level = "info", title = "Binomial Test")
    return(report)
  }

  test_val <- jaspNg::jasp_parse_formula_num(opts$test_value, 0.5, "testValue")
  test_str <- jaspNg::jasp_raw_formula_str(opts$test_value, test_val)
  .validate_binom_inputs(test_val, opts$alternative)

  alt_r <- switch(opts$alternative, greater = "greater", less = "less", "two.sided")
  ci_lvl <- opts$ci_level
  prepared <- .binom_prepare_vars(data, vars, opts$counts, need_seq = FALSE)

  cols <- list(
    jaspNg::jasp_col("variable", "Variable", "string"),
    jaspNg::jasp_col("level", "Level", "string"),
    jaspNg::jasp_col("counts", "Counts", "int"),
    jaspNg::jasp_col("total", "Total", "int"),
    jaspNg::jasp_col("proportion", "Proportion", "number"),
    jaspNg::jasp_col("p", "p", "pvalue")
  )
  if (isTRUE(opts$vovk_sellke)) {
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("vovk_sellke", "VS-MPR*", "number")
  }
  if (isTRUE(opts$ci)) {
    ov <- sprintf("%g%% CI for Proportion", 100 * ci_lvl)
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("lower_ci", "Lower", "number", overtitle = ov)
    cols[[length(cols) + 1L]] <- jaspNg::jasp_col("upper_ci", "Upper", "number", overtitle = ov)
  }

  rows <- list()
  for (item in prepared) {
    for (li in seq_along(item$lvls)) {
      cnt <- item$cnt_by_lvl[[li]]
      res <- .binom_test_step(cnt, item$n_tot, test_val, alt_r)
      row_obj <- list(
        variable   = item$v_disp,
        level      = item$lvls[li],
        counts     = res$counts,
        total      = res$total,
        proportion = res$proportion,
        p          = res$p
      )
      if (isTRUE(opts$vovk_sellke)) row_obj$vovk_sellke <- jaspStatsNg::js_vovk_sellke_mpr(res$p)
      if (isTRUE(opts$ci)) {
        ci_rng <- .binom_ci_step(cnt, item$n_tot, test_val, alt_r, ci_lvl)
        row_obj$lower_ci <- ci_rng[1L]
        row_obj$upper_ci <- ci_rng[2L]
      }
      rows[[length(rows) + 1L]] <- row_obj
    }
  }

  fn_texts <- c(if (isTRUE(opts$vovk_sellke)) .VS_MPR_FOOTNOTE, .binom_hyp_footnote(opts$alternative, test_str))
  report$table("binomial", "Binomial Test", cols, rows, footnotes = fn_texts)
  .binom_emit_descriptives_plots(report, prepared, test_val, opts$descriptives_plot_ci_level, opts)
  report
}

#' Bayesian Binomial Test (`jaspFrequenciesNg`).
#' @export
BinomialTestBayesian <- jaspNg::jasp_analysis(
  "BinomialTestBayesian",
  options = BinomialTestBayesianOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  vars <- opts$variables
  if (length(vars) == 0L) {
    report$callout("hint", "Select one or more categorical variables to run the Bayesian Binomial Test.",
                   level = "info", title = "Bayesian Binomial Test")
    return(report)
  }

  test_val <- jaspNg::jasp_parse_formula_num(opts$test_value, 0.5, "testValue")
  prior_a  <- jaspNg::jasp_parse_formula_num(opts$prior_a, 1.0, "priorA")
  prior_b  <- jaspNg::jasp_parse_formula_num(opts$prior_b, 1.0, "priorB")
  test_str <- jaspNg::jasp_raw_formula_str(opts$test_value, test_val)
  pa_str   <- jaspNg::jasp_raw_formula_str(opts$prior_a, prior_a)
  pb_str   <- jaspNg::jasp_raw_formula_str(opts$prior_b, prior_b)
  .validate_binom_inputs(test_val, opts$alternative, prior_a, prior_b)

  bf_type <- opts$bayes_factor_type
  hyp_jg  <- jaspBayesNg::jb_normalize_hypothesis(opts$alternative)
  prepared <- .binom_prepare_vars(data, vars, opts$counts, need_seq = isTRUE(opts$bf_sequential_plot))

  cols <- list(
    jaspNg::jasp_col("case", "Variable", "string"),
    jaspNg::jasp_col("level", "Level", "string"),
    jaspNg::jasp_col("counts", "Counts", "int"),
    jaspNg::jasp_col("total", "Total", "int"),
    jaspNg::jasp_col("proportion", "Proportion", "number"),
    jaspNg::jasp_col("bf", jaspBayesNg::jb_bf_header(bf_type, opts$alternative), "number")
  )

  rows <- list()
  level_infos <- list()
  for (item in prepared) {
    for (li in seq_along(item$lvls)) {
      lv <- item$lvls[li]
      cnt <- item$cnt_by_lvl[[li]]
      bf_res <- .binom_bayes_bf_step(cnt, item$n_tot, test_val, opts$alternative, prior_a, prior_b)
      rows[[length(rows) + 1L]] <- list(
        case       = item$v_disp,
        level      = lv,
        counts     = as.integer(cnt),
        total      = as.integer(item$n_tot),
        proportion = cnt / item$n_tot,
        bf         = jaspBayesNg::jb_recode_bf(bf_res$bf10, bf_type, log_bf10 = bf_res$log_bf10)
      )
      level_infos[[length(level_infos) + 1L]] <- list(
        v_disp = item$v_disp, lv = lv, cnt = cnt, n_tot = item$n_tot,
        bf10 = bf_res$bf10, log_bf10 = bf_res$log_bf10,
        is_level = (item$seq_chr == lv)
      )
    }
  }

  fn_txt <- sprintf(
    "%s The shape of the prior distribution under the alternative hypothesis is specified by Beta(%s, %s).",
    .binom_hyp_footnote(opts$alternative, test_str), pa_str, pb_str
  )
  report$table("binomial", "Bayesian Binomial Test", cols, rows, footnotes = fn_txt)

  if (isTRUE(opts$prior_posterior_plot) || isTRUE(opts$bf_sequential_plot)) {
    for (idx in seq_along(level_infos)) {
      inf <- level_infos[[idx]]
      tag <- jaspNg::jasp_safe_slug_id(as.character(idx), paste0(inf$v_disp, "_", inf$lv))
      lbl <- sprintf("%s - %s", inf$v_disp, inf$lv)

      if (isTRUE(opts$prior_posterior_plot) && is.finite(inf$bf10)) {
        pp <- .binom_bayes_pp_data(inf$cnt, inf$n_tot, test_val, opts$alternative, prior_a, prior_b, ci_level = 0.95)
        spec_pp <- jaspGraphsNg::jg_prior_and_posterior(
          x                  = pp$x,
          prior_density      = pp$prior,
          posterior_density  = pp$post,
          bf10               = inf$bf10,
          log_bf10           = inf$log_bf10,
          median             = pp$median,
          ci_lower           = pp$ci_lo,
          ci_upper           = pp$ci_hi,
          ci_level           = 0.95,
          prior_at_zero      = pp$p0,
          posterior_at_zero  = pp$q0,
          null_x             = test_val,
          parameter_label    = "Population proportion \u03b8",
          hypothesis         = hyp_jg,
          bf_type            = bf_type,
          show_pizza         = isTRUE(opts$prior_posterior_plot_additional_info),
          show_savage_dickey = TRUE,
          show_cri           = isTRUE(opts$prior_posterior_plot_additional_info),
          width              = opts$plot_width,
          height             = opts$plot_height
        )
        report$plot(paste0("plots/prior_post_", tag), sprintf("Prior and Posterior \u2014 %s", lbl), spec_pp,
                    width = opts$plot_width, height = opts$plot_height)
      }

      if (isTRUE(opts$bf_sequential_plot)) {
        seq_res <- .binom_bayes_seq_step(inf$is_level, test_val, opts$alternative, prior_a, prior_b)
        ok_seq <- is.finite(seq_res$log_bf10)
        if (sum(ok_seq) >= 2L) {
          spec_seq <- jaspGraphsNg::jg_bf_sequential(
            n          = seq_res$n[ok_seq],
            bf10       = seq_res$bf10[ok_seq],
            log_bf10   = seq_res$log_bf10[ok_seq],
            hypothesis = hyp_jg,
            bf_type    = bf_type,
            show_pizza = TRUE,
            width      = opts$plot_width,
            height     = opts$plot_height
          )
          report$plot(paste0("plots/sequential_", tag), sprintf("Sequential Analysis \u2014 %s", lbl), spec_seq,
                      width = opts$plot_width, height = opts$plot_height)
        }
      }
    }
  }

  .binom_emit_descriptives_plots(report, prepared, test_val, opts$descriptives_plot_ci_level, opts)
  report
}
