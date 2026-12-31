# RegressionLogLinear and RegressionLogLinearBayesian (`jaspFrequenciesNg`).

RegressionLogLinearOptions <- jaspNg::jasp_options(
  count                             = jaspNg::opt_var(default = ""),
  factors                           = jaspNg::opt_vars(default = character(0)),
  model_terms                       = jaspNg::opt_terms(default = list(), include_nuisance = TRUE),
  regression_coefficients_estimates = jaspNg::opt_bool(default = FALSE),
  regression_coefficients_ci        = jaspNg::opt_bool(default = FALSE),
  regression_coefficients_ci_level  = jaspNg::opt_ci(default = 0.95),
  vovk_sellke                       = jaspNg::opt_bool(default = FALSE),
  plot_width                        = jaspNg::opt_int(default = 480L, min = 50L, max = 4000L),
  plot_height                       = jaspNg::opt_int(default = 320L, min = 50L, max = 4000L)
)

RegressionLogLinearBayesianOptions <- jaspNg::jasp_options(
  count                                     = jaspNg::opt_var(default = ""),
  factors                                   = jaspNg::opt_vars(default = character(0)),
  bayes_factor_type                         = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
  prior_shape                               = jaspNg::opt_number(default = -1.0, min = -1.0),
  prior_scale                               = jaspNg::opt_number(default = 0.0),
  model_cut_off_best_displayed              = jaspNg::opt_int(default = 2L, min = 2L, max = 10000L),
  model_cut_off_posterior_probability       = jaspNg::opt_number(default = 0.1, min = 0.0, max = 0.5),
  model_terms                               = jaspNg::opt_terms(default = list(), include_nuisance = TRUE),
  regression_coefficients_estimates         = jaspNg::opt_bool(default = FALSE),
  regression_coefficients_ci                = jaspNg::opt_bool(default = FALSE),
  regression_coefficients_ci_level          = jaspNg::opt_ci(default = 0.95),
  regression_coefficients_submodel          = jaspNg::opt_bool(default = FALSE),
  regression_coefficients_submodel_no       = jaspNg::opt_int(default = 1L, min = 1L, max = 10000L),
  regression_coefficients_submodel_ci       = jaspNg::opt_bool(default = FALSE),
  regression_coefficients_submodel_ci_level = jaspNg::opt_ci(default = 0.95),
  sampling_method                           = jaspNg::opt_enum(c("auto", "manual"), default = "auto"),
  sampling_method_manual_samples            = jaspNg::opt_int(default = 10000L, min = 100L, max = 1000000L),
  set_seed                                  = jaspNg::opt_bool(default = FALSE),
  seed                                      = jaspNg::opt_int(default = 1L),
  plot_width                                = jaspNg::opt_int(default = 480L, min = 50L, max = 4000L),
  plot_height                               = jaspNg::opt_int(default = 320L, min = 50L, max = 4000L)
)

.loglin_prepare_df <- function(data, opts) {
  facs <- opts$factors
  cnt_var <- opts$count
  sub <- data$select(unique(c(facs, if (nzchar(cnt_var)) cnt_var)))$to_data_frame()

  ok <- rep(TRUE, nrow(sub))
  for (fv in facs) {
    sub[[fv]] <- jaspNg::jasp_to_factor(sub[[fv]])
    ok <- ok & !is.na(sub[[fv]])
  }
  if (nzchar(cnt_var)) {
    sub[[cnt_var]] <- jaspNg::jasp_to_numeric(sub[[cnt_var]])
    ok <- ok & is.finite(sub[[cnt_var]])
    if (any(sub[[cnt_var]][ok] < 0)) jaspNg::jasp_validation_error("Counts must be non-negative.")
  }
  sub <- droplevels(sub[ok, , drop = FALSE])
  if (nrow(sub) == 0L) jaspNg::jasp_validation_error("No valid complete observations.")

  for (fv in facs) {
    if (nlevels(sub[[fv]]) < 2L) {
      fv_disp <- .disp(data, fv)
      jaspNg::jasp_validation_error(
        sprintf("Factor '%s' must have at least 2 levels.", fv_disp),
        option = "factors", variable = fv_disp, code = "min_levels"
      )
    }
  }

  terms_parsed <- jaspNg::jasp_parse_model_terms(
    opts$model_terms, default_factors = facs, include_interactions = TRUE, include_nuisance = TRUE
  )
  if (length(terms_parsed) == 0L) jaspNg::jasp_validation_error("At least one model term is required.")

  # Map to safe short identifiers (D11 token safety for glm & conting::bcct)
  am <- jaspNg::jasp_alias_map(facs, prefix = "f")
  safe_cols <- unname(am$to_safe)
  if (!nzchar(cnt_var)) {
    cnt_df <- .count_factor_combos(sub[, facs, drop = FALSE])
    df_safe <- data.frame(y = as.numeric(cnt_df$freq), stringsAsFactors = FALSE)
    for (fv in facs) df_safe[[am$to_safe[[fv]]]] <- cnt_df[[fv]]
  } else {
    df_safe <- data.frame(y = as.numeric(sub[[cnt_var]]), stringsAsFactors = FALSE)
    for (fv in facs) df_safe[[am$to_safe[[fv]]]] <- sub[[fv]]
  }

  safe_terms <- unique(vapply(terms_parsed, function(tm) {
    sv <- unname(am$to_safe[tm$components])
    paste(sv[!is.na(sv)], collapse = ":")
  }, character(1L)))
  safe_terms <- safe_terms[nzchar(safe_terms)]
  if (length(safe_terms) == 0L) jaspNg::jasp_validation_error("No valid model terms specified.")

  disp_map <- stats::setNames(vapply(facs, function(fv) .disp(data, fv), character(1L)), safe_cols)
  list(df_safe = df_safe, safe_terms = safe_terms, safe_cols = safe_cols, disp_map = disp_map)
}

.loglin_decode_formula <- function(fstr, disp_map) {
  s <- trimws(sub("^[^~]*~", "", as.character(fstr)[1L]))
  parts <- trimws(strsplit(s, "+", fixed = TRUE)[[1L]])
  dec <- vapply(parts, function(p) jaspNg::jasp_format_term(p, data = disp_map, sep = "\u2009\u273b\u2009"), character(1L))
  paste(dec, collapse = " + ")
}

.loglin_coef_formatter <- function(safe_cols, df_safe, disp_map, indexed = FALSE) {
  lookup <- list("(Intercept)" = "(Intercept)")
  for (sf in safe_cols) {
    lvls <- levels(df_safe[[sf]])
    disp <- disp_map[[sf]]
    for (i in seq_along(lvls)) {
      key <- if (isTRUE(indexed)) paste0(sf, i) else paste0(sf, lvls[i])
      lookup[[key]] <- paste0(disp, " = ", lvls[i])
    }
  }
  function(nm) {
    parts <- strsplit(as.character(nm), ":", fixed = TRUE)[[1L]]
    paste(vapply(parts, function(p) lookup[[p]] %||% p, character(1L)), collapse = "*")
  }
}

.loglin_fit_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(df_safe, safe_terms) {
    fml <- jaspNg::jasp_safe_formula(lhs = "y", rhs_terms = safe_terms)
    fit <- stats::glm(fml, family = stats::poisson(), data = df_safe)
    list(anova = stats::anova(fit, test = "Chisq"), coefs = summary(fit)$coefficients)
  }

.bloglin_bcct_impl <- function(df_safe, safe_terms, prior_shape, prior_scale, sampling_method, manual_samples, seed_val) {
  fml <- jaspNg::jasp_safe_formula(lhs = "y", rhs_terms = safe_terms)
  jaspNg::jasp_with_sandbox_guards({
    bcct_obj <- jaspNg::jasp_with_optional_seed(!is.null(seed_val), seed_val, {
      tryCatch(
        conting::bcct(formula = fml, data = df_safe, prior = "SBH", n.sample = 2000L, a = prior_shape, b = prior_scale),
        error = function(e) {
          msg <- conditionMessage(e)
          if (grepl("leading minor of order [0-9]+ is not positive definite", msg)) {
            jaspNg::jasp_validation_error("Numerical error during sampling; simplify model or adjust priors.")
          }
          jaspNg::jasp_validation_error(paste("R package 'conting' error:", msg))
        }
      )
    })
    n_burn <- 2000 * 0.2
    if (identical(sampling_method, "manual")) {
      bcct_obj <- jaspNg::jasp_with_optional_seed(!is.null(seed_val), seed_val, {
        tryCatch(
          conting::bcctu(object = bcct_obj, n.sample = as.integer(manual_samples)),
          error = function(e) jaspNg::jasp_validation_error(paste("R package 'conting' error:", conditionMessage(e)))
        )
      })
      n_burn <- (2000 + as.numeric(manual_samples)) * 0.2
    }
    list(bcct = jaspNg::jasp_strip_model_env(bcct_obj), n_burnin = n_burn)
  }, single_core = TRUE, null_device = TRUE)
}

.bloglin_bcct_step <- jaspNg::jasp_step(cache = "always") %jasp%
  function(df_safe, safe_terms, prior_shape, prior_scale, sampling_method, manual_samples, seed_val) {
    .bloglin_bcct_impl(df_safe, safe_terms, prior_shape, prior_scale, sampling_method, manual_samples, seed_val)
  }

.bloglin_bcct <- function(df_safe, safe_terms, prior_shape, prior_scale, sampling_method, manual_samples, seed_val) {
  if (!is.null(seed_val)) {
    .bloglin_bcct_step(df_safe, safe_terms, prior_shape, prior_scale, sampling_method, manual_samples, seed_val)
  } else {
    .bloglin_bcct_impl(df_safe, safe_terms, prior_shape, prior_scale, sampling_method, manual_samples, NULL)
  }
}

.bloglin_modprobs_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(bcct_res, best_k) {
    jaspNg::jasp_with_sandbox_guards(
      conting::mod_probs(bcct_res$bcct, n.burnin = bcct_res$n_burnin, scale = 0, best = as.integer(best_k)),
      single_core = TRUE, null_device = TRUE
    )
  }

.bloglin_summary_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(bcct_res, cutoff, prob_level) {
    jaspNg::jasp_with_sandbox_guards(
      summary(bcct_res$bcct, n.burnin = bcct_res$n_burnin, cutoff = cutoff, prob.level = prob_level),
      single_core = TRUE, null_device = TRUE
    )
  }

.bloglin_submodel_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(bcct_res, order_no, prob_level) {
    jaspNg::jasp_with_sandbox_guards(
      conting::sub_model(bcct_res$bcct, n.burnin = bcct_res$n_burnin, order = as.integer(order_no), prob.level = prob_level),
      single_core = TRUE, null_device = TRUE
    )
  }

#' Classical Log-Linear Regression (`jaspFrequenciesNg`).
#' @export
RegressionLogLinear <- jaspNg::jasp_analysis(
  "RegressionLogLinear",
  options = RegressionLogLinearOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  if (length(opts$factors) == 0L) {
    report$callout("hint", "Assign at least one Factor to run Log-Linear Regression.",
                   level = "info", title = "Log-Linear Regression")
    return(report)
  }

  prep <- .loglin_prepare_df(data, opts)
  fit_res <- .loglin_fit_step(prep$df_safe, prep$safe_terms)

  anv <- fit_res$anova
  anv_names <- rownames(anv)
  anv_cols <- list(
    jaspNg::jasp_col("name", "", "string"),
    jaspNg::jasp_col("df", "df", "int"),
    jaspNg::jasp_col("dev", "Deviance", "number"),
    jaspNg::jasp_col("res_df", "Residual df", "int"),
    jaspNg::jasp_col("res_dev", "Residual Deviance", "number"),
    jaspNg::jasp_col("p", "p", "pvalue")
  )
  if (isTRUE(opts$vovk_sellke)) {
    anv_cols[[length(anv_cols) + 1L]] <- jaspNg::jasp_col("vovk_sellke", "VS-MPR*", "number")
  }

  anv_rows <- lapply(seq_len(nrow(anv)), function(i) {
    res_dev <- as.numeric(anv[["Resid. Dev"]][i])
    if (abs(res_dev) < 1e-4) res_dev <- 0.0
    if (i == 1L) {
      rr <- list(name = "NULL", df = NULL, dev = NULL,
                 res_df = as.integer(anv[["Resid. Df"]][i]), res_dev = res_dev, p = NULL)
      if (isTRUE(opts$vovk_sellke)) rr$vovk_sellke <- NULL
    } else {
      pv <- as.numeric(anv[["Pr(>Chi)"]][i])
      rr <- list(
        name    = jaspNg::jasp_format_term(anv_names[i], data = prep$disp_map, sep = "\u2009\u273b\u2009"),
        df      = as.integer(anv[["Df"]][i]),
        dev     = as.numeric(anv[["Deviance"]][i]),
        res_df  = as.integer(anv[["Resid. Df"]][i]),
        res_dev = res_dev,
        p       = pv
      )
      if (isTRUE(opts$vovk_sellke)) rr$vovk_sellke <- jaspStatsNg::js_vovk_sellke_mpr(pv)
    }
    rr
  })
  fn_vs <- if (isTRUE(opts$vovk_sellke)) .VS_MPR_FOOTNOTE else NULL
  report$table("anova", "ANOVA", anv_cols, anv_rows, footnotes = fn_vs)

  if (isTRUE(opts$regression_coefficients_estimates)) {
    format_coef <- .loglin_coef_formatter(prep$safe_cols, prep$df_safe, prep$disp_map, indexed = FALSE)
    cm <- fit_res$coefs
    ci_lvl <- opts$regression_coefficients_ci_level
    est <- as.numeric(cm[, "Estimate"]); se <- as.numeric(cm[, "Std. Error"])
    zv  <- as.numeric(cm[, "z value"]);  pv <- as.numeric(cm[, "Pr(>|z|)"])
    crit <- stats::qnorm(1 - (1 - ci_lvl) / 2)
    lo <- est - crit * se; hi <- est + crit * se

    c_cols <- list(
      jaspNg::jasp_col("name", "", "string"),
      jaspNg::jasp_col("coeff", "Estimate", "number"),
      jaspNg::jasp_col("se", "Standard Error", "number")
    )
    if (isTRUE(opts$regression_coefficients_ci)) {
      ov <- sprintf("%g%% Confidence Intervals", 100 * ci_lvl)
      c_cols[[length(c_cols) + 1L]] <- jaspNg::jasp_col("lower", "Lower", "number", overtitle = ov)
      c_cols[[length(c_cols) + 1L]] <- jaspNg::jasp_col("upper", "Upper", "number", overtitle = ov)
    }
    c_cols[[length(c_cols) + 1L]] <- jaspNg::jasp_col("z", "Z", "number")
    c_cols[[length(c_cols) + 1L]] <- jaspNg::jasp_col("p", "p", "pvalue")
    if (isTRUE(opts$vovk_sellke)) {
      c_cols[[length(c_cols) + 1L]] <- jaspNg::jasp_col("vovk_sellke", "VS-MPR*", "number")
    }

    rnms <- rownames(cm)
    c_rows <- lapply(seq_len(nrow(cm)), function(i) {
      rr <- list(name = format_coef(rnms[i]), coeff = est[i], se = se[i])
      if (isTRUE(opts$regression_coefficients_ci)) { rr$lower <- lo[i]; rr$upper <- hi[i] }
      rr$z <- zv[i]; rr$p <- pv[i]
      if (isTRUE(opts$vovk_sellke)) rr$vovk_sellke <- jaspStatsNg::js_vovk_sellke_mpr(pv[i])
      rr
    })
    report$table("coefficients", "Coefficients", c_cols, c_rows, footnotes = fn_vs)
  }

  report
}

#' Bayesian Log-Linear Regression (`jaspFrequenciesNg`).
#' @export
RegressionLogLinearBayesian <- jaspNg::jasp_analysis(
  "RegressionLogLinearBayesian",
  options = RegressionLogLinearBayesianOptions,
  input_mode = "single"
) %jasp% function(data, opts) {
  report <- jaspNg::jasp_report()
  if (length(opts$factors) < 2L) {
    report$callout("hint", "Assign at least two Factors to run Bayesian Log-Linear Regression.",
                   level = "info", title = "Bayesian Log-Linear Regression")
    return(report)
  }

  prep <- .loglin_prepare_df(data, opts)
  if (length(prep$safe_terms) == 1L && !nzchar(opts$count)) {
    jaspNg::jasp_validation_error("At least two factors or terms are required when Counts is not specified.")
  }

  manual_samples <- if (identical(opts$sampling_method, "manual")) as.integer(opts$sampling_method_manual_samples) else NULL
  bcct_res <- .bloglin_bcct(
    prep$df_safe, prep$safe_terms, opts$prior_shape, opts$prior_scale,
    opts$sampling_method, manual_samples, .norm_seed(opts$set_seed, opts$seed)
  )
  mp <- .bloglin_modprobs_step(bcct_res, opts$model_cut_off_best_displayed)

  n_visited <- as.integer(mp$totmodsvisit)
  n_rep <- min(n_visited, as.integer(opts$model_cut_off_best_displayed))
  mod_names <- unname(vapply(as.character(mp$table$model_formula), function(f) {
    .loglin_decode_formula(f, prep$disp_map)
  }, character(1L)))
  post_probs <- if (n_visited == 1L) 1.0 else as.numeric(mp$table$prob.Freq)
  bf10s <- if (n_visited == 1L) 1.0 else post_probs / max(post_probs)

  bf_type <- opts$bayes_factor_type
  bfs_disp <- jaspBayesNg::jb_recode_bf(bf10s, bf_type)

  mc_cols <- list(
    jaspNg::jasp_col("number", "", "int"),
    jaspNg::jasp_col("model", "Models", "string"),
    jaspNg::jasp_col("p_m_data", "P(M|data)", "number"),
    jaspNg::jasp_col("bf", jaspBayesNg::jb_bf_header(bf_type, "twoSided"), "number")
  )
  mc_rows <- lapply(seq_len(n_rep), function(i) {
    list(number = as.integer(i), model = mod_names[i], p_m_data = post_probs[i], bf = bfs_disp[i])
  })
  report$table("model_comparison", "Model Comparison", mc_cols, mc_rows,
               footnotes = sprintf("Total number of models visited = %d", n_visited))

  format_conting_term <- .loglin_coef_formatter(prep$safe_cols, prep$df_safe, prep$disp_map, indexed = TRUE)

  if (isTRUE(opts$regression_coefficients_estimates)) {
    ci_lvl <- opts$regression_coefficients_ci_level
    est_df <- .bloglin_summary_step(bcct_res, opts$model_cut_off_posterior_probability, ci_lvl)$int_stats
    s_cols <- list(
      jaspNg::jasp_col("name", "", "string"),
      jaspNg::jasp_col("post_prob", "P(incl|data)", "number"),
      jaspNg::jasp_col("post_mean", "Mean", "number"),
      jaspNg::jasp_col("post_var", "Variance", "number")
    )
    if (isTRUE(opts$regression_coefficients_ci)) {
      ov <- sprintf("%g%% Credible intervals", 100 * ci_lvl)
      s_cols[[length(s_cols) + 1L]] <- jaspNg::jasp_col("lower_lim", "Lower", "number", overtitle = ov)
      s_cols[[length(s_cols) + 1L]] <- jaspNg::jasp_col("upper_lim", "Upper", "number", overtitle = ov)
    }
    s_rows <- lapply(seq_along(est_df$term), function(i) {
      rr <- list(
        name      = format_conting_term(est_df$term[i]),
        post_prob = as.numeric(est_df$prob[i]),
        post_mean = as.numeric(est_df$post_mean[i]),
        post_var  = as.numeric(est_df$post_var[i])
      )
      if (isTRUE(opts$regression_coefficients_ci)) {
        rr$lower_lim <- as.numeric(est_df$lower[i]); rr$upper_lim <- as.numeric(est_df$upper[i])
      }
      rr
    })
    report$table("posterior_summary", "Posterior Summary Statistics", s_cols, s_rows)
  }

  if (isTRUE(opts$regression_coefficients_submodel)) {
    sub_no <- as.integer(opts$regression_coefficients_submodel_no)
    if (sub_no < 1L || sub_no > n_visited) {
      jaspNg::jasp_validation_error("Submodel specified is not within possible submodels.")
    }
    sub_ci <- opts$regression_coefficients_submodel_ci_level
    sub_sm <- .bloglin_submodel_step(bcct_res, sub_no, sub_ci)
    sub_cols <- list(
      jaspNg::jasp_col("name", "", "string"),
      jaspNg::jasp_col("post_mean", "Mean", "number"),
      jaspNg::jasp_col("post_var", "Variance", "number")
    )
    if (isTRUE(opts$regression_coefficients_submodel_ci)) {
      ov <- sprintf("%.0f%% Credible intervals", 100 * sub_ci)
      sub_cols[[length(sub_cols) + 1L]] <- jaspNg::jasp_col("lower_lim", "Lower", "number", overtitle = ov)
      sub_cols[[length(sub_cols) + 1L]] <- jaspNg::jasp_col("upper_lim", "Upper", "number", overtitle = ov)
    }
    sub_rows <- lapply(seq_along(sub_sm$term), function(i) {
      rr <- list(
        name      = format_conting_term(sub_sm$term[i]),
        post_mean = as.numeric(sub_sm$post_mean[i]),
        post_var  = as.numeric(sub_sm$post_var[i])
      )
      if (isTRUE(opts$regression_coefficients_submodel_ci)) {
        rr$lower_lim <- as.numeric(sub_sm$lower[i]); rr$upper_lim <- as.numeric(sub_sm$upper[i])
      }
      rr
    })
    sub_fns <- c(
      paste("Model formula:", .loglin_decode_formula(as.character(sub_sm$formula)[1L], prep$disp_map)),
      sprintf("Posterior model probability = %.3f", as.numeric(sub_sm$post_prob))
    )
    report$table(
      "submodel_summary",
      sprintf("Posterior Summary Statistics For Submodel %d", sub_no),
      sub_cols, sub_rows, footnotes = sub_fns
    )
  }

  report
}
