# RegressionLogLinear and RegressionLogLinearBayesian (`jaspFrequenciesNg`).

RegressionLogLinearOptions <- jaspNg::jasp_options(
  count                             = jaspNg::opt_var(default = ""),
  factors                           = jaspNg::opt_vars(default = character(0)),
  model_terms                       = jaspNg::opt_list(default = list()),
  regression_coefficients_estimates = jaspNg::opt_bool(default = FALSE),
  regression_coefficients_ci        = jaspNg::opt_bool(default = FALSE),
  regression_coefficients_ci_level  = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  vovk_sellke                       = jaspNg::opt_bool(default = FALSE),
  plot_width                        = jaspNg::opt_int(default = 480L, min = 50L, max = 4000L),
  plot_height                       = jaspNg::opt_int(default = 320L, min = 50L, max = 4000L)
)

RegressionLogLinearBayesianOptions <- jaspNg::jasp_options(
  count                                  = jaspNg::opt_var(default = ""),
  factors                                = jaspNg::opt_vars(default = character(0)),
  bayes_factor_type                      = jaspNg::opt_enum(c("BF10", "BF01", "LogBF10"), default = "BF10"),
  prior_shape                            = jaspNg::opt_number(default = -1.0, min = -1.0),
  prior_scale                            = jaspNg::opt_number(default = 0.0),
  model_cut_off_best_displayed           = jaspNg::opt_int(default = 2L, min = 2L, max = 10000L),
  model_cut_off_posterior_probability    = jaspNg::opt_number(default = 0.1, min = 0.0, max = 0.5),
  model_terms                            = jaspNg::opt_list(default = list()),
  regression_coefficients_estimates      = jaspNg::opt_bool(default = FALSE),
  regression_coefficients_ci             = jaspNg::opt_bool(default = FALSE),
  regression_coefficients_ci_level       = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  regression_coefficients_submodel       = jaspNg::opt_bool(default = FALSE),
  regression_coefficients_submodel_no    = jaspNg::opt_int(default = 1L, min = 1L, max = 10000L),
  regression_coefficients_submodel_ci    = jaspNg::opt_bool(default = FALSE),
  regression_coefficients_submodel_ci_level = jaspNg::opt_number(default = 0.95, min = 0.001, max = 99.99),
  sampling_method                        = jaspNg::opt_enum(c("auto", "manual"), default = "auto"),
  sampling_method_manual_samples         = jaspNg::opt_int(default = 10000L, min = 100L, max = 1000000L),
  set_seed                               = jaspNg::opt_bool(default = FALSE),
  seed                                   = jaspNg::opt_int(default = 1L),
  plot_width                             = jaspNg::opt_int(default = 480L, min = 50L, max = 4000L),
  plot_height                            = jaspNg::opt_int(default = 320L, min = 50L, max = 4000L)
)

.loglin_prepare_df <- function(data, opts, shift_ref_to_last = FALSE) {
  facs <- opts$factors
  cnt_var <- opts$count
  req <- unique(c(facs, if (nzchar(cnt_var)) cnt_var))
  sub <- data$select(req)$to_data_frame()

  ok <- rep(TRUE, nrow(sub))
  for (fv in facs) {
    sub[[fv]] <- .to_factor(sub[[fv]])
    ok <- ok & !is.na(sub[[fv]])
  }
  if (nzchar(cnt_var)) {
    sub[[cnt_var]] <- suppressWarnings(as.numeric(sub[[cnt_var]]))
    ok <- ok & is.finite(sub[[cnt_var]])
    if (any(sub[[cnt_var]][ok] < 0)) {
      jaspNg::jasp_validation_error("Counts must be non-negative.")
    }
  }
  sub <- droplevels(sub[ok, , drop = FALSE])
  if (nrow(sub) == 0L) jaspNg::jasp_validation_error("No valid complete observations.")

  for (fv in facs) {
    if (nlevels(sub[[fv]]) < 2L) {
      fv_disp <- .disp(data, fv)
      jaspNg::jasp_validation_error(
        sprintf("Factor '%s' must have at least 2 levels.", fv_disp),
        option = "factors",
        variable = fv_disp,
        code = "min_levels"
      )
    }
    if (isTRUE(shift_ref_to_last)) {
      lev <- levels(sub[[fv]])
      sub[[fv]] <- factor(sub[[fv]], levels = c(lev[-1L], lev[1L]))
    }
  }

  terms_parsed <- .parse_model_terms(opts$model_terms, default_factors = facs, include_interactions = TRUE)
  if (length(terms_parsed) == 0L) {
    jaspNg::jasp_validation_error("At least one model term is required.")
  }

  # Map to safe short identifiers (D11 token safety for glm & conting::bcct)
  cmap <- .safe_col_map(facs, prefix = "f")
  if (!nzchar(cnt_var)) {
    cnt_df <- plyr::count(sub[, facs, drop = FALSE])
    df_safe <- data.frame(y = as.numeric(cnt_df$freq), stringsAsFactors = FALSE)
    for (fv in facs) df_safe[[cmap$col_to_safe[[fv]]]] <- cnt_df[[fv]]
  } else {
    df_safe <- data.frame(y = as.numeric(sub[[cnt_var]]), stringsAsFactors = FALSE)
    for (fv in facs) df_safe[[cmap$col_to_safe[[fv]]]] <- sub[[fv]]
  }

  safe_terms <- vapply(terms_parsed, function(tm) {
    sv <- unname(cmap$col_to_safe[tm$components])
    sv <- sv[!is.na(sv)]
    paste(sv, collapse = ":")
  }, character(1L))
  safe_terms <- unique(safe_terms[nzchar(safe_terms)])
  if (length(safe_terms) == 0L) {
    jaspNg::jasp_validation_error("No valid model terms specified.")
  }

  disp_map <- stats::setNames(
    vapply(facs, function(fv) .disp(data, fv), character(1L)),
    cmap$safe
  )

  list(
    df_safe    = df_safe,
    safe_terms = safe_terms,
    cmap       = cmap,
    disp_map   = disp_map
  )
}

.loglin_decode_term <- function(term_str, disp_map, sep = "\u2009\u273b\u2009") {
  parts <- trimws(strsplit(as.character(term_str), ":", fixed = TRUE)[[1L]])
  lbls <- vapply(parts, function(p) {
    if (p %in% names(disp_map)) disp_map[[p]] else p
  }, character(1L))
  paste(lbls, collapse = sep)
}

.loglin_decode_formula <- function(fstr, disp_map) {
  s <- trimws(sub("^[^~]*~", "", as.character(fstr)[1L]))
  parts <- trimws(strsplit(s, "+", fixed = TRUE)[[1L]])
  dec <- vapply(parts, function(p) .loglin_decode_term(p, disp_map), character(1L))
  paste(dec, collapse = " + ")
}

.loglin_fit_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(df_safe, safe_terms) {
    fml <- stats::as.formula(paste("y ~", paste(safe_terms, collapse = " + ")))
    fit <- stats::glm(fml, family = stats::poisson(), data = df_safe)
    anv <- stats::anova(fit, test = "Chisq")
    sm  <- summary(fit)$coefficients
    list(anova = anv, coefs = sm)
  }

.strip_bcct_env <- function(obj) {
  obj <- jaspNg::jasp_strip_model_env(obj)
  if (is.list(obj) && !is.null(obj$maximal.mod)) {
    obj$maximal.mod <- jaspNg::jasp_strip_model_env(obj$maximal.mod)
  }
  obj
}

.bloglin_bcct_impl <- function(df_safe, safe_terms, prior_shape, prior_scale, sampling_method, manual_samples, seed_val) {
  fml <- stats::as.formula(paste("y ~", paste(safe_terms, collapse = " + ")))
  run_bcct <- function() {
    tryCatch(
      conting::bcct(
        formula  = fml,
        data     = df_safe,
        prior    = "SBH",
        n.sample = 2000L,
        a        = prior_shape,
        b        = prior_scale
      ),
      error = function(e) {
        msg <- conditionMessage(e)
        if (grepl("leading minor of order [0-9]+ is not positive definite", msg)) {
          jaspNg::jasp_validation_error("Numerical error during sampling; simplify model or adjust priors.")
        }
        jaspNg::jasp_validation_error(paste("R package 'conting' error:", msg))
      }
    )
  }
  bcct_obj <- if (!is.null(seed_val)) jaspNg::jasp_with_seed(seed_val, run_bcct()) else run_bcct()
  n_burn <- 2000 * 0.2
  if (identical(sampling_method, "manual")) {
    run_bcctu <- function() {
      tryCatch(
        conting::bcctu(object = bcct_obj, n.sample = as.integer(manual_samples)),
        error = function(e) jaspNg::jasp_validation_error(paste("R package 'conting' error:", conditionMessage(e)))
      )
    }
    bcct_obj <- if (!is.null(seed_val)) jaspNg::jasp_with_seed(seed_val, run_bcctu()) else run_bcctu()
    n_burn <- (2000 + as.numeric(manual_samples)) * 0.2
  }
  bcct_obj <- .strip_bcct_env(bcct_obj)
  list(bcct = bcct_obj, n_burnin = n_burn)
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
    conting::mod_probs(bcct_res$bcct, n.burnin = bcct_res$n_burnin, scale = 0, best = as.integer(best_k))
  }

.bloglin_summary_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(bcct_res, cutoff, prob_level) {
    summary(bcct_res$bcct, n.burnin = bcct_res$n_burnin, cutoff = cutoff, prob.level = prob_level)
  }

.bloglin_submodel_step <- jaspNg::jasp_step(cache = "auto") %jasp%
  function(bcct_res, order_no, prob_level) {
    conting::sub_model(bcct_res$bcct, n.burnin = bcct_res$n_burnin, order = as.integer(order_no), prob.level = prob_level)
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

  prep <- .loglin_prepare_df(data, opts, shift_ref_to_last = FALSE)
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

  anv_rows <- vector("list", nrow(anv))
  for (i in seq_len(nrow(anv))) {
    res_dev <- as.numeric(anv[["Resid. Dev"]][i])
    if (abs(res_dev) < 1e-4) res_dev <- 0.0
    if (i == 1L) {
      rr <- list(
        name    = "NULL",
        df      = NULL,
        dev     = NULL,
        res_df  = as.integer(anv[["Resid. Df"]][i]),
        res_dev = res_dev,
        p       = NULL
      )
      if (isTRUE(opts$vovk_sellke)) rr$vovk_sellke <- NULL
    } else {
      pv <- as.numeric(anv[["Pr(>Chi)"]][i])
      rr <- list(
        name    = .loglin_decode_term(anv_names[i], prep$disp_map),
        df      = as.integer(anv[["Df"]][i]),
        dev     = as.numeric(anv[["Deviance"]][i]),
        res_df  = as.integer(anv[["Resid. Df"]][i]),
        res_dev = res_dev,
        p       = pv
      )
      if (isTRUE(opts$vovk_sellke)) rr$vovk_sellke <- .vovk_sellke_mpr(pv)
    }
    anv_rows[[i]] <- rr
  }
  fn_vs <- if (isTRUE(opts$vovk_sellke)) {
    .make_fn("* Vovk-Sellke Maximum p-Ratio: 1/(-e p log(p)) for p <= 0.37 (Sellke, Bayarri, & Berger, 2001).")
  } else NULL
  report$table("anova", "ANOVA", anv_cols, anv_rows, footnotes = fn_vs)

  if (isTRUE(opts$regression_coefficients_estimates)) {
    lookup <- list("(Intercept)" = "(Intercept)")
    for (sf in prep$cmap$safe) {
      lvls <- levels(prep$df_safe[[sf]])
      disp <- prep$disp_map[[sf]]
      for (lv in lvls) {
        lookup[[paste0(sf, lv)]] <- paste0(disp, " = ", lv)
      }
    }
    format_coef <- function(nm) {
      parts <- strsplit(nm, ":", fixed = TRUE)[[1L]]
      dec <- vapply(parts, function(p) lookup[[p]] %||% p, character(1L))
      paste(dec, collapse = "*")
    }

    cm <- fit_res$coefs
    ci_lvl <- .norm_ci(opts$regression_coefficients_ci_level)
    alpha <- (1 - ci_lvl) / 2
    est <- as.numeric(cm[, "Estimate"])
    se  <- as.numeric(cm[, "Std. Error"])
    lo  <- est + stats::qnorm(alpha) * se
    hi  <- est + stats::qnorm(1 - alpha) * se
    zv  <- as.numeric(cm[, "z value"])
    pv  <- as.numeric(cm[, "Pr(>|z|)"])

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
    c_rows <- vector("list", nrow(cm))
    for (i in seq_len(nrow(cm))) {
      rr <- list(name = format_coef(rnms[i]), coeff = est[i], se = se[i])
      if (isTRUE(opts$regression_coefficients_ci)) {
        rr$lower <- lo[i]
        rr$upper <- hi[i]
      }
      rr$z <- zv[i]
      rr$p <- pv[i]
      if (isTRUE(opts$vovk_sellke)) rr$vovk_sellke <- .vovk_sellke_mpr(pv[i])
      c_rows[[i]] <- rr
    }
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

  prep <- .loglin_prepare_df(data, opts, shift_ref_to_last = FALSE)
  if (length(prep$safe_terms) == 1L && !nzchar(opts$count)) {
    jaspNg::jasp_validation_error("At least two factors or terms are required when Counts is not specified.")
  }

  manual_samples <- if (identical(opts$sampling_method, "manual")) {
    as.integer(opts$sampling_method_manual_samples)
  } else {
    NULL
  }
  seed_val <- .norm_seed(opts$set_seed, opts$seed)
  bcct_res <- .bloglin_bcct(
    prep$df_safe, prep$safe_terms,
    opts$prior_shape, opts$prior_scale,
    opts$sampling_method, manual_samples,
    seed_val
  )
  mp <- .bloglin_modprobs_step(bcct_res, opts$model_cut_off_best_displayed)

  n_visited <- as.integer(mp$totmodsvisit)
  n_rep <- min(n_visited, as.integer(opts$model_cut_off_best_displayed))
  mod_names <- unname(vapply(as.character(mp$table$model_formula), function(f) {
    .loglin_decode_formula(f, prep$disp_map)
  }, character(1L)))
  if (n_visited == 1L) {
    post_probs <- 1.0
    bf10s <- 1.0
  } else {
    post_probs <- as.numeric(mp$table$prob.Freq)
    bf10s <- post_probs / max(post_probs)
  }

  bf_type <- opts$bayes_factor_type
  bf_lbl  <- .bf_col_label(bf_type, "twoSided")
  bfs_disp <- .recode_bf(bf10s, bf_type)

  mc_cols <- list(
    jaspNg::jasp_col("number", "", "int"),
    jaspNg::jasp_col("model", "Models", "string"),
    jaspNg::jasp_col("p_m_data", "P(M|data)", "number"),
    jaspNg::jasp_col("bf", bf_lbl, "number")
  )
  mc_rows <- lapply(seq_len(n_rep), function(i) {
    list(
      number   = as.integer(i),
      model    = mod_names[i],
      p_m_data = post_probs[i],
      bf       = bfs_disp[i]
    )
  })
  report$table(
    "model_comparison", "Model Comparison", mc_cols, mc_rows,
    footnotes = .make_fn(sprintf("Total number of models visited = %d", n_visited))
  )

  # Lookup table for conting coefficient indexing (original factor levels numbered 1..L; contr.sum drops last level)
  lookup <- list("(Intercept)" = "(Intercept)")
  for (sf in prep$cmap$safe) {
    lvls <- levels(prep$df_safe[[sf]])
    disp <- prep$disp_map[[sf]]
    for (i in seq_along(lvls)) {
      lookup[[paste0(sf, i)]] <- paste0(disp, " = ", lvls[i])
    }
  }
  format_conting_term <- function(nm) {
    parts <- strsplit(as.character(nm), ":", fixed = TRUE)[[1L]]
    dec <- vapply(parts, function(p) lookup[[p]] %||% p, character(1L))
    paste(dec, collapse = "*")
  }

  if (isTRUE(opts$regression_coefficients_estimates)) {
    ci_lvl <- .norm_ci(opts$regression_coefficients_ci_level)
    sm <- .bloglin_summary_step(bcct_res, opts$model_cut_off_posterior_probability, ci_lvl)
    est_df <- sm$int_stats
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
        rr$lower_lim <- as.numeric(est_df$lower[i])
        rr$upper_lim <- as.numeric(est_df$upper[i])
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
    sub_ci <- .norm_ci(opts$regression_coefficients_submodel_ci_level)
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
        rr$lower_lim <- as.numeric(sub_sm$lower[i])
        rr$upper_lim <- as.numeric(sub_sm$upper[i])
      }
      rr
    })
    sub_fml_str <- .loglin_decode_formula(as.character(sub_sm$formula)[1L], prep$disp_map)
    sub_fns <- .make_fn(c(
      paste("Model formula:", sub_fml_str),
      sprintf("Posterior model probability = %.3f", as.numeric(sub_sm$post_prob))
    ))
    report$table(
      "submodel_summary",
      sprintf("Posterior Summary Statistics For Submodel %d", sub_no),
      sub_cols, sub_rows, footnotes = sub_fns
    )
  }

  report
}
