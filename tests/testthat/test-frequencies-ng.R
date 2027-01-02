# Comprehensive 4-layer test suite for `jaspFrequenciesNg` (all 11 analyses).

test_that("Layer 0: jaspFrequenciesNg passes strict jasp_check() against all 11 upstream QML files", {
  warnings <- jaspNg::jasp_check(jaspFrequenciesNg::MODULE, check_qml_options = TRUE)
  expect_equal(warnings, character(0))
})

test_that("Layer 1: 15-case Classic JASP MCP oracle parity across ALL 11 analyses", {
  oracle <- jsonlite::fromJSON(
    testthat::test_path("fixtures/classic_frequencies_oracle.json"),
    simplifyVector = FALSE
  )
  df_debug <- utils::read.csv(testthat::test_path("fixtures/debug.csv"), stringsAsFactors = FALSE)
  df_ab    <- utils::read.csv(testthat::test_path("fixtures/ab_test.csv"), stringsAsFactors = FALSE)
  df_ib    <- utils::read.csv(testthat::test_path("fixtures/informed_binom.csv"), stringsAsFactors = FALSE)

  td <- tempfile("jasp_freq_oracle_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  ds_map <- list(
    "debug.csv"          = jaspNg::jasp_dataset_from_df(df_debug, file.path(td, "debug.arrow")),
    "ab_test.csv"        = jaspNg::jasp_dataset_from_df(df_ab, file.path(td, "ab_test.arrow")),
    "informed_binom.csv" = jaspNg::jasp_dataset_from_df(df_ib, file.path(td, "informed_binom.arrow"))
  )

  num_or_na <- function(x) {
    if (is.null(x) || length(x) == 0L || identical(x, "") || is.list(x)) return(NA_real_)
    suppressWarnings(as.numeric(x))
  }
  expect_num <- function(got, want, tol = 1e-4, info = "") {
    g <- num_or_na(got); w <- num_or_na(want)
    if (is.na(w)) {
      expect_true(is.na(g), info = paste(info, "expected NA, got", format(g)))
    } else {
      expect_equal(g, w, tolerance = tol, info = paste(info, "got", format(g), "want", format(w)))
    }
  }
  run_case <- function(cname) {
    cobj <- oracle$cases[[cname]]
    fn <- jaspFrequenciesNg::MODULE$analyses[[cobj$analysis]]
    ds <- ds_map[[cobj$dataset]]
    res <- jaspNg::jasp_test_run(fn, ds, cobj$options)
    jaspNg::expect_valid_document(res$document)
    list(cobj = cobj, res = res)
  }

  # 1. contingency_2x2
  r1 <- run_case("contingency_2x2")
  t1 <- r1$cobj$tables
  cs1 <- r1$res$table("chisq_1_facGender_facExperim")$rows
  co_cs1 <- t1[["container_facGender_facExperim/collection/container_facGender_facExperim_crossTabChisq"]]$rows[[1L]]
  expect_num(cs1[[1L]]$value, co_cs1[["value[chiSquared]"]], 1e-4, "ct2x2 X2")
  expect_num(cs1[[1L]]$p, co_cs1[["p[chiSquared]"]], 1e-4, "ct2x2 X2 p")
  expect_num(cs1[[1L]]$vovk_sellke, co_cs1[["MPR[chiSquared]"]], 1e-4, "ct2x2 X2 MPR")
  expect_num(cs1[[2L]]$value, co_cs1[["value[chiSquared-cc]"]], 1e-4, "ct2x2 X2-cc")
  expect_num(cs1[[2L]]$p, co_cs1[["p[chiSquared-cc]"]], 1e-4, "ct2x2 X2-cc p")
  expect_num(cs1[[3L]]$value, co_cs1[["value[likelihood]"]], 1e-4, "ct2x2 LR")
  expect_num(cs1[[3L]]$p, co_cs1[["p[likelihood]"]], 1e-4, "ct2x2 LR p")
  expect_num(cs1[[4L]]$value, co_cs1[["value[N]"]], 1e-12, "ct2x2 N")

  or1 <- r1$res$table("odds_1_facGender_facExperim")$rows
  co_or1 <- t1[["container_facGender_facExperim/collection/container_facGender_facExperim_crossTabLogOdds"]]$rows[[1L]]
  expect_num(or1[[1L]]$value, co_or1[["value[oddsRatio]"]], 1e-4, "ct2x2 logOR")
  expect_num(or1[[1L]]$low, co_or1[["low[oddsRatio]"]], 1e-4, "ct2x2 logOR lo")
  expect_num(or1[[1L]]$up, co_or1[["up[oddsRatio]"]], 1e-4, "ct2x2 logOR hi")
  expect_num(or1[[2L]]$value, co_or1[["value[FisherTest]"]], 1e-4, "ct2x2 Fisher OR")
  expect_num(or1[[2L]]$p, co_or1[["p[FisherTest]"]], 1e-4, "ct2x2 Fisher p")

  nom1 <- r1$res$table("nominal_1_facGender_facExperim")$rows
  co_nom1 <- t1[["container_facGender_facExperim/collection/container_facGender_facExperim_crossTabNominal"]]$rows[[1L]]
  expect_num(nom1[[1L]]$value, co_nom1[["value[ContCoef]"]], 1e-4, "ct2x2 ContCoef")
  expect_num(nom1[[2L]]$value, co_nom1[["value[PhiCoef]"]], 1e-4, "ct2x2 Phi")
  expect_num(nom1[[3L]]$value, co_nom1[["value[CramerV]"]], 1e-4, "ct2x2 CramerV")

  gam1 <- r1$res$table("gamma_1_facGender_facExperim")$rows[[1L]]
  co_gam1 <- t1[["container_facGender_facExperim/collection/container_facGender_facExperim_crossTabGamma"]]$rows[[1L]]
  expect_num(gam1$gamma, co_gam1[["value[gammaCoef]"]], 1e-4, "ct2x2 Gamma")
  expect_num(gam1$se, co_gam1[["Sigma[gammaCoef]"]], 1e-4, "ct2x2 Gamma SE")
  expect_num(gam1$low, co_gam1[["low[gammaCoef]"]], 1e-4, "ct2x2 Gamma lo")
  expect_num(gam1$up, co_gam1[["up[gammaCoef]"]], 1e-4, "ct2x2 Gamma hi")

  kt1 <- r1$res$table("kendall_1_facGender_facExperim")$rows[[1L]]
  co_kt1 <- t1[["container_facGender_facExperim/collection/container_facGender_facExperim_crossTabKendallTau"]]$rows[[1L]]
  expect_num(kt1$value, co_kt1[["value[kTauB]"]], 1e-4, "ct2x2 tau-b")
  expect_num(kt1$z, co_kt1[["statistic[kTauB]"]], 1e-4, "ct2x2 tau-b Z")
  expect_num(kt1$p, co_kt1[["p[kTauB]"]], 1e-4, "ct2x2 tau-b p")

  # Main cell counts check
  m1 <- r1$res$table("main_1_facGender_facExperim")$rows
  expect_num(m1[[1L]]$c_1, 29, 1e-12, "ct2x2 f control count")
  expect_num(m1[[1L]]$c_2, 21, 1e-12, "ct2x2 f exp count")
  expect_num(m1[[2L]]$c_1, 25, 1e-12, "ct2x2 f control expected")

  # 2. contingency_2x5
  r2 <- run_case("contingency_2x5")
  t2 <- r2$cobj$tables
  cs2 <- r2$res$table("chisq_1_facGender_facFive")$rows
  co_cs2 <- t2[["container_facGender_facFive/collection/container_facGender_facFive_crossTabChisq"]]$rows[[1L]]
  expect_num(cs2[[1L]]$value, co_cs2[["value[chiSquared]"]], 1e-4, "ct2x5 X2")
  expect_num(cs2[[1L]]$df, co_cs2[["df[chiSquared]"]], 1e-12, "ct2x5 df")
  expect_num(cs2[[1L]]$p, co_cs2[["p[chiSquared]"]], 1e-4, "ct2x5 X2 p")
  expect_num(cs2[[2L]]$value, co_cs2[["value[likelihood]"]], 1e-4, "ct2x5 LR")
  nom2 <- r2$res$table("nominal_1_facGender_facFive")$rows
  co_nom2 <- t2[["container_facGender_facFive/collection/container_facGender_facFive_crossTabNominal"]]$rows[[1L]]
  expect_num(nom2[[1L]]$value, co_nom2[["value[ContCoef]"]], 1e-4, "ct2x5 ContCoef")
  expect_true(identical(nom2[[2L]]$value, "NaN"))
  expect_num(nom2[[3L]]$value, co_nom2[["value[CramerV]"]], 1e-4, "ct2x5 CramerV")

  # 3. loglinear_classical
  r3 <- run_case("loglinear_classical")
  t3 <- r3$cobj$tables
  anv3 <- r3$res$table("anova")$rows
  co_anv3 <- t3[["AnovaTable"]]$rows
  expect_equal(length(anv3), length(co_anv3))
  for (i in seq_along(co_anv3)) {
    expect_num(anv3[[i]]$dev, co_anv3[[i]]$dev, 1e-4, paste("ll anova dev", i))
    expect_num(anv3[[i]]$res_df, co_anv3[[i]]$resDf, 1e-12, paste("ll anova resDf", i))
    expect_num(anv3[[i]]$res_dev, co_anv3[[i]]$resDev, 1e-4, paste("ll anova resDev", i))
    expect_num(anv3[[i]]$p, co_anv3[[i]]$p, 1e-4, paste("ll anova p", i))
  }
  cf3 <- r3$res$table("coefficients")$rows
  co_cf3 <- t3[["CoefficientsTable"]]$rows
  expect_equal(length(cf3), length(co_cf3))
  for (i in seq_along(co_cf3)) {
    expect_identical(cf3[[i]]$name, co_cf3[[i]]$name)
    expect_num(cf3[[i]]$coeff, co_cf3[[i]]$Coeff, 1e-4, paste("ll coef", i))
    expect_num(cf3[[i]]$se, co_cf3[[i]]$SE, 1e-4, paste("ll se", i))
    expect_num(cf3[[i]]$lower, co_cf3[[i]]$Lower, 1e-4, paste("ll lo", i))
    expect_num(cf3[[i]]$upper, co_cf3[[i]]$Upper, 1e-4, paste("ll hi", i))
    expect_num(cf3[[i]]$z, co_cf3[[i]]$Z, 1e-4, paste("ll z", i))
    expect_num(cf3[[i]]$p, co_cf3[[i]]$p, 1e-4, paste("ll p", i))
  }

  # 4. contingency_bayesian
  r4 <- run_case("contingency_bayesian")
  t4 <- r4$cobj$tables
  bf4 <- r4$res$table("bf_1_facGender_facExperim")$rows
  co_bf4 <- t4[["container_facGender_facExperim/collection/container_facGender_facExperim_contTabBasBF"]]$rows[[1L]]
  expect_num(bf4[[1L]]$value, co_bf4[["value[BF]"]], 1e-4, "bct indep BF10")
  cv4 <- r4$res$table("cramers_v_1_facGender_facExperim")$rows[[1L]]
  co_cv4 <- t4[["container_facGender_facExperim/collection/container_facGender_facExperim_contTabBasCramersV"]]$rows[[1L]]
  expect_num(cv4$value, co_cv4[["value[CramerV]"]], 1e-3, "bct indep CramerV")
  expect_num(cv4$up, co_cv4[["up[CramerV]"]], 5e-3, "bct indep CramerV up")
  or4 <- r4$res$table("log_odds_1_facGender_facExperim")$rows[[1L]]
  co_or4 <- t4[["container_facGender_facExperim/collection/container_facGender_facExperim_contTabBasLogOdds"]]$rows[[1L]]
  expect_num(or4$value, co_or4[["value[oddsRatio]"]], 5e-3, "bct indep logOR")
  expect_num(or4$low, co_or4[["low[oddsRatio]"]], 5e-3, "bct indep logOR lo")
  expect_num(or4$up, co_or4[["up[oddsRatio]"]], 5e-3, "bct indep logOR hi")

  # 5. contingency_bayesian_poisson
  r5 <- run_case("contingency_bayesian_poisson")
  t5 <- r5$cobj$tables
  bf5 <- r5$res$table("bf_1_facGender_facExperim")$rows
  co_bf5 <- t5[["container_facGender_facExperim/collection/container_facGender_facExperim_contTabBasBF"]]$rows[[1L]]
  expect_num(bf5[[1L]]$value, co_bf5[["value[BF]"]], 1e-4, "bct poisson BF10")
  cv5 <- r5$res$table("cramers_v_1_facGender_facExperim")$rows[[1L]]
  co_cv5 <- t5[["container_facGender_facExperim/collection/container_facGender_facExperim_contTabBasCramersV"]]$rows[[1L]]
  expect_num(cv5$value, co_cv5[["value[CramerV]"]], 5e-3, "bct poisson CramerV")
  or5 <- r5$res$table("log_odds_1_facGender_facExperim")$rows[[1L]]
  co_or5 <- t5[["container_facGender_facExperim/collection/container_facGender_facExperim_contTabBasLogOdds"]]$rows[[1L]]
  expect_num(or5$value, co_or5[["value[oddsRatio]"]], 5e-3, "bct poisson logOR")

  # 6. loglinear_bayesian (conting RJ-MCMC; R462 unshifted contr.sum & n.burnin = 400)
  r6 <- run_case("loglinear_bayesian")
  t6 <- r6$cobj$tables
  mc6 <- r6$res$table("model_comparison")$rows
  co_mc6 <- t6[["Container/collection/Container_MainTable"]]$rows
  expect_equal(length(mc6), length(co_mc6))
  expect_identical(mc6[[1L]]$model, co_mc6[[1L]]$model)
  expect_identical(mc6[[2L]]$model, co_mc6[[2L]]$model)
  expect_num(mc6[[1L]]$p_m_data, 0.51, 1e-4, "bll pMdata 1 (n.burnin=400)")
  expect_num(mc6[[2L]]$p_m_data, 0.49, 1e-4, "bll pMdata 2 (n.burnin=400)")
  expect_num(mc6[[1L]]$bf, 1.0, 1e-12, "bll bf 1")
  expect_num(mc6[[2L]]$bf, 0.49 / 0.51, 1e-4, "bll bf 2")
  ps6 <- r6$res$table("posterior_summary")$rows
  co_ps6 <- t6[["Container/collection/Container_SummaryTable"]]$rows
  expect_equal(length(ps6), length(co_ps6))
  expect_identical(vapply(ps6, `[[`, character(1L), "name"),
                   c("(Intercept)", "facGender = f", "facExperim = control",
                     "facGender = f*facExperim = control"))
  for (i in seq_along(co_ps6)) {
    expect_num(ps6[[i]]$post_prob, co_ps6[[i]]$post_prob, 1e-4, paste("bll post_prob", i))
    expect_num(ps6[[i]]$post_mean, co_ps6[[i]]$post_mean, 1e-4, paste("bll post_mean", i))
  }
  ss6 <- r6$res$table("submodel_summary")$rows
  co_ss6 <- t6[["Container/collection/Container_SubSummaryTable"]]$rows
  expect_identical(vapply(ss6, `[[`, character(1L), "name"),
                   c("(Intercept)", "facGender = f", "facExperim = control",
                     "facGender = f*facExperim = control"))
  for (i in seq_along(co_ss6)) {
    expect_num(ss6[[i]]$post_mean, co_ss6[[i]]$post_mean, 1e-4, paste("bll sub mean", i))
  }

  # 7. binomial_classical
  r7 <- run_case("binomial_classical")
  nt7 <- r7$res$table("binomial")$rows
  co7 <- r7$cobj$tables[["binomialTable"]]$rows
  expect_equal(length(nt7), length(co7))
  for (i in seq_along(co7)) {
    expect_identical(nt7[[i]]$variable, co7[[i]]$variable)
    expect_identical(nt7[[i]]$level, co7[[i]]$level)
    expect_num(nt7[[i]]$counts, co7[[i]]$counts, 1e-12, paste("binom cnt", i))
    expect_num(nt7[[i]]$p, co7[[i]]$p, 1e-4, paste("binom p", i))
    expect_num(nt7[[i]]$vovk_sellke, co7[[i]]$vovkSellke, 1e-4, paste("binom MPR", i))
    expect_num(nt7[[i]]$lower_ci, co7[[i]]$lowerCI, 1e-4, paste("binom lo", i))
    expect_num(nt7[[i]]$upper_ci, co7[[i]]$upperCI, 1e-4, paste("binom hi", i))
  }

  # 8. multinomial_equal
  r8 <- run_case("multinomial_equal")
  nt8_m <- r8$res$table("multinomial")$rows[[1L]]
  co8_m <- r8$cobj$tables[["chisqTable"]]$rows[[1L]]
  expect_num(nt8_m$chisquare, co8_m$chisquare, 1e-4, "mult eq chi2")
  expect_num(nt8_m$df, co8_m$df, 1e-12, "mult eq df")
  expect_num(nt8_m$p, co8_m$p, 1e-4, "mult eq p")
  nt8_d <- r8$res$table("descriptives")$rows
  co8_d <- r8$cobj$tables[["descriptivesTable"]]$rows
  for (i in seq_along(co8_d)) {
    expect_num(nt8_d[[i]]$observed, co8_d[[i]]$observed, 1e-12, paste("mult eq obs", i))
    expect_num(nt8_d[[i]]$exp_1, co8_d[[i]]$expected, 1e-4, paste("mult eq exp", i))
    expect_num(nt8_d[[i]]$lower_ci, co8_d[[i]]$lowerCI, 1e-4, paste("mult eq lo", i))
    expect_num(nt8_d[[i]]$upper_ci, co8_d[[i]]$upperCI, 1e-4, paste("mult eq hi", i))
  }

  # 9. multinomial_expected
  r9 <- run_case("multinomial_expected")
  nt9_m <- r9$res$table("multinomial")$rows[[1L]]
  co9_m <- r9$cobj$tables[["chisqTable"]]$rows[[1L]]
  expect_identical(nt9_m$case, co9_m$case)
  expect_num(nt9_m$chisquare, co9_m$chisquare, 1e-4, "mult exp chi2")
  expect_num(nt9_m$p, co9_m$p, 1e-4, "mult exp p")
  expect_num(nt9_m$vovk_sellke, co9_m$vovkSellke, 1e-4, "mult exp MPR")
  nt9_d <- r9$res$table("descriptives")$rows
  co9_d <- r9$cobj$tables[["descriptivesTable"]]$rows
  for (i in seq_along(co9_d)) {
    expect_num(nt9_d[[i]]$exp_1, co9_d[[i]]$expected, 1e-4, paste("mult exp expected", i))
  }

  # 10. binomial_bayesian
  r10 <- run_case("binomial_bayesian")
  nt10 <- r10$res$table("binomial")$rows
  co10 <- r10$cobj$tables[["binomTable"]]$rows
  expect_equal(length(nt10), length(co10))
  for (i in seq_along(co10)) {
    expect_num(nt10[[i]]$bf, co10[[i]]$BF10, 1e-4, paste("bbinom BF10", i))
  }

  # 11. multinomial_bayesian
  r11 <- run_case("multinomial_bayesian")
  nt11_m <- r11$res$table("multinomial")$rows[[1L]]
  co11_m <- r11$cobj$tables[["multinomialTable"]]$rows[[1L]]
  expect_num(nt11_m$bf, co11_m$BF, 1e-4, "bmult BF10")
  nt11_d <- r11$res$table("descriptives")$rows
  co11_d <- r11$cobj$tables[["multinomialDescriptivesTable"]]$rows
  for (i in seq_along(co11_d)) {
    expect_num(nt11_d[[i]]$lower_ci, co11_d[[i]]$lowerCI, 1e-4, paste("bmult lo", i))
    expect_num(nt11_d[[i]]$upper_ci, co11_d[[i]]$upperCI, 1e-4, paste("bmult hi", i))
  }

  # 12. informed_multinomial_bayes
  r12 <- run_case("informed_multinomial_bayes")
  nt12_s <- r12$res$table("summary")$rows
  co12_s <- r12$cobj$tables[["summaryTable"]]$rows
  expect_equal(length(nt12_s), length(co12_s))
  for (i in seq_along(co12_s)) {
    expect_identical(nt12_s[[i]]$model, co12_s[[i]]$model)
    expect_num(nt12_s[[i]]$marglik, co12_s[[i]]$marglik, 1e-4, paste("infm1 logml", i))
    expect_num(nt12_s[[i]]$prior_prob, co12_s[[i]]$priorProb, 1e-4, paste("infm1 pM", i))
    expect_num(nt12_s[[i]]$post_prob, co12_s[[i]]$postProb, 1e-4, paste("infm1 pMdata", i))
    expect_num(nt12_s[[i]]$bf_inclusion, co12_s[[i]]$bfInclusion, 1e-4, paste("infm1 BFincl", i))
    expect_num(nt12_s[[i]]$bf, co12_s[[i]]$bf, 1e-4, paste("infm1 bf", i))
  }

  # 13. informed_multinomial_eq_ineq
  r13 <- run_case("informed_multinomial_eq_ineq")
  nt13_s <- r13$res$table("summary")$rows
  co13_s <- r13$cobj$tables[["summaryTable"]]$rows
  for (i in seq_along(co13_s)) {
    expect_num(nt13_s[[i]]$marglik, co13_s[[i]]$marglik, 1e-4, paste("infm2 logml", i))
    expect_num(nt13_s[[i]]$post_prob, co13_s[[i]]$postProb, 1e-4, paste("infm2 pMdata", i))
    expect_num(nt13_s[[i]]$bf, co13_s[[i]]$bf, 1e-4, paste("infm2 bf", i))
  }

  # 14. ab_test_bayesian
  r14 <- run_case("ab_test_bayesian")
  nt14_m <- r14$res$table("ab_test")$rows
  co14_m <- r14$cobj$tables[["abTestBayesianTable"]]$rows
  expect_equal(length(nt14_m), length(co14_m))
  for (i in seq_along(co14_m)) {
    expect_identical(nt14_m[[i]]$models, co14_m[[i]]$Models)
    expect_num(nt14_m[[i]]$prior_prob, co14_m[[i]]$prior_prob, 1e-4, paste("ab pM", i))
    expect_num(nt14_m[[i]]$post_prob, co14_m[[i]]$post_prob, 5e-3, paste("ab pMdata", i))
    expect_num(nt14_m$bf %||% nt14_m[[i]]$bf, co14_m[[i]]$BF, 5e-2, paste("ab bf", i))
  }
  nt14_d <- r14$res$table("descriptives")$rows
  co14_d <- r14$cobj$tables[["abTestDescriptivesTable"]]$rows
  for (i in seq_along(co14_d)) {
    expect_num(nt14_d[[i]]$counts, co14_d[[i]]$counts, 1e-12, paste("ab cnt", i))
    expect_num(nt14_d[[i]]$total, co14_d[[i]]$total, 1e-12, paste("ab tot", i))
    expect_num(nt14_d[[i]]$proportion, co14_d[[i]]$proportion, 1e-6, paste("ab prop", i))
  }

  # 15. informed_binomial_bayes
  r15 <- run_case("informed_binomial_bayes")
  nt15_s <- r15$res$table("summary")$rows
  co15_s <- r15$cobj$tables[["summaryTable"]]$rows
  for (i in seq_along(co15_s)) {
    expect_identical(nt15_s[[i]]$model, co15_s[[i]]$model)
    expect_num(nt15_s[[i]]$marglik, co15_s[[i]]$marglik, 1e-4, paste("infb logml", i))
    expect_num(nt15_s[[i]]$post_prob, co15_s[[i]]$postProb, 1e-4, paste("infb pMdata", i))
    expect_num(nt15_s[[i]]$bf, co15_s[[i]]$bf, 1e-2, paste("infb bf", i))
  }
  nt15_d <- r15$res$table("descriptives")$rows
  co15_d <- r15$cobj$tables[["descriptivesTable"]]$rows
  for (i in seq_along(co15_d)) {
    expect_num(nt15_d[[i]]$observed, co15_d[[i]]$observed, 1e-12, paste("infb obs", i))
    expect_num(nt15_d[[i]]$size, co15_d[[i]]$size, 1e-12, paste("infb size", i))
  }
})

test_that("Layer 2: Step DAG & CAS hits across display/CI/BF/plot toggles", {
  df_debug <- utils::read.csv(testthat::test_path("fixtures/debug.csv"), stringsAsFactors = FALSE)
  df_ab    <- utils::read.csv(testthat::test_path("fixtures/ab_test.csv"), stringsAsFactors = FALSE)
  td <- tempfile("jasp_freq_cas_")
  dir.create(td)
  on.exit(unlink(td, recursive = TRUE), add = TRUE)

  ds_debug <- jaspNg::jasp_dataset_from_df(df_debug, file.path(td, "debug.arrow"))
  ds_ab    <- jaspNg::jasp_dataset_from_df(df_ab, file.path(td, "ab.arrow"))
  cas      <- jaspNg::jasp_local_disk_cas(file.path(td, "cas"))

  # 1. BinomialTestBayesian CAS hit on BF type & plot toggle
  bb1 <- list(variables = list("facGender", "contBinom"), testValue = "0.5", priorA = "1", priorB = "1",
              bayesFactorType = "BF10", priorPosteriorPlot = FALSE)
  r_bb_cold <- jaspNg::jasp_run_analysis(jaspFrequenciesNg::BinomialTestBayesian, ds_debug, bb1,
                                         cache = cas, cas_threshold_ms = 0)
  expect_gte(r_bb_cold$stats$misses_persisted, 3L)
  bb2 <- bb1
  bb2$bayesFactorType <- "LogBF10"
  bb2$priorPosteriorPlot <- TRUE
  bb2$descriptivesPlot <- TRUE
  r_bb_warm <- jaspNg::jasp_run_analysis(jaspFrequenciesNg::BinomialTestBayesian, ds_debug, bb2,
                                         cache = cas, cas_threshold_ms = 0)
  expect_gte(r_bb_warm$stats$hits, 4L)

  # 2. ABTestBayesian CAS hit on BF order/type & descriptives toggle
  ab1 <- list(y1 = "y1", n1 = "n1", y2 = "y2", n2 = "n2", samples = 2000L, setSeed = TRUE, seed = 1L,
              bayesFactorType = "BF10", bayesFactorOrder = "bestModelTop", descriptivesTable = TRUE)
  r_ab_cold <- jaspNg::jasp_run_analysis(jaspFrequenciesNg::ABTestBayesian, ds_ab, ab1,
                                         cache = cas, cas_threshold_ms = 0)
  expect_gte(r_ab_cold$stats$misses_persisted, 1L)
  ab2 <- ab1
  ab2$bayesFactorType <- "BF01"
  ab2$bayesFactorOrder <- "nullModelTop"
  ab2$descriptivesTable <- FALSE
  r_ab_warm <- jaspNg::jasp_run_analysis(jaspFrequenciesNg::ABTestBayesian, ds_ab, ab2,
                                         cache = cas, cas_threshold_ms = 0)
  expect_gte(r_ab_warm$stats$hits, 1L)

  # 3. InformedMultinomialTestBayesian CAS hit on BF type / comparison / plot toggles
  im1 <- list(
    factor = "facFive", mcmcBurnin = 100L, mcmcSamples = 400L, bridgeSamples = 500L,
    setSeed = TRUE, seed = 1L,
    models = list(list(modelName = "Model 1", syntax = "1 < 2 < 3 < 4 < 5")),
    priorCounts = list(list(levels = c("1", "2", "3", "4", "5"), name = "data 1", values = c(1, 1, 1, 1, 1))),
    priorModelProbability = list(list(levels = c("Null", "Encompassing", "Model 1"), name = "data 1", values = c("1", "1", "1"))),
    bayesFactorType = "BF10", bfComparison = "Null", descriptivesTable = TRUE
  )
  r_im_cold <- jaspNg::jasp_run_analysis(jaspFrequenciesNg::InformedMultinomialTestBayesian, ds_debug, im1,
                                         cache = cas, cas_threshold_ms = 0)
  expect_gte(r_im_cold$stats$misses_persisted, 2L)
  im2 <- im1
  im2$bayesFactorType <- "BF01"
  im2$bfComparison <- "encompassing"
  im2$posteriorPlot <- TRUE
  im2$descriptivesPlot <- TRUE
  r_im_warm <- jaspNg::jasp_run_analysis(jaspFrequenciesNg::InformedMultinomialTestBayesian, ds_debug, im2,
                                         cache = cas, cas_threshold_ms = 0)
  expect_gte(r_im_warm$stats$hits, 2L)

  # 4. RegressionLogLinearBayesian CAS hit on BF type / CI toggle
  bl1 <- list(
    factors = list("facGender", "facExperim"),
    modelTerms = list(list(components = list("facGender")), list(components = list("facExperim")),
                      list(components = list("facGender", "facExperim"))),
    setSeed = TRUE, seed = 1L, bayesFactorType = "BF10",
    regressionCoefficientsEstimates = TRUE, regressionCoefficientsCi = TRUE
  )
  r_bl_cold <- jaspNg::jasp_run_analysis(jaspFrequenciesNg::RegressionLogLinearBayesian, ds_debug, bl1,
                                         cache = cas, cas_threshold_ms = 0)
  expect_gte(r_bl_cold$stats$misses_persisted, 3L)
  bl2 <- bl1
  bl2$bayesFactorType <- "LogBF10"
  bl2$regressionCoefficientsCi <- FALSE
  r_bl_warm <- jaspNg::jasp_run_analysis(jaspFrequenciesNg::RegressionLogLinearBayesian, ds_debug, bl2,
                                         cache = cas, cas_threshold_ms = 0)
  expect_gte(r_bl_warm$stats$hits, 2L)
})

test_that("Layer 3: D11 _end encoded dataset, QML envelopes, numeric-level factors, and ALL plot variants", {
  df_debug <- utils::read.csv(testthat::test_path("fixtures/debug.csv"), stringsAsFactors = FALSE)
  df_ab    <- utils::read.csv(testthat::test_path("fixtures/ab_test.csv"), stringsAsFactors = FALSE)
  df_ib    <- utils::read.csv(testthat::test_path("fixtures/informed_binom.csv"), stringsAsFactors = FALSE)

  enc_df <- data.frame(
    "Group (α)"         = df_debug$facGender,
    "Arm / Condition"   = df_debug$facExperim,
    "Binary Flag (0/1)" = df_debug$contBinom,
    "Rating [1..5]"     = df_debug$facFive,
    check.names         = FALSE,
    stringsAsFactors    = FALSE
  )

  # 1. BinomialTest & BinomialTestBayesian (with plots: twoSided & greater)
  r_b1 <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::BinomialTest, enc_df,
    list(variables = list(types = list("nominal", "nominal"), value = list("Group (α)", "Binary Flag (0/1)")),
         ci = TRUE, vovkSellke = TRUE, descriptivesPlot = TRUE),
    encoded = TRUE
  )
  expect_true(any(grepl("^plots/descriptives_", r_b1$node_ids)))

  r_bb1 <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::BinomialTestBayesian, enc_df,
    list(variables = list(types = list("nominal"), value = list("Binary Flag (0/1)")),
         alternative = "greater", testValue = "1/2",
         priorPosteriorPlot = TRUE, bfSequentialPlot = TRUE, descriptivesPlot = TRUE),
    encoded = TRUE
  )
  expect_true(any(grepl("^plots/prior_post_", r_bb1$node_ids)))
  expect_true(any(grepl("^plots/sequential_", r_bb1$node_ids)))
  expect_true(any(grepl("^plots/descriptives_", r_bb1$node_ids)))

  # 2. MultinomialTest & MultinomialTestBayesian (counts & proportions plots)
  r_m1 <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::MultinomialTest, enc_df,
    list(factor = list(types = list("nominal"), value = "Rating [1..5]"),
         descriptivesTable = TRUE, descriptivesTableCi = TRUE, descriptivesType = "proportions",
         descriptivesPlot = TRUE),
    encoded = TRUE
  )
  expect_true("plots/descriptives" %in% r_m1$node_ids)

  r_mb1 <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::MultinomialTestBayesian, enc_df,
    list(factor = list(types = list("nominal"), value = "Rating [1..5]"),
         descriptivesTable = TRUE, descriptivesTableCi = TRUE, descriptivesPlot = TRUE),
    encoded = TRUE
  )
  expect_true("plots/descriptives" %in% r_mb1$node_ids)

  # 3. ContingencyTables (layers + residuals + extra association measures) & ContingencyTablesBayesian (all plots)
  r_ct1 <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::ContingencyTables, enc_df,
    list(
      rows = list(types = list("nominal"), value = list("Group (α)")),
      columns = list(types = list("nominal"), value = list("Binary Flag (0/1)")),
      layers = list(list(name = "Layer 1", variables = list("Arm / Condition"))),
      chiSquared = TRUE, chiSquaredContinuityCorrection = TRUE, likelihoodRatio = TRUE,
      oddsRatio = TRUE, contingencyCoefficient = TRUE, phiAndCramersV = TRUE,
      lambda = TRUE, uncertaintyCoefficient = TRUE, gamma = TRUE,
      somersD = TRUE, kendallsTauB = TRUE, kendallsTauC = TRUE,
      byIntervalEta = TRUE, cochranAndMantel = TRUE,
      countsObserved = TRUE, countsExpected = TRUE,
      residualsUnstandardized = TRUE, residualsPearson = TRUE, residualsStandardized = TRUE,
      percentagesRow = TRUE, percentagesColumn = TRUE, percentagesTotal = TRUE
    ),
    encoded = TRUE
  )
  expect_true(any(grepl("^mantel_1_", r_ct1$node_ids)))

  r_ctb1 <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::ContingencyTablesBayesian, enc_df,
    list(
      rows = list(types = list("nominal"), value = list("Group (α)")),
      columns = list(types = list("nominal"), value = list("Binary Flag (0/1)")),
      oddsRatio = TRUE, cramersV = TRUE,
      posteriorOddsRatioPlot = TRUE, cramersVPlot = TRUE,
      setSeed = TRUE, seed = 1L
    ),
    encoded = TRUE
  )
  expect_true(any(grepl("^plots/log_or_", r_ctb1$node_ids)))
  expect_true(any(grepl("^plots/cramers_v_", r_ctb1$node_ids)))

  # 4. RegressionLogLinear & RegressionLogLinearBayesian on numeric-level factor + D11 _end columns
  r_ll <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::RegressionLogLinear, enc_df,
    list(
      factors = list(types = list("nominal", "nominal"), value = list("Group (α)", "Binary Flag (0/1)")),
      modelTerms = list(
        list(components = list("Group (α)")),
        list(components = list("Binary Flag (0/1)")),
        list(components = list("Group (α)", "Binary Flag (0/1)"))
      ),
      regressionCoefficientsEstimates = TRUE,
      regressionCoefficientsCi = TRUE,
      vovkSellke = TRUE
    ),
    encoded = TRUE
  )
  ll_cnames <- vapply(r_ll$table("coefficients")$rows, `[[`, character(1L), "name")
  expect_true(any(grepl("Binary Flag \\(0/1\\) = 1", ll_cnames)))

  r_bll <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::RegressionLogLinearBayesian, enc_df,
    list(
      factors = list(types = list("nominal", "nominal"), value = list("Group (α)", "Binary Flag (0/1)")),
      modelTerms = list(
        list(components = list("Group (α)")),
        list(components = list("Binary Flag (0/1)")),
        list(components = list("Group (α)", "Binary Flag (0/1)"))
      ),
      regressionCoefficientsEstimates = TRUE,
      regressionCoefficientsCi = TRUE,
      regressionCoefficientsSubmodel = TRUE,
      setSeed = TRUE, seed = 1L
    ),
    encoded = TRUE
  )
  bll_cnames <- vapply(r_bll$table("posterior_summary")$rows, `[[`, character(1L), "name")
  expect_true(any(grepl("Binary Flag \\(0/1\\) = [01]", bll_cnames)))

  # 5. ABTestBayesian (all 4 plots, including p1P2 & heatmap)
  enc_ab <- data.frame(
    "Succ (1)" = df_ab$y1,
    "N (1)"    = df_ab$n1,
    "Succ (2)" = df_ab$y2,
    "N (2)"    = df_ab$n2,
    check.names = FALSE
  )
  r_ab_p1 <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::ABTestBayesian, enc_ab,
    list(y1 = "Succ (1)", n1 = "N (1)", y2 = "Succ (2)", n2 = "N (2)",
         samples = 2000L, setSeed = TRUE, seed = 1L,
         descriptivesTable = TRUE,
         priorPosteriorPlot = TRUE, priorPosteriorPlotType = "logOddsRatio",
         priorPlot = TRUE, priorPlotType = "p1P2",
         bfSequentialPlot = TRUE, bfRobustnessPlot = TRUE,
         bfRobustnessPlotStepsPriorMean = 3L, bfRobustnessPlotStepsPriorSd = 3L),
    encoded = TRUE
  )
  expect_true(all(c("plots/prior_posterior", "plots/prior", "plots/sequential", "plots/robustness") %in% r_ab_p1$node_ids))

  r_ab_p2 <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::ABTestBayesian, enc_ab,
    list(y1 = "Succ (1)", n1 = "N (1)", y2 = "Succ (2)", n2 = "N (2)",
         samples = 2000L, setSeed = TRUE, seed = 1L,
         priorPosteriorPlot = TRUE, priorPosteriorPlotType = "p1P2",
         priorPlot = TRUE, priorPlotType = "oddsRatio"),
    encoded = TRUE
  )
  expect_true(all(c("plots/prior_posterior", "plots/prior") %in% r_ab_p2$node_ids))

  # 6. InformedMultinomialTestBayesian (individual data + descriptives, posterior, sequential BF & probs)
  im_opts <- list(
    factor = "Rating [1..5]", mcmcBurnin = 100L, mcmcSamples = 400L, bridgeSamples = 500L,
    setSeed = TRUE, seed = 1L,
    models = list(list(modelName = "Model 1", syntax = "1 < 2 < 3 < 4 < 5")),
    priorCounts = list(list(levels = c("1", "2", "3", "4", "5"), name = "data 1", values = c(1, 1, 1, 1, 1))),
    priorModelProbability = list(list(levels = c("Null", "Encompassing", "Model 1"), name = "data 1", values = c("1", "1", "1"))),
    descriptivesTable = TRUE, descriptivesPlot = TRUE, posteriorPlot = TRUE,
    sequentialAnalysisPlot = TRUE, sequentialAnalysisPlotType = "bayesFactor",
    sequentialAnalysisNumberOfSteps = 3L
  )
  r_im_p1 <- jaspNg::jasp_test_run(jaspFrequenciesNg::InformedMultinomialTestBayesian, enc_df, im_opts, encoded = TRUE)
  expect_true(all(c("plots/descriptives", "plots/posterior") %in% r_im_p1$node_ids))
  expect_true(any(grepl("^plots/sequential_", r_im_p1$node_ids)))

  im_opts$sequentialAnalysisPlotType <- "posteriorProbability"
  r_im_p2 <- jaspNg::jasp_test_run(jaspFrequenciesNg::InformedMultinomialTestBayesian, enc_df, im_opts, encoded = TRUE)
  expect_true("plots/sequential_probs" %in% r_im_p2$node_ids)

  # 7. InformedBinomialTestBayesian (aggregated stacked bar + posterior plot; individual sequential)
  enc_ib <- data.frame(
    "Cohort (α)" = df_ib$group,
    "Wins (#)"   = df_ib$successes,
    "Total (n)"  = df_ib$total,
    check.names  = FALSE,
    stringsAsFactors = FALSE
  )
  r_ib1 <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::InformedBinomialTestBayesian, enc_ib,
    list(
      factor = "Cohort (α)", successes = "Wins (#)", sampleSize = "Total (n)",
      mcmcBurnin = 100L, mcmcSamples = 400L, bridgeSamples = 500L,
      setSeed = TRUE, seed = 1L,
      models = list(list(modelName = "Model 1", syntax = "A < B < C < D")),
      priorCounts = list(
        list(levels = c("A", "B", "C", "D"), name = "data 1", values = c(1, 1, 1, 1)),
        list(levels = c("A", "B", "C", "D"), name = "data 2", values = c(1, 1, 1, 1))
      ),
      priorModelProbability = list(list(levels = c("Null", "Encompassing", "Model 1"), name = "data 1", values = c("1", "1", "1"))),
      descriptivesTable = TRUE, descriptivesPlot = TRUE, descriptivesDisplay = "counts",
      posteriorPlot = TRUE
    ),
    encoded = TRUE
  )
  expect_true(all(c("plots/descriptives", "plots/posterior") %in% r_ib1$node_ids))

  # Individual-level InformedBinomialTestBayesian for sequential analysis
  r_ib_ind <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::InformedBinomialTestBayesian, enc_df,
    list(
      factor = "Group (α)", successes = "Binary Flag (0/1)",
      mcmcBurnin = 100L, mcmcSamples = 400L, bridgeSamples = 500L,
      setSeed = TRUE, seed = 1L,
      models = list(list(modelName = "Model 1", syntax = "f < m")),
      priorCounts = list(
        list(levels = c("f", "m"), name = "data 1", values = c(1, 1)),
        list(levels = c("f", "m"), name = "data 2", values = c(1, 1))
      ),
      priorModelProbability = list(list(levels = c("Null", "Encompassing", "Model 1"), name = "data 1", values = c("1", "1", "1"))),
      sequentialAnalysisPlot = TRUE, sequentialAnalysisPlotType = "posteriorProbability",
      sequentialAnalysisNumberOfSteps = 3L
    ),
    encoded = TRUE
  )
  expect_true("plots/sequential_probs" %in% r_ib_ind$node_ids)
})

test_that("Layer 4: Wave 2B regressions — Binomial counts, McNemar, LogLinear burn-in/ref, CT/BCT footnotes, factor order", {
  # 1. [Freq-R-P0-1] BinomialTest & BinomialTestBayesian with aggregated counts variable
  agg_df <- data.frame(
    category  = factor(c("A", "B", "C", "D"), levels = c("A", "B", "C", "D")),
    obs_count = c(8L, 14L, 22L, 32L)
  )
  r_bc <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::BinomialTest, agg_df,
    list(variables = list("category"), counts = "obs_count",
         testValue = "1/4", alternative = "greater", ci = TRUE, ciLevel = 0.9,
         descriptivesPlot = TRUE, descriptivesPlotCiLevel = 0.9),
    encoded = TRUE
  )
  jaspNg::expect_no_leaked_tokens(r_bc$document, check_ids = TRUE)
  bc_rows <- r_bc$table("binomial")$rows
  expect_equal(vapply(bc_rows, `[[`, integer(1L), "counts"), c(8L, 14L, 22L, 32L))
  expect_equal(vapply(bc_rows, `[[`, integer(1L), "total"), c(76L, 76L, 76L, 76L))
  expect_equal(vapply(bc_rows, `[[`, numeric(1L), "p"),
               c(0.999554320890055, 0.931544320320777, 0.250020741502580, 0.0008139849854208),
               tolerance = 1e-6)
  expect_equal(vapply(bc_rows, `[[`, numeric(1L), "lower_ci"),
               c(0.0622492174652294, 0.127706532024827, 0.221205717658967, 0.344256341383786),
               tolerance = 1e-6)

  r_bbc <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::BinomialTestBayesian, agg_df,
    list(variables = list("category"), counts = "obs_count",
         testValue = "1/4", alternative = "greater", priorA = "1", priorB = "1",
         priorPosteriorPlot = TRUE, bfSequentialPlot = TRUE),
    encoded = TRUE
  )
  jaspNg::expect_no_leaked_tokens(r_bbc$document, check_ids = TRUE)
  bbc_rows <- r_bbc$table("binomial")$rows
  expect_equal(vapply(bbc_rows, `[[`, integer(1L), "counts"), c(8L, 14L, 22L, 32L))
  expect_equal(vapply(bbc_rows, `[[`, integer(1L), "total"), c(76L, 76L, 76L, 76L))
  expect_true(any(grepl("^plots/sequential_", r_bbc$node_ids)))

  # 2. [Freq-R-P0-2] ContingencyTables McNemar & McNemar CC across layers (+ non-2x2 footnote)
  mc_df <- data.frame(
    treatment = factor(rep(c("Control", "Control", "Drug", "Drug",
                             "Control", "Control", "Drug", "Drug"),
                           times = c(14, 6, 7, 13, 12, 8, 3, 17)),
                       levels = c("Control", "Drug")),
    response  = factor(rep(c("Failure", "Success", "Failure", "Success",
                             "Failure", "Success", "Failure", "Success"),
                           times = c(14, 6, 7, 13, 12, 8, 3, 17)),
                       levels = c("Failure", "Success")),
    clinic    = factor(c(rep("North", 40), rep("South", 40)), levels = c("North", "South"))
  )
  r_mc <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::ContingencyTables, mc_df,
    list(rows = list("treatment"), columns = list("response"),
         layers = list(list(name = "Layer 1", variables = list("clinic"))),
         chiSquared = TRUE, chiSquaredContinuityCorrection = TRUE,
         mcNemarChiSquared = TRUE, mcNemarChiSquaredContinuityCorrection = TRUE,
         likelihoodRatio = TRUE, vovkSellke = TRUE),
    encoded = TRUE
  )
  jaspNg::expect_no_leaked_tokens(r_mc$document, check_ids = TRUE)
  mc_rows <- r_mc$table("chisq_1_treatment_response")$rows
  expect_equal(length(mc_rows), 18L)
  tot_mc <- Filter(function(r) identical(r$lay_1, "Total") && identical(r$test, "McNemar's \u03a7\u00b2"), mc_rows)[[1L]]
  tot_mc_cc <- Filter(function(r) identical(r$lay_1, "Total") && identical(r$test, "McNemar's \u03a7\u00b2 continuity correction"), mc_rows)[[1L]]
  expect_equal(tot_mc$value, (14 - 10)^2 / (14 + 10), tolerance = 1e-6)
  expect_equal(tot_mc_cc$value, (abs(14 - 10) - 1)^2 / (14 + 10), tolerance = 1e-6)

  # 3. [Freq-R-P1-1] 1-sided Fisher / Odds Ratio alternative footnote
  z_df <- data.frame(
    row2 = factor(c(rep("A", 15), rep("B", 15)), levels = c("A", "B")),
    col2 = factor(c(rep("Pos", 15), rep("Pos", 12), rep("Neg", 3)), levels = c("Neg", "Pos"))
  )
  r_z <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::ContingencyTables, z_df,
    list(rows = list("row2"), columns = list("col2"),
         oddsRatio = TRUE, oddsRatioAsLogOdds = FALSE, oddsRatioAlternative = "greater",
         rowOrder = "descending", columnOrder = "descending"),
    encoded = TRUE
  )
  jaspNg::expect_no_leaked_tokens(r_z$document, check_ids = TRUE)
  z_fns <- vapply(r_z$table("odds_1_row2_col2")$footnotes, `[[`, character(1L), "text")
  expect_true(any(grepl("Odds ratio > 1 indicates 'Pos' is more likely in 'B'", z_fns, fixed = TRUE)))
  expect_true(any(grepl("alternative hypothesis specifies that group 'B' is greater than 'A'", z_fns, fixed = TRUE)))

  # 4. [Freq-R-P1-2] ContingencyTablesBayesian alternative hypothesis & non-2x2 footnotes
  r_bct1 <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::ContingencyTablesBayesian, mc_df,
    list(rows = list("treatment"), columns = list("response"),
         samplingModel = "independentMultinomialRowsFixed", alternative = "greater",
         setSeed = TRUE, seed = 1L),
    encoded = TRUE
  )
  jaspNg::expect_no_leaked_tokens(r_bct1$document, check_ids = TRUE)
  bct1_fns <- vapply(r_bct1$table("bf_1_treatment_response")$footnotes, `[[`, character(1L), "text")
  expect_true(any(grepl("group Control is greater than Drug", bct1_fns, fixed = TRUE)))

  r_bct2 <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::ContingencyTablesBayesian, mc_df,
    list(rows = list("treatment"), columns = list("response"),
         samplingModel = "poisson", alternative = "twoSided", bayesFactorType = "BF01",
         rowOrder = "descending", setSeed = TRUE, seed = 1L),
    encoded = TRUE
  )
  bct2_fns <- vapply(r_bct2$table("bf_1_treatment_response")$footnotes, `[[`, character(1L), "text")
  expect_true(any(grepl("group Drug is not equal to Control", bct2_fns, fixed = TRUE)))

  # 5. [Freq-R-P0-3] RegressionLogLinearBayesian drops last level & matches Submodel prob (n.burnin)
  bll_df <- data.frame(
    tier   = factor(rep(c("Basic", "Plus", "Pro"), each = 4L), levels = c("Basic", "Plus", "Pro")),
    status = factor(rep(rep(c("Fail", "Pass"), each = 2L), 3L), levels = c("Fail", "Pass")),
    site   = factor(rep(c("East", "West"), 6L), levels = c("East", "West")),
    cnt    = c(18L, 14L, 6L, 5L, 11L, 9L, 12L, 10L, 4L, 5L, 20L, 18L)
  )
  r_bll <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::RegressionLogLinearBayesian, bll_df,
    list(count = "cnt", factors = list("tier", "status", "site"),
         modelTerms = list(
           list(components = list("tier")), list(components = list("status")), list(components = list("site")),
           list(components = list("tier", "status")), list(components = list("tier", "site")),
           list(components = list("status", "site"))
         ),
         modelCutOffBestDisplayed = 4L,
         regressionCoefficientsEstimates = TRUE, regressionCoefficientsCi = TRUE,
         regressionCoefficientsSubmodel = TRUE, regressionCoefficientsSubmodelNo = 1L,
         setSeed = TRUE, seed = 1L),
    encoded = TRUE
  )
  jaspNg::expect_no_leaked_tokens(r_bll$document, check_ids = TRUE)
  bll_names <- vapply(r_bll$table("posterior_summary")$rows, `[[`, character(1L), "name")
  expect_true("tier = Basic" %in% bll_names)
  expect_true("tier = Plus" %in% bll_names)
  expect_false("tier = Pro" %in% bll_names)
  expect_true("status = Fail" %in% bll_names)
  expect_true("site = East" %in% bll_names)
  mc_top_p <- r_bll$table("model_comparison")$rows[[1L]]$p_m_data
  sub_fns <- vapply(r_bll$table("submodel_summary")$footnotes, `[[`, character(1L), "text")
  expect_true(any(grepl(sprintf("Posterior model probability = %.3f", mc_top_p), sub_fns, fixed = TRUE)))

  # 6. Non-alphabetical factor levels & numeric-coded factors preserved via jasp_factor_levels()
  nonalpha_df <- data.frame(
    Priority = factor(c("Zebra", "Zebra", "Zebra", "Alpha", "Alpha", "Alpha", "Zebra", "Alpha"),
                      levels = c("Zebra", "Alpha")),
    Score    = c(1L, 2L, 10L, 1L, 2L, 10L, 10L, 1L)
  )
  r_ord <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::ContingencyTables, nonalpha_df,
    list(rows = list("Priority"), columns = list("Score"), countsObserved = TRUE),
    encoded = TRUE
  )
  main_tbl <- r_ord$table("main_1_Priority_Score")
  col_labels <- vapply(main_tbl$columns, `[[`, character(1L), "label")
  expect_identical(col_labels[2:4], c("1", "2", "10"))
  expect_identical(main_tbl$rows[[1L]]$row_level, "Zebra")
  expect_identical(main_tbl$rows[[2L]]$row_level, "Alpha")
})

test_that("Layer 5: Deterministic one-sided 2x2 Bayesian contingency table BFs (no MCMC zero-collapse)", {
  make_2x2_df <- function(mat) {
    data.frame(
      R = factor(c("R1", "R1", "R2", "R2"), levels = c("R1", "R2")),
      C = factor(c("C1", "C2", "C1", "C2"), levels = c("C1", "C2")),
      N = as.integer(c(mat[1L, 1L], mat[1L, 2L], mat[2L, 1L], mat[2L, 2L]))
    )
  }

  # 1. Extreme opposing tail [[12, 1], [1, 12]] under jointMultinomial, a = 1, alternative = "less"
  #    Must deterministically equal 0.1205876351765 (never 0 and invariant to MCMC seed).
  df_ext <- make_2x2_df(matrix(c(12L, 1L, 1L, 12L), nrow = 2L, ncol = 2L))
  r_ext_1 <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::ContingencyTablesBayesian, df_ext,
    list(rows = list("R"), columns = list("C"), counts = "N",
         samplingModel = "jointMultinomial", priorConcentration = 1.0,
         alternative = "less", setSeed = TRUE, seed = 1L)
  )
  r_ext_2 <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::ContingencyTablesBayesian, df_ext,
    list(rows = list("R"), columns = list("C"), counts = "N",
         samplingModel = "jointMultinomial", priorConcentration = 1.0,
         alternative = "less", setSeed = TRUE, seed = 999L)
  )
  bf_ext_1 <- r_ext_1$table("bf_1_R_C")$rows[[1L]]$value
  bf_ext_2 <- r_ext_2$table("bf_1_R_C")$rows[[1L]]$value
  expect_equal(bf_ext_1, 0.1205876351765, tolerance = 1e-10)
  expect_identical(bf_ext_1, bf_ext_2)

  # Verify BF01 and LogBF10 display scales stay exact on the opposing tail
  r_ext_log <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::ContingencyTablesBayesian, df_ext,
    list(rows = list("R"), columns = list("C"), counts = "N",
         samplingModel = "jointMultinomial", priorConcentration = 1.0,
         alternative = "less", bayesFactorType = "LogBF10", setSeed = TRUE, seed = 1L)
  )
  expect_equal(r_ext_log$table("bf_1_R_C")$rows[[1L]]$value, log(0.1205876351765), tolerance = 1e-10)

  # 2. Moderate tables across ALL 4 non-hypergeometric sampling models and BOTH one-sided alternatives
  #    Check exact agreement with jb_beta_gt_prob_log, sign direction, and 0.5*(BF_+0 + BF_-0) == BF_10.
  mod_mats <- list(
    matrix(c(8L, 5L, 4L, 7L), nrow = 2L, ncol = 2L),
    matrix(c(10L, 3L, 2L, 9L), nrow = 2L, ncol = 2L)
  )
  sampling_models <- c(
    "poisson",
    "jointMultinomial",
    "independentMultinomialRowsFixed",
    "independentMultinomialColumnsFixed"
  )
  a_pr <- 1.0

  for (mat in mod_mats) {
    df_m <- make_2x2_df(mat)
    log_p_gt <- jaspBayesNg::jb_beta_gt_prob_log(mat[1L, 1L] + a_pr, mat[1L, 2L] + a_pr,
                                                 mat[2L, 1L] + a_pr, mat[2L, 2L] + a_pr)
    log_p_lt <- jaspBayesNg::jb_beta_gt_prob_log(mat[2L, 1L] + a_pr, mat[2L, 2L] + a_pr,
                                                 mat[1L, 1L] + a_pr, mat[1L, 2L] + a_pr)

    for (sm in sampling_models) {
      r_two <- jaspNg::jasp_test_run(
        jaspFrequenciesNg::ContingencyTablesBayesian, df_m,
        list(rows = list("R"), columns = list("C"), counts = "N",
             samplingModel = sm, priorConcentration = a_pr,
             alternative = "twoSided", setSeed = TRUE, seed = 1L)
      )
      r_gt <- jaspNg::jasp_test_run(
        jaspFrequenciesNg::ContingencyTablesBayesian, df_m,
        list(rows = list("R"), columns = list("C"), counts = "N",
             samplingModel = sm, priorConcentration = a_pr,
             alternative = "greater", setSeed = TRUE, seed = 1L)
      )
      r_lt <- jaspNg::jasp_test_run(
        jaspFrequenciesNg::ContingencyTablesBayesian, df_m,
        list(rows = list("R"), columns = list("C"), counts = "N",
             samplingModel = sm, priorConcentration = a_pr,
             alternative = "less", setSeed = TRUE, seed = 1L)
      )
      bf_two <- r_two$table("bf_1_R_C")$rows[[1L]]$value
      bf_gt  <- r_gt$table("bf_1_R_C")$rows[[1L]]$value
      bf_lt  <- r_lt$table("bf_1_R_C")$rows[[1L]]$value

      expect_equal(bf_gt, bf_two * exp(log_p_gt) / 0.5, tolerance = 1e-11, info = paste(sm, "greater"))
      expect_equal(bf_lt, bf_two * exp(log_p_lt) / 0.5, tolerance = 1e-11, info = paste(sm, "less"))
      expect_equal(0.5 * (bf_gt + bf_lt), bf_two, tolerance = 1e-11, info = paste(sm, "mixture identity"))
      expect_gt(bf_gt, bf_two)
      expect_lt(bf_lt, bf_two)
    }
  }

  # Verify descending rowOrder flips the direction cleanly (n11*n22 < n12*n21 => BF_-0 > BF_10 > BF_+0)
  df_flip <- make_2x2_df(matrix(c(10L, 3L, 2L, 9L), nrow = 2L, ncol = 2L))
  r_fl_gt <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::ContingencyTablesBayesian, df_flip,
    list(rows = list("R"), columns = list("C"), counts = "N",
         samplingModel = "independentMultinomialColumnsFixed", priorConcentration = 1.0,
         alternative = "greater", rowOrder = "descending", setSeed = TRUE, seed = 1L)
  )
  r_fl_lt <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::ContingencyTablesBayesian, df_flip,
    list(rows = list("R"), columns = list("C"), counts = "N",
         samplingModel = "independentMultinomialColumnsFixed", priorConcentration = 1.0,
         alternative = "less", rowOrder = "descending", setSeed = TRUE, seed = 1L)
  )
  expect_gt(r_fl_lt$table("bf_1_R_C")$rows[[1L]]$value, r_fl_gt$table("bf_1_R_C")$rows[[1L]]$value)
})

test_that("Consolidation: opt_ci percent inputs, jaspBayesNg A/B workflow & VL6 specs, opt_terms", {
  # 1. opt_ci accepts 0.90, 90, "90%" identically
  df_bin <- data.frame(x = factor(c(rep("A", 14L), rep("B", 6L))))
  r_b1 <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::BinomialTest, df_bin,
    list(variables = "x", ci = TRUE, ciLevel = 0.90)
  )
  r_b2 <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::BinomialTest, df_bin,
    list(variables = "x", ci = TRUE, ciLevel = "90%")
  )
  r_b3 <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::BinomialTest, df_bin,
    list(variables = "x", ci = TRUE, ciLevel = 90)
  )
  expect_equal(r_b2$table("binomial")$rows[[1L]]$lower_ci, r_b1$table("binomial")$rows[[1L]]$lower_ci, tolerance = 1e-12)
  expect_equal(r_b3$table("binomial")$rows[[1L]]$upper_ci, r_b1$table("binomial")$rows[[1L]]$upper_ci, tolerance = 1e-12)

  # 2. ABTestBayesian via jaspBayesNg::jb_ab_* & jb_plot_ab_* (clipped VL6, nullModelTop, footnote)
  df_ab <- utils::read.csv(testthat::test_path("fixtures/ab_test.csv"), stringsAsFactors = FALSE)
  r_ab <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::ABTestBayesian, df_ab,
    list(
      y1 = "y1", n1 = "n1", y2 = "y2", n2 = "n2",
      samples = 1500L, setSeed = TRUE, seed = 1L,
      bayesFactorOrder = "nullModelTop",
      descriptivesTable = TRUE,
      priorPosteriorPlot = TRUE, priorPosteriorPlotType = "logOddsRatio",
      bfSequentialPlot = TRUE, priorPlot = TRUE, priorPlotType = "logOddsRatio"
    )
  )
  jaspNg::expect_valid_document(r_ab$document)
  expect_identical(r_ab$table("ab_test")$rows[[1L]]$models, "Log odds ratio = 0")
  expect_equal(r_ab$table("ab_test")$rows[[1L]]$bf, 1.0, tolerance = 1e-12)
  expect_identical(r_ab$table("ab_test")$footnotes[[1L]]$text, jaspBayesNg::JB_AB_TEST_FOOTNOTE)
  seq_json <- jaspNg::jasp_to_json(r_ab$plot("plots/sequential")$spec)
  expect_true(grepl('"clip":true', seq_json, fixed = TRUE))
  expect_false(grepl("jasp_zoom", seq_json, fixed = TRUE))
})

test_that("Stratified 2x2 Poisson ContingencyTablesBayesian prepends layer column and labels stratum plots", {
  df_strat <- data.frame(
    treatment = factor(
      c(rep("Drug", 20L), rep("Control", 20L), rep("Drug", 20L), rep("Control", 20L)),
      levels = c("Control", "Drug")
    ),
    response = factor(
      c(rep("Failure", 5L), rep("Success", 15L),
        rep("Failure", 12L), rep("Success", 8L),
        rep("Failure", 1L), rep("Success", 19L),
        rep("Failure", 10L), rep("Success", 10L)),
      levels = c("Failure", "Success")
    ),
    clinic = factor(c(rep("North", 40L), rep("South", 40L)), levels = c("North", "South"))
  )

  res <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::ContingencyTablesBayesian, df_strat,
    list(
      rows = list("treatment"),
      columns = list("response"),
      layers = list(list(name = "Layer 1", variables = list("clinic"))),
      samplingModel = "poisson",
      alternative = "twoSided",
      bayesFactorType = "BF01",
      priorConcentration = 1.0,
      oddsRatio = TRUE,
      oddsRatioCiLevel = 0.90,
      posteriorOddsRatioPlot = TRUE,
      posteriorOddsRatioPlotAdditionalInfo = FALSE,
      rowOrder = "descending",
      setSeed = TRUE,
      seed = 2L
    ),
    encoded = TRUE
  )
  jaspNg::expect_valid_document(res$document)
  jaspNg::expect_no_leaked_tokens(res$document, check_ids = TRUE)

  # Layer column 'clinic' must be FIRST in BF and Log Odds Ratio tables (Classic & Python NG parity)
  bf_tbl  <- Filter(function(n) grepl("^bf_", n$id), res$document$nodes)[[1L]]
  lor_tbl <- Filter(function(n) grepl("^log_odds_", n$id), res$document$nodes)[[1L]]
  expect_identical(bf_tbl$columns[[1L]]$label, "clinic")
  expect_identical(lor_tbl$columns[[1L]]$label, "clinic")
  expect_identical(vapply(lor_tbl$rows, `[[`, character(1L), "lay_1"), c("North", "South", "Total"))
  expect_equal(lor_tbl$rows[[1L]]$value, -1.413, tolerance = 0.05)
  expect_equal(lor_tbl$rows[[2L]]$value, -2.547, tolerance = 0.08)
  expect_equal(lor_tbl$rows[[3L]]$value, -1.867, tolerance = 0.05)

  # Each stratum Log Odds Ratio plot carries explicit stratum label in title and safe slug in ID
  lor_plots <- Filter(function(n) grepl("^plots/log_or_", n$id), res$document$nodes)
  expect_length(lor_plots, 3L)
  expect_identical(
    vapply(lor_plots, `[[`, character(1L), "title"),
    c(
      "Log Odds Ratio \u2014 treatment \u00d7 response (clinic = North)",
      "Log Odds Ratio \u2014 treatment \u00d7 response (clinic = South)",
      "Log Odds Ratio \u2014 treatment \u00d7 response (clinic = Total)"
    )
  )
  expect_identical(
    sub("^.*_", "", vapply(lor_plots, `[[`, character(1L), "id")),
    c("North", "South", "Total")
  )
})

test_that("Wave 7 P1: ABTest robustness heatmap matches log10(BF) units and OR prior reaches (0, 0)", {
  df_ab <- data.frame(y1 = c(10, 22), n1 = c(30, 60), y2 = c(18, 38), n2 = c(30, 60))
  r_ab <- jaspNg::jasp_test_run(
    jaspFrequenciesNg::ABTestBayesian, df_ab,
    list(
      y1 = "y1", n1 = "n1", y2 = "y2", n2 = "n2",
      normalPriorMean = -0.2, normalPriorSd = 0.8,
      samples = 300L, setSeed = TRUE, seed = 2L,
      bfRobustnessPlot = TRUE, bfRobustnessPlotType = "BF10",
      bfRobustnessPlotStepsPriorMean = 3L, bfRobustnessPlotStepsPriorSd = 3L,
      bfRobustnessPlotLowerPriorMean = -0.5, bfRobustnessPlotUpperPriorMean = 0.5,
      bfRobustnessPlotLowerPriorSd = 0.2, bfRobustnessPlotUpperPriorSd = 1.0,
      priorPlot = TRUE, priorPlotType = "oddsRatio"
    )
  )
  jaspNg::expect_valid_document(r_ab$document)

  rob_sp <- r_ab$plot("plots/robustness")$spec
  expect_identical(rob_sp$layer[[1L]]$encoding$color$title, "log\u2081\u2080(BF10)")
  expect_gte(rob_sp$layer[[1L]]$encoding$color$legend$titlePadding, 8)
  expect_null(rob_sp$layer[[2L]]$encoding$color$scale)
  rob_df <- rob_sp$layer[[1L]]$data$values
  expect_identical(as.character(rob_df$text), sprintf("%.2f", as.numeric(rob_df$plot_val)))
  expect_true(all(as.character(rob_df$text_color) %in% c("#ffffff", "#0f172a")))

  pr_sp <- r_ab$plot("plots/prior")$spec
  expect_equal(length(pr_sp$layer), 2L)
  pr_df <- pr_sp$layer[[1L]]$data$values
  expect_equal(as.numeric(pr_df$x[1L]), 0.0)
  expect_equal(as.numeric(pr_df$density[1L]), 0.0)
  expect_equal(as.numeric(pr_sp$layer[[1L]]$encoding$x$scale$domain), c(0.0, 5.0))
})
