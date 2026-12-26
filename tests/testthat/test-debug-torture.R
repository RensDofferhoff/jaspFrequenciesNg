# Regression tests for adversarial counts and single-level/zero-count tables in `jaspFrequenciesNg`.

test_that("BinomialTest and ContingencyTablesBayesian reject integer-overflow counts cleanly", {
  df <- data.frame(
    grp1      = factor(rep(c("A", "B"), each = 10L)),
    grp2      = factor(rep(c("X", "Y"), times = 10L)),
    huge_cnt  = rep(1e99, 20L),
    zero_cnt  = rep(0L, 20L),
    one_lvl   = factor(rep("only", 20L))
  )

  expect_error(
    jaspNg::jasp_test_run(jaspFrequenciesNg::BinomialTest, df, list(variables = "grp1", counts = "huge_cnt")),
    class = "jasp_validation_error"
  )
  expect_error(
    jaspNg::jasp_test_run(jaspFrequenciesNg::ContingencyTablesBayesian, df, list(
      rows = "grp1", columns = "grp2", counts = "huge_cnt", set_seed = TRUE, seed = 1L
    )),
    class = "jasp_validation_error"
  )

  # MultinomialTest on a 1-level factor raises jasp_validation_error instead of chisq.test crash
  expect_error(
    jaspNg::jasp_test_run(jaspFrequenciesNg::MultinomialTest, df, list(factor = "one_lvl")),
    class = "jasp_validation_error"
  )

  # ContingencyTables with all-zero counts + uncertainty_coefficient / lambda / phi does not crash
  r_zero <- jaspNg::jasp_test_run(jaspFrequenciesNg::ContingencyTables, df, list(
    rows = "grp1", columns = "grp2", counts = "zero_cnt",
    chi_squared = TRUE, phi_and_cramers_v = TRUE, lambda = TRUE, uncertainty_coefficient = TRUE
  ))
  jaspNg::expect_valid_document(r_zero$document)
})
