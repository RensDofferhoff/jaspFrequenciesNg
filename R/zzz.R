#' Module descriptor for `jaspFrequenciesNg` (discovered by `jaspNg`).
#' @export
MODULE <- jaspNg::jasp_module(
  name = "jaspFrequenciesNg",
  version = "0.1.0",
  analyses = list(
    BinomialTest                    = BinomialTest,
    MultinomialTest                 = MultinomialTest,
    ContingencyTables               = ContingencyTables,
    RegressionLogLinear             = RegressionLogLinear,
    BinomialTestBayesian            = BinomialTestBayesian,
    ABTestBayesian                  = ABTestBayesian,
    MultinomialTestBayesian         = MultinomialTestBayesian,
    InformedMultinomialTestBayesian = InformedMultinomialTestBayesian,
    InformedBinomialTestBayesian    = InformedBinomialTestBayesian,
    ContingencyTablesBayesian       = ContingencyTablesBayesian,
    RegressionLogLinearBayesian     = RegressionLogLinearBayesian
  )
)
