# jaspFrequenciesNg

NEO JASP Frequencies Module (R NG SDK) — built on the NEO JASP R Next-Generation SDK ([`RensDofferhoff/jaspNg`](https://github.com/RensDofferhoff/jaspNg) + [`RensDofferhoff/jaspGraphsNg`](https://github.com/RensDofferhoff/jaspGraphsNg)).

Complete R Next-Generation port of jaspFrequencies (Classical and Bayesian Binomial, Multinomial, Informed Multinomial, Informed Multi-Binomial, A/B Test, Contingency Tables, and Log-Linear Regression) with automatic content-addressed step caching, statistical parity via abtest/BayesFactor/ bridgesampling/conting/multibridge/vcd, and Vega-Lite v6 plots via jaspGraphsNg.

## Analyses Included
- `BinomialTest`
- `MultinomialTest`
- `ContingencyTables`
- `RegressionLogLinear`
- `BinomialTestBayesian`
- `ABTestBayesian`
- `MultinomialTestBayesian`
- `InformedMultinomialTestBayesian`
- `InformedBinomialTestBayesian`
- `ContingencyTablesBayesian`
- `RegressionLogLinearBayesian`

## Installation & Testing

```r
remotes::install_github("RensDofferhoff/jaspNg")
remotes::install_github("RensDofferhoff/jaspGraphsNg")
remotes::install_github("RensDofferhoff/jaspFrequenciesNg")

# Run full test suite (includes strict QML check & Classic parity oracle)
testthat::test_local(".")
```
