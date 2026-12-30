## HB08_v0.3() exists so that a researcher can reproduce an overall test
## reported from RItools 0.3-5 (#146). The test of it in
## test.suppliedCovariances.R uses simulated data without clusters. The test
## here uses two data sets of the package, one of them with clusters, since a
## published analysis of a cluster-randomized study would have gone through
## cluster() and strata().
##
## Both formulas give a null covariance of full rank, so the reference values
## do not depend on the platform, and the current calculation returns them
## too.

test_that("HB08_v0.3() returns the overall tests of RItools 0.3-5, with and without clusters (#146)", {
  ## The reference values are those the release tagged v0.3-5 returned.
  ## The p-value must be the upper tail of the chi-square distribution on the
  ## reported degrees of freedom.
  expect_chisq_pvalue <- function(overall) {
    expect_equal(overall[, "p.value"],
                 pchisq(overall[, "chisquare"], overall[, "df"], lower.tail = FALSE))
  }

  ## 32 plants in two strata, no clusters
  data(nuclearplants)
  plants <- balanceTest(pr ~ date + t1 + t2 + cap + cum.n + strata(pt), data = nuclearplants,
                        inferentials.calculator = HB08_v0.3)
  expect_equal(plants$overall[c("pt", "--"), "chisquare"], c(9.83161546393, 10.08485479357),
               tolerance = 1e-7)
  expect_equal(plants$overall[c("pt", "--"), "df"], c(5, 5))
  expect_chisq_pvalue(plants$overall)

  ## patients within practices, and practices within strata
  data(ym_long)
  practices <- balanceTest(trt ~ assessed + hypo + lipid + aspirin +
                             strata(assess_strata) + cluster(practice),
                           data = ym_long, inferentials.calculator = HB08_v0.3)
  expect_equal(practices$overall[c("assess_strata", "--"), "chisquare"],
               c(2.38601983844, 2.15552674626), tolerance = 1e-7)
  expect_equal(practices$overall[c("assess_strata", "--"), "df"], c(5, 5))
  expect_chisq_pvalue(practices$overall)
})

test_that("HB08_v0.3() returns NA for the overall test when every covariate is constant (#146)", {
  ## RItools 0.3-5 stopped with an error here. A chi-square of 0 with a
  ## p-value of 1 would read as evidence of balance, so the function follows
  ## HB08() instead.
  d <- data.frame(z = rep(0:1, 10), x1 = 1, x2 = 3, s = rep(1:2, each = 10))
  for (ff in list(z ~ x1 + x2, z ~ x1 + x2 + strata(s))) {
    was <- suppressMessages(balanceTest(ff, data = d, inferentials.calculator = HB08_v0.3))
    now <- suppressMessages(balanceTest(ff, data = d))
    expect_true(all(is.na(was$overall[, "chisquare"])))
    expect_true(all(is.na(was$overall[, "p.value"])))
    expect_equal(was$overall, now$overall)
  }
})
