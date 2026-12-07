cal <- sim_probs(2000, seed = 41)
imb <- sim_imbalanced(3000, seed = 42)

test_that("risk and cost targets validate their inputs", {
  expect_error(target_risk(0), "risk")
  expect_error(target_risk(0.1, delta = 1), "delta")
  expect_error(target_risk(0.1, n_candidates = 2.5), "n_candidates")
  expect_error(target_cost(-1), "reject")
  expect_error(target_cost(0.1, error = 0), "positive")
  expect_error(selective_fit(cal$p, target = target_risk(0.1)), "truth")
  expect_error(selective_fit(cal$p, target = target_cost(0.1)), "truth")
  expect_error(selective_fit(cal$p, cal$y, strategy = "label",
                             target = target_risk(0.1)), "label")
  expect_error(selective_fit(cal$p, cal$y, strategy = "label",
                             target = target_cost(0.1)), "label")
})

test_that("the binomial bound agrees with binom.test", {
  for (e in c(0, 3, 20)) {
    ref <- stats::binom.test(e, 20, alternative = "less",
                             conf.level = 0.97)$conf.int[2]
    expect_equal(sp_binom_upper(e, 20, 0.03), ref)
  }
  expect_equal(sp_binom_upper(0, 0, 0.05), 1)
})

test_that("sp_just_below gives a strictly smaller number", {
  for (x in c(0, 1, 1e-300, 0.3, -0.3, -1, 1e10)) {
    expect_lt(sp_just_below(x), x)
    expect_equal(sp_just_below(x), x)
  }
})

test_that("a certified selector reports a bound below the target", {
  sel <- selective_fit(cal$p, cal$y, target = target_risk(0.15))
  g <- sel$guarantee
  expect_equal(g$group, "all")
  expect_lte(g$risk_bound, 0.15)
  expect_gt(g$risk_bound, g$n_errors / g$n_accepted)
  expect_equal(sel$performance[["risk"]], g$n_errors / g$n_accepted)
  expect_equal(sum(predict(sel, cal$p, type = "accept")), g$n_accepted)
  expect_output(print(sel), "guarantee")
  # more cautious than the plain metric target
  plain <- selective_fit(cal$p, cal$y,
                         target = target_metric(metric_error_rate(), 0.15))
  expect_lt(sel$coverage, plain$coverage)
})

test_that("the guarantee holds over repeated calibration samples", {
  skip_on_cran()
  # error probability increases with the score: P(error | s) = s / 2, so the
  # risk of accepting s <= t is t / 4
  set.seed(1)
  bad <- replicate(2000, {
    s <- stats::runif(400)
    err <- stats::runif(400) < s / 2
    t <- sp_certify(s, err, 0.15, 0.1, 20L)$threshold
    is.finite(t) && min(t, 1) / 4 > 0.15
  })
  expect_lte(mean(bad), 0.1)
})

test_that("a risk that cannot be certified gives a warning and abstention", {
  expect_warning(
    sel <- selective_fit(cal$p[1:30, ], cal$y[1:30],
                         target = target_risk(0.01)),
    "abstain on everything"
  )
  expect_equal(sel$coverage, 0)
  expect_output(print(sel), "not certified")
})

test_that("the class-conditional guarantee is given per predicted class", {
  sel <- selective_fit(imb$p, imb$y, target = target_risk(0.1),
                       strategy = "class_conditional")
  expect_equal(sel$guarantee$group, c("a", "b"))
  expect_true(all(sel$guarantee$risk_bound <= 0.1))
  # too few observations in the minority class for a strict target
  expect_warning(
    sel2 <- selective_fit(imb$p[1:300, ], imb$y[1:300],
                          target = target_risk(0.05),
                          strategy = "class_conditional"),
    "predicted class\\(es\\) b"
  )
  expect_equal(sel2$threshold[["b"]], -Inf)
})

test_that("the cost target finds the minimum over all thresholds", {
  s <- uncert_margin()$fun(cal$p)
  err <- sp_pred_class(cal$p) != cal$y
  cost <- function(t) mean(ifelse(s <= t, err, 0.2))
  best <- min(vapply(c(-Inf, s), cost, numeric(1)))
  sel <- selective_fit(cal$p, cal$y, target = target_cost(0.2))
  expect_equal(sel$cost, best)
  expect_equal(cost(sel$threshold[[1]]), best)
  expect_output(print(sel), "mean cost")
  cc <- selective_fit(cal$p, cal$y, target = target_cost(0.2),
                      strategy = "class_conditional")
  expect_lte(cc$cost, sel$cost)
})

test_that("extreme costs accept or reject everything", {
  free <- selective_fit(cal$p, cal$y, target = target_cost(0))
  expect_lt(free$coverage, 0.5)
  dear <- selective_fit(cal$p, cal$y, target = target_cost(1))
  expect_equal(dear$coverage, 1)
  expect_true(all(dear$threshold == Inf))
})

test_that("Chow's rule is recovered for calibrated probabilities", {
  big <- sim_probs(20000, seed = 43)
  sel <- selective_fit(big$p, big$y, score = uncert_lc(),
                       target = target_cost(0.2))
  expect_equal(sel$threshold[[1]], 0.2, tolerance = 0.2)
})

test_that("error costs can depend on the true class", {
  base <- selective_fit(cal$p, cal$y, target = target_cost(0.2))
  high <- selective_fit(cal$p, cal$y,
                        target = target_cost(0.2, c(c = 1, a = 10, b = 1)))
  expect_lt(high$coverage, base$coverage)
  expect_error(selective_fit(cal$p, cal$y,
                             target = target_cost(0.2, c(a = 1, z = 2))),
               "named by the classes")
})

test_that("LABEL respects the error level when a class is too small", {
  i <- c(which(cal$y != "a"), which(cal$y == "a")[1:5])
  sel <- selective_fit(cal$p[i, ], cal$y[i], strategy = "label",
                       target = target_level(0.1))
  expect_equal(sel$threshold[["a"]], 0)
})
