d <- sim_probs(600, seed = 51)
new <- sim_probs(400, seed = 52)

test_that("class-wise areas average to the class-averaged area", {
  cv <- selective_curve(d$p, d$y)
  a <- ca_aurc(cv, by_class = TRUE)
  expect_named(a, c("a", "b", "c"))
  expect_equal(mean(a), ca_aurc(cv))
  expect_equal(mean(ca_augrc(cv, by_class = TRUE)), ca_augrc(cv))
})

test_that("NAURC is 0 for an ideal and 1 for a random score", {
  wrong <- as.numeric(sp_pred_class(d$p) != d$y)
  ideal <- uncert_custom(function(p) wrong + seq_along(wrong) / 1e4)
  cv <- selective_curve(d$p, d$y, ideal, n_grid = 600)
  expect_equal(naurc(cv), 0, tolerance = 1e-8)
  expect_equal(eaurc(cv), 0, tolerance = 1e-8)
  expect_equal(naurc(cv, extend = TRUE), 0, tolerance = 1e-8)

  big <- sim_probs(20000, seed = 53)
  set.seed(1)
  u <- stats::runif(20000)
  rnd <- selective_curve(big$p, big$y, uncert_custom(function(p) u))
  expect_equal(naurc(rnd), 1, tolerance = 0.05)
  good <- selective_curve(big$p, big$y)
  expect_gt(naurc(good), 0)
  expect_lt(naurc(good), 1)
})

test_that("the ideal area matches the closed form", {
  big <- sim_probs(5000, seed = 54)
  cv <- selective_curve(big$p, big$y, n_grid = 5000)
  r <- attr(cv, "full_risk")
  expect_equal(sp_reference_areas(cv, TRUE)[["ideal"]],
               r + (1 - r) * log(1 - r), tolerance = 1e-3)
})

test_that("normalized areas handle special cases", {
  y <- factor(rep(c("a", "b"), 20))
  p <- cbind(a = ifelse(y == "a", 0.9, 0.1), b = ifelse(y == "a", 0.1, 0.9))
  expect_true(is.na(naurc(selective_curve(p, y))))
  lab <- selective_curve(d$p, d$y, strategy = "label")
  expect_error(naurc(lab), "label")
  expect_equal(naurc(selective_fit(d$p, d$y)), naurc(selective_curve(d$p, d$y)))
})

test_that("bootstrap intervals are reproducible and contain the estimate", {
  sel <- selective_fit(d$p, d$y, strategy = "class_conditional")
  set.seed(1)
  b <- auc_boot(sel, new$p, new$y, times = 60)
  set.seed(1)
  expect_equal(auc_boot(sel, new$p, new$y, times = 60), b)
  expect_equal(b$measure, c("AURC", "AUGRC", "AUAC", "AUIC", "CA_AURC",
                            "CA_AUGRC", "E_AURC", "NAURC"))
  cv <- selective_curve(sel, new$p, new$y)
  expect_equal(b$estimate, unname(c(auc_all(cv), eaurc(cv), naurc(cv))))
  expect_true(all(b$lower < b$upper))
  expect_true(all(b$lower <= b$estimate & b$estimate <= b$upper))
  expect_true(all(b$n_valid == 60))
})

test_that("auc_boot works for LABEL, without strata and checks its input", {
  sel <- selective_fit(d$p, d$y, strategy = "label", target = target_level(0.1))
  b <- auc_boot(sel, new$p, new$y, times = 5, stratified = FALSE, n_grid = 21)
  expect_equal(nrow(b), 6L)
  expect_error(auc_boot(1), "selective_fit")
  expect_error(auc_boot(sel, times = 1), "times")
  expect_error(auc_boot(sel, level = 1), "level")
  expect_error(auc_boot(sel, new$p), "truth")
})
