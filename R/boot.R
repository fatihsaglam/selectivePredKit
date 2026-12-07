#' Bootstrap confidence intervals for the areas
#'
#' Percentile bootstrap intervals for the areas of [auc_all()], and for
#' [eaurc()] and [naurc()]. The evaluation observations are resampled with
#' replacement; the selector, and therefore its thresholds, stays fixed. The
#' intervals describe the uncertainty that comes from the finite evaluation
#' set. They do not include the variation from training the classifier or
#' from choosing the calibration set.
#'
#' This differs from the intervals in Sağlam et al. (2026), which resample the
#' scores of repeated cross-validation folds. With several folds, compute
#' [auc_all()] in each fold and resample those values instead.
#'
#' Use an evaluation set that was used neither to train the classifier nor to
#' fit the selector. Set a seed with [set.seed()] for reproducible intervals.
#'
#' @param object A fitted [sp_selector][selective_fit()].
#' @param probs Evaluation class probabilities (or posterior draws). If
#'   `NULL`, the calibration data stored in the selector are used.
#' @param truth True classes of `probs`.
#' @param times Number of bootstrap samples.
#' @param level Confidence level.
#' @param stratified Resample within each true class, so that every bootstrap
#'   sample has the class counts of the evaluation set. Useful when a class is
#'   rare, because it could otherwise be missing from some samples.
#' @param n_grid Number of coverage levels, see [selective_curve()].
#' @param extend Complete the areas to coverage 0, see [auc_all()].
#'
#' @return A data frame with one row per measure and the columns `measure`,
#'   `estimate` (on the evaluation data), `lower`, `upper` and `n_valid` (the
#'   number of bootstrap samples in which the measure was defined). The
#'   measures `E_AURC` and `NAURC` are left out for the `"label"` strategy.
#' @seealso [auc_all()], [eaurc()]
#' @examples
#' set.seed(1)
#' logits <- matrix(rnorm(1800, sd = 2), ncol = 3)
#' p <- exp(logits) / rowSums(exp(logits))
#' colnames(p) <- c("a", "b", "c")
#' y <- factor(apply(p, 1, function(r) sample(colnames(p), 1, prob = r)),
#'             levels = colnames(p))
#' sel <- selective_fit(p[1:300, ], y[1:300])
#' # use more samples (e.g. times = 1000) in practice
#' auc_boot(sel, p[301:600, ], y[301:600], times = 50)
#' @export
auc_boot <- function(object, probs = NULL, truth = NULL, times = 1000L,
                     level = 0.95, stratified = TRUE, n_grid = 101L,
                     extend = FALSE) {
  if (!inherits(object, "sp_selector")) {
    stop("`object` must be a selector from selective_fit().", call. = FALSE)
  }
  if (!is.numeric(times) || length(times) != 1L || !is.finite(times) ||
      times < 2) {
    stop("`times` must be a single number >= 2.", call. = FALSE)
  }
  if (!is.numeric(level) || length(level) != 1L || is.na(level) ||
      level <= 0 || level >= 1) {
    stop("`level` must be a single number in (0, 1).", call. = FALSE)
  }
  ev <- sp_eval_data(object, probs, truth)
  alphas <- seq(0, 1, length.out = n_grid)
  tm <- sp_selector_thr_fun(object)(alphas)

  areas <- function(i) {
    cv <- sp_as_curve(
      sp_sweep(function(a) tm, alphas, object$strategy, ev$s[i], ev$pred[i],
               ev$y[i], ev$P[i, , drop = FALSE], object$classes),
      object$score, object$strategy, object$classes,
      mean(ev$pred[i] != ev$y[i])
    )
    out <- auc_all(cv, extend)
    if (object$strategy != "label") {
      out <- c(out, E_AURC = eaurc(cv, extend), NAURC = naurc(cv, extend))
    }
    out
  }

  n <- length(ev$y)
  groups <- if (isTRUE(stratified)) {
    split(seq_len(n), ev$y, drop = TRUE)
  } else {
    list(seq_len(n))
  }
  draw <- function() {
    unlist(lapply(groups, function(g) {
      g[sample.int(length(g), replace = TRUE)]
    }), use.names = FALSE)
  }

  est <- areas(seq_len(n))
  b <- vapply(seq_len(times), function(i) areas(draw()), est)
  a <- (1 - level) / 2
  q <- apply(b, 1L, stats::quantile, probs = c(a, 1 - a), na.rm = TRUE,
             names = FALSE)
  data.frame(measure = names(est), estimate = unname(est),
             lower = unname(q[1L, ]), upper = unname(q[2L, ]),
             n_valid = unname(rowSums(is.finite(b))), row.names = NULL)
}
