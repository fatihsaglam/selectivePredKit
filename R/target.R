#' Targets: how the acceptance threshold is chosen
#'
#' A target tells [selective_fit()] how to turn the calibration scores into
#' threshold(s). Observations with `score <= threshold` are accepted.
#'
#' * `target_threshold()`: use a given score threshold directly. No labels
#'   are needed. Only for the `"global"` strategy.
#' * `target_coverage()`: accept the requested share of observations. The
#'   threshold is the sample quantile (type 7) of the calibration scores, as
#'   in Sağlam et al. (2026), so the realised calibration coverage can be
#'   below the request by less than one observation (per predicted class for
#'   the `"class_conditional"` strategy). No labels are needed. With
#'   the `"global"` strategy the share refers to all observations; with the
#'   `"class_conditional"` strategy it applies to each predicted class
#'   separately (coverage matching, Algorithm 1 of Sağlam et al., 2026). With
#'   tied scores the realised coverage can be larger.
#' * `target_level()`: the error level `alpha` of the `"label"` strategy
#'   (Sadinle et al., 2019): each prediction set contains the true class with
#'   probability at least `1 - alpha`. Larger `alpha` gives larger coverage.
#'   Labels are required.
#' * `target_metric()`: choose the **largest coverage** level whose
#'   selective metric on the accepted observations still satisfies the
#'   condition. The condition is `metric >= value` for metrics where higher
#'   is better and `metric <= value` otherwise. Labels are required. The
#'   metric is not assumed to be monotone in the threshold, so a grid of
#'   levels is scanned (see `n_grid` in [selective_fit()]). The condition
#'   holds on the calibration data only; use `target_risk()` for a guarantee.
#' * `target_risk()`: choose the largest coverage whose error rate on accepted
#'   observations is **guaranteed** to be at most `risk` with probability at
#'   least `1 - delta` over the calibration sample. See the section on the
#'   guarantee. Labels are required.
#' * `target_cost()`: choose the threshold(s) with the smallest average cost
#'   on the calibration data, when rejecting costs `reject` and an accepted
#'   error costs `error` (Chow, 1970). `error` can differ by true class, for
#'   example to make missing a rare disease expensive. Labels are required.
#'   If the probabilities are well calibrated and `error` is a single number,
#'   Chow's rule itself needs no labels: use [uncert_lc()] with
#'   `target_threshold(reject / error)`.
#'
#' @section Risk guarantee:
#' `target_risk()` assumes that calibration and new observations are
#' independent draws from the same distribution, and that neither the
#' classifier nor the score was tuned on the calibration data. A fixed set of
#' `n_candidates` coverage levels is tested with the exact binomial
#' (Clopper-Pearson) upper bound, and `delta` is divided by the number of
#' candidates to account for choosing among them. The idea follows the
#' selection with guaranteed risk of Geifman and El-Yaniv (2017) and Learn
#' then Test (Angelopoulos et al., 2021), but the candidates are fixed in
#' advance rather than found by a binary search.
#'
#' With the `"class_conditional"` strategy `delta` is also divided by the
#' number of classes, and the guarantee holds for **every predicted class**
#' at the same time: among accepted observations predicted as class `k`, at
#' most a share `risk` is wrong. It is not a guarantee for each true class.
#' Small classes need enough observations: even without any error, about
#' `log(n_candidates * K / delta) / risk` accepted observations are required
#' in each predicted class. Classes that cannot be certified are always
#' rejected, with a warning.
#'
#' @param threshold A single finite number.
#' @param coverage A single number in `(0, 1]`.
#' @param alpha A single number in `[0, 1]`.
#' @param metric An [metric_custom()] object, for example [metric_accuracy()].
#' @param value The value the metric has to reach on the accepted
#'   observations.
#' @param risk Largest acceptable error rate among accepted observations, in
#'   `(0, 1)`.
#' @param delta Probability with which the guarantee may fail, in `(0, 1)`.
#' @param n_candidates Number of candidate coverage levels.
#' @param reject Cost of rejecting one observation, a non-negative number.
#' @param error Cost of an accepted error: a single positive number, or a
#'   vector named by the true class.
#'
#' @return An object of class `sp_target`.
#' @references
#' Angelopoulos AN, Bates S, Candès EJ, Jordan MI, Lei L (2021). Learn then
#' test: Calibrating predictive algorithms to achieve risk control.
#' \doi{10.48550/arXiv.2110.01052}
#'
#' Chow CK (1970). On optimum recognition error and reject tradeoff. *IEEE
#' Transactions on Information Theory*, 16(1), 41-46.
#' \doi{10.1109/TIT.1970.1054406}
#'
#' Geifman Y, El-Yaniv R (2017). Selective classification for deep neural
#' networks. *Advances in Neural Information Processing Systems*, 30.
#' \doi{10.48550/arXiv.1705.08500}
#' @examples
#' target_threshold(0.3)
#' target_coverage(0.8)
#' target_level(0.1)
#' target_metric(metric_accuracy(), value = 0.95)
#' target_metric(metric_error_rate(), value = 0.05)
#' target_risk(0.05, delta = 0.1)
#' target_cost(reject = 0.2)
#' target_cost(reject = 0.2, error = c(healthy = 1, ill = 5))
#' @name target_threshold
NULL

#' @rdname target_threshold
#' @export
target_threshold <- function(threshold) {
  if (!is.numeric(threshold) || length(threshold) != 1L ||
      !is.finite(threshold)) {
    stop("`threshold` must be a single finite number.", call. = FALSE)
  }
  structure(
    list(type = "threshold", threshold = as.numeric(threshold),
         label = sprintf("score <= %s", format(threshold))),
    class = "sp_target"
  )
}

#' @rdname target_threshold
#' @export
target_coverage <- function(coverage) {
  if (!is.numeric(coverage) || length(coverage) != 1L || is.na(coverage) ||
      coverage <= 0 || coverage > 1) {
    stop("`coverage` must be a single number in (0, 1].", call. = FALSE)
  }
  structure(
    list(type = "coverage", coverage = as.numeric(coverage),
         label = sprintf("coverage = %s", format(coverage))),
    class = "sp_target"
  )
}

#' @rdname target_threshold
#' @export
target_level <- function(alpha) {
  if (!is.numeric(alpha) || length(alpha) != 1L || is.na(alpha) ||
      alpha < 0 || alpha > 1) {
    stop("`alpha` must be a single number in [0, 1].", call. = FALSE)
  }
  structure(
    list(type = "level", alpha = as.numeric(alpha),
         label = sprintf("alpha = %s", format(alpha))),
    class = "sp_target"
  )
}

#' @rdname target_threshold
#' @export
target_metric <- function(metric, value) {
  if (!inherits(metric, "sp_metric")) {
    stop("`metric` must be created with metric_custom() or one of the built-in ",
         "sp_*() metrics, e.g. metric_accuracy().", call. = FALSE)
  }
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value)) {
    stop("`value` must be a single finite number.", call. = FALSE)
  }
  structure(
    list(type = "metric", metric = metric, value = as.numeric(value),
         label = sprintf("%s %s %s", metric$name,
                         if (metric$higher_is_better) ">=" else "<=",
                         format(value))),
    class = "sp_target"
  )
}

#' @rdname target_threshold
#' @export
target_risk <- function(risk, delta = 0.05, n_candidates = 20L) {
  in01 <- function(x) {
    is.numeric(x) && length(x) == 1L && !is.na(x) && x > 0 && x < 1
  }
  if (!in01(risk)) {
    stop("`risk` must be a single number in (0, 1).", call. = FALSE)
  }
  if (!in01(delta)) {
    stop("`delta` must be a single number in (0, 1).", call. = FALSE)
  }
  if (!is.numeric(n_candidates) || length(n_candidates) != 1L ||
      !is.finite(n_candidates) || n_candidates < 1 ||
      n_candidates != round(n_candidates)) {
    stop("`n_candidates` must be a single whole number >= 1.", call. = FALSE)
  }
  structure(
    list(type = "risk", risk = as.numeric(risk), delta = as.numeric(delta),
         n_candidates = as.integer(n_candidates),
         label = sprintf("risk <= %s with confidence %s", format(risk),
                         format(1 - delta))),
    class = "sp_target"
  )
}

#' @rdname target_threshold
#' @export
target_cost <- function(reject, error = 1) {
  if (!is.numeric(reject) || length(reject) != 1L || !is.finite(reject) ||
      reject < 0) {
    stop("`reject` must be a single non-negative number.", call. = FALSE)
  }
  if (!is.numeric(error) || !length(error) || any(!is.finite(error)) ||
      any(error <= 0)) {
    stop("`error` must contain positive numbers.", call. = FALSE)
  }
  err <- if (is.null(names(error))) error else paste0(names(error), "=", error)
  structure(
    list(type = "cost", reject = as.numeric(reject), error = error,
         label = sprintf("minimum cost (reject: %s, error: %s)",
                         format(reject), paste(err, collapse = ", "))),
    class = "sp_target"
  )
}

#' @export
print.sp_target <- function(x, ...) {
  cat("<sp_target> ", x$type, ": ", x$label, "\n", sep = "")
  invisible(x)
}
