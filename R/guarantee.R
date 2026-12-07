# Thresholds with a risk guarantee and thresholds that minimise a cost ---------

# A double just below `x` (at most two units in the last place).
sp_just_below <- function(x) {
  if (x == 0) -.Machine$double.xmin else x - abs(x) * .Machine$double.eps
}

# Exact (Clopper-Pearson) upper confidence bound for an error probability.
sp_binom_upper <- function(err, n, delta) {
  out <- rep(1, length(n))
  i <- err < n
  out[i] <- stats::qbeta(1 - delta, err[i] + 1, n[i] - err[i])
  out
}

# Certified threshold for one group of calibration observations.
#
# The candidates are fixed *ranks* of the scores, chosen before looking at the
# labels. For the candidate at rank z the threshold is placed just below the
# z-th smallest score. Given that score, the observations strictly below it
# are an i.i.d. sample from the accepted population, so their number of errors
# is binomial and the exact bound holds although the threshold itself comes
# from the data. The last candidate accepts everything and uses all
# observations. `delta` is divided by the number of candidates (union bound).
sp_certify <- function(s, err, risk, delta, n_candidates) {
  n <- length(s)
  none <- list(threshold = -Inf, n_accepted = 0L, n_errors = 0L,
               bound = NA_real_)
  if (n == 0L) {
    return(none)
  }
  srt <- sort(s)
  lev <- seq_len(n_candidates - 1L) / n_candidates
  ranks <- unique(pmax(ceiling(lev * n), 1))
  thr <- c(vapply(srt[ranks], sp_just_below, numeric(1)), Inf)
  n_acc <- vapply(thr, function(t) sum(s <= t), numeric(1))
  n_err <- vapply(thr, function(t) sum(err[s <= t]), numeric(1))
  bound <- sp_binom_upper(n_err, n_acc, delta / n_candidates)
  ok <- which(n_acc > 0 & bound <= risk)
  if (!length(ok)) {
    return(none)
  }
  i <- ok[length(ok)]
  list(threshold = thr[i], n_accepted = as.integer(n_acc[i]),
       n_errors = as.integer(n_err[i]), bound = bound[i])
}

sp_fit_risk <- function(target, strategy, s, pred, y, classes) {
  K <- length(classes)
  err <- pred != y
  if (strategy == "global") {
    res <- list(sp_certify(s, err, target$risk, target$delta,
                           target$n_candidates))
    group <- "all"
    thr <- rep(res[[1L]]$threshold, K)
  } else {
    res <- lapply(classes, function(k) {
      i <- pred == k
      sp_certify(s[i], err[i], target$risk, target$delta / K,
                 target$n_candidates)
    })
    group <- classes
    thr <- vapply(res, function(r) r$threshold, numeric(1))
  }
  tab <- data.frame(
    group = group,
    n_accepted = vapply(res, function(r) r$n_accepted, integer(1)),
    n_errors = vapply(res, function(r) r$n_errors, integer(1)),
    risk_bound = vapply(res, function(r) r$bound, numeric(1))
  )
  failed <- tab$group[tab$n_accepted == 0L]
  if (length(failed)) {
    where <- if (strategy == "global") {
      "; the selector will abstain on everything."
    } else {
      sprintf(" in predicted class(es) %s; the selector will always abstain there.",
              paste(failed, collapse = ", "))
    }
    warning("No threshold can be certified for ", target$label, where,
            call. = FALSE)
  }
  list(threshold = stats::setNames(thr, classes), guarantee = tab)
}

# Threshold minimising sum(loss[accepted]), where `loss` is the cost of
# accepting an observation minus the cost of rejecting it. Ties in the total
# are resolved in favour of the larger coverage.
sp_min_cost <- function(s, loss) {
  o <- order(s)
  ss <- s[o]
  last <- which(!duplicated(ss, fromLast = TRUE))
  total <- cumsum(loss[o])[last]
  best <- min(total)
  tol <- 1e-12 * max(1, sum(abs(loss)))
  if (best > tol) {
    return(-Inf)
  }
  i <- max(which(total <= best + tol))
  if (i == length(last)) Inf else ss[last[i]]
}

sp_error_cost <- function(error, classes) {
  if (length(error) == 1L && is.null(names(error))) {
    return(stats::setNames(rep(error, length(classes)), classes))
  }
  if (is.null(names(error)) || length(error) != length(classes) ||
      !setequal(names(error), classes)) {
    stop("`error` in target_cost() must be a single number or a vector named ",
         "by the classes: ", paste(classes, collapse = ", "), ".",
         call. = FALSE)
  }
  error[classes]
}

sp_fit_cost <- function(target, strategy, s, pred, y, classes) {
  w <- unname(sp_error_cost(target$error, classes)[as.integer(y)])
  err_cost <- w * (pred != y)
  loss <- err_cost - target$reject
  thr <- stats::setNames(rep(sp_min_cost(s, loss), length(classes)), classes)
  if (strategy == "class_conditional") {
    seen <- classes %in% pred
    for (k in classes[seen]) {
      i <- pred == k
      thr[[k]] <- sp_min_cost(s[i], loss[i])
    }
    if (!all(seen)) {
      warning(sprintf(
        "Class(es) never predicted in the calibration data: %s. Their thresholds fall back to the global one.",
        paste(classes[!seen], collapse = ", ")
      ), call. = FALSE)
    }
  }
  accept <- s <= thr[as.integer(pred)]
  list(threshold = thr, cost = mean(ifelse(accept, err_cost, target$reject)))
}
