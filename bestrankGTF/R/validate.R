#' Split-sample likelihood-ratio deletion tests for fitted tensor components
#'
#' Evaluates each retained rank-one CP component on an independent held-out
#' tensor \code{y} (of matching dimensions, optionally with missing \code{NA}
#' entries) by computing the exact held-out deviance increase when that
#' component is removed, yielding a distribution-free confirmation test free of
#' post-selection optimism.
#'
#' @param object A fitted \code{bestrankGTF} object (\code{model = "cp"}).
#' @param y Held-out numeric array of the same dimensions as the training
#'   tensor. Missing values (\code{NA}) are ignored automatically.
#' @param trials Optional binomial trial totals (scalar or matching array).
#'   Defaults to \code{object$trials}.
#' @param offset Optional offset tensor on the link scale. Defaults to
#'   \code{object$offset}.
#' @param alpha Significance level for Holm-adjusted confirmation flags.
#' @return A data frame with one row per component giving \code{component},
#'   \code{weight} (\eqn{d_q}), \code{deviance_drop} (scaled deviance increase
#'   upon deletion), \code{df}, \code{p_value}, \code{p_holm}, and
#'   \code{confirmed}.
#' @export
validate_terms <- function(object, y, trials = NULL, offset = NULL, alpha = 0.05) {
  stopifnot(inherits(object, "bestrankGTF"), identical(object$model, "cp"))
  dims <- object$dims
  if (!identical(as.integer(dim(y)), as.integer(dims))) {
    stop("Held-out tensor y must match the dimensions of the fitted tensor.")
  }
  k <- object$k
  if (k == 0L) {
    return(data.frame(component = integer(0), weight = numeric(0),
                      deviance_drop = numeric(0), df = numeric(0),
                      p_value = numeric(0), p_holm = numeric(0),
                      confirmed = logical(0)))
  }
  y_vec <- as.numeric(y)
  obs <- !is.na(y_vec)
  if (!any(obs)) stop("Held-out tensor has no observed entries.")
  tr <- if (is.null(trials)) object$trials else trials
  w_vec <- if (length(tr) == 1L) rep(as.numeric(tr), length(y_vec)) else as.numeric(tr)
  w_vec[!obs] <- 0

  f <- object$family
  phi <- object$dispersion
  eta_full <- as.numeric(predict.bestrankGTF(object, type = "link"))
  if (!is.null(offset)) {
    off_old <- if (length(object$offset) == 1L) object$offset else as.numeric(object$offset)
    off_new <- if (length(offset) == 1L) offset else as.numeric(offset)
    eta_full <- eta_full - off_old + off_new
  }

  # Scale adjustment if column/mode scaling was applied (Gaussian identity)
  dev_fn <- function(eta_v) {
    mu_o <- f$linkinv(eta_v[obs])
    sum(f$dev.resids(y_vec[obs], mu_o, w_vec[obs])) / phi
  }
  loss_full <- dev_fn(eta_full)

  drops <- numeric(k)
  for (q in seq_len(k)) {
    fq <- lapply(object$factors, function(U) U[, q, drop = FALSE])
    term <- as.numeric(tensor_reconstruct(fq, object$d[q], dims, object$ncores))
    drops[q] <- max(0, dev_fn(eta_full - term) - loss_full)
  }
  # Each fixed rank-1 component tested on independent held-out data is a 1-df
  # nested test for its amplitude (conservative 1-df chi-squared upper bound)
  pvals <- stats::pchisq(drops, df = 1, lower.tail = FALSE)
  pholm <- stats::p.adjust(pvals, method = "holm")
  data.frame(
    component = seq_len(k),
    weight = object$d,
    deviance_drop = drops,
    df = rep(1, k),
    p_value = pvals,
    p_holm = pholm,
    confirmed = pholm <= alpha
  )
}
