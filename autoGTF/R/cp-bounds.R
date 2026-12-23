#' Lower bounds for CP approximation error and signal rank
#'
#' A CP term unfolds to a matrix of rank at most one at every cut. A
#' singular-value tail gives a deterministic lower bound on squared error.
#' For known independent Gaussian noise, singular values above simultaneous
#' thresholds also give a one-sided lower confidence bound on CP rank.
#' @param y Complete numeric array after subtracting known nuisance terms.
#' @param ranks Nonnegative distinct CP ranks.
#' @param cuts List of nonempty proper sets of mode numbers. Complements are
#'   removed. Defaults to all cuts up to order four, and all singleton cuts
#'   plus one approximately balanced split for higher orders.
#' @param sigma Known positive standard deviation of independent Gaussian noise.
#' @param alpha Simultaneous one-sided error probability.
#' @details The maximum tail, not the sum, bounds the squared Frobenius
#'   error of any CP approximation. A small bound does not certify a fit.
#'   For \code{cp_rank_lower}, prespecify the cuts independently of the noise.
#'   At cut dimensions a by b the threshold is
#'   \eqn{\sigma(\sqrt a+\sqrt b+\sqrt{2\log(L/\alpha)})}, for L cuts.
#'   Weyl's inequality and a Gaussian operator-norm bound, followed by a
#'   union bound, give coverage of at least \eqn{1-\alpha}. This is
#'   neither an estimate of Tucker ranks nor an identifiability test.
#'   Estimated offsets, missing cells and fitted dispersion require new theory.
#' @return \code{cp_error_bound} gives a data frame of \code{rank},
#'   \code{rss_lower} and the strongest cut. \code{cp_rank_lower} gives
#'   a list with \code{lower}, \code{confidence} and per-cut \code{details}.
#' @examples
#' # Crossed matches. Single-mode ranks are 2, CP rank is 4.
#' Y <- array(10 * diag(4), rep(2L, 4L))
#' cuts <- list(1L, 2L, 3L, 4L, 1:2, c(1,3), c(1,4))
#' cp_error_bound(Y, 0:4, cuts)
#' set.seed(31)
#' cp_rank_lower(Y + rnorm(16), sigma = 1, cuts = cuts)
#' @seealso \code{\link{validate_rank}}
#' @export
cp_error_bound <- function(y, ranks, cuts = NULL) {
    tails <- .ev_tails(.ev_spectra(y, cuts), ranks)
    maxima <- max.col(tails, ties.method = "first")
    data.frame(rank = ranks, rss_lower = tails[cbind(seq_along(ranks),maxima)],
               cut = colnames(tails)[maxima], row.names = NULL)
}

#' @rdname cp_error_bound
#' @export
cp_rank_lower <- function(y, sigma, alpha = .05, cuts = NULL) {
    if (!is.numeric(sigma) || length(sigma) != 1L || !is.finite(sigma) || sigma <= 0 ||
        !is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
        alpha <= 0 || alpha >= 1) stop("Check sigma and alpha.")
    spectra <- .ev_spectra(y, cuts)
    detail <- do.call(rbind, lapply(spectra, function(s) {
        threshold <- sigma * (sqrt(s$rows) + sqrt(s$cols) +
                                   sqrt(2 * (log(length(spectra)) - log(alpha))))
        data.frame(cut = s$cut, rows = s$rows, cols = s$cols,
                   threshold = threshold, lower = sum(s$d > threshold))
    }))
    list(lower = max(detail$lower), confidence = 1-alpha, details = detail)
}

#' Scalar prediction threshold for fixed effective mode dimensions
#'
#' Compute the unique crossing between squared strength and the prediction
#' penalty when the dimensions and support code are held fixed and the
#' analytic noise edge is used. It is a scalar diagnostic. In a refit the
#' Fisher weights, effective dimensions and other components may change.
#' @param dims Numeric vector of at least two positive effective dimensions.
#' @param code A finite nonnegative support cost in natural log units.
#' @return Squared strength at the crossing.
#' @seealso \code{\link{tensor_component_price}}
#' @examples
#' d <- rep(2, 4)
#' s <- tensor_prediction_threshold(d)
#' tensor_component_price(d, s, "prediction")
#' @export
tensor_prediction_threshold <- function(dims, code = 0) {
    if (!is.numeric(dims) || !is.null(dim(dims)) || length(dims) < 2L ||
        any(!is.finite(dims) | dims <= 0) || !is.numeric(code) ||
        length(code) != 1L || !is.finite(code) || code < 0)
        stop("Supply at least two positive dimensions and one nonnegative code.")
    df <- sum(dims)
    r <- sum(sqrt(dims))^2 - df
    a <- df + 2*code
    t <- (a + sqrt(a^2 + 3*r^2))/2
    2*(df+code) + r^2/t
}
