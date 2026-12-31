.gtf_integer <- function(x, minimum = 1L) {
  is.numeric(x) && length(x) == 1L && is.finite(x) && x >= minimum &&
    x <= .Machine$integer.max && x == floor(x)
}

.default_ncores <- function() {
  n <- suppressWarnings(tryCatch(parallel::detectCores(), error = function(e) 1L))
  if (is.na(n) || n < 1L) return(1L)
  k <- max(1L, as.integer(round(n / 2)))
  if (nzchar(Sys.getenv("_R_CHECK_LIMIT_CORES_", ""))) k <- min(k, 2L)
  k
}

# Exact median of the Marchenko-Pastur distribution for aspect ratio beta in (0, 1].
.mp_median <- function(beta) {
  a <- (1 - sqrt(beta))^2
  b <- (1 + sqrt(beta))^2
  f <- function(x) {
    inside <- x > a & x < b
    out <- numeric(length(x))
    if (any(inside)) {
      xi <- x[inside]
      out[inside] <- sqrt(pmax(0, (b - xi) * (xi - a))) / (2 * pi * beta * xi)
    }
    out
  }
  cdf <- function(x) stats::integrate(f, a, x, subdivisions = 200L, rel.tol = 1e-8)$value
  stats::uniroot(function(x) cdf(x) - 0.5, c(a, b), tol = 1e-8)$root
}

# Balanced matricisation spectral variance estimator for arbitrary-order
# complete Gaussian tensors. Grouping modes into two subsets (A, B) whose
# dimension products N_A, N_B are closest gives a matrix of rank <= CP_rank.
.balanced_split <- function(dims) {
  M <- length(dims)
  if (M == 2L) return(list(A = 1L, B = 2L))
  # Avoid exponential enumeration for high orders.
  if (M > 16L) {
    side <- c(1,1)
    group <- integer(M)
    for (m in order(dims, decreasing = TRUE)) {
      j <- which.min(side)
      side[j] <- side[j] * dims[m]
      group[m] <- j
    }
    return(list(A = which(group == 1L), B = which(group == 2L)))
  }
  best_ratio <- -1
  best_A <- 1L
  total <- prod(dims)
  for (mask in seq_len(bitwShiftL(1L, M - 1L) - 1L)) {
    A <- which(as.logical(intToBits(mask)[seq_len(M)]))
    nA <- prod(dims[A])
    nB <- total / nA
    r <- min(nA, nB) / max(nA, nB)
    if (r > best_ratio) {
      best_ratio <- r
      best_A <- A
    }
  }
  list(A = best_A, B = setdiff(seq_len(M), best_A))
}

.spectral_sigma2 <- function(Y, df_adj = NULL) {
  dims <- dim(Y)
  sp <- .balanced_split(dims)
  Yp <- aperm(Y, c(sp$A, sp$B))
  nA <- prod(dims[sp$A])
  nB <- prod(dims[sp$B])
  dim(Yp) <- c(nA, nB)
  if (nA > nB) { Yp <- t(Yp); tmp <- nA; nA <- nB; nB <- tmp }
  sv <- svd(Yp, nu = 0L, nv = 0L)$d
  # Exclude zero singular values caused by centring projections
  if (!is.null(df_adj) && df_adj > 0L) {
    n_eff <- max(1L, min(nA, nA - df_adj))
    sv <- sv[seq_len(n_eff)]
  } else {
    n_eff <- nA
  }
  beta <- n_eff / nB
  med_mp <- .mp_median(beta)
  s_med <- stats::median(sv)
  max(1e-12, (s_med^2) / (nB * med_mp))
}

#' Compute the noise edge for an order-M Gaussian tensor
#'
#' Computes either the provable finite-sample Sudakov--Fernique / Borell--TIS
#' squared injective-norm envelope or a finite-sample white-tensor Monte Carlo
#' quantile using compiled OpenMP rank-1 alternating least squares. The
#' latter describes the finite-start search. It need not bound a global
#' maximum or give a level-alpha test for another fitting algorithm.
#' The latter calibrates a finite-start numerical statistic. It need not
#' give an upper bound on the global injective norm.
#'
#' @param dims Positive integer vector of mode dimensions \eqn{(n_1,\dots,n_M)}.
#' @param alpha Upper tail probability in \code{(0, 1)}.
#' @param draws Number of white-Gaussian tensor Monte Carlo draws. Zero returns
#'   the analytic Sudakov--Fernique / Borell--TIS envelope. For simulation,
#'   choose enough draws that (draws + 1) times alpha is at least one.
#' @param n_starts Number of random starts per Monte Carlo tensor.
#' @param seed Integer RNG seed for deterministic Monte Carlo calibration.
#' @param ncores Number of OpenMP threads (defaults to half the detected cores).
#' @return A list with \code{edge} (analytic squared envelope or simulation median),
#'   \code{support_threshold} (squared upper-\code{alpha} quantile), and
#'   \code{draws} (vector of simulated squared norms when \code{draws > 0}).
#' @example examples/tensor_noise_edge.R
#' @export
tensor_noise_edge <- function(dims, alpha = 0.05, draws = 0L, n_starts = 4L,
                              seed = 1L, ncores = NULL) {
  if (is.null(ncores)) ncores <- .default_ncores()
  if (!is.numeric(dims) || !is.null(dim(dims)) || length(dims) < 2L ||
      any(!is.finite(dims) | dims < 1 | dims != floor(dims) |
          dims > .Machine$integer.max))
    stop("Supply at least two positive integer dimensions.")
  if (!is.numeric(alpha) || length(alpha) != 1L || !is.finite(alpha) ||
      alpha <= 0 || alpha >= 1)
    stop("alpha must be between zero and one.")
  if (!.gtf_integer(draws, 0) || !.gtf_integer(n_starts) ||
      !.gtf_integer(ncores) || !.gtf_integer(seed, 0))
    stop("Check draws, n_starts, ncores and seed.")
  if (draws > 0 && (draws + 1)*alpha < 1 - 1e-12)
    stop("Increase draws to at least 1/alpha - 1 for this tail probability.")
  if (draws > 0 && prod(dims) > .Machine$integer.max)
    stop("Tensor too large for simulated calibration.")
  dims <- as.integer(dims)
  sf <- sum(sqrt(dims))
  edge_sf <- sf^2
  sup_sf <- (sf + sqrt(2 * log(1 / alpha)))^2
  if (draws <= 0L) {
    return(list(edge = edge_sf, support_threshold = sup_sf, draws = numeric(0),
                method = "analytic"))
  }
  sim <- tensor_null_edge(dims, as.integer(draws), as.integer(n_starts),
                          25L, as.integer(seed), as.integer(ncores))
  q_idx <- min(length(sim), ceiling((1 - alpha) * (length(sim) + 1)))
  s_sorted <- sort(sim)
  list(edge = stats::median(sim),
       support_threshold = s_sorted[q_idx],
       draws = sim,
       method = "monte_carlo")
}

#' Calculate the penalty for retaining a rank-one tensor component
#'
#' Evaluates the adaptive prediction-risk or component-support penalty for a
#' single rank-one order-\eqn{M} tensor component of squared Fisher strength
#' \code{strength}. For matrices (\eqn{M = 2}), \code{ic = "prediction"} reduces
#' algebraically to Gavish--Donoho optimal hard thresholding and
#' \code{ic = "support"} reduces to Gordon--Davidson--Szarek white-Wishart
#' control. For arbitrary tensor order \eqn{M \ge 2}, both criteria generalise
#' directly via the Sudakov--Fernique injective-norm edge
#' \eqn{E_0 = (\sum_{m=1}^M \sqrt{a_m})^2} and mode-wise Fisher participation
#' fractions.
#'
#' @param dims Numeric vector of positive mode dimensions \eqn{(s_1,\dots,s_M)}
#'   (or an \eqn{M \times k} matrix with one column per component).
#' @param strength Numeric vector of squared Fisher strengths \eqn{S_q \ge 0}.
#' @param ic Either \code{"prediction"} or \code{"support"}.
#' @param fractions Optional \eqn{M \times k} matrix (or length-\eqn{M} vector)
#'   of mode-wise Fisher participation fractions in \code{(0, 1]}. Defaults to 1.
#' @param code Nonnegative natural-log combinatorial support code length(s).
#' @param alpha Upper tail probability in \code{(0, 1)} for \code{"support"}.
#' @param null_edge Optional positive scalar replacing the analytic noise bulk
#'   edge (e.g. from \code{\link{tensor_noise_edge}} with \code{draws > 0}).
#' @return A data frame with \code{strength}, \code{df} (sum of effective mode
#'   dimensions), \code{edge}, \code{code}, and \code{component} penalty.
#' @example examples/tensor_component_price.R
#' @export
tensor_component_price <- function(dims, strength, ic = c("prediction", "support"),
                                   fractions = NULL, code = 0, alpha = 0.05,
                                   null_edge = NULL) {
  ic <- match.arg(ic)
  if (!is.numeric(dims) || !is.numeric(code) || !is.numeric(strength) ||
      !length(code) || !length(strength) || !length(dims))
    stop("Supply positive dimensions, strengths and code lengths.")
  if (!is.matrix(dims)) dims <- matrix(as.numeric(dims), ncol = 1L)
  M <- nrow(dims)
  k <- max(ncol(dims), length(strength), length(code))
  if (M < 2L || !all(c(ncol(dims),length(strength),length(code)) %in% c(1L,k)))
    stop("Incompatible numbers of modes or components.")
  if (!is.null(fractions) && (!is.numeric(fractions) ||
      !(length(fractions) %in% c(M, M*k))))
    stop("Supply one participation fraction per mode or per mode and component.")
  if (ncol(dims) == 1L && k > 1L) dims <- dims[, rep(1L, k), drop = FALSE]
  if (length(strength) == 1L && k > 1L) strength <- rep(strength, k)
  if (length(code) == 1L && k > 1L) code <- rep(code, k)
  if (is.null(fractions)) {
    fractions <- matrix(1, M, k)
  } else if (!is.matrix(fractions)) {
    fractions <- matrix(as.numeric(fractions), M, k)
  }
  stopifnot(nrow(fractions) == M, ncol(fractions) == k,
            all(is.finite(dims)), all(dims > 0),
            all(is.finite(strength)), all(strength >= 0),
            all(is.finite(code)), all(code >= 0),
            all(fractions > 0 & fractions <= 1),
            length(alpha) == 1L, alpha > 0, alpha < 1)

  # Nominal Sudakov-Fernique noise edge E_nom = (sum sqrt(s_m))^2.
  sf_nom <- colSums(sqrt(dims))
  edge_nom <- sf_nom^2
  if (!is.null(null_edge)) {
    stopifnot(length(null_edge) == 1L, is.finite(null_edge), null_edge > 0)
    if (any(edge_nom != edge_nom[1L]))
      stop("Use a separate null_edge for each different tensor shape.")
    edge_scale <- null_edge / edge_nom[1L]
  } else {
    edge_scale <- 1
  }

  # Signal-weighted Fisher participation adjustment (applied only above noise edge).
  omega <- pmax(0, 1 - (edge_nom * edge_scale) / pmax(strength, .Machine$double.xmin))
  eff_dims <- dims * (1 - sweep(1 - fractions, 2L, omega, "*"))
  d1 <- colSums(eff_dims)
  sf_eff <- colSums(sqrt(eff_dims))
  edge_eff <- (sf_eff^2) * edge_scale

  if (ic == "prediction") {
    # Generalised Gavish-Donoho / Sudakov-Fernique prediction risk penalty:
    # At M = 2, R0 = 2*sqrt(a*b), recovering 2*(a + b + 2*a*b/tau + code) identically.
    R0 <- pmax(0, edge_eff - d1)
    gap <- pmax(R0, strength - d1)
    tau <- 0.5 * (gap + sqrt(pmax(0, gap^2 - R0^2)))
    cost <- 2 * (d1 + ifelse(R0 > 0, (R0^2) / pmax(2 * tau, .Machine$double.xmin), 0) + code)
  } else {
    if (!is.null(null_edge) && all(code == 0)) {
      # When a Monte Carlo support quantile is supplied directly via null_edge
      cost <- rep(null_edge, k)
    } else {
      cost <- (sqrt(edge_eff) + sqrt(2 * (code - log(alpha))))^2
    }
  }
  data.frame(strength = strength, df = d1, edge = edge_eff,
             code = code, component = cost)
}

.adaptive_tensor <- function(P, factors, d, eta) {
  k <- length(d)
  if (k == 0L) return(NULL)
  dims <- P$dims
  M <- length(dims)
  if (isTRUE(P$uniform)) {
    # Fast path when Fisher weight is uniform (complete Gaussian identity)
    supp <- vapply(seq_len(M), function(m) {
      if (P$sparse_modes[m]) colSums(factors[[m]] != 0) else rep(dims[m], k)
    }, numeric(k))
    if (k == 1L) supp <- matrix(supp, nrow = 1L)
    supp <- t(supp) # M x k
    strength <- P$information[1L] * (d^2)
    fracs <- matrix(1, M, k)
  } else {
    fi <- tensor_fisher_info(P$information, factors, d, P$sparse_modes, dims, P$ncores)
    strength <- fi$strength
    fracs <- fi$fractions
    supp <- fi$support
  }
  # Adjust mode degrees of freedom for centring/main-effect subspaces on dense signed modes
  adj <- ifelse(!P$sparse_modes & !P$nn, P$mode_df_adj, 0L)
  s_eff <- pmax(supp - adj, 1)

  code <- rep(0, k)
  for (m in seq_len(M)) {
    if (P$sparse_modes[m]) {
      sm <- supp[m, ]
      code <- code + log(dims[m]) + lchoose(dims[m], sm)
    }
  }
  null_e <- if (!is.null(P$mc_threshold) && P$ic == "support" && !P$any_sparse) P$mc_threshold else NULL
  tensor_component_price(s_eff, strength, P$ic, fracs, code, P$alpha, null_edge = null_e)
}
