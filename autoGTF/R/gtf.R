#' Negative-binomial family with optional pilot size estimation
#'
#' @param theta Positive NB2 size parameter. Leave \code{NULL} to estimate one
#'   common size parameter from a provisional pilot fit.
#' @param link Link function accepted by \code{\link[MASS]{negative.binomial}}.
#' @return An ordinary GLM family object tagged for use in \code{\link{gtf}}.
#' @example examples/gtf_nb.R
#' @export
gtf_nb <- function(theta = NULL, link = "log") {
  if (!is.null(theta)) stopifnot(length(theta) == 1L, is.finite(theta), theta > 0)
  f <- MASS::negative.binomial(if (is.null(theta)) 1 else theta, link = link)
  attr(f, "gtf_auto") <- is.null(theta)
  f
}

#' Unified Generalised Exponential-Family Tensor Factorisation with Automatic Rank Selection
#'
#' Fits low-rank tensor factorisations of arbitrary order \eqn{M \ge 2} under
#' arbitrary exponential dispersion families, differentiable link functions,
#' and quasi-likelihoods while automatically recovering the optimal rank (CP
#' rank \eqn{k}, Tucker multilinear rank \eqn{(r_1,\dots,r_M)}, or active
#' sparse/nonnegative/localised component count) in a single adaptive pass
#' without cross-validation grids or cubic \eqn{O(k^3)} Khatri--Rao inversions.
#'
#' Five broad tensor factorisation families arise in this interface. The Tucker
#' path screens each unfolding separately and then enforces the joint
#' dimension constraints of a Tucker core.
#' \enumerate{
#'   \item \strong{Gaussian CP & Multilinear Tucker / HOSVD / HOOI}:
#'     \code{family = gaussian("identity")} with \code{model = "cp"} (automatic
#'     CP rank via Sudakov--Fernique / white-tensor calibration) or
#'     \code{model = "tucker"} (automatic multilinear rank via unfolding
#'     Gavish--Donoho / Gordon--Bonferroni thresholds + HOOI), with optional
#'     Bro--Smilde across-mode centring (\code{center}).
#'   \item \strong{Sparse CP & Tensor Biclustering / Co-clustering}:
#'     entrywise \eqn{\ell_0} sparsity on any subset of modes via \code{sparse}
#'     (logical scalar, length-\eqn{M} logical vector, or mode indices) with
#'     Kraft-coded combinatorial support penalties.
#'   \item \strong{Generalised Exponential-Family CP (GCP) & Missing-Data Tensor
#'     Completion}: arbitrary exponential dispersion families or
#'     quasi-likelihoods---including Poisson CP (\code{poisson("log")}),
#'     Bernoulli/binomial logistic CP (\code{binomial("logit")}), negative-binomial
#'     CP (\code{\link{gtf_nb}()}), Gamma CP (\code{Gamma("log")}), and
#'     inverse-Gaussian CP---with optional additive mode main effects
#'     (\code{main_effects}), binomial \code{trials}, \code{offset}s, entrywise
#'     sparsity, and native missing-entry (\code{NA}) handling.
#'   \item \strong{Nonnegative & Sparse Nonnegative Tensor Factorisation (NTF /
#'     Bregman NCP)}: \code{nonnegative = TRUE} under Euclidean (\code{gaussian}),
#'     generalised KL (\code{poisson("identity")}), Itakura--Saito
#'     (\code{Gamma("identity")}), negative-binomial
#'     (\code{gtf_nb(link = "identity")}), or logistic binary
#'     (\code{binomial("logit")}) losses, with no cancellation among nonnegative
#'     rank-one terms. Generalised losses can still have boundary optima.
#'   \item \strong{Ordered-Mode Localised Nonnegative CP (Automatic-Rank
#'     PARAFAC)}: \code{ordered_mode = m} with \code{nonnegative = TRUE} on the
#'     identity link across 8 native exponential families for 3-way
#'     chromatographic or spatiotemporal tensors with localised overlapping
#'     profiles along mode \code{m}.
#' }
#'
#' @param y Numeric array of order \eqn{M \ge 2}, a \code{Matrix::dgCMatrix}
#'   (for \eqn{M = 2}), or a sparse tensor container created by
#'   \code{\link{sparse_tensor}} (COO) or \code{\link{csf_tensor}} /
#'   \code{\link{as_csf_tensor}} (CSF). Missing entries (\code{NA}) are
#'   supported natively across CP/GCP/NTF/ordered paths (zero-weight cells) and
#'   on \code{model = "tucker"} via Masked EM-HOOI automatic-rank Tucker
#'   completion. With \code{ordered_mode}, COO/CSF sparse tensors run natively
#'   in \eqn{O(\mathrm{nnz})} memory without allocating a dense 3-way array
#'   (for Gaussian, Poisson/quasi-Poisson, or any family with
#'   \code{missing_as_na = TRUE}).
#' @param family A scalar R GLM family object or constructor, or
#'   \code{\link{gtf_nb}()}.
#' @param model Either \code{"cp"} (Canonical Polyadic / PARAFAC, default) or
#'   \code{"tucker"} (multilinear HOSVD/HOOI for complete Gaussian identity
#'   tensors and Masked EM-HOOI for incomplete Gaussian tensors with \code{NA}s).
#' @param nonnegative Logical; constrain all factor matrices to be nonnegative.
#' @param sparse Entrywise \eqn{\ell_0} sparsity specification: \code{FALSE} for
#'   dense factors, \code{TRUE} for sparsity on all modes, a length-\eqn{M}
#'   logical vector, or integer mode indices in \code{1..M}.
#' @param max_rank Positive integer search ceiling (or length-\eqn{M} vector for
#'   \code{model = "tucker"}). Defaults to \code{max(2L, min(20L, floor(prod(dims) / (2 * sum(dims)))))}
#'   for general CP, \code{dims} for Tucker, or \code{ceiling(dims[ordered_mode] / 3)}
#'   for ordered-mode fits.
#' @param intercept Logical or \code{NULL}. Include a scalar intercept. Defaults
#'   to \code{TRUE} for non-Gaussian or non-identity CP fits without offsets or
#'   main effects, and \code{FALSE} for Gaussian identity and ordered fits.
#' @param offset Scalar or array matching \code{dim(y)} on the link scale (mean
#'   scale for ordered identity-link fits).
#' @param trials Positive integer binomial trial totals (scalar or matching array).
#' @param dispersion Positive dispersion scale \eqn{\phi}. If \code{NULL},
#'   estimated automatically via balanced-matricisation spectral median
#'   (complete Gaussian) or a provisional pilot fit.
#' @param ic Information criterion: \code{"prediction"} (mean-tensor
#'   reconstruction error, matching Gavish--Donoho at \eqn{M=2}),
#'   \code{"support"} (component detection with Sudakov--Fernique / Borell--TIS
#'   or white-tensor Monte Carlo calibration), \code{"bic"}, or \code{"chen_li"}.
#' @param alpha Upper tail level in \code{(0, 1)} for \code{ic = "support"}.
#' @param center Bro--Smilde across-mode centring for signed Gaussian identity
#'   fits without missing values: \code{FALSE} (none), \code{TRUE} (mode 1),
#'   length-\eqn{M} logical vector, or integer mode indices.
#' @param main_effects Mode-wise additive slab intercepts \eqn{\beta^{(m)}_{i_m}}
#'   for arbitrary exponential-family CP fits: \code{NULL}/\code{FALSE} (none),
#'   length-\eqn{M} logical vector, or integer mode indices.
#' @param ordered_mode Optional mode index in \code{1..3} for 3-way localised
#'   nonnegative identity-link CP (automatic-rank PARAFAC).
#' @param scope Penalty scope for \code{ordered_mode}: \code{"local"} (windowed)
#'   or \code{"global"}.
#' @param radius Half-width in slices along \code{ordered_mode} for local windows.
#' @param peak_cutoff Positive Pearson-score proposal threshold for ordered fits.
#' @param null_draws Number of white-Gaussian tensor Monte Carlo draws for
#'   empirical \code{ic = "support"} calibration (0 uses the analytic
#'   Sudakov--Fernique / Borell--TIS envelope).
#' @param sweeps Maximum joint cyclic refit passes per stage.
#' @param cycles Mode-update cycles per cyclic sweep.
#' @param anchors Number of additional starting directions in each birth step.
#' @param rounds Proposal rounds for \code{ordered_mode} fits.
#' @param init Optional starting list with \code{factors} (list of \eqn{M}
#'   matrices), optional \code{d}, and optional scalar \code{a}.
#' @param tol Relative convergence tolerance.
#' @param ridge_guard Logical; reject border-rank collinear degeneracy swaps in
#'   unconstrained real CP (\eqn{M \ge 3}).
#' @param materialize Logical or \code{NULL}; store full reconstructed
#'   \code{eta} and \code{mu} arrays in the returned object.
#' @param compiled Logical; use compiled C++17 OpenMP kernels when available.
#' @param bounds Optional length-2 numeric predictor range \code{c(lo, hi)}.
#' @param ncores Positive integer number of OpenMP threads. Leave \code{NULL}
#'   to use \code{max(1L, round(parallel::detectCores() / 2))}.
#' @param shape Optional per-mode shape constraint: a character vector of length
#'   1 (applied to all modes) or length \eqn{M} with values in
#'   \code{c("none", "unimodal", "logconcave")}. \code{"unimodal"} enforces
#'   exact \eqn{O(n_m)} prefix/suffix PAVA unimodality; \code{"logconcave"}
#'   enforces exact \eqn{O(q)} tridiagonal \eqn{\mathrm{LDL}^\top} discrete
#'   log-concavity (nonnegative on identity/non-log links, or concave on log
#'   links so \eqn{\exp(u)} is log-concave). Supported on both general
#'   \code{model = "cp"} and dense or sparse \code{ordered_mode} fits.
#' @param gpu Logical or \code{"auto"}: optional cross-platform OpenCL GPU
#'   acceleration for dense CP/GCP/NTF tensor sweeps (default \code{FALSE};
#'   see \code{\link{gpu_support}} for Windows/Linux/macOS prerequisites and
#'   automatic CPU fallback).
#' @return An object of class \code{"autoGTF"}. For CP, \code{k} is the
#'   selected component count. For Tucker, \code{unfolding_ranks} contains
#'   the screened dimensions after applying the supplied ceilings, while
#'   \code{ranks} and \code{k} are feasible core dimensions. No mode can
#'   have more independent directions than the product of the other
#'   dimensions. A zero in any mode gives a zero core in all modes.
#' @example examples/gtf.R
#' @export
gtf <- function(y, family = gaussian(), model = c("cp", "tucker"),
                        nonnegative = FALSE, sparse = FALSE, max_rank = NULL,
                        intercept = NULL, offset = NULL, trials = 1,
                        dispersion = NULL,
                        ic = c("prediction", "support", "bic", "chen_li"),
                        alpha = 0.05, center = FALSE, main_effects = NULL,
                        ordered_mode = NULL, scope = c("local", "global"),
                        radius = 40L, peak_cutoff = 6, null_draws = 0L,
                        sweeps = NULL, cycles = 2L, anchors = 3L, rounds = 1L,
                        init = NULL, tol = 1e-6, ridge_guard = TRUE,
                        materialize = NULL, compiled = TRUE, bounds = NULL,
                        ncores = NULL, shape = "none", gpu = FALSE) {
  model <- match.arg(model)
  ic <- match.arg(ic)
  scope <- match.arg(scope)
  stopifnot(length(alpha) == 1L, alpha > 0, alpha < 1)
  if (is.null(ncores)) ncores <- .default_ncores()
  if (!is.numeric(ncores) || length(ncores) != 1L || !is.finite(ncores) ||
      ncores < 1 || ncores != floor(ncores)) {
    stop("ncores must be a positive integer.")
  }
  ncores <- as.integer(ncores)
  .prev_thr <- .hpc_with_threads(blas = .hpc_blas_cap(ncores), openmp = ncores)
  on.exit(.hpc_restore_threads(.prev_thr), add = TRUE)
  if (is.function(family)) family <- family()
  if (!inherits(family, "family") && is.null(attr(family, "gtf_ext")))
    stop("Supply a scalar R GLM family object, gtf_nb(), or an extended family.")

  # Native complex-valued tensor path (dense / NA-incomplete / mixed real+complex CP & Tucker)
  if (is.complex(y)) {
    return(.gtf_complex(y = y, family = family, model = model, nonnegative = nonnegative,
                        sparse = sparse, max_rank = max_rank, dispersion = dispersion,
                        ic = ic, alpha = alpha, sweeps = sweeps, cycles = cycles, tol = tol,
                        materialize = materialize, ncores = ncores, shape = shape))
  }

  # Native zero-copy O(nnz) sparse COO/CSF ordered_mode fast path (never densifies!)
  if (inherits(y, "sparse_tensor") && !is.null(ordered_mode) && is.null(attr(family, "gtf_ext"))) {
    dims_sp <- as.integer(y$dims)
    M_sp <- length(dims_sp)
    sh_sp <- .parse_shape_gtf(shape, M_sp)
    sparse_modes_sp <- .parse_modes_arg(sparse, M_sp, "sparse")
    center_modes_sp <- if (is.logical(center) && length(center) == 1L && isTRUE(center)) 1L else which(.parse_modes_arg(center, M_sp, "center"))
    main_modes_sp <- .parse_modes_arg(main_effects, M_sp, "main_effects")
    if (model != "cp") stop("ordered_mode requires model = 'cp'.")
    stopifnot(length(ordered_mode) == 1L, ordered_mode %in% seq_len(M_sp))
    ordered_mode <- as.integer(ordered_mode)
    if (!isTRUE(nonnegative) || family$link != "identity" || length(center_modes_sp) > 0L ||
        any(main_modes_sp) || !isTRUE(compiled)) {
      stop("ordered_mode requires nonnegative=TRUE, identity link, no centring/main_effects, and compiled=TRUE.")
    }
    can_native_sparse <- isTRUE(y$missing_as_na) ||
      (family$family %in% c("gaussian", "poisson", "quasipoisson"))
    if (can_native_sparse) {
      if (is.null(max_rank)) max_rank <- as.integer(ceiling(dims_sp[ordered_mode] / 3))
      if (is.null(sweeps)) sweeps <- 8L
      if (is.null(materialize)) materialize <- FALSE
      ans <- .ordered_gtf_sparse(y, family, trials, offset, ic, alpha, dispersion, bounds,
                                 ordered_mode, as.integer(max_rank), as.integer(radius),
                                 as.integer(sweeps), as.integer(rounds), peak_cutoff, scope,
                                 sparse_modes_sp, isTRUE(materialize), ncores, sh_sp$id)
      f_out <- ans$family_resolved; ans$family_resolved <- NULL
      ans$family <- f_out; ans$criterion <- ic; ans$alpha <- alpha
      ans$trials <- trials; ans$ncores <- ncores
      class(ans) <- "autoGTF"
      return(ans)
    }
  }

  if (inherits(y, "sparseMatrix") || inherits(y, "sparse_tensor")) {
    y <- .unpack_sparse_tensor(y)
  }
  if (!is.null(attr(family, "gtf_ext"))) {
    sh_ext <- .parse_shape_gtf(shape, length(dim(y)))
    return(.gtf_extended(y = y, family = family, nonnegative = nonnegative,
                         sparse = sparse, max_rank = max_rank, offset = offset,
                         trials = trials, dispersion = dispersion, ic = ic,
                         alpha = alpha, sweeps = sweeps, cycles = cycles,
                         tol = tol, ncores = ncores,
                         shape_id = sh_ext$id, shape_names = sh_ext$names))
  }
  if (!is.function(family$valideta)) family$valideta <- function(x) TRUE
  if (!is.function(family$validmu)) family$validmu <- function(x) TRUE

  dims <- dim(y)
  if (is.null(dims) || length(dims) < 2L || any(dims < 2L)) {
    stop("Supply a numeric array of order >= 2 with every mode dimension >= 2.")
  }
  M <- length(dims)
  N <- prod(dims)
  if (!is.numeric(y) || is.complex(y) || N > .Machine$integer.max)
    stop("Supply a real numeric array with at most 2^31 - 1 cells.")
  if (!is.null(max_rank) && (!is.numeric(max_rank) ||
      !(length(max_rank) %in% c(1L, if (model == "tucker") M else 1L)) ||
      any(!is.finite(max_rank) | max_rank < 1 | max_rank != floor(max_rank) |
          max_rank > .Machine$integer.max)))
    stop("max_rank must contain positive integers, one for CP or one per mode for Tucker.")
  if (!is.null(init)) {
    if (model != "cp" || !is.null(ordered_mode) || !is.list(init) ||
        !is.list(init$factors) || length(init$factors) != M)
      stop("init must supply one factor matrix per mode for an ordinary CP fit.")
    for (m in seq_len(M)) {
      U <- init$factors[[m]]
      if (!is.matrix(U) || !is.numeric(U) || nrow(U) != dims[m] ||
          ncol(U) != ncol(init$factors[[1L]]) || any(!is.finite(U)) ||
          (isTRUE(nonnegative) && any(U < 0)))
        stop("init factor dimensions, values or signs are incompatible with this fit.")
    }
    ki <- ncol(init$factors[[1L]])
    if ((!is.null(init$d) && (!is.numeric(init$d) || length(init$d) != ki ||
          any(!is.finite(init$d) | init$d < 0))) ||
        (!is.null(init$a) && (!is.numeric(init$a) || length(init$a) != 1L ||
          !is.finite(init$a))))
      stop("Check init component weights and intercept.")
  }
  y <- array(as.numeric(y), dim = dims)
  if (any(is.infinite(y) | is.nan(y))) stop("Observed tensor entries must be finite (use NA for missing).")
  has_na <- anyNA(y)

  nn <- isTRUE(nonnegative)
  sh_parsed <- .parse_shape_gtf(shape, M)
  shape_id <- sh_parsed$id
  shape_names <- sh_parsed$names
  any_shape <- any(shape_id > 0L)
  sparse_modes <- .parse_modes_arg(sparse, M, "sparse")
  any_sparse <- any(sparse_modes)
  center_modes <- if (is.logical(center) && length(center) == 1L && isTRUE(center)) {
    1L
  } else {
    which(.parse_modes_arg(center, M, "center"))
  }
  main_modes <- .parse_modes_arg(main_effects, M, "main_effects")
  any_main <- any(main_modes)

  gauss_id <- (family$family == "gaussian" && family$link == "identity")
  if (is.null(materialize)) materialize <- (N <= 2e6)

  finish <- function(ans, f = family) {
    ans$family <- f
    ans$criterion <- ic
    ans$alpha <- alpha
    ans$trials <- trials
    ans$ncores <- ncores
    if (is.null(ans$sparse)) ans$sparse <- sparse_modes
    if (is.null(ans$shape)) ans$shape <- shape_names
    class(ans) <- "autoGTF"
    ans
  }

  if (!is.null(dispersion) && (!is.numeric(dispersion) || length(dispersion) != 1L ||
      !is.finite(dispersion) || dispersion <= 0))
    stop("Supply a finite positive dispersion.")
  # Path 1: Multilinear Tucker / HOSVD / HOOI (complete or masked EM-HOOI)
  if (model == "tucker") {
    if (!gauss_id || nn || any_sparse || any_main || any_shape || !is.null(ordered_mode)) {
      stop("model='tucker' currently supports signed dense Gaussian identity tensors without shape constraints.")
    }
    if (has_na && length(center_modes) > 0L) {
      stop("Bro-Smilde across-mode centring (center) in Tucker requires complete tensors.")
    }
    if (is.null(max_rank)) max_rank <- dims
    obs_tk <- !is.na(y)
    if (!any(obs_tk)) stop("Tensor has no observed entries.")
    if (length(trials) == 1L) {
      if (!is.finite(trials) || trials != 1) stop("Gaussian Tucker fits require unit trial totals.")
    } else {
      if (!identical(as.integer(dim(trials)), as.integer(dims)) ||
          any(!is.finite(trials[obs_tk])) || any(trials[obs_tk] != 1))
        stop("Gaussian Tucker fits require unit trial totals.")
    }
    tucker_offset <- if (is.null(offset)) 0 else offset
    if (!is.numeric(tucker_offset) || any(!is.finite(tucker_offset)) ||
        (length(tucker_offset) != 1L && !identical(dim(tucker_offset),dims)))
      stop("Supply a finite scalar or a matching offset array.")
    if (length(tucker_offset) == 1L) tucker_offset <- as.numeric(tucker_offset)
    ans <- .tucker_fit(y - tucker_offset, max_rank, dispersion, ic, alpha, center_modes,
                       materialize, tol)
    ans$offset <- tucker_offset
    if (materialize) ans$mu <- ans$eta <- ans$eta + tucker_offset
    return(finish(ans))
  }

  # Prepare trials & offset arrays
  obs_arr <- !is.na(y)
  if (!any(obs_arr)) stop("Tensor has no observed entries.")
  if (length(trials) == 1L) {
    w_arr <- array(as.numeric(trials), dim = dims)
  } else {
    stopifnot(identical(as.integer(dim(trials)), as.integer(dims)))
    w_arr <- array(as.numeric(trials), dim = dims)
  }
  stopifnot(all(is.finite(w_arr[obs_arr])), all(w_arr[obs_arr] > 0),
            all(w_arr[obs_arr] == floor(w_arr[obs_arr])))
  if (has_na) w_arr[!obs_arr] <- 0

  user_off <- !is.null(offset)
  if (is.null(offset)) {
    off_arr <- array(0, dim = dims)
  } else if (length(offset) == 1L) {
    off_arr <- array(as.numeric(offset), dim = dims)
  } else {
    stopifnot(identical(as.integer(dim(offset)), as.integer(dims)))
    off_arr <- array(as.numeric(offset), dim = dims)
  }
  stopifnot(all(is.finite(off_arr)))
  if (user_off) attr(off_arr, "user_supplied") <- TRUE

  # Path 2: Ordered-mode localised nonnegative CP (3-way automatic-rank PARAFAC)
  if (!is.null(ordered_mode)) {
    stopifnot(length(ordered_mode) == 1L, ordered_mode %in% seq_len(M))
    ordered_mode <- as.integer(ordered_mode)
    if (!nn || family$link != "identity" || length(center_modes) > 0L || any_main || !compiled) {
      stop("ordered_mode requires nonnegative=TRUE, identity link, no centring/main_effects, and compiled=TRUE.")
    }
    if (is.null(max_rank)) max_rank <- as.integer(ceiling(dims[ordered_mode] / 3))
    if (is.null(sweeps)) sweeps <- 8L
    P <- .model_gtf(family, y, w_arr, off_arr, dims, TRUE, ic, sparse_modes,
                    FALSE, rep(FALSE, M), dispersion, TRUE, sweeps, cycles,
                    anchors, tol, bounds, FALSE, ncores)
    P$alpha <- alpha
    if (P$autoNB) stop("Specify negative-binomial size theta for ordered_mode fits.")
    if (P$autoPhi && P$id != 1L) stop("Supply dispersion for ordered non-Poisson fits.")
    ans <- .ordered_gtf(array(P$y, dim = dims), w_arr, off_arr, P, ordered_mode, max_rank,
                        as.integer(radius), as.integer(sweeps), as.integer(rounds),
                        peak_cutoff, scope, sparse_modes, materialize, ncores, shape_id)
    ans$has_na <- has_na
    ans$missing_fraction <- mean(!obs_arr)
    ans$dispersion <- P$phi
    ans$dispersion_method <- "fixed"
    if (P$id == 5L) { ans$theta <- P$theta; ans$theta_estimated <- FALSE }
    ans$scope <- scope
    return(finish(ans, P$f))
  }

  # Path 3: General arbitrary-order CP / GCP / NTF / Sparse CP
  if (length(center_modes) > 0L) {
    if (!gauss_id || nn || has_na || any_main) {
      stop("Bro-Smilde across-mode centring (center) requires complete signed Gaussian identity tensors without main_effects. Use main_effects for exponential-family models.")
    }
    cen <- .center_tensor_gaussian(y - off_arr, center_modes)
    y_work <- cen$Y
    off_work <- array(0, dim = dims)
    mode_df_adj <- integer(M)
    mode_df_adj[center_modes] <- 1L
  } else {
    cen <- NULL
    y_work <- y
    off_work <- off_arr
    mode_df_adj <- as.integer(main_modes)
  }

  if (is.null(intercept)) {
    intercept <- !gauss_id && !any_main && !user_off && length(center_modes) == 0L
  }
  if (is.null(max_rank)) {
    max_rank <- max(2L, min(20L, as.integer(floor(sum(w_arr > 0) / (2 * sum(dims))))))
  }
  if (!is.null(init) && ki > max_rank) stop("init exceeds max_rank.")
  if (is.null(sweeps)) {
    sweeps <- if (nn && !any_sparse) 12L else 8L
  }

  if (!intercept && family$link == "identity" &&
      family$family %in% c("poisson", "quasipoisson") && nn) {
    off_work[off_work == 0] <- 1e-10
  }

  P <- .model_gtf(family, y_work, w_arr, off_work, dims, nn, ic, sparse_modes,
                  isTRUE(intercept), main_modes, dispersion, compiled,
                  as.integer(sweeps), as.integer(cycles), as.integer(anchors),
                  tol, bounds, isTRUE(ridge_guard), ncores)
  P$alpha <- alpha
  P$mode_df_adj <- mode_df_adj
  P$shape_id <- shape_id
  P$shape_names <- shape_names
  P$any_shape <- any_shape
  P$use_gpu <- !any_shape && isTRUE(compiled) && !is.null(P$native) &&
    (P$id %in% c(0L, 1L, 2L, 3L, 5L)) && (P$f$link %in% c("identity", "log", "logit")) &&
    .use_gpu_gtf(gpu, P$N, threshold = 250000)
  if (isTRUE(P$use_gpu)) on.exit(gtf_gpu_clear_cache_cpp(), add = TRUE)
  if (any_shape && is.null(P$native)) {
    stop("Shape constraints require compiled = TRUE with a built-in exponential family.")
  }

  # Optional white-tensor Monte Carlo calibration for ic = "support"
  mc_draws <- numeric(0)
  if (!.gtf_integer(null_draws, 0)) stop("null_draws must be a nonnegative integer.")
  if (null_draws > 0L) {
    if (ic != "support" || any_sparse || alpha * (1 + null_draws) < 1 - 1e-12) {
      stop("null_draws requires ic='support', dense factors, and at least 1/alpha - 1 draws.")
    }
    mc_seed <- as.integer(sample.int(1e7L, 1L))
    ne <- tensor_noise_edge(dims - mode_df_adj, alpha = alpha, draws = as.integer(null_draws),
                            n_starts = max(12L, anchors + 4L), seed = mc_seed, ncores = ncores)
    P$mc_threshold <- ne$support_threshold
    mc_draws <- ne$draws
  }

  if (P$autoPhi || P$autoNB) {
    P <- .estimate_gtf(P, max_rank)
  } else {
    P$disp_method <- "fixed"
  }

  z <- .search_gtf(P, as.integer(max_rank), init = init)
  z$model <- "cp"
  z$dims <- dims
  z$center_info <- cen
  z$main_modes <- main_modes
  z$offset <- if (length(unique(as.numeric(off_arr))) == 1L) off_arr[1L] else off_arr
  z$dispersion <- P$phi
  z$dispersion_method <- P$disp_method
  if (P$id == 5L) { z$theta <- P$theta; z$theta_estimated <- P$autoNB }
  z$pilot_rank <- P$pilot_rank
  z$constrained <- nn
  z$sparse <- sparse_modes
  z$solver <- if (is.null(P$native)) "R Fisher CP" else if (isTRUE(P$use_gpu)) "OpenCL GPU Fisher CP" else "compiled Fisher CP"
  z$backend <- if (isTRUE(P$use_gpu)) "gpu_opencl" else "cpu_openmp"
  z$null_draws <- mc_draws
  z$missing_fraction <- mean(!P$obs)

  # Restore centring & original offset for materialised predictions
  if (materialize) {
    eta_arr <- array(z$eta, dim = dims)
    if (!is.null(cen)) eta_arr <- .uncenter_tensor_gaussian(eta_arr, cen) + off_arr
    z$eta <- eta_arr
    z$mu <- array(P$f$linkinv(as.numeric(eta_arr)), dim = dims)
  } else {
    z$eta <- NULL
    z$mu <- NULL
  }
  finish(z, P$f)
}

#' Reconstruct fitted values or linear predictors from an autoGTF object
#'
#' @param object A fitted \code{autoGTF} object.
#' @param indices Optional list of length \eqn{M} specifying index subsets along
#'   each mode (use \code{NULL} elements to include all indices in that mode).
#' @param type Either \code{"response"} (fitted means) or \code{"link"} (linear
#'   predictors).
#' @param ... Reserved for S3 compatibility.
#' @return A numeric array of reconstructed values.
#' @example examples/predict.autoGTF.R
#' @export
predict.autoGTF <- function(object, indices = NULL,
                                type = c("response", "link"), ...) {
  type <- match.arg(type)
  dims <- object$dims
  M <- length(dims)
  if (isTRUE(object$is_complex)) {
    if (identical(object$model, "tucker")) {
      fit_c <- if (any(object$ranks == 0L)) array(0 + 0i, dim = dims) else
        .tucker_reconstruct_complex(object$core, object$factors)
      if (!is.null(indices)) {
        idx <- lapply(seq_len(M), function(m) if (is.null(indices[[m]])) seq_len(dims[m]) else indices[[m]])
        fit_c <- do.call(`[`, c(list(fit_c), idx, list(drop = FALSE)))
      }
      return(fit_c)
    }
    if (is.null(indices)) {
      idx <- lapply(dims, seq_len)
    } else {
      idx <- lapply(seq_len(M), function(m) if (is.null(indices[[m]])) seq_len(dims[m]) else as.integer(indices[[m]]))
    }
    sub_dims <- lengths(idx)
    if (object$k == 0L) return(array(0 + 0i, dim = sub_dims))
    fr <- lapply(seq_len(M), function(m) Re(object$factors[[m]][idx[[m]], , drop = FALSE]))
    fi <- lapply(seq_len(M), function(m) Im(object$factors[[m]][idx[[m]], , drop = FALSE]))
    rec <- complex_tensor_reconstruct_cpp(fr, fi, object$d, as.integer(sub_dims), object$ncores)
    return(array(complex(real = rec$re, imaginary = rec$im), dim = sub_dims))
  }
  if (identical(object$model, "tucker")) {
    if (!is.null(object$eta) && is.null(indices)) return(object$eta)
    fit_c <- if (any(object$ranks == 0L)) array(0, dim = dims) else
      .tucker_reconstruct(object$core, object$factors)
    out <- .uncenter_tensor_gaussian(fit_c, object$center_info) + object$offset
    if (!is.null(indices)) {
      stopifnot(is.list(indices), length(indices) == M)
      idx <- lapply(seq_len(M), function(m) if (is.null(indices[[m]])) seq_len(dims[m]) else indices[[m]])
      out <- do.call(`[`, c(list(out), idx, list(drop = FALSE)))
    }
    return(out)
  }

  # CP / ordered CP reconstruction
  if (is.null(indices)) {
    idx <- lapply(dims, seq_len)
  } else {
    stopifnot(is.list(indices), length(indices) == M)
    idx <- lapply(seq_len(M), function(m) if (is.null(indices[[m]])) seq_len(dims[m]) else as.integer(indices[[m]]))
  }
  sub_dims <- lengths(idx)
  sub_factors <- lapply(seq_len(M), function(m) object$factors[[m]][idx[[m]], , drop = FALSE])
  e <- if (object$k > 0L) {
    tensor_reconstruct(sub_factors, object$d, as.integer(sub_dims), object$ncores)
  } else {
    array(0, dim = sub_dims)
  }
  e <- e + object$a
  if (length(object$main_beta)) {
    for (m in seq_len(M)) {
      bm <- object$main_beta[[m]]
      if (length(bm)) {
        bm_s <- bm[idx[[m]]]
        inner <- if (m == 1L) 1L else prod(sub_dims[seq_len(m - 1L)])
        outer <- if (m == M) 1L else prod(sub_dims[(m + 1L):M])
        e <- e + array(rep(rep(bm_s, each = inner), times = outer), dim = sub_dims)
      }
    }
  }
  if (!is.null(object$center_info) && length(object$center_info$modes)) {
    # Add back Bro-Smilde centring on full tensor then slice if needed
    full_e <- if (is.null(indices)) {
      .uncenter_tensor_gaussian(e, object$center_info)
    } else {
      fe <- if (object$k > 0L) tensor_reconstruct(object$factors, object$d, dims, object$ncores) else array(0, dim = dims)
      fe <- .uncenter_tensor_gaussian(fe + object$a, object$center_info)
      do.call(`[`, c(list(fe), idx, list(drop = FALSE)))
    }
    e <- full_e
  }
  off <- object$offset
  if (inherits(off, "autoGTF_slice_offset")) {
    om <- attr(off, "ordered_mode")
    other <- setdiff(seq_len(M), om)
    off_sub_mat <- off[idx[[other[1L]]], idx[[other[2L]]], drop = FALSE]
    perm_o <- c(om, other)
    inv_p <- order(perm_o)
    off_arr <- array(rep(as.numeric(off_sub_mat), each = sub_dims[om]),
                     dim = sub_dims[perm_o])
    e <- e + aperm(off_arr, inv_p)
  } else if (length(off) == 1L) {
    e <- e + off
  } else {
    off_sub <- do.call(`[`, c(list(off), idx, list(drop = FALSE)))
    e <- e + off_sub
  }
  if (type == "link") return(e)
  array(object$family$linkinv(as.numeric(e)), dim = sub_dims)
}

#' Print a fitted autoGTF tensor factorisation
#'
#' @param x A fitted \code{autoGTF} object.
#' @param ... Reserved for S3 compatibility.
#' @return The fitted object, invisibly.
#' @usage \method{print}{autoGTF}(x, ...)
#' @example examples/print.autoGTF.R
#' @export
print.autoGTF <- function(x, ...) {
  fam_lbl <- if (isTRUE(x$is_complex)) paste0("complex ", x$family$family) else x$family$family
  cat("autoGTF  ", toupper(x$model), " | ", fam_lbl, " / ", x$family$link,
      " | dims = ", paste(x$dims, collapse = " x "), "\n", sep = "")
  if (identical(x$model, "tucker")) {
    cat("Tucker dimensions (", paste(x$ranks, collapse = ", "), ") | ",
        x$criterion, " | ", x$solver, "\n", sep = "")
    if (length(x$unfolding_ranks) && any(x$ranks != x$unfolding_ranks))
      cat("Separate unfolding screens (", paste(x$unfolding_ranks, collapse = ", "),
          ") reduced for a feasible core.\n", sep = "")
  } else {
    cat(x$k, " components | ", x$criterion, " | ", x$solver, sep = "")
    if (!is.null(x$missing_fraction) && x$missing_fraction > 0) {
      cat(sprintf(" | %.1f%% missing", 100 * x$missing_fraction))
    }
    cat("\n")
  }
  cat("Scaled deviance ", format(x$loss), "  penalty ", format(x$penalty),
      "  criterion ", format(x$gic), "\n", sep = "")
  if (isTRUE(x$cap_reached)) cat("Search ceiling reached. Check max_rank.\n")
  invisible(x)
}

#' Summarise a fitted autoGTF tensor factorisation
#'
#' @param object A fitted \code{autoGTF} object.
#' @param ... Reserved for S3 compatibility.
#' @return The fitted object, invisibly.
#' @usage \method{summary}{autoGTF}(object, ...)
#' @example examples/summary.autoGTF.R
#' @export
summary.autoGTF <- function(object, ...) {
  print.autoGTF(object)
  cat("Dispersion:", format(object$dispersion), paste0("(", object$dispersion_method, ")"),
      " | OpenMP threads:", object$ncores, "\n")
  if (identical(object$model, "cp") && object$k > 0L) {
    df <- data.frame(component = seq_len(object$k), weight = object$d)
    for (m in seq_len(length(object$dims))) {
      df[[paste0("nnz_m", m)]] <- colSums(object$factors[[m]] != 0)
    }
    if (!is.null(object$calibration)) {
      df$strength <- object$calibration$strength
      df$penalty <- object$calibration$component
    }
    print(df, digits = 4, row.names = FALSE)
  }
  invisible(object)
}
