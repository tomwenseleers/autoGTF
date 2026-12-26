#' Extended Harmonised Noise Families and Sparse Tensor Support for autoGTF
#'
#' Harmonises \pkg{autoGTF} with the broader \pkg{auto}-suite by adding:
#' \itemize{
#'   \item \code{gtf_zip()}: Zero-Inflated Poisson CP tensor factorisation via
#'     exact structural-zero EM wrapping compiled OpenMP \code{tensor_coordinate_sweep}.
#'   \item \code{gtf_zinb()}: Zero-Inflated Negative Binomial CP tensor
#'     factorisation (fixed or automatic \eqn{\theta}; ideal for multi-donor
#'     single-cell RNA-seq tensors).
#'   \item \code{gtf_dm()}: Overdispersed Dirichlet-Multinomial CP tensor
#'     factorisation along a compositional mode via exact Chinese-Restaurant-Table
#'     (CRT) Poisson Majorisation--Minimisation without pseudocounts.
#'   \item \code{gtf_student_t()}: Outlier-robust Student-\eqn{t} CP tensor
#'     factorisation via exact scale-mixture EM.
#'   \item \code{sparse_tensor()} & \code{csf_tensor()}: Coordinate-list (COO)
#'     and Compressed Sparse Fiber (CSF) sparse tensor containers accepted
#'     natively by \code{\link{gtf}} (including zero-copy \eqn{O(\mathrm{nnz})}
#'     \code{ordered_mode} fitting without dense array allocation, alongside
#'     \code{Matrix::dgCMatrix} for 2-way tensors).
#' }
#'
#' @param theta Positive NB2 size parameter for \code{gtf_zinb()}, or
#'   \code{NULL} to estimate automatically.
#' @param link Link function (default \code{"log"}).
#' @param mode Compositional mode index for \code{gtf_dm()} (default last mode
#'   \code{NULL}, e.g., taxa/genes mode).
#' @param df Student-\eqn{t} degrees of freedom \eqn{\nu > 1.5} (default \code{4}).
#' @param indices Integer matrix (\code{nnz x M}) of 1-based coordinates for
#'   \code{sparse_tensor()} and \code{csf_tensor()}.
#' @param values Numeric vector of length \code{nnz} of observed entries.
#' @param dims Integer vector of tensor mode dimensions.
#' @param mode_order Optional integer permutation of \code{1..length(dims)}
#'   defining outer-to-inner CSF fiber hierarchy (defaults to \code{seq_along(dims)}).
#' @param x Dense array, \code{Matrix::dgCMatrix}, \code{sparse_tensor}, or
#'   \code{csf_tensor} to convert via \code{as_csf_tensor()} / \code{as_coo_tensor()}.
#' @param missing_as_na Logical; if \code{TRUE}, unlisted entries are treated as
#'   missing (\code{NA}) for tensor completion; if \code{FALSE} (default),
#'   unlisted entries are structural zeros.
#' @param ... Further S3 arguments.
#' @return A tagged family object or \code{"sparse_tensor"} object.
#' @examples
#' set.seed(1)
#' dims <- c(14L, 10L, 8L)
#' M <- outer(outer(rnorm(dims[1]), rnorm(dims[2])), rnorm(dims[3]))
#'
#' # 1. 3-way ZINB (multi-donor scRNA-seq dropout) & ZIP
#' Y_zinb <- array(rnbinom(prod(dims), mu = exp(1.2 + 0.6 * M), size = 3), dims)
#' Y_zinb[runif(prod(dims)) < 0.30] <- 0
#' f_zinb <- gtf(Y_zinb, family = gtf_zinb(), max_rank = 2, ncores = 1)
#' c(rank = f_zinb$k, pi0 = round(f_zinb$pi0, 2))
#'
#' Y_zip <- array(rpois(prod(dims), exp(1.1 + 0.5 * M)), dims)
#' Y_zip[runif(prod(dims)) < 0.25] <- 0
#' gtf(Y_zip, family = gtf_zip(), max_rank = 2, ncores = 1)$k
#'
#' # 2. Mode-3 Dirichlet-Multinomial compositional tensor (zero pseudocounts)
#' A <- exp(0.7 + 0.5 * M)
#' Y_dm <- array(0, dims)
#' for (i in seq_len(dims[1])) for (j in seq_len(dims[2])) {
#'   g <- rgamma(dims[3], A[i, j, ], 1)
#'   Y_dm[i, j, ] <- as.numeric(rmultinom(1, 300, g / sum(g)))
#' }
#' gtf(Y_dm, family = gtf_dm(mode = 3L), max_rank = 2, ncores = 1)$k
#'
#' # 3. Outlier-robust Student-t tensor & coordinate-list sparse_tensor()
#' Y_rob <- 2.0 * M + array(rnorm(prod(dims), sd = 0.4), dims)
#' Y_rob[sample.int(prod(dims), 30)] <- Y_rob[sample.int(prod(dims), 30)] + 25
#' gtf(Y_rob, family = gtf_student_t(df = 4), max_rank = 2, ncores = 1)$k
#'
#' idx <- which(abs(M) > 0.3, arr.ind = TRUE)
#' st <- sparse_tensor(idx, M[idx] + rnorm(nrow(idx), sd = 0.2), dims, missing_as_na = TRUE)
#' gtf(st, family = gaussian(), max_rank = 2, ncores = 1)$k
#' @name gtf_extended_families
#' @export
gtf_zip <- function(link = "log") {
  f <- stats::poisson(link = link)
  attr(f, "gtf_ext") <- "zip"
  f
}

#' @rdname gtf_extended_families
#' @export
gtf_zinb <- function(theta = NULL, link = "log") {
  if (!is.null(theta)) stopifnot(is.numeric(theta), length(theta) == 1L, is.finite(theta), theta > 0)
  f <- gtf_nb(theta = theta, link = link)
  attr(f, "gtf_ext") <- "zinb"
  attr(f, "gtf_auto") <- is.null(theta)
  attr(f, "gtf_theta") <- if (is.null(theta)) 2 else as.numeric(theta)
  f
}

#' @rdname gtf_extended_families
#' @export
gtf_dm <- function(mode = NULL) {
  f <- stats::poisson(link = "log")
  attr(f, "gtf_ext") <- "dm"
  attr(f, "gtf_dm_mode") <- mode
  f
}

#' @rdname gtf_extended_families
#' @export
gtf_student_t <- function(df = 4) {
  stopifnot(is.numeric(df), length(df) == 1L, is.finite(df), df > 1.5)
  f <- stats::gaussian(link = "identity")
  attr(f, "gtf_ext") <- "student_t"
  attr(f, "gtf_df") <- as.numeric(df)
  f
}

#' @rdname gtf_extended_families
#' @export
sparse_tensor <- function(indices, values, dims, missing_as_na = FALSE) {
  dims <- as.integer(dims)
  M <- length(dims)
  if (M < 2L || anyNA(dims) || any(dims < 2L)) {
    stop("dims must be an integer vector of length >= 2 with entries >= 2.")
  }
  idx <- as.matrix(indices)
  storage.mode(idx) <- "integer"
  vals <- as.numeric(values)
  stopifnot(ncol(idx) == M, nrow(idx) == length(vals))
  if (nrow(idx) > 0L) {
    if (anyNA(idx)) stop("indices cannot contain NA.")
    for (m in seq_len(M)) {
      if (any(idx[, m] < 1L | idx[, m] > dims[m])) {
        stop(sprintf("indices in mode %d out of range [1, %d].", m, dims[m]))
      }
    }
    if (any(is.infinite(vals) | is.nan(vals))) stop("values must be finite.")
    # Aggregate duplicate coordinates cleanly when present
    ord <- do.call(order, lapply(seq_len(M), function(m) idx[, m]))
    idx <- idx[ord, , drop = FALSE]
    vals <- vals[ord]
    if (nrow(idx) > 1L) {
      same <- rep(TRUE, nrow(idx) - 1L)
      for (m in seq_len(M)) same <- same & (idx[-1L, m] == idx[-nrow(idx), m])
      if (any(same)) {
        grp <- cumsum(c(TRUE, !same))
        first <- !duplicated(grp)
        idx <- idx[first, , drop = FALSE]
        vals <- as.numeric(rowsum(vals, grp, reorder = FALSE))
      }
    }
  }
  structure(list(indices = idx, values = vals, dims = dims,
                 nnz = nrow(idx), missing_as_na = isTRUE(missing_as_na)),
            class = "sparse_tensor")
}

#' @rdname gtf_extended_families
#' @export
csf_tensor <- function(indices, values, dims, mode_order = NULL, missing_as_na = FALSE) {
  coo <- sparse_tensor(indices, values, dims, missing_as_na = missing_as_na)
  M <- length(coo$dims)
  if (is.null(mode_order)) {
    mode_order <- seq_len(M)
  } else {
    mode_order <- as.integer(mode_order)
    if (length(mode_order) != M || !setequal(mode_order, seq_len(M))) {
      stop("mode_order must be a permutation of 1..length(dims).")
    }
  }
  idx_p <- coo$indices[, mode_order, drop = FALSE]
  vals <- coo$values
  nnz <- nrow(idx_p)
  if (nnz > 0L) {
    ord <- do.call(order, lapply(seq_len(M), function(l) idx_p[, l]))
    idx_p <- idx_p[ord, , drop = FALSE]
    vals <- vals[ord]
  }
  # Build Smith-Karypis Compressed Sparse Fiber (CSF) tree pointers & fiber IDs
  fptr <- vector("list", M - 1L)
  fids <- vector("list", M)
  if (nnz == 0L) {
    for (l in seq_len(M - 1L)) fptr[[l]] <- 0L
    for (l in seq_len(M)) fids[[l]] <- integer(0)
  } else {
    # Track unique prefix nodes at each level 1..(M-1)
    fids[[M]] <- idx_p[, M]
    node_ids <- vector("list", M - 1L)
    for (l in seq_len(M - 1L)) {
      if (nnz == 1L) {
        chg <- TRUE
      } else {
        chg <- rep(FALSE, nnz)
        chg[1L] <- TRUE
        for (r in seq_len(l)) chg[-1L] <- chg[-1L] | (idx_p[-1L, r] != idx_p[-nnz, r])
      }
      starts_l <- which(chg)
      fids[[l]] <- idx_p[starts_l, l]
      node_ids[[l]] <- starts_l
    }
    # Link parent nodes at level l to child node spans at level l + 1
    for (l in seq_len(M - 1L)) {
      p_starts <- node_ids[[l]]
      if (l == M - 1L) {
        fptr[[l]] <- as.integer(c(p_starts - 1L, nnz))
      } else {
        c_starts <- node_ids[[l + 1L]]
        pos <- match(p_starts, c_starts)
        fptr[[l]] <- as.integer(c(pos - 1L, length(c_starts)))
      }
    }
  }
  structure(list(dims = coo$dims, mode_order = mode_order,
                 fptr = fptr, fids = fids, vals = vals,
                 nnz = nnz, missing_as_na = isTRUE(missing_as_na)),
            class = c("csf_tensor", "sparse_tensor"))
}

#' @rdname gtf_extended_families
#' @export
as_coo_tensor <- function(x) {
  if (inherits(x, "csf_tensor")) {
    M <- length(x$dims)
    nnz <- x$nnz
    if (nnz == 0L) {
      return(sparse_tensor(matrix(integer(0), 0L, M), numeric(0), x$dims, x$missing_as_na))
    }
    idx_p <- matrix(0L, nnz, M)
    idx_p[, M] <- x$fids[[M]]
    # Expand each level's fids down to the nnz leaves via nested fiber pointers
    # Start from leaf count per level-(M-1) node and lift upwards
    leaf_counts <- diff(x$fptr[[M - 1L]])
    idx_p[, M - 1L] <- rep.int(x$fids[[M - 1L]], leaf_counts)
    if (M >= 3L) {
      cur_counts <- leaf_counts
      for (l in seq.int(M - 2L, 1L, by = -1L)) {
        fp <- x$fptr[[l]]
        n_par <- length(x$fids[[l]])
        par_counts <- integer(n_par)
        for (i in seq_len(n_par)) {
          a <- fp[i] + 1L; b <- fp[i + 1L]
          if (b >= a) par_counts[i] <- sum(cur_counts[a:b])
        }
        idx_p[, l] <- rep.int(x$fids[[l]], par_counts)
        cur_counts <- par_counts
      }
    }
    inv_ord <- order(x$mode_order)
    idx <- idx_p[, inv_ord, drop = FALSE]
    return(structure(list(indices = idx, values = x$vals, dims = x$dims,
                          nnz = nnz, missing_as_na = x$missing_as_na),
                     class = "sparse_tensor"))
  }
  if (inherits(x, "sparse_tensor")) return(x)
  if (inherits(x, "sparseMatrix")) {
    sm <- methods::as(x, "TsparseMatrix")
    idx <- cbind(sm@i + 1L, sm@j + 1L)
    return(sparse_tensor(idx, sm@x, dim(x), missing_as_na = FALSE))
  }
  if (is.array(x) || is.matrix(x)) {
    dims <- dim(x)
    has_na <- anyNA(x)
    sel <- if (has_na) which(!is.na(x), arr.ind = TRUE) else which(x != 0, arr.ind = TRUE)
    return(sparse_tensor(sel, as.numeric(x[sel]), dims, missing_as_na = has_na))
  }
  stop("Cannot coerce object to COO sparse_tensor.")
}

#' @rdname gtf_extended_families
#' @export
as_csf_tensor <- function(x, mode_order = NULL, missing_as_na = NULL) {
  if (inherits(x, "csf_tensor") && (is.null(mode_order) || identical(as.integer(mode_order), x$mode_order)) &&
      (is.null(missing_as_na) || identical(isTRUE(missing_as_na), x$missing_as_na))) {
    return(x)
  }
  coo <- as_coo_tensor(x)
  mna <- if (is.null(missing_as_na)) coo$missing_as_na else isTRUE(missing_as_na)
  csf_tensor(coo$indices, coo$values, coo$dims, mode_order = mode_order, missing_as_na = mna)
}

#' @rdname gtf_extended_families
#' @export
print.sparse_tensor <- function(x, ...) {
  fmt <- if (inherits(x, "csf_tensor")) "CSF" else "COO"
  nnz <- if (!is.null(x$nnz)) x$nnz else length(x$values)
  N <- prod(as.double(x$dims))
  cat(sprintf("autoGTF %s sparse tensor | dims = %s | nnz = %d (%.2f%%) | unlisted = %s\n",
              fmt, paste(x$dims, collapse = " x "), nnz, 100 * nnz / max(1, N),
              if (isTRUE(x$missing_as_na)) "NA (missing)" else "0 (structural zero)"))
  if (inherits(x, "csf_tensor")) {
    cat("Fiber mode order:", paste(x$mode_order, collapse = " -> "), "\n")
  }
  invisible(x)
}

.unpack_sparse_tensor <- function(y) {
  if (inherits(y, "sparseMatrix")) return(as.matrix(y))
  if (inherits(y, "csf_tensor")) y <- as_coo_tensor(y)
  if (inherits(y, "sparse_tensor")) {
    arr <- array(if (y$missing_as_na) NA_real_ else 0.0, dim = y$dims)
    if (nrow(y$indices) > 0L) arr[y$indices] <- y$values
    return(arr)
  }
  y
}

# Reconstruct CP tensor from list of M factor matrices
.cp_reconstruct <- function(factors, dims) {
  M <- length(factors); k <- ncol(factors[[1L]])
  if (k == 0L) return(array(0.0, dim = dims))
  out <- numeric(prod(dims))
  for (q in seq_len(k)) {
    v <- factors[[1L]][, q]
    for (m in 2L:M) v <- outer(v, factors[[m]][, q])
    out <- out + as.numeric(v)
  }
  array(out, dim = dims)
}

# Rank-1 HOSVD seed from a residual array
.cp_seed_rank1 <- function(R_arr, dims, nonnegative = FALSE) {
  M <- length(dims)
  facs <- vector("list", M)
  for (m in seq_len(M)) {
    perm <- c(m, setdiff(seq_len(M), m))
    mat <- matrix(aperm(R_arr, perm), nrow = dims[m])
    sv <- svd(mat, nu = 1L, nv = 0L)
    u <- sv$u[, 1L]
    if (isTRUE(nonnegative)) u <- abs(u)
    facs[[m]] <- u
  }
  s <- max(1e-4, norm(matrix(R_arr), "F") / sqrt(prod(dims)))
  scale_m <- (s * 0.25)^(1 / M)
  lapply(facs, function(u) matrix(u * scale_m, ncol = 1L))
}

.gtf_extended <- function(y, family, nonnegative = FALSE, sparse = FALSE,
                          max_rank = NULL, offset = NULL, trials = 1,
                          dispersion = NULL, ic = "prediction", alpha = 0.05,
                          sweeps = 6L, cycles = 2L, tol = 1e-6, ncores = 1L,
                          shape_id = NULL, shape_names = NULL) {
  y <- .unpack_sparse_tensor(y)
  dims <- as.integer(dim(y)); M <- length(dims); N <- prod(dims)
  if (is.null(shape_id)) shape_id <- rep(0L, M)
  if (is.null(shape_names)) shape_names <- rep("none", M)
  obs <- is.finite(y)
  ext_type <- attr(family, "gtf_ext")
  if (is.null(max_rank)) max_rank <- min(8L, min(dims))
  max_rank <- as.integer(max_rank)
  if (is.null(sweeps)) sweeps <- 6L
  W_base <- array(1.0, dim = dims)
  if (length(trials) > 1L || trials != 1) W_base <- W_base * as.numeric(trials)
  W_base[!obs] <- 0.0
  off_arr <- if (is.null(offset)) array(0.0, dim = dims) else array(as.numeric(offset), dim = dims)

  # Sudakov-Fernique / Chen-Li tensor rank price on scaled deviance scale
  sum_d <- sum(dims)
  price_k <- if (ic == "chen_li") {
    max(dims) * log(max(2, min(dims))) * 1.5
  } else if (ic == "support") {
    (sqrt(sum_d) + sqrt(2 * log(1 / alpha)))^2 * 1.5
  } else {
    sum_d * (2.0 + log(max(2, M)))
  }

  make_gtf_fit <- function(factors, eta, mu, loss, pen, phi, extra = list()) {
    k <- ncol(factors[[1L]])
    out <- c(list(
      k = as.integer(k), factors = factors, d = rep(1.0, k), a = 0.0,
      dims = dims, eta = eta, mu = mu, loss = loss, penalty = pen,
      gic = loss + pen, dispersion = phi, family = family,
      criterion = ic, alpha = alpha, trials = trials,
      offset = if (is.null(offset)) 0 else offset,
      sparse = .parse_modes_arg(sparse, M, "sparse"),
      shape = shape_names,
      ncores = ncores, model = "cp", has_na = !all(obs),
      missing_fraction = mean(!obs), cap_reached = (k >= max_rank)
    ), extra)
    class(out) <- "autoGTF"
    out
  }

  # 1. ZIP / ZINB Tensor Factorisation via exact EM + compiled tensor_coordinate_sweep
  if (ext_type %in% c("zip", "zinb")) {
    Y0 <- ifelse(obs, pmax(y, 0.0), 0.0)
    is_zero <- obs & (Y0 <= 1e-12)
    is_zinb <- (ext_type == "zinb")
    theta <- if (!is_zinb) Inf else if (!is.null(attr(family, "gtf_theta"))) attr(family, "gtf_theta") else 3.0
    auto_th <- is_zinb && isTRUE(attr(family, "gtf_auto"))
    pos_mean <- mean(Y0[obs & Y0 > 0]); if (!is.finite(pos_mean)) pos_mean <- 1.0
    pi0 <- max(0.01, min(0.85, mean(is_zero) - exp(-pos_mean)))
    eta_base <- off_arr + log(max(1e-3, pos_mean))
    cfg <- c(if (is_zinb) 5L else 1L, 1L, if (is_zinb) theta else 1.0, -20.0, 20.0, 1.0)

    eval_zi <- function(eta_a, p0, th = theta) {
      mu_a <- exp(pmax(pmin(eta_a, 20), -20))
      lc0 <- if (is_zinb) th * log(th / (th + mu_a)) else -mu_a
      lz <- log(pmax(p0 + (1 - p0) * exp(lc0), 1e-15))
      lp <- if (is_zinb) {
        log(pmax(1 - p0, 1e-15)) + lgamma(Y0 + th) - lgamma(th) - lgamma(Y0 + 1) +
          lc0 + Y0 * log(pmax(mu_a / (th + mu_a), 1e-15))
      } else {
        log(pmax(1 - p0, 1e-15)) + Y0 * log(pmax(mu_a, 1e-15)) - mu_a - lgamma(Y0 + 1)
      }
      -2.0 * sum(W_base * ifelse(is_zero, lz, ifelse(obs, lp, 0.0)))
    }

    factors <- lapply(dims, function(dm) matrix(0, dm, 0))
    eta <- eta_base
    best <- make_gtf_fit(factors, eta, exp(eta), eval_zi(eta, pi0), 0, 1.0,
                         extra = list(pi0 = pi0, theta = if (is_zinb) theta else NULL))

    for (k_c in seq_len(max_rank)) {
      mu_c <- exp(pmax(pmin(eta, 20), -20))
      pc0 <- if (is_zinb) (theta / (theta + mu_c))^theta else exp(-mu_c)
      tau <- ifelse(is_zero, pi0 / pmax(pi0 + (1 - pi0) * pc0, 1e-15), 0.0)
      W_em <- W_base * (1 - tau)
      res_a <- W_em * (Y0 - mu_c) / sqrt(pmax(mu_c, 1e-4))
      f1 <- .cp_seed_rank1(res_a, dims, nonnegative)
      f_try <- Map(cbind, factors, f1)
      eta_try <- eta + .cp_reconstruct(f1, dims)
      p0_try <- pi0; th_try <- theta
      for (em_it in seq_len(max(5L, sweeps))) {
        mu_t <- exp(pmax(pmin(eta_try, 20), -20))
        pc0 <- if (is_zinb) (th_try / (th_try + mu_t))^th_try else exp(-mu_t)
        tau <- ifelse(is_zero, p0_try / pmax(p0_try + (1 - p0_try) * pc0, 1e-15), 0.0)
        W_em <- W_base * (1 - tau)
        p0_try <- max(1e-4, min(0.95, sum(tau) / max(1, sum(obs))))
        if (auto_th && em_it >= 2L) {
          ok_w <- W_em > 1e-6
          y_w <- Y0[ok_w]; m_w <- mu_t[ok_w]; wt_w <- W_em[ok_w]
          opt_th <- tryCatch(stats::optimize(function(lt) {
            -sum(wt_w * stats::dnbinom(round(y_w), mu = m_w, size = exp(lt), log = TRUE))
          }, c(-0.5, 4.5), tol = 1e-2), error = function(e) list(minimum = log(th_try)))
          th_try <- exp(opt_th$minimum); cfg[3L] <- th_try
        }
        sw <- tensor_coordinate_sweep(as.numeric(Y0), as.numeric(W_em), as.numeric(eta_try),
                                      f_try, dims, cfg, rep(0, M), isTRUE(nonnegative),
                                      cycles, 0L, ncores, shape_id)
        f_try <- sw$factors
        eta_try <- array(sw$eta, dim = dims)
      }
      lk <- eval_zi(eta_try, p0_try, th_try); pk <- k_c * price_k
      if (lk + pk < best$gic) {
        factors <- f_try; eta <- eta_try; pi0 <- p0_try; theta <- th_try
        best <- make_gtf_fit(factors, eta, exp(eta), lk, pk, 1.0,
                             extra = list(pi0 = pi0, theta = if (is_zinb) theta else NULL))
      } else break
    }
    return(best)
  }

  # 2. Overdispersed Dirichlet-Multinomial Tensor Factorisation (CRT-Poisson MM along mode `dm_mode`)
  if (ext_type == "dm") {
    dm_mode <- attr(family, "gtf_dm_mode")
    if (is.null(dm_mode)) dm_mode <- M
    dm_mode <- as.integer(dm_mode)
    Y0 <- ifelse(obs, pmax(y, 0.0), 0.0)
    other_modes <- setdiff(seq_len(M), dm_mode)
    N_slice <- apply(Y0, other_modes, sum)
    p_comp <- dims[dm_mode]
    # Broadcast helper along dm_mode
    bcast <- function(arr_red) {
      perm_back <- order(c(other_modes, dm_mode))
      aperm(array(rep(as.numeric(arr_red), times = p_comp), dim = c(dims[other_modes], p_comp)), perm_back)
    }
    p_bar <- pmax(apply(Y0, dm_mode, sum) / max(1, sum(Y0)), 1e-4)
    init_A <- min(40, max(2, p_comp * 0.4))
    eta <- aperm(array(rep(log(init_A * p_bar), each = prod(dims[other_modes])),
                       dim = c(dims[other_modes], p_comp)), order(c(other_modes, dm_mode)))
    cfg <- c(1L, 1L, 1.0, -14.0, 14.0, 1.0)
    eval_dm <- function(eta_a) {
      A_a <- exp(pmax(pmin(eta_a, 12), -12)) * obs
      A_sum <- pmax(apply(A_a, other_modes, sum), 1e-8)
      ll <- sum(lgamma(N_slice + 1) + lgamma(A_sum) - lgamma(N_slice + A_sum)) +
            sum(ifelse(obs, lgamma(Y0 + A_a) - lgamma(pmax(A_a, 1e-12)) - lgamma(Y0 + 1), 0.0))
      -2.0 * ll
    }
    factors <- lapply(dims, function(dm) matrix(0, dm, 0))
    A0 <- exp(eta)
    best <- make_gtf_fit(factors, eta, A0 / bcast(pmax(apply(A0, other_modes, sum), 1e-8)),
                         eval_dm(eta), 0, 1.0, extra = list(alpha_dm = A0, compositional_mode = dm_mode))

    for (k_c in seq_len(max_rank)) {
      A_c <- exp(pmax(pmin(eta, 12), -12))
      A_s <- pmax(apply(A_c * obs, other_modes, sum), 1e-8)
      y_crt <- ifelse(obs & Y0 > 0, A_c * (digamma(Y0 + A_c) - digamma(A_c)), 0.0)
      e_crt <- bcast(pmax(digamma(N_slice + A_s) - digamma(A_s), 1e-8))
      f1 <- .cp_seed_rank1(y_crt - e_crt * A_c, dims, nonnegative)
      f_try <- Map(cbind, factors, f1)
      eta_try <- eta + .cp_reconstruct(f1, dims)
      for (mm_it in seq_len(max(5L, sweeps))) {
        A_t <- exp(pmax(pmin(eta_try, 12), -12))
        A_s <- pmax(apply(A_t * obs, other_modes, sum), 1e-8)
        y_crt <- ifelse(obs & Y0 > 0, A_t * (digamma(Y0 + A_t) - digamma(A_t)), 0.0)
        e_crt <- bcast(pmax(digamma(N_slice + A_s) - digamma(A_s), 1e-8))
        eta_sh <- eta_try + log(e_crt)
        sw <- tensor_coordinate_sweep(as.numeric(y_crt), as.numeric(W_base), as.numeric(eta_sh),
                                      f_try, dims, cfg, rep(0, M), isTRUE(nonnegative),
                                      cycles, 0L, ncores, shape_id)
        f_try <- sw$factors
        eta_try <- array(sw$eta, dim = dims) - log(e_crt)
      }
      lk <- eval_dm(eta_try); pk <- k_c * price_k
      if (lk + pk < best$gic) {
        factors <- f_try; eta <- eta_try
        A_f <- exp(pmax(pmin(eta, 12), -12))
        best <- make_gtf_fit(factors, eta, A_f / bcast(pmax(apply(A_f, other_modes, sum), 1e-8)),
                             lk, pk, 1.0, extra = list(alpha_dm = A_f, compositional_mode = dm_mode))
      } else break
    }
    return(best)
  }

  # 3. Outlier-Robust Student-t CP Tensor Factorisation
  nu <- attr(family, "gtf_df")
  eta_base <- off_arr
  phi_use <- if (!is.null(dispersion)) as.numeric(dispersion) else {
    max(1e-4, stats::mad((y - eta_base)[obs], constant = 1.4826)^2)
  }
  cfg <- c(0L, 0L, 1.0, -Inf, Inf, phi_use)
  eval_t <- function(eta_a) {
    r <- y - eta_a
    sum(W_base * ifelse(obs, (nu + 1) * log1p((r * r) / (nu * phi_use)), 0.0))
  }
  factors <- lapply(dims, function(dm) matrix(0, dm, 0))
  eta <- eta_base
  best <- make_gtf_fit(factors, eta, eta, eval_t(eta), 0, phi_use)

  for (k_c in seq_len(max_rank)) {
    r0 <- ifelse(obs, y - eta, 0.0)
    r0 <- r0 * (nu + 1) / (nu + r0^2 / phi_use)
    f1 <- .cp_seed_rank1(r0, dims, nonnegative)
    f_try <- Map(cbind, factors, f1)
    eta_try <- eta + .cp_reconstruct(f1, dims)
    for (em_it in seq_len(max(6L, sweeps))) {
      r <- ifelse(obs, y - eta_try, 0.0)
      W_em <- W_base * (nu + 1) / (nu + (r * r) / phi_use)
      Y_em <- ifelse(obs, y, 0.0)
      sw <- tensor_coordinate_sweep(as.numeric(Y_em), as.numeric(W_em), as.numeric(eta_try),
                                    f_try, dims, cfg, rep(0, M), isTRUE(nonnegative),
                                    cycles, 0L, ncores, shape_id)
      f_try <- sw$factors
      eta_try <- array(sw$eta, dim = dims)
    }
    lk <- eval_t(eta_try); pk <- k_c * price_k
    if (lk + pk < best$gic) {
      factors <- f_try; eta <- eta_try
      best <- make_gtf_fit(factors, eta, eta, lk, pk, phi_use)
    } else break
  }
  best
}

#' Single-Tensor Poisson Count Thinning Confirmation for autoGTF
#'
#' Splits a single nonnegative integer Poisson tensor \code{y} via exact
#' binomial count thinning \eqn{Y_{\mathrm{tr}} \sim \mathrm{Binomial}(Y, \rho)}
#' and validates discovered CP components on the strictly independent complement
#' \eqn{Y_{\mathrm{val}} = Y - Y_{\mathrm{tr}}} via \code{\link{validate_terms}}.
#'
#' @param y Nonnegative integer count array (\code{NA}s allowed).
#' @param train_frac Thinning fraction \eqn{\rho \in (0, 1)} (default \code{0.5}).
#' @param family Poisson family (default \code{poisson("log")}).
#' @param control \code{"FWER"} or \code{"FDR"}.
#' @param alpha Nominal error level in \code{(0, 1)}.
#' @param seed Random seed.
#' @param ... Additional arguments passed to \code{\link{gtf}}.
#' @return A list with \code{fit}, \code{validation}, and \code{confirmed_terms}.
#' @examples
#' set.seed(2)
#' dims <- c(14L, 10L, 8L)
#' M <- outer(outer(rnorm(dims[1]), rnorm(dims[2])), rnorm(dims[3]))
#' Y <- array(rpois(prod(dims), exp(1.5 + 0.6 * M)), dims)
#' res <- confirm_thinning(Y, train_frac = 0.5, max_rank = 2, control = "FWER", ncores = 1)
#' res$confirmed_terms
#' @export
confirm_thinning <- function(y, train_frac = 0.5, family = stats::poisson("log"),
                             control = c("FWER", "FDR"), alpha = 0.05,
                             seed = 1L, ...) {
  control <- match.arg(control)
  ya <- .unpack_sparse_tensor(y); dims <- dim(ya)
  obs <- is.finite(ya)
  if (any(ya[obs] < 0) || any(ya[obs] != floor(ya[obs]))) {
    stop("confirm_thinning() requires nonnegative integer Poisson counts.")
  }
  stopifnot(train_frac > 0, train_frac < 1)
  set.seed(seed)
  Y_tr <- array(NA_real_, dim = dims)
  Y_tr[obs] <- stats::rbinom(sum(obs), as.integer(ya[obs]), train_frac)
  Y_val <- ya - Y_tr
  ratio <- (1 - train_frac) / train_frac
  fit_tr <- gtf(Y_tr, family = family, ...)
  off_val <- if (family$link == "log") log(ratio) else NULL
  fit_sc <- fit_tr
  if (family$link == "identity" && fit_tr$k > 0L) fit_sc$d <- fit_tr$d * ratio
  val <- if (fit_tr$k > 0L) {
    validate_terms(fit_sc, Y_val, offset = off_val, control = control, alpha = alpha, null = "fixed")
  } else data.frame(component = integer(0), confirmed = logical(0))
  ok <- !is.na(val$confirmed) & as.logical(val$confirmed)
  list(fit = fit_tr, validation = val, confirmed_terms = val$component[ok])
}
