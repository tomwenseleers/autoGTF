# Mode-m unfolding of tensor Y into an n_m x (N / n_m) matrix.
.unfold <- function(Y, m) {
  dims <- dim(Y)
  M <- length(dims)
  perm <- c(m, seq_len(M)[-m])
  Yp <- aperm(Y, perm)
  dim(Yp) <- c(dims[m], length(Y) / dims[m])
  Yp
}

# Fold an n_m x (N / n_m) matrix back into a tensor with shape dims.
.fold <- function(mat, m, dims) {
  M <- length(dims)
  perm <- c(m, seq_len(M)[-m])
  arr <- array(mat, dim = dims[perm])
  aperm(arr, order(perm))
}

# n-mode product of tensor Y with matrix A (r x n_m) along mode m.
.mode_prod <- function(Y, A, m) {
  dims <- dim(Y)
  Ym <- .unfold(Y, m)
  res <- A %*% Ym
  dims_new <- dims
  dims_new[m] <- nrow(A)
  .fold(res, m, dims_new)
}

# Reconstruct Tucker tensor G x_1 U_1 x_2 ... x_M U_M.
.tucker_reconstruct <- function(G, factors) {
  out <- G
  for (m in seq_along(factors)) {
    out <- .mode_prod(out, factors[[m]], m)
  }
  out
}

# Exact Gavish-Donoho squared hard threshold in noise units for an a x b matrix.
.gd_matrix_threshold <- function(a, b) {
  tensor_prediction_threshold(c(a,b))
}

# Bro-Smilde across-mode centring (commuting orthogonal projections along
# specified modes) for Gaussian arrays. Returns centred tensor + mean slices.
.center_tensor_gaussian <- function(Y, modes) {
  dims <- dim(Y)
  M <- length(dims)
  if (!length(modes)) return(list(Y = Y, shifts = list(), modes = integer(0)))
  shifts <- vector("list", length(modes))
  cur <- Y
  for (idx in seq_along(modes)) {
    m <- modes[idx]
    other <- seq_len(M)[-m]
    mu_m <- apply(cur, other, mean)
    shifts[[idx]] <- mu_m
    # Subtract mu_m broadcast along mode m
    perm <- c(m, other)
    cur_p <- aperm(cur, perm)
    dim(cur_p) <- c(dims[m], length(cur) / dims[m])
    cur_p <- sweep(cur_p, 2L, as.vector(mu_m), "-")
    dim(cur_p) <- dims[perm]
    cur <- aperm(cur_p, order(perm))
  }
  list(Y = cur, shifts = shifts, modes = modes)
}

# Add back Bro-Smilde centring shifts in reverse order.
.uncenter_tensor_gaussian <- function(Y, center_info) {
  if (is.null(center_info) || !length(center_info$modes)) return(Y)
  dims <- dim(Y)
  M <- length(dims)
  cur <- Y
  for (idx in rev(seq_along(center_info$modes))) {
    m <- center_info$modes[idx]
    other <- seq_len(M)[-m]
    mu_m <- center_info$shifts[[idx]]
    perm <- c(m, other)
    cur_p <- aperm(cur, perm)
    dim(cur_p) <- c(dims[m], length(cur) / dims[m])
    cur_p <- sweep(cur_p, 2L, as.vector(mu_m), "+")
    dim(cur_p) <- dims[perm]
    cur <- aperm(cur_p, order(perm))
  }
  cur
}

# Helper: enforce feasible Tucker core dimensions r_m <= prod(r_{-m})
.tucker_feasible <- function(ranks) {
  if (any(ranks <= 0L)) return(rep(0L, length(ranks)))
  m <- which.max(ranks)
  r <- prod(ranks[-m])
  if (ranks[m] > r) ranks[m] <- as.integer(r)
  as.integer(ranks)
}

# Helper: monotone EM-HOOI on observed entries for fixed positive Tucker ranks
.em_hooi <- function(Y0, obs, ranks, tol = 1e-6, max_iter = 40L) {
  dims <- dim(Y0)
  M <- length(dims)
  rho <- mean(obs)
  Y_imp <- Y0 / max(rho, 0.05)
  factors <- vector("list", M)
  for (m in seq_len(M)) {
    Ym <- .unfold(Y_imp, m)
    if (dims[m] <= ncol(Ym)) {
      eg <- eigen(tcrossprod(Ym), symmetric = TRUE)
      factors[[m]] <- eg$vectors[, seq_len(ranks[m]), drop = FALSE]
    } else {
      sv <- svd(Ym, nu = ranks[m], nv = 0L)
      factors[[m]] <- sv$u[, seq_len(ranks[m]), drop = FALSE]
    }
  }
  prev_rss <- Inf
  core <- NULL
  fit_c <- array(0, dim = dims)
  for (it in seq_len(max_iter)) {
    for (m in seq_len(M)) {
      Z <- Y_imp
      for (l in seq_len(M)) {
        if (l != m) Z <- .mode_prod(Z, t(factors[[l]]), l)
      }
      Zm <- .unfold(Z, m)
      if (dims[m] <= ncol(Zm)) {
        eg <- eigen(tcrossprod(Zm), symmetric = TRUE)
        factors[[m]] <- eg$vectors[, seq_len(ranks[m]), drop = FALSE]
      } else {
        sv <- svd(Zm, nu = ranks[m], nv = 0L)
        factors[[m]] <- sv$u[, seq_len(ranks[m]), drop = FALSE]
      }
    }
    core <- Y_imp
    for (m in seq_len(M)) core <- .mode_prod(core, t(factors[[m]]), m)
    fit_c <- .tucker_reconstruct(core, factors)
    rss <- sum((Y0[obs] - fit_c[obs])^2)
    Y_imp <- fit_c
    Y_imp[obs] <- Y0[obs]
    if (it > 1L && abs(prev_rss - rss) <= tol * (1 + rss)) break
    prev_rss <- rss
  }
  list(core = core, factors = factors, fit = fit_c, rss = prev_rss)
}

# Masked EM-HOOI automatic multilinear-rank Tucker completion
.tucker_fit_masked <- function(Y, max_rank, dispersion, ic, alpha,
                               materialize, tol, max_iter = 45L) {
  dims <- dim(Y)
  M <- length(dims)
  N <- length(Y)
  obs <- !is.na(Y)
  n_obs <- sum(obs)
  rho <- n_obs / N
  if (n_obs < 1L) stop("Tensor has no observed entries.")
  Y0 <- Y
  Y0[!obs] <- 0

  if (length(max_rank) == 1L) {
    max_r <- pmin(dims, rep(as.integer(max_rank), M))
  } else {
    stopifnot(length(max_rank) == M)
    max_r <- pmin(dims, as.integer(max_rank))
  }

  # Estimate dispersion via masked EM-HOOI pilot when unknown
  if (is.null(dispersion)) {
    r_pil <- pmin(max_r, pmax(1L, pmin(4L, as.integer(floor(dims / 4)))))
    r_pil <- .tucker_feasible(r_pil)
    df_pil <- prod(r_pil) + sum(r_pil * (dims - r_pil))
    if (all(r_pil > 0L) && n_obs > df_pil + 5L) {
      pil <- .em_hooi(Y0, obs, r_pil, tol = 1e-4, max_iter = 20L)
      phi <- max(1e-10, pil$rss / (n_obs - df_pil))
    } else {
      phi <- max(1e-10, stats::var(Y0[obs]))
    }
    disp_method <- "pilot masked Tucker"
  } else {
    phi <- dispersion
    disp_method <- "fixed"
  }

  # Mode-by-mode unfolding thresholds (matching complete Tucker)
  mode_thresh <- numeric(M)
  mode_sv <- vector("list", M)
  ranks <- integer(M)
  for (m in seq_len(M)) {
    a <- dims[m]
    b <- prod(dims[-m])
    thr <- switch(ic,
      prediction = .gd_matrix_threshold(a, b),
      support = (sqrt(a) + sqrt(b) + sqrt(2 * log(M / alpha)))^2,
      bic = (a + b - 1) * log(n_obs),
      chen_li = max(a, b) * log(min(a, b))
    )
    mode_thresh[m] <- thr
    Ym <- .unfold(Y0, m)
    s2 <- if (dims[m] <= ncol(Ym)) pmax(0, eigen(tcrossprod(Ym), symmetric = TRUE, only.values = TRUE)$values) else svd(Ym, nu = 0L, nv = 0L)$d^2
    mode_sv[[m]] <- sqrt(s2 / rho)
    ranks[m] <- as.integer(min(max_r[m], sum((s2 / (rho * phi)) > thr)))
  }
  unfolding_ranks <- ranks

  # If any mode passed the initial masked screen, allow iterative residual re-screening
  # so strong signal mask-noise does not hide weaker modes.
  if (any(ranks > 0L)) {
    ranks <- pmax(1L, ranks)
    ranks <- .tucker_feasible(ranks)
    for (round in seq_len(8L)) {
      sol <- .em_hooi(Y0, obs, ranks, tol = max(tol, 1e-5), max_iter = 25L)
      R_res <- array(0, dim = dims)
      R_res[obs] <- Y0[obs] - sol$fit[obs]
      grew <- FALSE
      for (m in seq_len(M)) {
        if (ranks[m] >= max_r[m]) next
        Rm <- .unfold(R_res, m)
        s1_sq <- if (dims[m] <= ncol(Rm)) {
          max(0, eigen(tcrossprod(Rm), symmetric = TRUE, only.values = TRUE)$values[1L])
        } else {
          svd(Rm, nu = 0L, nv = 0L)$d[1L]^2
        }
        if ((s1_sq / (rho * phi)) > mode_thresh[m]) {
          cand_r <- ranks
          cand_r[m] <- cand_r[m] + 1L
          if (cand_r[m] <= prod(cand_r[-m])) {
            ranks <- as.integer(cand_r)
            grew <- TRUE
          }
        }
      }
      if (!grew) break
    }
    unfolding_ranks <- pmax(unfolding_ranks, ranks)
    ranks <- .tucker_feasible(ranks)
  }

  # Final tight EM-HOOI solve & null check
  null_loss <- sum(Y0[obs]^2) / phi
  if (any(ranks == 0L)) {
    ranks[] <- 0L
    factors <- lapply(dims, function(dm) matrix(0, dm, 0L))
    core <- array(0, dim = ranks)
    fit_c <- array(0, dim = dims)
    loss <- null_loss
    pen <- 0
  } else {
    sol <- .em_hooi(Y0, obs, ranks, tol = tol, max_iter = max_iter)
    loss <- sol$rss / phi
    df_tucker <- prod(ranks) + sum(ranks * (dims - ranks))
    pen <- if (ic == "bic") df_tucker * log(n_obs) else 2 * df_tucker
    if (null_loss - loss <= min(mode_thresh)) {
      ranks[] <- 0L
      factors <- lapply(dims, function(dm) matrix(0, dm, 0L))
      core <- array(0, dim = ranks)
      fit_c <- array(0, dim = dims)
      loss <- null_loss
      pen <- 0
    } else {
      core <- sol$core
      factors <- sol$factors
      fit_c <- sol$fit
    }
  }

  list(
    model = "tucker",
    k = ranks,
    ranks = ranks,
    unfolding_ranks = unfolding_ranks,
    core = core,
    factors = factors,
    d = numeric(0),
    a = 0,
    main_effects = list(),
    center_info = list(Y = Y0, shifts = list(), modes = integer(0)),
    loss = loss,
    penalty = pen,
    gic = loss + pen,
    dispersion = phi,
    dispersion_method = disp_method,
    mode_sv = mode_sv,
    mode_thresholds = mode_thresh,
    solver = "EM-HOOI",
    dims = dims,
    has_na = TRUE,
    missing_fraction = 1 - rho,
    eta = if (materialize) fit_c else NULL,
    mu = if (materialize) fit_c else NULL,
    cap_reached = any(unfolding_ranks == max_r & max_r < dims)
  )
}

# Automatic multilinear-rank Tucker / HOSVD / HOOI for Gaussian tensors.
.tucker_fit <- function(Y, max_rank, dispersion, ic, alpha, center_modes,
                        materialize, tol, max_iter = 25L) {
  if (anyNA(Y)) {
    return(.tucker_fit_masked(Y, max_rank, dispersion, ic, alpha,
                              materialize, tol, max_iter = max(max_iter, 45L)))
  }
  dims <- dim(Y)
  M <- length(dims)
  N <- length(Y)
  cen <- .center_tensor_gaussian(Y, center_modes)
  Yc <- cen$Y
  df_adj <- integer(M)
  if (length(center_modes)) df_adj[center_modes] <- 1L
  dims_eff <- dims - df_adj

  # Estimate noise variance via balanced matricisation Gavish-Donoho median
  if (is.null(dispersion)) {
    phi <- .spectral_sigma2(Yc, df_adj = sum(df_adj))
    disp_method <- "spectral"
  } else {
    phi <- dispersion
    disp_method <- "fixed"
  }

  if (length(max_rank) == 1L) {
    max_r <- pmin(dims_eff, rep(as.integer(max_rank), M))
  } else {
    stopifnot(length(max_rank) == M)
    max_r <- pmin(dims_eff, as.integer(max_rank))
  }

  # Mode-by-mode HOSVD rank selection via unfolding spectral thresholds
  ranks <- integer(M)
  factors <- vector("list", M)
  mode_sv <- vector("list", M)
  mode_thresh <- numeric(M)

  for (m in seq_len(M)) {
    Ym <- .unfold(Yc, m)
    a <- dims_eff[m]
    b <- prod(dims_eff[-m])
    # Fast Gram eigendecomposition when n_m <= N / n_m
    if (dims[m] <= ncol(Ym)) {
      G <- tcrossprod(Ym)
      eg <- eigen(G, symmetric = TRUE)
      s2 <- pmax(0, eg$values)
      U_all <- eg$vectors
    } else {
      sv <- svd(Ym)
      s2 <- sv$d^2
      U_all <- sv$u
    }
    s2_norm <- s2 / phi
    mode_sv[[m]] <- sqrt(s2)

    thr <- switch(ic,
      prediction = .gd_matrix_threshold(a, b),
      support = (sqrt(a) + sqrt(b) + sqrt(2 * log(M / alpha)))^2,
      bic = (a + b - 1) * log(N),
      chen_li = max(a, b) * log(min(a, b))
    )
    mode_thresh[m] <- thr
    rm_sel <- min(max_r[m], sum(s2_norm > thr))
    ranks[m] <- as.integer(rm_sel)
    if (rm_sel > 0L) {
      factors[[m]] <- U_all[, seq_len(rm_sel), drop = FALSE]
    } else {
      factors[[m]] <- matrix(0, dims[m], 0L)
    }
  }

  # An unfolding of the core has r[m] rows and prod(r[-m]) columns.
  # Independent spectral screens can propose more rows than columns.
  # Reduce that mode to the greatest jointly feasible dimension. There
  # can be at most one violation when all dimensions are positive.
  unfolding_ranks <- ranks
  if (all(ranks > 0L)) {
    m <- which.max(ranks)
    r <- prod(ranks[-m])
    if (ranks[m] > r) {
      ranks[m] <- as.integer(r)
      factors[[m]] <- factors[[m]][, seq_len(ranks[m]), drop = FALSE]
    }
  }

  # If any mode has rank 0, the core tensor is empty (null fit)
  if (any(ranks == 0L)) {
    ranks[] <- 0L
    for (m in seq_len(M)) factors[[m]] <- matrix(0, dims[m], 0L)
    core <- array(0, dim = ranks)
    fit_c <- array(0, dim = dims)
    loss <- sum(Yc^2) / phi
    pen <- 0
  } else {
    # HOOI (Higher-Order Orthogonal Iteration) refinement
    prev_norm <- 0
    for (it in seq_len(max_iter)) {
      for (m in seq_len(M)) {
        Z <- Yc
        for (l in seq_len(M)) {
          if (l != m) Z <- .mode_prod(Z, t(factors[[l]]), l)
        }
        Zm <- .unfold(Z, m)
        if (dims[m] <= ncol(Zm)) {
          eg <- eigen(tcrossprod(Zm), symmetric = TRUE)
          factors[[m]] <- eg$vectors[, seq_len(ranks[m]), drop = FALSE]
        } else {
          sv <- svd(Zm, nu = ranks[m], nv = 0L)
          factors[[m]] <- sv$u[, seq_len(ranks[m]), drop = FALSE]
        }
      }
      core <- Yc
      for (m in seq_len(M)) core <- .mode_prod(core, t(factors[[m]]), m)
      cn <- sum(core^2)
      if (it > 1L && abs(cn - prev_norm) <= tol * (1 + cn)) break
      prev_norm <- cn
    }
    fit_c <- .tucker_reconstruct(core, factors)
    loss <- sum((Yc - fit_c)^2) / phi
    df_tucker <- prod(ranks) + sum(ranks * (dims_eff - ranks))
    pen <- if (ic == "bic") df_tucker * log(N) else 2 * df_tucker
  }

  eta_full <- .uncenter_tensor_gaussian(fit_c, cen)
  list(
    model = "tucker",
    k = ranks,
    ranks = ranks,
    unfolding_ranks = unfolding_ranks,
    core = core,
    factors = factors,
    d = numeric(0),
    a = 0,
    main_effects = list(),
    center_info = cen,
    loss = loss,
    penalty = pen,
    gic = loss + pen,
    dispersion = phi,
    dispersion_method = disp_method,
    mode_sv = mode_sv,
    mode_thresholds = mode_thresh,
    solver = "HOSVD/HOOI",
    dims = dims,
    eta = if (materialize) eta_full else NULL,
    mu = if (materialize) eta_full else NULL,
    cap_reached = any(unfolding_ranks == max_r & max_r < dims_eff)
  )
}
