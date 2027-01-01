# ============================================================================
# autoGTF: Native Arbitrary-Order Complex-Valued Tensor Factorisation (M >= 2)
#   - Complex CP / PARAFAC with Mixed Real-Nonnegative / Shape-Constrained Modes,
#     Phase-Invariant Modulus L0 Sparsity, Complex Robust Student-t / Huber IRLS,
#     Missing-Entry (NA) Completion, & Beta=2 Sudakov-Fernique Rank Calibration
#   - Complex Complete & Masked EM-HOOI Multilinear Tucker Decomposition
#   - Complex Split-Sample Universal Inference (validate_terms)
# ============================================================================

# Complex mode-m unfolding and n-mode product
.unfold_complex <- function(Y, m) {
  dims <- dim(Y); M <- length(dims)
  perm <- c(m, seq_len(M)[-m])
  Yp <- aperm(Y, perm)
  dim(Yp) <- c(dims[m], length(Y) / dims[m])
  Yp
}

.fold_complex <- function(mat, m, dims) {
  M <- length(dims); perm <- c(m, seq_len(M)[-m])
  arr <- array(mat, dim = dims[perm])
  aperm(arr, order(perm))
}

.mode_prod_complex <- function(Y, A, m) {
  dims <- dim(Y)
  Ym <- .unfold_complex(Y, m)
  res <- A %*% Ym
  dims_new <- dims; dims_new[m] <- nrow(A)
  .fold_complex(res, m, dims_new)
}

.tucker_reconstruct_complex <- function(G, factors) {
  out <- G
  for (m in seq_along(factors)) out <- .mode_prod_complex(out, factors[[m]], m)
  out
}

# Complex balanced-matricisation Marchenko-Pastur spectral noise estimator
.complex_tensor_spectral_var <- function(Y, obs = NULL) {
  dims <- dim(Y); M <- length(dims)
  if (!is.null(obs) && !all(obs)) {
    rho <- mean(obs)
    Y0 <- Y; Y0[!obs] <- 0+0i
    Y_use <- Y0 / max(rho, 0.05)
    scale_rho <- rho
  } else {
    Y_use <- Y
    scale_rho <- 1.0
  }
  # Find most balanced bipartition of modes
  sides <- c(1, 1); A <- integer(0)
  for (j in order(dims, decreasing = TRUE)) {
    i <- which.min(sides)
    sides[i] <- sides[i] * dims[j]
    if (i == 1L) A <- c(A, j)
  }
  B <- setdiff(seq_len(M), A)
  mat <- matrix(aperm(Y_use, c(A, B)), nrow = prod(dims[A]), ncol = prod(dims[B]))
  # Subsample if huge
  if (nrow(mat) > 256L) mat <- mat[unique(round(seq(1, nrow(mat), length.out = 256L))), , drop = FALSE]
  if (ncol(mat) > 256L) mat <- mat[, unique(round(seq(1, ncol(mat), length.out = 256L))), drop = FALSE]
  d <- svd(mat, nu = 0L, nv = 0L)$d
  m_max <- max(nrow(mat), ncol(mat)); beta <- min(nrow(mat), ncol(mat)) / m_max
  x_fn <- function(th) (1 - sqrt(beta))^2 + 4 * sqrt(beta) * sin(th / 2)^2
  dens <- function(th) if (beta == 1) 2 * cos(th / 2)^2 / pi else 2 * sin(th)^2 / (pi * x_fn(th))
  med <- stats::uniroot(function(t) stats::integrate(dens, 0, t)$value - 0.5, c(0, pi), tol = 1e-10)$root
  phi <- (stats::median(d)^2 / (m_max * x_fn(med))) * scale_rho
  max(phi, 1e-12 * mean(Mod(Y[!is.na(Y)])^2))
}

# Exact beta=2 Complex Tucker (Complete HOSVD/HOOI & Masked EM-HOOI Completion)
.tucker_complex_fit <- function(Y, max_rank, dispersion, ic, alpha,
                                materialize, tol = 1e-6, max_iter = 40L) {
  dims <- dim(Y); M <- length(dims); N <- length(Y)
  obs <- !is.na(Y); has_na <- !all(obs)
  if (!any(obs)) stop("Complex tensor has no observed entries.", call. = FALSE)
  rho <- mean(obs)

  if (length(max_rank) == 1L) max_rank <- rep(as.integer(max_rank), M)
  max_rank <- pmin(as.integer(max_rank), dims)

  if (is.null(dispersion)) {
    phi <- .complex_tensor_spectral_var(Y, obs)
    disp_method <- if (has_na) "complex EM-spectral" else "complex spectral (beta=2 MP)"
  } else {
    phi <- as.numeric(dispersion)
    disp_method <- "fixed"
  }

  # Screen each Hermitian unfolding with exact beta=2 thresholds (Bonferroni alpha/M for support)
  Y0 <- Y; if (has_na) Y0[!obs] <- 0+0i
  Y_work <- if (has_na) Y0 / max(rho, 0.05) else Y0
  unfolding_ranks <- integer(M)
  factors <- vector("list", M)

  for (m in seq_len(M)) {
    Ym <- .unfold_complex(Y_work, m)
    a <- nrow(Ym); b <- ncol(Ym)
    sv <- svd(Ym, nu = min(max_rank[m], a, b), nv = 0L)
    s2_thr <- switch(ic,
      prediction = tensor_prediction_threshold(c(a, b)),
      support = (sqrt(a) + sqrt(b) + sqrt(-log(alpha / M)))^2,
      bic = max(a, b) * log(min(a, b)),
      chen_li = max(a, b) * log(min(a, b))
    )
    thr_use <- (phi / max(rho, 0.1)) * s2_thr
    rm_k <- sum(sv$d^2 > thr_use)
    rm_k <- min(max_rank[m], rm_k)
    unfolding_ranks[m] <- rm_k
    factors[[m]] <- if (rm_k > 0L) sv$u[, seq_len(rm_k), drop = FALSE] else matrix(0+0i, a, 0L)
  }

  ranks <- .tucker_feasible(unfolding_ranks)
  if (any(ranks == 0L)) {
    ranks <- rep(0L, M)
    factors <- lapply(dims, function(nm) matrix(0+0i, nm, 0L))
    core <- array(0+0i, dim = rep(0L, M))
    fit_c <- array(0+0i, dim = dims)
    rss <- sum(Mod(Y0[obs])^2)
  } else {
    for (m in seq_len(M)) factors[[m]] <- factors[[m]][, seq_len(ranks[m]), drop = FALSE]
    Y_imp <- Y_work
    prev_rss <- Inf
    core <- NULL; fit_c <- array(0+0i, dim = dims)
    n_hooi <- if (has_na) max_iter else 25L
    for (it in seq_len(n_hooi)) {
      for (m in seq_len(M)) {
        Z <- Y_imp
        for (l in seq_len(M)) if (l != m) Z <- .mode_prod_complex(Z, Conj(t(factors[[l]])), l)
        Zm <- .unfold_complex(Z, m)
        sv <- svd(Zm, nu = ranks[m], nv = 0L)
        factors[[m]] <- sv$u[, seq_len(ranks[m]), drop = FALSE]
      }
      core <- Y_imp
      for (m in seq_len(M)) core <- .mode_prod_complex(core, Conj(t(factors[[m]])), m)
      fit_c <- .tucker_reconstruct_complex(core, factors)
      rss <- sum(Mod(Y0[obs] - fit_c[obs])^2)
      if (has_na) {
        Y_imp <- fit_c
        Y_imp[obs] <- Y0[obs]
      }
      if (it > 1L && abs(prev_rss - rss) <= tol * (1.0 + rss)) break
      prev_rss <- rss
    }
    # Canonical phase gauge on each mode's orthonormal columns
    for (m in seq_len(M)) {
      Um <- factors[[m]]
      for (q in seq_len(ncol(Um))) {
        im <- which.max(Mod(Um[, q]))
        if (Mod(Um[im, q]) > 1e-15) {
          rot <- Conj(Um[im, q]) / Mod(Um[im, q])
          Um[, q] <- Um[, q] * rot
        }
      }
      factors[[m]] <- Um
    }
    # Recompute core under canonicalized unitary factors
    core <- if (has_na) Y_imp else Y0
    for (m in seq_len(M)) core <- .mode_prod_complex(core, Conj(t(factors[[m]])), m)
    fit_c <- .tucker_reconstruct_complex(core, factors)
    rss <- sum(Mod(Y0[obs] - fit_c[obs])^2)
  }

  loss <- (2.0 / phi) * rss
  df_c <- prod(ranks) + sum(ranks * (dims - ranks))
  pen <- 2.0 * df_c * log(max(2, sum(obs)))

  list(
    model = "tucker", dims = dims, ranks = ranks, unfolding_ranks = unfolding_ranks,
    k = ranks, core = core, factors = factors,
    loss = loss, penalty = pen, gic = loss + pen,
    dispersion = phi, dispersion_method = disp_method,
    cap_reached = any(ranks >= max_rank & max_rank < dims),
    eta = if (materialize) fit_c else NULL,
    mu = if (materialize) fit_c else NULL,
    solver = if (has_na) "Complex Masked EM-HOOI" else "Complex HOSVD/HOOI",
    backend = "cpu_openmp", is_complex = TRUE,
    has_na = has_na, missing_fraction = mean(!obs), offset = 0
  )
}

# Complex CP / PARAFAC (Mixed Real/Nonneg/Shape Modes, Modulus L0 Sparsity,
# Complex Student-t / Huber Robust IRLS, Missing NA Completion)
.cp_complex_fit <- function(Y, family, nn_modes, sparse_modes, shape_id, max_rank,
                            dispersion, ic, alpha, sweeps, cycles, tol,
                            materialize, ncores) {
  dims <- dim(Y); M <- length(dims); N <- length(Y)
  obs <- !is.na(Y); has_na <- !all(obs)
  if (!any(obs)) stop("Complex tensor has no observed entries.", call. = FALSE)

  Y_re <- as.numeric(Re(Y)); Y_im <- as.numeric(Im(Y))
  Y_re[!obs] <- 0.0; Y_im[!obs] <- 0.0
  W_base <- as.numeric(obs)

  ext_type <- if (is.list(family) && !is.null(attr(family, "gtf_ext"))) attr(family, "gtf_ext") else "gaussian"
  is_robust <- ext_type %in% c("student_t", "huber")
  t_df <- if (ext_type == "student_t") as.numeric(family$df %||% 4.0) else 4.0
  hub_k <- if (ext_type == "huber") as.numeric(family$delta %||% 1.345) else 1.345

  if (is.null(dispersion)) {
    phi <- .complex_tensor_spectral_var(Y, obs)
    disp_method <- "complex spectral (beta=2 MP)"
  } else {
    phi <- as.numeric(dispersion)
    disp_method <- "fixed"
  }

  # Exact beta=2 Sudakov-Fernique / Gavish-Donoho complex tensor threshold on s_q^2 / phi
  # Scaled by 2 for complex deviance D_C = (2/phi) * sum |R|^2!
  s2_thr <- switch(ic,
    prediction = tensor_prediction_threshold(dims),
    support = (sum(sqrt(dims)) + sqrt(-log(alpha)))^2,
    bic = sum(dims) * log(max(2, sum(obs))),
    chen_li = max(dims) * log(max(2, min(dims)))
  )
  comp_pen <- 2.0 * s2_thr
  ll <- log(log(max(3, sum(obs))))
  prices <- ifelse(sparse_modes, 2.0 * log(dims) * ll, 0.0)

  if (is.null(max_rank)) {
    max_rank <- max(2L, min(20L, as.integer(floor(sum(obs) / (2 * sum(dims))))))
  }
  cap <- as.integer(max_rank)

  Fr <- lapply(dims, function(nm) matrix(0.0, nm, 0L))
  Fi <- lapply(dims, function(nm) matrix(0.0, nm, 0L))
  d_cur <- numeric(0)
  R_re <- Y_re; R_im <- Y_im
  W_cur <- W_base
  best_loss <- (2.0 / phi) * sum(W_base * (R_re^2 + R_im^2))
  best_gic <- best_loss

  for (step in seq_len(cap)) {
    # Propose new rank-1 complex tensor via HOSVD leading singular vector on each unfolding of W * R!
    R_arr <- array(complex(real = W_cur * R_re, imaginary = W_cur * R_im), dim = dims)
    u_r_new <- vector("list", M); u_i_new <- vector("list", M)
    for (m in seq_len(M)) {
      Rm <- .unfold_complex(R_arr, m)
      sv1 <- svd(Rm, nu = 1L, nv = 0L)
      v1 <- sv1$u[, 1L]
      if (nn_modes[m]) {
        ang <- Arg(sum(v1))
        v1 <- v1 * exp(-1i * ang)
        if (sum(pmax(0, Re(v1))^2) < sum(pmax(0, -Re(v1))^2)) v1 <- -v1
        v1 <- pmax(0, Re(v1))
        if (sum(v1^2) < 1e-18) v1 <- rep(1.0, dims[m])
        v1 <- v1 / sqrt(sum(v1^2))
        u_r_new[[m]] <- v1; u_i_new[[m]] <- numeric(dims[m])
      } else {
        u_r_new[[m]] <- Re(v1); u_i_new[[m]] <- Im(v1)
      }
    }
    # Compute optimal rank-1 complex projection amplitude onto residual
    # (absorb complex phase of projection into the last complex mode!)
    tmp_f <- lapply(seq_len(M), function(m) matrix(complex(real = u_r_new[[m]], imaginary = u_i_new[[m]]), dims[m], 1L))
    z_vec <- array(1+0i, dim = 1L)
    for (m in seq_len(M)) z_vec <- outer(z_vec, tmp_f[[m]][, 1L])
    proj_c <- sum(W_cur * as.vector(R_arr) * Conj(as.vector(z_vec))) / max(1e-15, sum(W_cur * Mod(as.vector(z_vec))^2))
    d_new <- Mod(proj_c)
    if (!is.finite(d_new) || d_new <= 1e-12) break
    last_c <- utils::tail(which(!nn_modes), 1L)
    if (length(last_c) == 1L && d_new > 1e-15) {
      ph_rot <- proj_c / d_new
      vc <- complex(real = u_r_new[[last_c]], imaginary = u_i_new[[last_c]]) * ph_rot
      u_r_new[[last_c]] <- Re(vc); u_i_new[[last_c]] <- Im(vc)
    }

    Fr_try <- lapply(seq_len(M), function(m) cbind(Fr[[m]], u_r_new[[m]]))
    Fi_try <- lapply(seq_len(M), function(m) cbind(Fi[[m]], u_i_new[[m]]))
    d_try <- c(d_cur, d_new)
    W_try <- W_cur

    res <- NULL
    prev_sw_loss <- Inf
    n_sw_max <- if (is_robust) max(4L, sweeps) else max(8L, 2L * sweeps)
    cyc_use <- if (is_robust) max(2L, as.integer(cycles)) else max(4L, as.integer(cycles))
    for (sw in seq_len(n_sw_max)) {
      res <- complex_tensor_sweep_cpp(
        Y_re = Y_re, Y_im = Y_im, W = W_try,
        factors_re0 = Fr_try, factors_im0 = Fi_try, d0 = d_try,
        dims_in = as.integer(dims), phi = phi, prices = prices,
        nn_modes = nn_modes, shape_modes = shape_id,
        cycles = cyc_use, ncores = as.integer(ncores)
      )
      Fr_try <- res$factors_re; Fi_try <- res$factors_im; d_try <- res$d
      if (is_robust) {
        r2 <- res$R_re^2 + res$R_im^2
        if (ext_type == "student_t") {
          W_try <- W_base * (t_df + 2.0) / (t_df + 2.0 * r2 / max(phi, 1e-12))
        } else {
          rmag <- sqrt(r2 / max(phi / 2.0, 1e-12))
          W_try <- W_base * ifelse(rmag <= hub_k, 1.0, hub_k / pmax(rmag, 1e-12))
        }
      }
      if (sw >= 2L && abs(prev_sw_loss - res$loss) <= tol * (1.0 + abs(res$loss))) break
      prev_sw_loss <- res$loss
    }

    k_try <- length(d_try)
    sp_pen <- 0.0
    for (m in seq_len(M)) {
      if (sparse_modes[m]) {
        sp_pen <- sp_pen + sum((Fr_try[[m]]^2 + Fi_try[[m]]^2) > 0) * prices[m]
      }
    }
    pen_try <- k_try * comp_pen + sp_pen
    loss_try <- if (ext_type == "student_t") {
      sum(W_base * (t_df + 2.0) * log1p(2.0 * (res$R_re^2 + res$R_im^2) / (t_df * phi)))
    } else if (ext_type == "huber") {
      r_s <- sqrt((res$R_re^2 + res$R_im^2) / max(phi / 2.0, 1e-12))
      sum(W_base * ifelse(r_s <= hub_k, r_s^2, 2.0 * hub_k * r_s - hub_k^2))
    } else {
      res$loss
    }
    gic_try <- loss_try + pen_try

    if (gic_try < best_gic - 1e-6 * (1.0 + abs(best_gic))) {
      Fr <- Fr_try; Fi <- Fi_try; d_cur <- d_try
      R_re <- res$R_re; R_im <- res$R_im
      W_cur <- W_try
      best_loss <- loss_try; best_gic <- gic_try
    } else {
      break
    }
  }

  k_fin <- length(d_cur)
  # Order components by descending d_q
  if (k_fin > 1L) {
    ord <- order(d_cur, decreasing = TRUE)
    d_cur <- d_cur[ord]
    Fr <- lapply(Fr, function(m) m[, ord, drop = FALSE])
    Fi <- lapply(Fi, function(m) m[, ord, drop = FALSE])
  }
  factors_c <- lapply(seq_len(M), function(m) {
    matrix(complex(real = Fr[[m]], imaginary = Fi[[m]]), nrow = dims[m], ncol = k_fin)
  })
  mu_arr <- NULL
  if (materialize) {
    rec <- complex_tensor_reconstruct_cpp(Fr, Fi, d_cur, as.integer(dims), as.integer(ncores))
    mu_arr <- array(complex(real = rec$re, imaginary = rec$im), dim = dims)
  }

  list(
    model = "cp", dims = dims, k = k_fin, d = d_cur, a = 0+0i,
    factors = factors_c,
    loss = best_loss, penalty = best_gic - best_loss, gic = best_gic,
    dispersion = phi, dispersion_method = disp_method,
    cap_reached = (k_fin == cap),
    eta = mu_arr, mu = mu_arr,
    solver = if (is_robust) paste0("Complex Robust CP (", ext_type, ")") else "Complex Compiled CP",
    backend = "cpu_openmp", is_complex = TRUE,
    has_na = has_na, missing_fraction = mean(!obs),
    constrained = any(nn_modes), nonnegative_modes = nn_modes, offset = 0
  )
}

# Master dispatcher for complex arrays inside gtf()
.gtf_complex <- function(y, family, model, nonnegative, sparse, max_rank,
                         dispersion, ic, alpha, sweeps, cycles, tol,
                         materialize, ncores, shape) {
  dims <- dim(y)
  if (is.null(dims) || length(dims) < 2L || any(dims < 2L)) {
    stop("Supply a complex array of order >= 2 with every mode dimension >= 2.", call. = FALSE)
  }
  M <- length(dims)
  nn_modes <- .parse_modes_arg(nonnegative, M, "nonnegative")
  sparse_modes <- .parse_modes_arg(sparse, M, "sparse")
  sh <- .parse_shape_gtf(shape, M)
  if (is.null(materialize)) materialize <- (prod(dims) <= 2e6)
  if (is.null(sweeps)) sweeps <- 8L

  if (model == "tucker") {
    if (any(nn_modes) || any(sparse_modes) || any(sh$id > 0L)) {
      stop("Complex model = 'tucker' supports unconstrained dense/incomplete complex tensors.", call. = FALSE)
    }
    if (is.null(max_rank)) max_rank <- dims
    ans <- .tucker_complex_fit(y, max_rank, dispersion, ic, alpha, materialize, tol)
  } else {
    ans <- .cp_complex_fit(y, family, nn_modes, sparse_modes, sh$id, max_rank,
                           dispersion, ic, alpha, sweeps, cycles, tol,
                           materialize, ncores)
  }

  ext_type <- if (is.list(family) && !is.null(attr(family, "gtf_ext"))) attr(family, "gtf_ext") else "gaussian"
  ans$family <- if (inherits(family, "family")) family else list(family = paste0("complex_", ext_type), link = "identity")
  ans$criterion <- ic; ans$alpha <- alpha; ans$ncores <- ncores
  ans$sparse <- sparse_modes; ans$shape <- sh$names
  class(ans) <- "autoGTF"
  ans
}

# Complex Split-Sample Universal Inference Helper for autoGTF::validate_terms()
.validate_complex_gtf <- function(object, y, alpha = 0.05, control = "FWER",
                                  weights = NULL, null = "auto") {
  dims <- object$dims; M <- length(dims); k <- object$k
  if (k == 0L) return(data.frame(component = integer(0), weight = numeric(0),
                                 gain = numeric(0), log_e = numeric(0),
                                 e_value = numeric(0), p_value = numeric(0), confirmed = logical(0)))
  obs <- !is.na(y); n_obs <- sum(obs)
  eta_full <- predict.autoGTF(object, type = "link")
  rss_full <- sum(Mod(y[obs] - eta_full[obs])^2)
  phi <- object$dispersion
  unknown_scale <- (null == "scale") || (null == "auto" && !identical(object$dispersion_method, "fixed"))
  if (is.null(weights)) weights <- rep(1.0 / k, k)

  Fr <- lapply(object$factors, Re); Fi <- lapply(object$factors, Im)
  gain <- numeric(k); log_e <- numeric(k)
  for (i in seq_len(k)) {
    fr_i <- lapply(Fr, function(U) U[, i, drop = FALSE])
    fi_i <- lapply(Fi, function(U) U[, i, drop = FALSE])
    rec <- complex_tensor_reconstruct_cpp(fr_i, fi_i, object$d[i], as.integer(dims), object$ncores)
    term_i <- array(complex(real = rec$re, imaginary = rec$im), dim = dims)
    eta_m <- eta_full - term_i
    rss_m <- sum(Mod(y[obs] - eta_m[obs])^2)
    gain[i] <- (2.0 / phi) * (rss_m - rss_full)
    if (unknown_scale) {
      phi_null <- max(rss_m / n_obs, 1e-30)
      log_e[i] <- n_obs * log(phi_null / phi) + n_obs - rss_full / phi
    } else {
      log_e[i] <- (rss_m - rss_full) / phi
    }
  }
  e_val <- exp(pmin(log_e, 700))
  p_val <- pmin(1.0, 1.0 / pmax(e_val, 1e-300))
  if (control == "FWER") {
    thr <- log(1.0 / (alpha * weights))
    conf <- log_e >= thr
    adj <- pmin(1.0, 1.0 / pmax(weights * e_val, 1e-300))
  } else {
    ord <- order(weights * e_val, decreasing = TRUE)
    r_pass <- which((weights * e_val)[ord] >= seq_len(k) / (alpha * k))
    r_max <- if (length(r_pass)) max(r_pass) else 0L
    conf <- logical(k)
    if (r_max > 0L) conf[ord[seq_len(r_max)]] <- TRUE
    adj <- pmin(1.0, k / pmax(seq_len(k) * (weights * e_val)[ord], 1e-300))
    adj[ord] <- rev(cummin(rev(adj)))
    thr <- rep(log(max(1L, r_max) / (alpha * k)), k)
  }
  data.frame(component = seq_len(k), weight = object$d, gain = gain, deviance_drop = gain,
             log_e = log_e, e_value = e_val, p_value = p_val,
             adjusted = adj, threshold = thr, confirmed = conf,
             predictive = gain > 0,
             method = if (unknown_scale) "complex scale" else "complex fixed")
}
