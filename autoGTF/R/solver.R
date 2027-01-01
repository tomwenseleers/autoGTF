.parse_shape_gtf <- function(shape, M) {
  valid <- c("none", "unimodal", "logconcave")
  if (is.null(shape)) shape <- rep("none", M)
  if (!is.character(shape) || !(length(shape) %in% c(1L, M)) ||
      anyNA(shape) || !all(shape %in% valid)) {
    stop(sprintf("shape must be a character vector of length 1 or %d with values in c('none', 'unimodal', 'logconcave').", M))
  }
  if (length(shape) == 1L) shape <- rep(shape, M)
  list(names = unname(shape), id = as.integer(match(shape, valid) - 1L))
}

.parse_modes_arg <- function(arg, M, name) {
  if (is.null(arg) || (is.logical(arg) && length(arg) == 1L && isFALSE(arg))) {
    return(rep(FALSE, M))
  }
  if (is.logical(arg)) {
    if (length(arg) == 1L && !is.na(arg)) return(rep(arg, M))
    if (length(arg) == M && !anyNA(arg)) return(arg)
  }
  if (is.numeric(arg) && !anyNA(arg) && all(arg == floor(arg)) &&
      all(arg >= 1L & arg <= M)) {
    out <- rep(FALSE, M)
    out[as.integer(arg)] <- TRUE
    return(out)
  }
  stop(sprintf("Invalid %s specification: use logical (length 1 or %d) or mode indices in 1..%d.",
               name, M, M))
}

.model_gtf <- function(f, y, w, offset, dims, nn, ic, sparse_modes,
                       intercept, main_modes, phi, compiled, sweeps, cycles,
                       anchors, tol, bounds, ridge_guard, ncores) {
  M <- length(dims)
  N <- prod(dims)
  key <- f$family
  link <- f$link
  autoNB <- isTRUE(attr(f, "gtf_auto"))
  theta <- 1
  if (grepl("^negative binomial", tolower(key))) {
    if (is.function(f$getTheta)) {
      autoNB <- isTRUE(f$n.theta > 0)
      theta <- as.numeric(f$getTheta(TRUE))
      f <- MASS::negative.binomial(theta, link = link)
    } else {
      theta <- get(".Theta", envir = environment(f$variance), inherits = FALSE)
    }
    key <- "NB"
  }
  if (inherits(f, "extended.family")) stop("Supply a scalar ordinary GLM family or gtf_nb().")
  quasi <- startsWith(key, "quasi")
  id <- match(key, c("gaussian", "poisson", "binomial", "Gamma", "inverse.gaussian", "NB"), 0L) - 1L
  if (key == "quasipoisson") id <- 1L
  if (key == "quasibinomial") id <- 2L
  lid <- match(link, c("identity", "log", "inverse", "sqrt", "logit", "probit",
                        "cloglog", "cauchit", "1/mu^2"), 0L) - 1L

  obs <- w > 0
  if (!any(obs)) stop("Tensor has no observed entries.")
  y_obs <- y[obs]
  w_obs <- w[obs]
  if (id == 2L) {
    if (any(y_obs < 0 | y_obs > 1) || (!quasi && any(abs(y_obs * w_obs - round(y_obs * w_obs)) > 1e-6)))
      stop("Binomial y must contain proportions in [0, 1] with compatible trial totals.")
  } else if (any(w_obs != 1)) {
    stop("Use trial totals > 1 only with binomial or quasibinomial.")
  }
  if (id %in% c(1L, 5L) && (any(y_obs < 0) || (!quasi && any(abs(y_obs - round(y_obs)) > 1e-6))))
    stop("Use nonnegative integer counts, or quasipoisson for noninteger intensities.")
  if (id %in% 3:4 && min(y_obs) <= 0) stop("Strictly positive observed responses required.")
  if (!quasi && id %in% c(1L, 2L, 5L) && !is.null(phi) && phi != 1)
    stop("Unit dispersion is required for Poisson, binomial, and NB2.")

  autoPhi <- is.null(phi) && (quasi || id %in% c(0L, 3L, 4L))
  if (is.null(phi)) phi <- 1

  # Safe dummy value for missing entries so deviance never produces NaN
  if (!all(obs)) {
    y[!obs] <- if (id %in% 3:4) 1.0 else 0.0
  }

  ll <- log(log(max(3, sum(w_obs))))
  prices <- ifelse(sparse_modes, log(dims) * ll, 0)

  lo <- -Inf; hi <- Inf
  if (link == "log") { lo <- -30; hi <- if (id == 2L) -1e-8 else 30 }
  if (link == "identity" && id %in% 1:5) lo <- 1e-10
  if (link == "identity" && id == 2L) hi <- 1 - 1e-10
  if (link %in% c("sqrt", "1/mu^2") || (link == "inverse" && id > 0L)) lo <- 1e-10
  if (link == "logit") { lo <- -8; hi <- 8 }
  if (link == "probit") { lo <- -7; hi <- 7 }
  if (link == "cauchit") { lo <- -1e6; hi <- 1e6 }
  if (link == "cloglog") { lo <- -25; hi <- 3.3 }
  if (!is.null(bounds)) {
    stopifnot(length(bounds) == 2L, !anyNA(bounds), bounds[1L] < bounds[2L])
    lo <- max(lo, bounds[1L]); hi <- min(hi, bounds[2L])
  }
  if (lo >= hi) stop("Empty predictor range.")

  s <- list(
    y = as.numeric(y), w = as.numeric(w), obs = obs, n_obs = sum(obs),
    offset = as.numeric(offset), dims = as.integer(dims), M = M, N = N,
    f = f, id = id, lid = lid, nn = nn,
    any_sparse = any(sparse_modes), sparse_modes = sparse_modes,
    intercept = intercept, main_modes = main_modes, any_main = any(main_modes),
    mode_df_adj = integer(M),
    ic = ic, phi = phi, theta = theta, autoNB = autoNB, autoPhi = autoPhi,
    quasi = quasi, sweeps = sweeps, cycles = cycles, tol = tol,
    anchors = anchors, ridge_guard = ridge_guard, ncores = ncores,
    prices = prices, lo = lo, hi = hi,
    cfg = c(id, lid, theta, lo, hi, phi)
  )
  if (compiled && id >= 0L && lid >= 0L) s$native <- tensor_coordinate_sweep
  if (compiled && id == 1L && link == "log") {
    pos <- y_obs[y_obs > 0]
    s$constant <- sum(pos * (log(pos) - 1))
  }
  s
}

.info_gtf <- function(P, eta) {
  f <- P$f
  mu <- f$linkinv(eta)
  d <- f$mu.eta(eta)
  v <- f$variance(mu)
  if (any(!is.finite(mu)) || any(!is.finite(d)) || any(!is.finite(v)) || any(v <= 0))
    stop("Undefined GLM variance or derivative.")
  list(score = P$w * (P$y - mu) * d / v,
       weight = P$w * (d * d / v))
}

.loss_gtf <- function(P, eta) {
  if (any(!is.finite(eta)) || min(eta) < P$lo - 1e-10 || max(eta) > P$hi + 1e-10 ||
      !isTRUE(P$f$valideta(eta))) return(Inf)
  if (!is.null(P$native) && !is.null(P$constant) && all(P$obs)) {
    return(max(0, 2 * (sum(exp(eta) - P$y * eta) + P$constant) / P$phi))
  }
  eta_o <- if (all(P$obs)) eta else eta[P$obs]
  y_o <- if (all(P$obs)) P$y else P$y[P$obs]
  w_o <- if (all(P$obs)) P$w else P$w[P$obs]
  mu_o <- suppressWarnings(P$f$linkinv(eta_o))
  if (!all(is.finite(mu_o)) || !isTRUE(P$f$validmu(mu_o))) return(Inf)
  val <- sum(P$f$dev.resids(y_o, mu_o, w_o)) / P$phi
  if (is.finite(val)) val else Inf
}

.pen_gtf <- function(P, factors, d) {
  k <- length(d)
  if (k == 0L) return(0)
  dims <- P$dims
  M <- P$M
  supp <- vapply(seq_len(M), function(m) {
    if (P$sparse_modes[m]) colSums(factors[[m]] != 0) else rep(dims[m] - P$mode_df_adj[m], k)
  }, numeric(k))
  if (k == 1L) supp <- matrix(supp, nrow = 1L)
  supp <- t(supp) # M x k
  code <- rep(0, k)
  for (m in seq_len(M)) {
    if (P$sparse_modes[m]) code <- code + log(dims[m]) + lchoose(dims[m], supp[m, ])
  }
  if (P$ic == "bic") {
    df_k <- pmax(1, colSums(supp) - (M - 1))
    return(sum(df_k * log(max(2, P$n_obs)) + 2 * code))
  }
  # chen_li generalised to order M: max_m(s_m) * log(prod_{l != m*} s_l) + 2*code
  mx <- apply(supp, 2L, max)
  pr <- apply(supp, 2L, prod) / pmax(1, mx)
  sum(mx * log(pmax(2, pr)) + 2 * code)
}

# Normalise Kruskal factors so every column of factors[[m]] has unit l2 norm
# and component weights d >= 0 are stored separately.
.normalise_kruskal <- function(factors, d = NULL) {
  M <- length(factors)
  k <- ncol(factors[[1L]])
  if (k == 0L) return(list(factors = factors, d = numeric(0)))
  if (is.null(d)) d <- rep(1, k)
  keep <- rep(TRUE, k)
  for (m in seq_len(M)) {
    nrm <- sqrt(colSums(factors[[m]]^2))
    keep <- keep & (nrm > 1e-14)
    d <- d * nrm
    factors[[m]] <- sweep(factors[[m]], 2L, ifelse(nrm > 1e-14, nrm, 1), "/")
  }
  if (!all(keep)) {
    d <- d[keep]
    factors <- lapply(factors, function(U) U[, keep, drop = FALSE])
  }
  k <- length(d)
  if (k > 0L) {
    neg <- d < 0
    if (any(neg)) {
      factors[[1L]][, neg] <- -factors[[1L]][, neg, drop = FALSE]
      d[neg] <- -d[neg]
    }
    # Canonical ordering by descending weight d
    ord <- order(d, decreasing = TRUE)
    d <- d[ord]
    factors <- lapply(factors, function(U) U[, ord, drop = FALSE])
  }
  list(factors = factors, d = d)
}

# Scale mode-1 factor by d for C++ sweep input.
.scale_mode1 <- function(factors, d) {
  out <- factors
  if (length(d) > 0L) out[[1L]] <- sweep(out[[1L]], 2L, d, "*")
  out
}

# Check for unconstrained CP border-rank degeneracy (nearly collinear cancelling pairs).
.is_degenerate <- function(P, factors, d, eta, eta_nuis) {
  if (!P$ridge_guard || P$nn || P$M < 3L || length(d) < 2L) return(FALSE)
  k <- length(d)
  G <- matrix(1, k, k)
  for (m in seq_len(P$M)) G <- G * crossprod(factors[[m]])
  diag(G) <- 0
  if (max(abs(G)) < 0.995) return(FALSE)
  sig_norm2 <- sum((eta - eta_nuis)^2)
  sum(d^2) > 10 * max(1, sig_norm2)
}

# Add broadcast main effects beta_m to base eta.
.build_nuisance_eta <- function(P, a, main_beta) {
  eta <- P$offset + a
  if (P$any_main) {
    dims <- P$dims
    for (m in which(P$main_modes)) {
      bm <- main_beta[[m]]
      if (length(bm)) {
        inner <- if (m == 1L) 1L else prod(dims[seq_len(m - 1L)])
        outer <- if (m == P$M) 1L else prod(dims[(m + 1L):P$M])
        eta <- eta + rep(rep(bm, each = inner), times = outer)
      }
    }
  }
  eta
}

.state_gtf <- function(P, factors, d = NULL, a = 0, main_beta = NULL, eta = NULL) {
  if (is.null(main_beta)) {
    main_beta <- lapply(seq_len(P$M), function(m) if (P$main_modes[m]) rep(0, P$dims[m]) else numeric(0))
  }
  nk <- .normalise_kruskal(factors, d)
  factors <- nk$factors
  d <- nk$d
  k <- length(d)
  if (is.null(eta)) {
    eta <- .build_nuisance_eta(P, a, main_beta)
    if (k > 0L) eta <- eta + as.numeric(tensor_reconstruct(factors, d, P$dims, P$ncores))
  }
  loss <- .loss_gtf(P, eta)
  cal <- NULL
  if (P$ic %in% c("prediction", "support") && k > 0L && is.finite(loss)) {
    cal <- .adaptive_tensor(P, factors, d, eta)
    penalty <- sum(cal$component)
  } else if (P$ic == "pilot") {
    penalty <- 0
  } else {
    penalty <- .pen_gtf(P, factors, d)
  }
  list(k = k, factors = factors, d = d, a = a, main_beta = main_beta,
       eta = eta, calibration = cal, loss = loss, penalty = penalty,
       gic = loss + penalty)
}

# Portable pure-R reference sweep for arbitrary custom R GLM families.
.sweep_r_gtf <- function(P, eta, factors, prices, cycles = 1L, mode_sel = 0L) {
  M <- P$M
  dims <- P$dims
  k <- ncol(factors[[1L]])
  if (k == 0L) return(list(factors = factors, eta = eta))
  modes <- if (mode_sel >= 1L && mode_sel <= M) mode_sel else rev(seq_len(M))
  for (pass in seq_len(cycles)) {
    for (m in modes) {
      nm <- dims[m]
      inner <- if (m == 1L) 1L else prod(dims[seq_len(m - 1L)])
      outer <- if (m == M) 1L else prod(dims[(m + 1L):M])
      stride_out <- inner * nm
      price <- P$phi * prices[m]
      for (q in seq_len(k)) {
        # Build left & right products
        left <- 1
        if (m > 1L) for (l in seq_len(m - 1L)) left <- as.numeric(outer(left, factors[[l]][, q]))
        right <- 1
        if (m < M) for (l in (m + 1L):M) right <- as.numeric(outer(right, factors[[l]][, q]))
        nz_l <- which(left != 0)
        nz_r <- which(right != 0)
        if (!length(nz_l) || !length(nz_r)) { factors[[m]][, q] <- 0; next }
        x_slice <- as.numeric(outer(left[nz_l], right[nz_r]))
        for (j in seq_len(nm)) {
          # Gather indices for slice j
          idx <- as.integer(outer(nz_l, (nz_r - 1L) * stride_out, "+")) + (j - 1L) * inner
          old <- factors[[m]][j, q]
          e_sub <- eta[idx]
          w_sub <- P$w[idx]
          y_sub <- P$y[idx]
          obs_s <- w_sub > 0
          base <- e_sub - old * x_slice
          l_b <- (P$lo - base) / x_slice
          u_b <- (P$hi - base) / x_slice
          lo <- max(if (P$nn) 0 else -Inf, pmin(l_b, u_b))
          hi <- min(pmax(l_b, u_b))
          if (lo > hi || !any(obs_s)) next
          mu_s <- P$f$linkinv(e_sub[obs_s])
          d_s <- P$f$mu.eta(e_sub[obs_s])
          v_s <- P$f$variance(mu_s)
          t_s <- w_sub[obs_s] * d_s / v_s
          g <- sum(x_slice[obs_s] * t_s * (y_sub[obs_s] - mu_s))
          h <- sum(x_slice[obs_s]^2 * t_s * d_s)
          if (!(h > 0) || !is.finite(g)) next
          loss <- sum(P$f$dev.resids(y_sub[obs_s], mu_s, w_sub[obs_s]))
          zero <- if (price > 0 && old != 0) {
            if (all(base >= P$lo & base <= P$hi) && isTRUE(P$f$valideta(base))) {
              m0 <- suppressWarnings(P$f$linkinv(base[obs_s]))
              if (all(is.finite(m0)) && isTRUE(P$f$validmu(m0))) sum(P$f$dev.resids(y_sub[obs_s], m0, w_sub[obs_s])) else Inf
            } else Inf
          } else loss
          v <- min(hi, max(lo, old + g / h))
          val <- loss
          for (bt in 0:20) {
            cand <- e_sub + x_slice * (v - old)
            ok <- all(is.finite(cand)) && min(cand) >= P$lo - 1e-10 && max(cand) <= P$hi + 1e-10 && isTRUE(P$f$valideta(cand))
            if (ok) {
              mc <- suppressWarnings(P$f$linkinv(cand[obs_s]))
              if (all(is.finite(mc)) && isTRUE(P$f$validmu(mc))) {
                val <- sum(P$f$dev.resids(y_sub[obs_s], mc, w_sub[obs_s]))
                if (is.finite(val) && val <= loss) break
              }
            }
            if (bt == 20L) { v <- old; val <- loss; break }
            v <- 0.5 * (old + v)
          }
          if (price > 0 && zero - val <= price) v <- 0
          if (v != old) {
            eta[idx] <- e_sub + x_slice * (v - old)
            factors[[m]][j, q] <- v
          }
        }
      }
    }
  }
  list(factors = factors, eta = eta)
}

.sweep_gtf <- function(P, eta, factors, d, prices, cycles = 1L, mode_sel = 0L) {
  if (length(d) == 0L) return(list(factors = factors, eta = eta))
  f_in <- .scale_mode1(factors, d)
  sh_id <- if (is.null(P$shape_id)) rep(0L, P$M) else as.integer(P$shape_id)
  if (isTRUE(P$use_gpu) && all(sh_id == 0L) && !is.null(P$native)) {
    gpu_res <- tryCatch(
      tensor_coordinate_sweep_gpu(P$y, P$w, eta, f_in, P$dims, P$cfg, prices, P$nn,
                                  as.integer(cycles), as.integer(mode_sel)),
      error = function(e) NULL
    )
    if (!is.null(gpu_res)) return(gpu_res)
  }
  if (!is.null(P$native)) {
    return(P$native(P$y, P$w, eta, f_in, P$dims, P$cfg, prices, P$nn,
                    as.integer(cycles), as.integer(mode_sel), as.integer(P$ncores), sh_id))
  }
  .sweep_r_gtf(P, eta, f_in, prices, cycles, mode_sel)
}

.nuisance_gtf <- function(P, z) {
  if (P$any_main && !is.null(P$native)) {
    eta <- z$eta
    mb <- z$main_beta
    for (m in which(P$main_modes)) {
      res <- tensor_main_effect_sweep(P$y, P$w, eta, mb[[m]], as.integer(m),
                                      P$dims, P$cfg, as.integer(P$ncores))
      mb[[m]] <- res$beta
      eta <- res$eta
    }
    cand <- .state_gtf(P, z$factors, z$d, z$a, mb, eta)
    if (is.finite(cand$gic) && cand$gic <= z$gic) z <- cand
  }
  if (!P$intercept) return(z)
  D <- .info_gtf(P, z$eta)
  step <- sum(D$score) / max(1e-18, sum(D$weight))
  step <- min(P$hi - max(z$eta), max(P$lo - min(z$eta), step))
  for (i in 0:20) {
    if (!is.finite(step) || abs(step) < 1e-12) break
    trial <- .state_gtf(P, z$factors, z$d, z$a + step, z$main_beta, z$eta + step)
    if (trial$gic <= z$gic) return(trial)
    step <- 0.5 * step
  }
  z
}

.null_gtf <- function(P) {
  a <- 0
  if (P$intercept) {
    ybar <- sum(P$w[P$obs] * P$y[P$obs]) / sum(P$w[P$obs])
    if (P$id == 2L) ybar <- min(1 - 1e-7, max(1e-7, ybar))
    if (P$id %in% c(1L, 3L, 4L, 5L)) ybar <- max(1e-7, ybar)
    if (P$f$link == "inverse" && ybar == 0) ybar <- 1e-3
    if (P$f$link == "log" && ybar <= 0) ybar <- 1e-6
    a <- P$f$linkfun(ybar) - mean(P$offset[P$obs])
    a <- min(P$hi - max(P$offset), max(P$lo - min(P$offset), a))
  }
  empty_f <- lapply(P$dims, function(nm) matrix(0, nm, 0L))
  z <- .state_gtf(P, empty_f, numeric(0), a)
  if (!is.finite(z$gic)) stop("No valid null predictor. Supply an admissible offset or intercept.")
  if (P$intercept || P$any_main) {
    for (i in 1:15) {
      alt <- .nuisance_gtf(P, z)
      if (z$gic - alt$gic < 1e-9) break
      z <- alt
    }
  }
  z
}

.refit_gtf <- function(P, z, sweeps, eta_nuis = NULL) {
  if (z$k == 0L) return(z)
  for (i in seq_len(sweeps)) {
    step <- .sweep_gtf(P, z$eta, z$factors, z$d, P$prices, P$cycles)
    alt <- .state_gtf(P, step$factors, NULL, z$a, z$main_beta, step$eta)
    if (!is.finite(alt$gic)) break
    if (!is.null(eta_nuis) && .is_degenerate(P, alt$factors, alt$d, alt$eta, eta_nuis)) break
    alt <- .nuisance_gtf(P, alt)
    gain <- z$gic - alt$gic
    if (gain < 0) break
    z <- alt
    if (z$k == 0L || gain <= P$tol * (1 + abs(z$gic))) break
  }
  z
}

.starts_gtf <- function(P, z) {
  D <- .info_gtf(P, z$eta)
  S <- D$score
  if (!any(S != 0)) return(list())
  dims <- P$dims
  M <- P$M
  S_arr <- array(S, dim = dims)
  W_arr <- array(D$weight, dim = dims)

  # Mode-wise separable Fisher whitening (used only to initialise directions)
  scales <- vector("list", M)
  B_arr <- S_arr
  for (m in seq_len(M)) {
    wm <- apply(W_arr, m, mean)
    rm <- sqrt(pmax(wm, 1e-14))
    scales[[m]] <- rm
    # Divide B_arr along mode m by rm
    perm <- c(m, seq_len(M)[-m])
    Bp <- aperm(B_arr, perm)
    dim(Bp) <- c(dims[m], P$N / dims[m])
    Bp <- sweep(Bp, 1L, rm, "/")
    dim(Bp) <- dims[perm]
    B_arr <- aperm(Bp, order(perm))
  }
  B_vec <- as.numeric(B_arr)

  # Start 1: HOSVD unfolding leading left singular vectors + fast C++ rank-1 ALS
  u_hosvd <- vector("list", M)
  for (m in seq_len(M)) {
    Bm <- .unfold(B_arr, m)
    if (dims[m] <= ncol(Bm)) {
      eg <- eigen(tcrossprod(Bm), symmetric = TRUE)
      u_hosvd[[m]] <- eg$vectors[, 1L]
    } else {
      u_hosvd[[m]] <- svd(Bm, nu = 1L, nv = 0L)$u[, 1L]
    }
  }
  als1 <- tensor_rank1_als_cpp(B_vec, dims, u_hosvd, 15L, 1e-6)$u
  u1 <- mapply(function(u, r) { v <- u / r; nrm <- sqrt(sum(v^2)); if (nrm > 1e-14) v / nrm else v },
               als1, scales, SIMPLIFY = FALSE)

  ans <- list()
  sh_id <- if (is.null(P$shape_id)) rep(0L, M) else P$shape_id
  pos_modes <- (sh_id == 2L) & (P$f$link != "log")
  if (!P$nn) {
    ans[[1L]] <- u1
    if (any(pos_modes)) {
      pn <- function(v) { v <- pmax(v, 0); nrm <- sqrt(sum(v^2)); if (nrm > 1e-14) v / nrm else rep(1 / sqrt(length(v)), length(v)) }
      ans[[length(ans) + 1L]] <- mapply(function(v, pm) if (pm) pn(v) else v, u1, pos_modes, SIMPLIFY = FALSE)
      ans[[length(ans) + 1L]] <- mapply(function(v, pm) if (pm) pn(-v) else -v, u1, pos_modes, SIMPLIFY = FALSE)
    }
    # Balanced matricisation SVD start for M >= 3 (bridges tensor-PCA gap)
    if (M >= 3L) {
      sp <- .balanced_split(dims)
      Bp <- aperm(B_arr, c(sp$A, sp$B))
      nA <- prod(dims[sp$A]); nB <- prod(dims[sp$B])
      dim(Bp) <- c(nA, nB)
      sv <- if (min(nA, nB) > 12L && requireNamespace("RSpectra", quietly = TRUE)) {
        tryCatch(RSpectra::svds(Bp, 1L, nu = 1L, nv = 1L), error = function(e) svd(Bp, nu = 1L, nv = 1L))
      } else svd(Bp, nu = 1L, nv = 1L)
      u_bal <- vector("list", M)
      # Fold sv$u into modes A and sv$v into modes B
      for (grp in list(list(modes = sp$A, vec = sv$u[, 1L]), list(modes = sp$B, vec = sv$v[, 1L]))) {
        ms <- grp$modes
        if (length(ms) == 1L) {
          u_bal[[ms]] <- grp$vec
        } else {
          sub_arr <- array(grp$vec, dim = dims[ms])
          for (idx in seq_along(ms)) {
            sm <- .unfold(sub_arr, idx)
            u_bal[[ms[idx]]] <- svd(sm, nu = 1L, nv = 0L)$u[, 1L]
          }
        }
      }
      als2 <- tensor_rank1_als_cpp(B_vec, dims, u_bal, 15L, 1e-6)$u
      u2 <- mapply(function(u, r) { v <- u / r; nrm <- sqrt(sum(v^2)); if (nrm > 1e-14) v / nrm else v },
                   als2, scales, SIMPLIFY = FALSE)
      ans[[length(ans) + 1L]] <- u2
    }
    # Diagonal-screened start for sparse modes
    if (P$any_sparse) {
      u_scr <- u_hosvd
      for (m in which(P$sparse_modes)) {
        if (dims[m] > 10L) {
          Bm <- .unfold(B_arr, m)
          en <- rowSums(Bm^2)
          mkeep <- max(4L, as.integer(floor(sqrt(dims[m]))))
          keep <- order(en, decreasing = TRUE)[seq_len(min(mkeep, dims[m]))]
          v <- rep(0, dims[m])
          if (length(keep) > 0L) {
            sub_B <- Bm[keep, , drop = FALSE]
            v[keep] <- svd(sub_B, nu = 1L, nv = 0L)$u[, 1L]
          }
          u_scr[[m]] <- v
        }
      }
      als_s <- tensor_rank1_als_cpp(B_vec, dims, u_scr, 12L, 1e-6)$u
      us <- mapply(function(u, r) { v <- u / r; nrm <- sqrt(sum(v^2)); if (nrm > 1e-14) v / nrm else v },
                   als_s, scales, SIMPLIFY = FALSE)
      ans[[length(ans) + 1L]] <- us
    }
    # Deterministic-seed random starts refined by C++ rank-1 ALS
    for (st in seq_len(P$anchors)) {
      u_r <- lapply(seq_len(M), function(m) {
        # Deterministic quasi-random vector per start & mode
        ang <- seq_len(dims[m]) * (1.6180339887 * st + 0.7320508 * m + 0.37 * z$k)
        v <- sin(ang * 13.7 + cos(ang * 5.3))
        v / max(1e-14, sqrt(sum(v^2)))
      })
      als_r <- tensor_rank1_als_cpp(B_vec, dims, u_r, 15L, 1e-6)$u
      ur <- mapply(function(u, r) { v <- u / r; nrm <- sqrt(sum(v^2)); if (nrm > 1e-14) v / nrm else v },
                   als_r, scales, SIMPLIFY = FALSE)
      ans[[length(ans) + 1L]] <- ur
    }
    return(Filter(function(u) all(vapply(u, function(v) sum(v^2) > 1e-20, logical(1L))), ans))
  }

  # Nonnegative starts: positive and negative parts of u1 + max-energy positive anchors
  pos_norm <- function(v) { v <- pmax(v, 0); nrm <- sqrt(sum(v^2)); if (nrm > 1e-14) v / nrm else rep(1 / sqrt(length(v)), length(v)) }
  ans[[1L]] <- lapply(u1, pos_norm)
  ans[[2L]] <- lapply(u1, function(v) pos_norm(-v))

  A_pos <- pmax(S_arr, 0)
  if (any(A_pos > 0) && P$anchors > 0L) {
    # Pick mode with largest dimension for diverse positive slab anchors
    m0 <- which.max(dims)
    Am <- .unfold(A_pos, m0) # dims[m0] x (N / dims[m0])
    en <- sqrt(rowSums(Am^2))
    unit <- sweep(Am, 1L, pmax(en, 1e-14), "/")
    prio <- en
    for (i in seq_len(min(P$anchors, dims[m0]))) {
      j <- which.max(prio)
      if (prio[j] <= 1e-10) break
      # Build positive factor seed from slab j along mode m0
      u_a <- vector("list", M)
      u_a[[m0]] <- rep(1e-3, dims[m0]); u_a[[m0]][j] <- 1
      u_a[[m0]] <- u_a[[m0]] / sqrt(sum(u_a[[m0]]^2))
      slab_dims <- dims[-m0]
      slab_arr <- array(Am[j, ], dim = slab_dims)
      other_m <- seq_len(M)[-m0]
      for (idx in seq_along(other_m)) {
        v <- apply(slab_arr, idx, mean)
        u_a[[other_m[idx]]] <- pos_norm(v)
      }
      ans[[length(ans) + 1L]] <- u_a
      sim <- drop(unit %*% unit[j, ])
      prio <- pmin(prio, en * pmax(0, 1 - sim^2))
    }
  }
  Filter(function(u) all(vapply(u, function(v) sum(v^2) > 1e-20, logical(1L))), ans)
}

.birth_gtf <- function(P, z, eta_nuis) {
  best <- NULL
  M <- P$M
  for (seed in .starts_gtf(P, z)) {
    f1 <- lapply(seed, function(v) matrix(v, ncol = 1L))
    d1 <- 1e-3
    eta <- z$eta
    # Start with mode-1 zeroed so eta stays exact, and fit mode 1 first!
    f1[[1L]][] <- 0
    step0 <- .sweep_gtf(P, eta, f1, 1, rep(0, M), 1L, mode_sel = 1L)
    f1 <- step0$factors
    eta <- step0$eta
    if (any(vapply(f1, function(U) !any(U != 0), logical(1L)))) next
    nk <- .normalise_kruskal(f1)
    if (length(nk$d) == 0L) next
    f1 <- nk$factors; d1 <- nk$d
    for (it in 1:5) {
      step <- .sweep_gtf(P, eta, f1, d1, if (it == 1L) rep(0, M) else P$prices, 1L)
      f1 <- step$factors
      eta <- step$eta
      if (any(vapply(f1, function(U) !any(U != 0), logical(1L)))) break
      nk <- .normalise_kruskal(f1)
      if (length(nk$d) == 0L) break
      f1 <- nk$factors; d1 <- nk$d
    }
    if (any(vapply(f1, function(U) !any(U != 0), logical(1L)))) next
    nk <- .normalise_kruskal(f1, d1)
    if (length(nk$d) == 0L) next
    f_cand <- mapply(cbind, z$factors, nk$factors, SIMPLIFY = FALSE)
    d_cand <- c(z$d, nk$d)
    cand <- .state_gtf(P, f_cand, d_cand, z$a, z$main_beta, eta)
    if (is.finite(cand$gic) && !.is_degenerate(P, cand$factors, cand$d, cand$eta, eta_nuis)) {
      if (is.null(best) || cand$gic < best$gic) best <- cand
    }
  }
  if (is.null(best)) return(NULL)
  .refit_gtf(P, best, P$sweeps, eta_nuis)
}

.deletion_costs_gtf <- function(P, z) {
  vapply(seq_len(z$k), function(q) {
    fq <- lapply(z$factors, function(U) U[, q, drop = FALSE])
    term <- as.numeric(tensor_reconstruct(fq, z$d[q], P$dims, P$ncores))
    price <- if (!is.null(z$calibration)) z$calibration$component[q] else
      .pen_gtf(P, fq, z$d[q])
    .loss_gtf(P, z$eta - term) - z$loss - price
  }, 0.)
}

.prune_gtf <- function(P, z, eta_nuis) {
  while (z$k > 0L) {
    cost <- .deletion_costs_gtf(P, z)
    if (!any(is.finite(cost))) break
    q <- which.min(replace(cost, !is.finite(cost), Inf))
    fq_drop <- lapply(z$factors, function(U) U[, -q, drop = FALSE])
    fq_only <- lapply(z$factors, function(U) U[, q, drop = FALSE])
    term <- as.numeric(tensor_reconstruct(fq_only, z$d[q], P$dims, P$ncores))
    b <- .state_gtf(P, fq_drop, z$d[-q], z$a, z$main_beta, z$eta - term)
    if (!is.finite(b$gic)) break
    b <- .refit_gtf(P, b, P$sweeps, eta_nuis)
    if (b$gic >= z$gic - 1e-8) break
    z <- b
  }
  z
}

.estimate_gtf <- function(P, cap) {
  # Spectral variance estimator for complete dense Gaussian identity tensors
  if (P$id == 0L && P$lid == 0L && all(P$obs) && !P$any_main && !P$intercept) {
    sp <- .balanced_split(P$dims)
    min_dim <- min(prod(P$dims[sp$A]), prod(P$dims[sp$B]))
    if (min_dim >= 12L) {
      P$phi <- P$cfg[6L] <- .spectral_sigma2(array(P$y - P$offset, dim = P$dims),
                                             df_adj = sum(P$mode_df_adj))
      P$disp_method <- "spectral"
      return(P)
    }
  }
  # Single provisional pilot fit for nuisance dispersion / NB2 size estimation
  A <- P
  k_max_pilot <- min(cap, 6L, max(1L, floor(P$n_obs / (4 * sum(P$dims)))))
  A$ic <- "pilot"
  A$any_sparse <- FALSE
  A$sparse_modes <- rep(FALSE, P$M)
  A$prices <- rep(0, P$M)
  A$shape_id <- rep(0L, P$M)
  A$any_shape <- FALSE
  A$sweeps <- min(P$sweeps, 3L)
  A$cycles <- 1L
  A$anchors <- min(P$anchors, 2L)
  z <- .search_gtf(A, k_max_pilot, pilot = TRUE)
  mu_o <- A$f$linkinv(z$eta[P$obs])
  y_o <- P$y[P$obs]
  w_o <- P$w[P$obs]
  nuis_df <- as.integer(P$intercept) + sum(P$dims[P$main_modes])
  df <- max(1, P$n_obs - z$k * (sum(P$dims) - (P$M - 1L)) - nuis_df)
  if (P$autoNB) {
    obj <- function(a) -sum(stats::dnbinom(y_o, mu = mu_o, size = exp(a), log = TRUE))
    th <- exp(stats::optimize(obj, log(c(1e-4, 1e6)))$minimum)
    P$f <- MASS::negative.binomial(th, link = P$f$link)
    P$theta <- P$cfg[3L] <- th
    P$disp_method <- "pilot NB2"
  } else {
    v <- sum(w_o * (y_o - mu_o)^2 / P$f$variance(mu_o)) / df
    if (!is.finite(v)) stop("Cannot estimate dispersion. Supply a positive dispersion.")
    P$phi <- P$cfg[6L] <- max(if (P$quasi) 1 else 1e-10, v)
    P$disp_method <- "pilot Pearson"
  }
  P$pilot_rank <- z$k
  P
}

.search_gtf <- function(P, cap, init = NULL, pilot = FALSE) {
  null <- .null_gtf(P)
  eta_nuis <- null$eta
  if (P$ic %in% c("prediction", "support")) {
    P$information <- .info_gtf(P, null$eta)$weight / P$phi
    P$uniform <- all(P$obs) && all(P$information == P$information[1L])
  }
  z <- null
  if (!is.null(init)) {
    stopifnot(is.list(init), is.list(init$factors), length(init$factors) == P$M)
    a0 <- if (is.null(init$a)) z$a else init$a
    d0 <- if (is.null(init$d)) NULL else init$d
    start <- .state_gtf(P, init$factors, d0, a0, z$main_beta)
    if (is.finite(start$gic)) {
      start <- .refit_gtf(P, start, P$sweeps, eta_nuis)
      if (start$gic < z$gic) z <- start
    }
  }
  trace <- data.frame(step = "null", k = z$k, loss = z$loss, penalty = z$penalty, gic = z$gic)
  add_row <- function(step, obj) {
    trace <<- rbind(trace, data.frame(step = step, k = obj$k, loss = obj$loss,
                                      penalty = obj$penalty, gic = obj$gic))
  }

  # Forward birth loop
  while (z$k < cap) {
    cand <- .birth_gtf(P, z, eta_nuis)
    if (is.null(cand) || !is.finite(cand$gic)) break
    if (pilot) {
      # Stop pilot once relative deviance drop flattens
      if (z$k > 0L && (z$loss - cand$loss) <= 2.5 * sum(P$dims)) break
      z <- cand
      add_row("pilot", z)
      next
    }
    if (cand$gic < z$gic - 1e-6) {
      z <- cand
      add_row("birth", z)
    } else {
      break
    }
  }

  # Backward pruning pass (skip for pilot)
  if (!pilot && z$k > 0L) {
    z_p <- .prune_gtf(P, z, eta_nuis)
    if (z_p$gic < z$gic - 1e-8) {
      z <- z_p
      add_row("prune", z)
    }
  }

  z$trace <- trace
  z$cap_reached <- (z$k >= cap && cap > 0L)
  z
}
