# 3-way ordered-mode localised nonnegative CP (automatic-rank PARAFAC).
# Mode `ordered_mode` has contiguous sparse windows (e.g. chromatographic
# retention scans); the remaining two modes represent channels/spectra and
# samples/replicates. Supports all 8 native identity-link EDFs.

.ordered_gtf <- function(y, w, offset, P, ordered_mode, max_rank, radius,
                         sweeps, rounds, peak_cutoff, scope, sparse_modes,
                         materialize, ncores) {
  dims0 <- dim(y)
  if (length(dims0) != 3L) {
    stop("ordered_mode currently supports 3-way tensors (e.g., scans x channels x samples).")
  }
  perm <- c(ordered_mode, setdiff(1:3, ordered_mode))
  inv_perm <- order(perm)
  yp <- aperm(y, perm)
  wp <- aperm(w, perm)
  offp <- aperm(offset, perm)
  dims <- dim(yp)
  nt <- dims[1L]; nc <- dims[2L]; ns <- dims[3L]
  N <- nt * nc * ns
  obs <- wp > 0
  if (!all(obs)) yp[!obs] <- if (P$id %in% 3:4) 1.0 else 0.0

  # Baseline estimation for Poisson / quasi-Poisson when offset was NULL:
  # identify quiet baseline scans via lowest total intensity across channels/samples
  # and average within each (channel, sample) fiber (with empirical-Bayes floor).
  if (is.null(attr(offset, "user_supplied")) && P$id == 1L) {
    tic <- apply(yp * as.numeric(obs), 1L, sum)
    n_bg <- max(5L, as.integer(round(0.25 * nt)))
    bg_idx <- order(tic)[seq_len(min(nt, n_bg))]
    global_bg <- mean(yp[bg_idx, , ][obs[bg_idx, , ]])
    bg <- array(0, dim = dims)
    for (s in seq_len(ns)) {
      for (c in seq_len(nc)) {
        v <- yp[bg_idx, c, s][obs[bg_idx, c, s]]
        b_cs <- if (length(v)) mean(v) else global_bg
        # Mild shrinkage toward global quiet mean prevents zero-count collapse
        b0 <- (length(v) * b_cs + 2 * global_bg) / (length(v) + 2)
        bg[, c, s] <- max(1e-4, b0)
      }
    }
    offp <- bg
  }

  # Set per-mode entrywise L0 screening prices
  ll <- log(log(max(3, sum(wp[obs]))))
  sp_perm <- sparse_modes[perm]
  # Time mode and mode 2 (channels) are always sparsified; mode 3 (samples) optional
  sp_perm[1L] <- TRUE
  sp_perm[2L] <- TRUE
  w_len <- min(nt, 2L * radius + 1L)
  prices <- c(
    if (scope == "local") log(w_len) * ll else log(nt) * ll,
    log(nc) * ll,
    if (sp_perm[3L]) log(ns) * ll else 0
  )

  # Build model state on permuted tensor
  P_ord <- P
  P_ord$y <- as.numeric(yp)
  P_ord$w <- as.numeric(wp)
  P_ord$obs <- as.logical(obs)
  P_ord$n_obs <- sum(obs)
  P_ord$dims <- dims
  P_ord$N <- N
  P_ord$offset <- as.numeric(offp)
  P_ord$information <- .info_gtf(P_ord, P_ord$offset)$weight / P_ord$phi

  # Helper: evaluate ordered criterion for (T, C, S, starts, ends, mu)
  eval_ord <- function(Tmat, Cmat, Smat, starts, ends, mu) {
    k <- ncol(Tmat)
    loss <- .loss_gtf(P_ord, mu)
    if (k == 0L || !is.finite(loss)) {
      return(list(k = k, T = Tmat, C = Cmat, S = Smat, starts = starts,
                  ends = ends, mu = mu, loss = loss, penalty = 0,
                  gic = loss, calibration = NULL))
    }
    # Normalise columns cleanly for Fisher pricing
    nT <- sqrt(colSums(Tmat^2)); nC <- sqrt(colSums(Cmat^2)); nS <- sqrt(colSums(Smat^2))
    keep <- (nT > 1e-12) & (nC > 1e-12) & (nS > 1e-12)
    if (!all(keep)) {
      Tmat <- Tmat[, keep, drop = FALSE]
      Cmat <- Cmat[, keep, drop = FALSE]
      Smat <- Smat[, keep, drop = FALSE]
      starts <- starts[keep]; ends <- ends[keep]
      k <- ncol(Tmat)
      if (k == 0L) {
        return(list(k = 0L, T = Tmat, C = Cmat, S = Smat, starts = starts,
                    ends = ends, mu = P_ord$offset, loss = .loss_gtf(P_ord, P_ord$offset),
                    penalty = 0, gic = .loss_gtf(P_ord, P_ord$offset), calibration = NULL))
      }
      nT <- nT[keep]; nC <- nC[keep]; nS <- nS[keep]
    }
    d_vec <- nT * nC * nS
    Tu <- sweep(Tmat, 2L, nT, "/")
    Cu <- sweep(Cmat, 2L, nC, "/")
    Su <- sweep(Smat, 2L, nS, "/")

    fi <- tensor_fisher_info(P_ord$information, list(Tu, Cu, Su), d_vec,
                             sp_perm, dims, ncores)
    supp <- fi$support # 3 x k
    w_q <- pmax(1L, ends - starts + 1L)
    if (P$ic %in% c("prediction", "support")) {
      code <- if (scope == "local") {
        log(nt) + log(w_q) + lchoose(w_q, pmin(w_q, supp[1L, ])) +
          log(nc) + lchoose(nc, supp[2L, ]) +
          (if (sp_perm[3L]) log(ns) + lchoose(ns, supp[3L, ]) else 0)
      } else {
        log(nt) + lchoose(nt, supp[1L, ]) +
          log(nc) + lchoose(nc, supp[2L, ]) +
          (if (sp_perm[3L]) log(ns) + lchoose(ns, supp[3L, ]) else 0)
      }
      cal <- tensor_component_price(pmax(supp, 1), fi$strength, P$ic,
                                    fi$fractions, code, P$alpha)
      pen <- sum(cal$component)
    } else {
      cal <- NULL
      code <- log(nt) + lchoose(w_q, pmin(w_q, supp[1L, ])) +
        log(nc) + lchoose(nc, supp[2L, ]) +
        (if (sp_perm[3L]) log(ns) + lchoose(ns, supp[3L, ]) else 0)
      if (P$ic == "bic") {
        pen <- sum((colSums(supp) - 2) * log(max(2, P_ord$n_obs)) + 2 * code)
      } else {
        # Ordered Chen-Li
        if (scope == "local") {
          mx <- pmax(w_q, supp[2L, ], supp[3L, ])
          pr <- (w_q * supp[2L, ] * supp[3L, ]) / pmax(1, mx)
          pen <- sum(mx * log(pmax(2, pr)) + 2 * log(nt) + 2 * code)
        } else {
          mx <- max(dims)
          pr <- N / mx
          pen <- k * (mx * log(max(2, pr)) + 2 * log(nt)) + sum(2 * code)
        }
      }
    }
    list(k = k, T = Tmat, C = Cmat, S = Smat, starts = starts, ends = ends,
         mu = mu, loss = loss, penalty = pen, gic = loss + pen, calibration = cal)
  }

  # Propose candidate peak apex locations from positive Pearson residuals
  propose_peaks <- function(mu_cur, existing_apex, budget) {
    if (budget <= 0L) return(integer(0))
    v_mu <- P$f$variance(mu_cur)
    res <- ifelse(P_ord$w > 0, (P_ord$y - mu_cur) * sqrt(P_ord$w / (P$phi * pmax(v_mu, 1e-12))), 0)
    res_arr <- array(pmax(res, 0), dim = dims)
    # Aggregate positive evidence across samples, then max across channels per scan
    tc_score <- sqrt(apply(res_arr^2, c(1L, 2L), sum))
    # Mild 3-point triangular smoothing along time mode
    if (nt >= 3L) {
      sm <- tc_score
      sm[2:(nt - 1L), ] <- 0.25 * tc_score[1:(nt - 2L), ] +
        0.5 * tc_score[2:(nt - 1L), ] + 0.25 * tc_score[3:nt, ]
    } else sm <- tc_score
    prof <- apply(sm, 1L, max)
    # Local maxima above peak_cutoff
    is_max <- rep(FALSE, nt)
    for (t in seq_len(nt)) {
      left_ok <- (t == 1L) || (prof[t] >= prof[t - 1L])
      right_ok <- (t == nt) || (prof[t] > prof[t + 1L])
      if (left_ok && right_ok && prof[t] >= peak_cutoff) is_max[t] <- TRUE
    }
    cand <- which(is_max)
    if (!length(cand)) return(integer(0))
    cand <- cand[order(prof[cand], decreasing = TRUE)]
    min_sep <- max(2L, as.integer(radius %/% 4L))
    picked <- integer(0)
    for (t in cand) {
      if (length(picked) >= budget) break
      if (length(existing_apex) && min(abs(t - existing_apex)) < max(2L, min_sep %/% 2L)) next
      if (length(picked) && min(abs(t - picked)) < min_sep) next
      picked <- c(picked, t)
    }
    picked
  }

  Tmat <- matrix(0, nt, 0L)
  Cmat <- matrix(0, nc, 0L)
  Smat <- matrix(0, ns, 0L)
  starts <- integer(0)
  ends <- integer(0)
  z <- eval_ord(Tmat, Cmat, Smat, starts, ends, P_ord$offset)
  trace <- data.frame(step = "null", k = 0L, loss = z$loss, penalty = 0, gic = z$gic)

  # Iterative rounds of peak proposal + windowed C++17 refit
  for (rd in seq_len(max(1L, rounds))) {
    existing_apex <- if (z$k > 0L) apply(z$T, 2L, which.max) else integer(0)
    peaks <- propose_peaks(z$mu, existing_apex, max_rank - z$k)
    if (!length(peaks)) break

    # Initialise new components on local windows [t - radius, t + radius]
    m_new <- length(peaks)
    res_pos <- array(pmax(P_ord$y - z$mu, 0) * as.numeric(P_ord$obs), dim = dims)
    T_add <- matrix(0, nt, m_new)
    C_add <- matrix(0, nc, m_new)
    S_add <- matrix(0, ns, m_new)
    st_add <- integer(m_new)
    en_add <- integer(m_new)
    for (j in seq_len(m_new)) {
      tp <- peaks[j]
      r0 <- max(1L, tp - radius)
      r1 <- min(nt, tp + radius)
      st_add[j] <- r0; en_add[j] <- r1
      # Gaussian-shaped local seed around apex
      idx_w <- r0:r1
      sig_w <- max(1.5, radius / 4)
      t_seed <- exp(-0.5 * ((idx_w - tp) / sig_w)^2)
      T_add[idx_w, j] <- t_seed / max(1e-12, sqrt(sum(t_seed^2)))
      # Spectrum and sample seed from positive residual in narrow core [tp-2, tp+2]
      c0 <- max(r0, tp - 2L); c1 <- min(r1, tp + 2L)
      sub <- res_pos[c0:c1, , , drop = FALSE]
      obs_sub <- obs[c0:c1, , , drop = FALSE]
      c_seed <- apply(sub, 2L, sum) / pmax(1, apply(obs_sub, 2L, sum))
      s_seed <- apply(sub, 3L, sum) / pmax(1, apply(obs_sub, 3L, sum))
      if (sum(c_seed^2) <= 1e-14) c_seed <- rep(1, nc)
      if (sum(s_seed^2) <= 1e-14) s_seed <- rep(1, ns)
      C_add[, j] <- c_seed / sqrt(sum(c_seed^2))
      S_add[, j] <- s_seed / sqrt(sum(s_seed^2)) * 1e-3
    }

    # Combine with existing components and run compiled windowed refit
    T_all <- cbind(z$T, T_add)
    C_all <- cbind(z$C, C_add)
    S_all <- cbind(z$S, S_add)
    st_all <- c(z$starts, st_add)
    en_all <- c(z$ends, en_add)

    # First pass without L0 price so new components establish amplitude, then with prices
    sw1 <- tensor_ordered_sweep(P_ord$y, P_ord$w, z$mu, T_all, C_all, S_all,
                                st_all, en_all, P_ord$cfg, c(0, 0, 0), 2L, ncores)
    sw2 <- tensor_ordered_sweep(P_ord$y, P_ord$w, sw1$mu, sw1$T, sw1$C, sw1$S,
                                st_all, en_all, P_ord$cfg, prices, sweeps, ncores)
    cand <- eval_ord(sw2$T, sw2$C, sw2$S, st_all, en_all, sw2$mu)
    if (is.finite(cand$gic) && cand$gic < z$gic) {
      z <- cand
      trace <- rbind(trace, data.frame(step = paste0("round_", rd), k = z$k,
                                       loss = z$loss, penalty = z$penalty, gic = z$gic))
    }
  }

  # Merge pass: combine nearby components with correlated spectra/samples if GIC improves
  merged <- TRUE
  while (merged && z$k >= 2L) {
    merged <- FALSE
    nC <- sqrt(colSums(z$C^2)); nS <- sqrt(colSums(z$S^2))
    Cu <- sweep(z$C, 2L, pmax(nC, 1e-12), "/")
    Su <- sweep(z$S, 2L, pmax(nS, 1e-12), "/")
    apex <- apply(z$T, 2L, which.max)
    sim <- crossprod(Cu) * crossprod(Su)
    diag(sim) <- -1
    # Check candidate overlapping pairs sorted by descending similarity
    pairs <- which(sim > 0.5 & upper.tri(sim), arr.ind = TRUE)
    if (nrow(pairs) > 0L) {
      ord_p <- order(sim[pairs], decreasing = TRUE)
      for (idx_p in ord_p) {
        p1 <- pairs[idx_p, 1L]; p2 <- pairs[idx_p, 2L]
        if (abs(apex[p1] - apex[p2]) > radius) next
        r0 <- min(z$starts[p1], z$starts[p2])
        r1 <- max(z$ends[p1], z$ends[p2])
        T_m <- z$T[, -p2, drop = FALSE]
        C_m <- z$C[, -p2, drop = FALSE]
        S_m <- z$S[, -p2, drop = FALSE]
        st_m <- z$starts[-p2]; en_m <- z$ends[-p2]
        # Initialise merged component as sum of the two
        T_m[, p1] <- z$T[, p1] + z$T[, p2]
        C_m[, p1] <- 0.5 * (z$C[, p1] + z$C[, p2])
        S_m[, p1] <- 0.5 * (z$S[, p1] + z$S[, p2])
        st_m[p1] <- r0; en_m[p1] <- r1
        # Rebuild mu cleanly on affected window
        mu_m <- array(P_ord$offset, dim = dims)
        for (q in seq_len(ncol(T_m))) {
          rq0 <- st_m[q]; rq1 <- en_m[q]
          blk <- array(as.numeric(outer(as.numeric(outer(T_m[rq0:rq1, q], C_m[, q])), S_m[, q])),
                       dim = c(rq1 - rq0 + 1L, nc, ns))
          mu_m[rq0:rq1, , ] <- mu_m[rq0:rq1, , ] + blk
        }
        sw <- tensor_ordered_sweep(P_ord$y, P_ord$w, as.numeric(mu_m),
                                   T_m, C_m, S_m, st_m, en_m,
                                   P_ord$cfg, prices, max(3L, sweeps %/% 2L), ncores)
        b <- eval_ord(sw$T, sw$C, sw$S, st_m, en_m, sw$mu)
        if (is.finite(b$gic) && b$gic < z$gic - 1e-6) {
          z <- b
          trace <- rbind(trace, data.frame(step = "merge", k = z$k,
                                           loss = z$loss, penalty = z$penalty, gic = z$gic))
          merged <- TRUE
          break
        }
      }
    }
  }

  # Backward deletion pruning of any spurious or redundant components
  while (z$k > 0L) {
    # Fast per-component deletion screen
    costs <- vapply(seq_len(z$k), function(q) {
      r0 <- z$starts[q]; r1 <- z$ends[q]
      tq <- z$T[r0:r1, q]
      cq <- z$C[, q]
      sq <- z$S[, q]
      # Reconstruct local window block
      blk <- array(as.numeric(outer(as.numeric(outer(tq, cq)), sq)), dim = c(r1 - r0 + 1L, nc, ns))
      mu_arr <- array(z$mu, dim = dims)
      mu_arr[r0:r1, , ] <- pmax(mu_arr[r0:r1, , ] - blk, P_ord$lo)
      loss_drop <- .loss_gtf(P_ord, as.numeric(mu_arr))
      pen_q <- if (!is.null(z$calibration)) z$calibration$component[q] else z$penalty / z$k
      loss_drop - z$loss - pen_q
    }, 0.)
    if (!any(is.finite(costs)) || min(costs, na.rm = TRUE) >= -1e-6) break
    q <- which.min(replace(costs, !is.finite(costs), Inf))
    r0 <- z$starts[q]; r1 <- z$ends[q]
    blk <- array(as.numeric(outer(as.numeric(outer(z$T[r0:r1, q], z$C[, q])), z$S[, q])),
                 dim = c(r1 - r0 + 1L, nc, ns))
    mu_arr <- array(z$mu, dim = dims)
    mu_arr[r0:r1, , ] <- pmax(P_ord$lo, mu_arr[r0:r1, , ] - blk)
    T_sub <- z$T[, -q, drop = FALSE]
    C_sub <- z$C[, -q, drop = FALSE]
    S_sub <- z$S[, -q, drop = FALSE]
    st_sub <- z$starts[-q]; en_sub <- z$ends[-q]
    if (ncol(T_sub) > 0L) {
      sw <- tensor_ordered_sweep(P_ord$y, P_ord$w, as.numeric(mu_arr),
                                 T_sub, C_sub, S_sub, st_sub, en_sub,
                                 P_ord$cfg, prices, max(2L, sweeps %/% 2L), ncores)
      b <- eval_ord(sw$T, sw$C, sw$S, st_sub, en_sub, sw$mu)
    } else {
      b <- eval_ord(T_sub, C_sub, S_sub, st_sub, en_sub, P_ord$offset)
    }
    if (!is.finite(b$gic) || b$gic >= z$gic - 1e-8) break
    z <- b
    trace <- rbind(trace, data.frame(step = "prune", k = z$k,
                                     loss = z$loss, penalty = z$penalty, gic = z$gic))
  }

  # Canonicalise and unpermute factors back to original mode order
  nk <- .normalise_kruskal(list(z$T, z$C, z$S))
  # Track window permutation from descending d sort
  if (z$k > 0L) {
    nT <- sqrt(colSums(z$T^2)); nC <- sqrt(colSums(z$C^2)); nS <- sqrt(colSums(z$S^2))
    ord_d <- order(nT * nC * nS, decreasing = TRUE)
    starts_ord <- z$starts[ord_d]
    ends_ord <- z$ends[ord_d]
    apex_ord <- apply(nk$factors[[1L]], 2L, which.max)
    windows <- data.frame(start = starts_ord, end = ends_ord, apex = apex_ord)
  } else {
    windows <- data.frame(start = integer(0), end = integer(0), apex = integer(0))
  }
  factors_orig <- nk$factors[inv_perm]
  mu_orig <- aperm(array(z$mu, dim = dims), inv_perm)
  off_orig <- aperm(array(P_ord$offset, dim = dims), inv_perm)

  list(
    model = "cp",
    k = length(nk$d),
    factors = factors_orig,
    d = nk$d,
    a = 0,
    main_effects = list(),
    windows = windows,
    ordered_mode = ordered_mode,
    offset = off_orig,
    loss = z$loss,
    penalty = z$penalty,
    gic = z$gic,
    calibration = z$calibration,
    trace = trace,
    cap_reached = (length(nk$d) >= max_rank),
    solver = "compiled ordered CP",
    dims = dims0,
    eta = if (materialize) mu_orig else NULL,
    mu = if (materialize) mu_orig else NULL,
    constrained = TRUE,
    sparse = sp_perm[inv_perm]
  )
}
