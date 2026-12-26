#ifndef AUTO_SHAPE_PROJECT_H
#define AUTO_SHAPE_PROJECT_H

#include <vector>
#include <cmath>
#include <algorithm>
#include <limits>

namespace autoshape {

// Shape mode codes shared across autoGMF and autoGTF:
//   0 = none
//   1 = unimodal  (exact O(n) prefix/suffix PAVA isotonic regression)
//   2 = logconcave (exact O(q) tridiagonal LDL^T active-set concave projection)
constexpr int SHAPE_NONE = 0;
constexpr int SHAPE_UNIMODAL = 1;
constexpr int SHAPE_LOGCONCAVE = 2;

struct PavaBlock {
  int l, r;
  double W, WZ, WZ2;
  inline double val(bool nonneg) const {
    if (W <= 0.) return 0.;
    double m = WZ / W;
    return (nonneg && m < 0.) ? 0. : m;
  }
  inline double sse(bool nonneg) const {
    if (W <= 0.) return 0.;
    double m = val(nonneg);
    double e = WZ2 - 2. * m * WZ + W * m * m;
    return e > 0. ? e : 0.;
  }
};

// Exact O(n) weighted nondecreasing (dir=+1) or nonincreasing (dir=-1) PAVA
// with optional nonnegativity constraint. Zero-weight entries (w[i] <= 0) do
// not affect the fit and inherit neighboring block values.
inline void pava_pass(const double* z, const double* w, int n, bool nonneg,
                      bool reverse, double* out,
                      double* cum_err = nullptr, double* cum_peak = nullptr) {
  std::vector<PavaBlock> st;
  st.reserve(n);
  double total_sse = 0.;
  for (int step = 0; step < n; ++step) {
    const int idx = reverse ? (n - 1 - step) : step;
    const double wi = (w[idx] > 0. && std::isfinite(w[idx]) && std::isfinite(z[idx])) ? w[idx] : 0.;
    if (wi > 0.) {
      PavaBlock blk{step, step, wi, wi * z[idx], wi * z[idx] * z[idx]};
      total_sse += blk.sse(nonneg);
      st.push_back(blk);
      while (st.size() >= 2) {
        auto& b = st[st.size() - 1];
        auto& a = st[st.size() - 2];
        if (a.val(nonneg) > b.val(nonneg)) {
          total_sse -= (a.sse(nonneg) + b.sse(nonneg));
          a.r = b.r;
          a.W += b.W;
          a.WZ += b.WZ;
          a.WZ2 += b.WZ2;
          total_sse += a.sse(nonneg);
          st.pop_back();
        } else {
          break;
        }
      }
      if (total_sse < 0.) total_sse = 0.;
    } else {
      if (!st.empty()) {
        st.back().r = step;
      } else {
        st.push_back(PavaBlock{step, step, 0., 0., 0.});
      }
    }
    if (cum_err) cum_err[idx] = total_sse;
    if (cum_peak) {
      double pk = nonneg ? 0. : -std::numeric_limits<double>::infinity();
      for (int s = static_cast<int>(st.size()) - 1; s >= 0; --s) {
        if (st[s].W > 0.) { pk = st[s].val(nonneg); break; }
      }
      cum_peak[idx] = pk;
    }
  }
  if (out) {
    // Back-fill any leading zero-weight block from first weighted block
    double first_val = 0.;
    for (const auto& b : st) {
      if (b.W > 0.) { first_val = b.val(nonneg); break; }
    }
    for (const auto& b : st) {
      double v = (b.W > 0.) ? b.val(nonneg) : first_val;
      for (int s = b.l; s <= b.r; ++s) {
        const int idx = reverse ? (n - 1 - s) : s;
        out[idx] = v;
      }
    }
  }
}

// Exact O(n) weighted unimodal projection (Stout 2008 prefix/suffix PAVA).
// Minimises sum_i w[i] * (out[i] - z[i])^2 subject to unimodality (and out >= 0
// when nonneg=true). Returns the optimal split/apex index in 0..n-1.
inline int project_unimodal(const double* z, const double* w, int n, bool nonneg,
                            double* out, double* out_sse = nullptr) {
  if (n <= 0) return 0;
  if (n == 1) {
    double v = (w[0] > 0. && std::isfinite(z[0])) ? z[0] : 0.;
    out[0] = (nonneg && v < 0.) ? 0. : v;
    if (out_sse) *out_sse = 0.;
    return 0;
  }
  std::vector<double> errL(n, 0.), errR(n, 0.);
  pava_pass(z, w, n, nonneg, false, nullptr, errL.data(), nullptr);
  pava_pass(z, w, n, nonneg, true,  nullptr, errR.data(), nullptr);

  // Split a in {-1, 0, ..., n-1}: [0..a] nondecreasing, [a+1..n-1] nonincreasing.
  int best_split = -1;
  double best_err = errR[0];
  for (int a = 0; a < n; ++a) {
    double e = errL[a] + (a + 1 < n ? errR[a + 1] : 0.);
    if (e < best_err) {
      best_err = e;
      best_split = a;
    }
  }
  if (best_split >= 0) {
    pava_pass(z, w, best_split + 1, nonneg, false, out, nullptr, nullptr);
  }
  if (best_split + 1 < n) {
    pava_pass(z + best_split + 1, w + best_split + 1, n - best_split - 1,
              nonneg, true, out + best_split + 1, nullptr, nullptr);
  }
  if (out_sse) *out_sse = best_err;
  int apex = 0;
  for (int i = 1; i < n; ++i) if (out[i] > out[apex]) apex = i;
  return apex;
}

// Exact O(n) weighted unimodal projection with a FIXED apex index (convex cone).
// Used for guaranteed monotone convex backtracking in non-Gaussian GLMs.
inline void project_unimodal_fixed_apex(const double* z, const double* w, int n,
                                        int apex, bool nonneg, double* out) {
  if (n <= 0) return;
  apex = std::max(0, std::min(n - 1, apex));
  std::vector<PavaBlock> L, R;
  L.reserve(apex);
  R.reserve(n - 1 - apex);

  auto push_side = [&](std::vector<PavaBlock>& st, int idx) {
    double wi = (w[idx] > 0. && std::isfinite(w[idx]) && std::isfinite(z[idx])) ? w[idx] : 0.;
    if (wi > 0.) {
      st.push_back(PavaBlock{idx, idx, wi, wi * z[idx], wi * z[idx] * z[idx]});
      while (st.size() >= 2) {
        auto& b = st[st.size() - 1];
        auto& a = st[st.size() - 2];
        if (a.val(nonneg) > b.val(nonneg)) {
          a.l = std::min(a.l, b.l);
          a.r = std::max(a.r, b.r);
          a.W += b.W;
          a.WZ += b.WZ;
          a.WZ2 += b.WZ2;
          st.pop_back();
        } else break;
      }
    } else if (!st.empty()) {
      st.back().l = std::min(st.back().l, idx);
      st.back().r = std::max(st.back().r, idx);
    } else {
      st.push_back(PavaBlock{idx, idx, 0., 0., 0.});
    }
  };

  for (int i = 0; i < apex; ++i) push_side(L, i);
  for (int i = n - 1; i > apex; --i) push_side(R, i);

  double wa = (w[apex] > 0. && std::isfinite(w[apex]) && std::isfinite(z[apex])) ? w[apex] : 0.;
  PavaBlock M{apex, apex, wa, wa * z[apex], wa * z[apex] * z[apex]};

  // Absorb zero-weight top blocks adjacent to apex into M
  while (!L.empty() && L.back().W <= 0.) {
    M.l = std::min(M.l, L.back().l);
    L.pop_back();
  }
  while (!R.empty() && R.back().W <= 0.) {
    M.r = std::max(M.r, R.back().r);
    R.pop_back();
  }

  // Greedily merge highest adjacent block exceeding apex block mean into M
  while (true) {
    const double vm = M.val(nonneg);
    const bool okL = !L.empty() && L.back().W > 0. && (M.W <= 0. || L.back().val(nonneg) > vm);
    const bool okR = !R.empty() && R.back().W > 0. && (M.W <= 0. || R.back().val(nonneg) > vm);
    if (!okL && !okR) break;
    bool takeL = okL && (!okR || L.back().val(nonneg) >= R.back().val(nonneg));
    if (takeL) {
      M.l = std::min(M.l, L.back().l);
      M.W += L.back().W;
      M.WZ += L.back().WZ;
      M.WZ2 += L.back().WZ2;
      L.pop_back();
      while (!L.empty() && L.back().W <= 0.) {
        M.l = std::min(M.l, L.back().l);
        L.pop_back();
      }
    } else {
      M.r = std::max(M.r, R.back().r);
      M.W += R.back().W;
      M.WZ += R.back().WZ;
      M.WZ2 += R.back().WZ2;
      R.pop_back();
      while (!R.empty() && R.back().W <= 0.) {
        M.r = std::max(M.r, R.back().r);
        R.pop_back();
      }
    }
  }

  double mval = M.val(nonneg);
  double firstL = mval;
  for (const auto& b : L) if (b.W > 0.) { firstL = b.val(nonneg); break; }
  for (const auto& b : L) {
    double v = (b.W > 0.) ? b.val(nonneg) : firstL;
    for (int i = b.l; i <= b.r; ++i) out[i] = v;
  }
  for (int i = M.l; i <= M.r; ++i) out[i] = mval;
  double firstR = mval;
  for (const auto& b : R) if (b.W > 0.) { firstR = b.val(nonneg); break; }
  for (const auto& b : R) {
    double v = (b.W > 0.) ? b.val(nonneg) : firstR;
    for (int i = b.l; i <= b.r; ++i) out[i] = v;
  }
}

// Exact O(q) tridiagonal LDL^T active-set projection onto the discrete concave cone:
//   min_{eta} 0.5 * sum_i w[i] * (eta[i] - z[i])^2
//   s.t.  (eta[i+2] - eta[i+1]) / dt[i+1] - (eta[i+1] - eta[i]) / dt[i] <= 0.
// Returns the fitted cone face dimension (2 + number of strictly active kinks).
inline int project_concave_1d(const double* z, const double* w, int q,
                              double* out, const double* t = nullptr) {
  if (q <= 0) return 0;
  if (q <= 2) {
    for (int i = 0; i < q; ++i) out[i] = std::isfinite(z[i]) ? z[i] : 0.;
    return q;
  }

  double max_w = 0.;
  int n_pos_w = 0;
  for (int i = 0; i < q; ++i) {
    if (w[i] > 0. && std::isfinite(w[i]) && std::isfinite(z[i])) {
      max_w = std::max(max_w, w[i]);
      ++n_pos_w;
    }
  }
  if (max_w <= 0. || n_pos_w == 0) {
    for (int i = 0; i < q; ++i) out[i] = std::isfinite(z[i]) ? z[i] : 0.;
    return 1;
  }

  std::vector<double> wn(q, 0.), zn(q, 0.), tv(q), dt(q - 1);
  for (int i = 0; i < q; ++i) {
    tv[i] = t ? t[i] : static_cast<double>(i);
    if (w[i] > 0. && std::isfinite(w[i]) && std::isfinite(z[i])) {
      wn[i] = w[i] / max_w;
      zn[i] = z[i];
    }
  }
  for (int i = 0; i < q - 1; ++i) dt[i] = std::max(1e-12, tv[i + 1] - tv[i]);

  const int nc = q - 2;
  // Start with all slope constraints active (pure affine line -> always primal feasible).
  std::vector<unsigned char> act(nc, 1);
  std::vector<int> knots;
  knots.reserve(q);
  std::vector<double> diag, off, rhs, d_fac, l_fac, theta, eta(q, 0.);
  std::vector<double> lam(nc, 0.);

  auto solve_active = [&]() {
    knots.clear();
    knots.push_back(0);
    for (int i = 0; i < nc; ++i) if (!act[i]) knots.push_back(i + 1);
    knots.push_back(q - 1);
    const int m = static_cast<int>(knots.size());

    diag.assign(m, 0.);
    off.assign(m - 1, 0.);
    rhs.assign(m, 0.);

    // Assemble exact tridiagonal Gram matrix C^T W C and C^T W z in O(q)
    for (int r = 0; r < m - 1; ++r) {
      const int k0 = knots[r], k1 = knots[r + 1];
      const double span = tv[k1] - tv[k0];
      const int end_j = (r == m - 2) ? k1 : (k1 - 1);
      for (int j = k0; j <= end_j; ++j) {
        const double wj = wn[j];
        if (wj <= 0.) continue;
        const double f1 = (tv[j] - tv[k0]) / span;
        const double f0 = 1. - f1;
        diag[r]     += wj * f0 * f0;
        diag[r + 1] += wj * f1 * f1;
        off[r]      += wj * f0 * f1;
        rhs[r]      += wj * f0 * zn[j];
        rhs[r + 1]  += wj * f1 * zn[j];
      }
    }

    // Tiny Tikhonov floor only on zero-information knots (missing-value safety)
    for (int r = 0; r < m; ++r) {
      if (diag[r] < 1e-12) diag[r] += 1e-12;
    }

    // Exact O(m) symmetric tridiagonal LDL^T factorization & solve
    d_fac.resize(m);
    l_fac.resize(m - 1);
    theta.resize(m);
    d_fac[0] = diag[0];
    for (int r = 0; r < m - 1; ++r) {
      l_fac[r] = off[r] / d_fac[r];
      d_fac[r + 1] = std::max(1e-14, diag[r + 1] - l_fac[r] * off[r]);
    }
    theta[0] = rhs[0];
    for (int r = 1; r < m; ++r) theta[r] = rhs[r] - l_fac[r - 1] * theta[r - 1];
    theta[m - 1] /= d_fac[m - 1];
    for (int r = m - 2; r >= 0; --r) theta[r] = theta[r] / d_fac[r] - l_fac[r] * theta[r + 1];

    // Interpolate piecewise-linear concave vector eta = C * theta
    for (int r = 0; r < m - 1; ++r) {
      const int k0 = knots[r], k1 = knots[r + 1];
      const double span = tv[k1] - tv[k0];
      const int end_j = (r == m - 2) ? k1 : (k1 - 1);
      for (int j = k0; j <= end_j; ++j) {
        const double f1 = (tv[j] - tv[k0]) / span;
        eta[j] = (1. - f1) * theta[r] + f1 * theta[r + 1];
      }
    }
    return m;
  };

  int m_knots = 2;
  const int max_it = 4 * q + 30;
  for (int it = 0; it < max_it; ++it) {
    m_knots = solve_active();

    // 1. Check primal feasibility: (D eta)_i <= 0
    int worst_p = -1;
    double max_viol = 1e-10;
    for (int i = 0; i < nc; ++i) {
      if (act[i]) continue;
      double s_left  = (eta[i + 1] - eta[i]) / dt[i];
      double s_right = (eta[i + 2] - eta[i + 1]) / dt[i + 1];
      double viol = s_right - s_left;
      if (viol > max_viol) {
        max_viol = viol;
        worst_p = i;
      }
    }
    if (worst_p >= 0) {
      act[worst_p] = 1;
      continue;
    }

    // 2. Compute exact KKT dual multipliers D^T lam = -r in O(q) via 2-line recurrence
    double p_run = 0., lam_prev = 0.;
    int worst_d = -1;
    double min_lam = -1e-10;
    for (int i = 0; i < nc; ++i) {
      const double r_i = wn[i] * (eta[i] - zn[i]);
      p_run -= r_i;
      const double l_i = lam_prev + dt[i] * p_run;
      lam[i] = l_i;
      lam_prev = l_i;
      if (act[i] && l_i < min_lam) {
        min_lam = l_i;
        worst_d = i;
      }
    }
    if (worst_d < 0) break;  // Primal & dual KKT satisfied!
    act[worst_d] = 0;
  }

  // Final safety pass ensuring strict primal concavity
  for (int fix = 0; fix < nc; ++fix) {
    int worst_p = -1;
    double max_viol = 1e-9;
    for (int i = 0; i < nc; ++i) {
      if (act[i]) continue;
      double viol = (eta[i + 2] - eta[i + 1]) / dt[i + 1] - (eta[i + 1] - eta[i]) / dt[i];
      if (viol > max_viol) { max_viol = viol; worst_p = i; }
    }
    if (worst_p < 0) break;
    act[worst_p] = 1;
    m_knots = solve_active();
  }

  for (int i = 0; i < q; ++i) out[i] = eta[i];
  return m_knots;
}

// Helper: find contiguous active support [i1, i2] around the apex of a nonnegative
// vector b[r0..r1], and ensure it is initialized strictly positive & log-concave.
inline void init_logconcave_support(const double* b, int r0, int r1,
                                    int& i1, int& i2) {
  int apex = r0;
  double mx = 0.;
  for (int i = r0; i <= r1; ++i) {
    if (b[i] > mx) { mx = b[i]; apex = i; }
  }
  if (mx <= 0.) { i1 = r0; i2 = r1; return; }
  const double thr = mx * 1e-12;
  i1 = apex;
  while (i1 > r0 && b[i1 - 1] > thr) --i1;
  i2 = apex;
  while (i2 < r1 && b[i2 + 1] > thr) ++i2;
}

// Count effective face dimension of a nonnegative discrete log-concave vector.
inline int count_logconcave_df(const double* b, int n) {
  int i1 = -1, i2 = -1;
  for (int i = 0; i < n; ++i) {
    if (b[i] > 0.) {
      if (i1 < 0) i1 = i;
      i2 = i;
    }
  }
  if (i1 < 0) return 0;
  int len = i2 - i1 + 1;
  if (len <= 2) return len;
  int kinks = 0;
  for (int i = i1; i <= i2 - 2; ++i) {
    if (b[i] <= 0. || b[i + 1] <= 0. || b[i + 2] <= 0.) continue;
    double d2 = std::log(b[i + 2]) - 2. * std::log(b[i + 1]) + std::log(b[i]);
    if (d2 < -1e-6) ++kinks;
  }
  return 2 + kinks;
}

}  // namespace autoshape

#endif  // AUTO_SHAPE_PROJECT_H
