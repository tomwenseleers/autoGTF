// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
#include "shape_project.h"
#include <vector>
#include <cmath>
#include <limits>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif

namespace {

struct SpOrdModel {
  // Identity-link EDFs: 0 Gaussian, 1 Poisson/QP, 2 Bin/QB, 3 Gamma, 4 IG, 5 NB2.
  int family;
  double theta, lo, hi, phi;
  explicit SpOrdModel(Rcpp::NumericVector cfg)
      : family(static_cast<int>(cfg[0])),
        theta(cfg[2]),
        lo(cfg[3]),
        hi(cfg[4]),
        phi(cfg[5]) {}

  inline double var(double m) const {
    switch (family) {
      case 0: return 1.;
      case 1: return m;
      case 2: return m * (1. - m);
      case 3: return m * m;
      case 4: return m * m * m;
      default: return m * (1. + m / theta);
    }
  }

  inline double dev(double y, double m) const {
    double z = y - m;
    switch (family) {
      case 0: return z * z;
      case 1: return 2. * ((y > 0. ? y * std::log(y / m) : 0.) - z);
      case 2: return -2. * ((y > 0. ? y * std::log(m) : 0.) + (y < 1. ? (1. - y) * std::log1p(-m) : 0.));
      case 3: return 2. * (z / m - std::log(y / m));
      case 4: return z * z / (y * m * m);
      default: return 2. * ((y > 0. ? y * std::log(y / m) : 0.) - (y + theta) * std::log1p(z / (m + theta)));
    }
  }

  inline bool valid(double m) const {
    return std::isfinite(m) && m >= lo && m <= hi;
  }
};

inline double dot_vec(const double* a, const double* b, int n) {
  double s = 0.;
  for (int i = 0; i < n; ++i) s += a[i] * b[i];
  return s;
}

inline double sum_vec(const double* a, int n) {
  double s = 0.;
  for (int i = 0; i < n; ++i) s += a[i];
  return s;
}

}  // namespace

// Recompute exact fitted means mu_nz at the nnz CSF/COO positions (O(nnz * k_loc)).
// [[Rcpp::export]]
Rcpp::NumericVector tensor_sparse_ordered_mu(
    Rcpp::IntegerVector t_ptr,
    Rcpp::IntegerVector c_idx,
    Rcpp::IntegerVector s_idx,
    Rcpp::NumericMatrix bg_cs,
    Rcpp::NumericMatrix T0,
    Rcpp::NumericMatrix C0,
    Rcpp::NumericMatrix S0,
    Rcpp::IntegerVector starts,
    Rcpp::IntegerVector ends,
    double lo = 1e-10) {
  const int nt = t_ptr.size() - 1;
  const int nnz = c_idx.size();
  const int k = T0.ncol();
  const int nc = bg_cs.nrow();
  Rcpp::NumericVector mu(nnz);
  const int* tp = t_ptr.begin();
  const int* ci = c_idx.begin();
  const int* si = s_idx.begin();
  const double* bg = bg_cs.begin();
  double* pm = mu.begin();

  for (int p = 0; p < nnz; ++p) pm[p] = bg[si[p] * nc + ci[p]];
  for (int q = 0; q < k; ++q) {
    const int r0 = std::max(0, starts[q] - 1);
    const int r1 = std::min(nt - 1, ends[q] - 1);
    if (r0 > r1) continue;
    const double* tq = &T0(0, q);
    const double* cq = &C0(0, q);
    const double* sq = &S0(0, q);
    for (int t = r0; t <= r1; ++t) {
      const double tv = tq[t];
      if (tv == 0.) continue;
      for (int p = tp[t]; p < tp[t + 1]; ++p) {
        pm[p] += tv * cq[ci[p]] * sq[si[p]];
      }
    }
  }
  for (int p = 0; p < nnz; ++p) if (pm[p] < lo) pm[p] = lo;
  return mu;
}

// Fast exact per-component deletion deviance increase: loss(without q) - loss(full)
// for all q = 0..k-1 in a single O(sum_q nnz_window(q)) OpenMP-parallel pass.
// [[Rcpp::export]]
Rcpp::NumericVector tensor_sparse_ordered_drop_delta(
    Rcpp::IntegerVector t_ptr,
    Rcpp::IntegerVector c_idx,
    Rcpp::IntegerVector s_idx,
    Rcpp::NumericVector y_val,
    Rcpp::NumericVector w_val,
    Rcpp::NumericVector mu_nz,
    Rcpp::NumericMatrix bg_cs,
    Rcpp::NumericMatrix T0,
    Rcpp::NumericMatrix C0,
    Rcpp::NumericMatrix S0,
    Rcpp::IntegerVector starts,
    Rcpp::IntegerVector ends,
    Rcpp::NumericVector cfg,
    bool missing_as_na,
    int ncores = 1) {
  SpOrdModel M(cfg);
  const int nt = t_ptr.size() - 1;
  const int nc = C0.nrow(), ns = S0.nrow(), k = T0.ncol();
  Rcpp::NumericVector deltas(k, 0.);
  if (k == 0) return deltas;
  const bool unit_w = (w_val.size() == 1);
  const double w0 = unit_w ? w_val[0] : 1.;
  const int *tp = t_ptr.begin(), *ci = c_idx.begin(), *si = s_idx.begin();
  const double *py = y_val.begin(), *pw = w_val.begin(), *pm = mu_nz.begin(), *bg = bg_cs.begin();
  const double *pT = T0.begin(), *pC = C0.begin(), *pS = S0.begin();
  const int *pst = starts.begin(), *pen = ends.begin();
  double* pd = deltas.begin();
  const int n_thr = std::max(1, ncores);

#ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic) num_threads(n_thr) if (n_thr > 1 && k >= 4)
#endif
  for (int q = 0; q < k; ++q) {
    const int r0 = std::max(0, pst[q] - 1);
    const int r1 = std::min(nt - 1, pen[q] - 1);
    if (r0 > r1) { pd[q] = 0.; continue; }
    const double* tq = pT + static_cast<size_t>(q) * nt;
    const double* cq = pC + static_cast<size_t>(q) * nc;
    const double* sq = pS + static_cast<size_t>(q) * ns;

    if (missing_as_na) {
      double acc = 0.;
      bool ok = true;
      for (int t = r0; t <= r1 && ok; ++t) {
        const double tv = tq[t];
        if (tv == 0.) continue;
        for (int p = tp[t]; p < tp[t + 1]; ++p) {
          const double wp = unit_w ? w0 : pw[p];
          if (wp <= 0.) continue;
          const double mv = pm[p];
          const double mv_d = std::max(M.lo, mv - tv * cq[ci[p]] * sq[si[p]]);
          if (!M.valid(mv_d)) { ok = false; break; }
          acc += wp * (M.dev(py[p], mv_d) - M.dev(py[p], mv));
        }
      }
      pd[q] = ok ? (acc / M.phi) : INFINITY;
    } else if (M.family == 1) {
      double sumT = 0., log_diff = 0.;
      for (int t = r0; t <= r1; ++t) {
        const double tv = tq[t];
        if (tv == 0.) continue;
        sumT += tv;
        for (int p = tp[t]; p < tp[t + 1]; ++p) {
          const double yv = py[p];
          if (yv <= 0.) continue;
          const double d_ij = tv * cq[ci[p]] * sq[si[p]];
          if (d_ij == 0.) continue;
          const double mv = pm[p];
          const double mv_d = std::max(M.lo, mv - d_ij);
          log_diff += yv * std::log(mv / mv_d);
        }
      }
      const double sum_drop = sumT * sum_vec(cq, nc) * sum_vec(sq, ns);
      pd[q] = 2. * (log_diff - sum_drop) / M.phi;
    } else if (M.family == 0) {
      double y_dot = 0., sumT = 0., normT2 = 0.;
      for (int t = r0; t <= r1; ++t) {
        const double tv = tq[t];
        if (tv == 0.) continue;
        sumT += tv;
        normT2 += tv * tv;
        for (int p = tp[t]; p < tp[t + 1]; ++p) {
          y_dot += py[p] * tv * cq[ci[p]] * sq[si[p]];
        }
      }
      double bcs = 0.;
      for (int s = 0; s < ns; ++s) {
        const double sv = sq[s];
        if (sv == 0.) continue;
        for (int c = 0; c < nc; ++c) bcs += bg[s * nc + c] * cq[c] * sv;
      }
      double mu_dot = sumT * bcs;
      for (int q2 = 0; q2 < k; ++q2) {
        const int o0 = std::max(r0, std::max(0, pst[q2] - 1));
        const int o1 = std::min(r1, std::min(nt - 1, pen[q2] - 1));
        if (o0 > o1) continue;
        const double* t2 = pT + static_cast<size_t>(q2) * nt;
        const double* c2 = pC + static_cast<size_t>(q2) * nc;
        const double* s2 = pS + static_cast<size_t>(q2) * ns;
        double tt = 0.;
        for (int t = o0; t <= o1; ++t) tt += t2[t] * tq[t];
        if (tt == 0.) continue;
        mu_dot += tt * dot_vec(c2, cq, nc) * dot_vec(s2, sq, ns);
      }
      const double a2 = normT2 * dot_vec(cq, cq, nc) * dot_vec(sq, sq, ns);
      pd[q] = (2. * y_dot - 2. * mu_dot + a2) / M.phi;
    }
  }
  return deltas;
}

// Exact O(nnz + k * (w + nc + ns)) total scaled deviance for sparse 3-way
// ordered_mode tensors (zero dense allocation!).
// - missing_as_na = true: all 6 native EDFs evaluated strictly on the nnz observed entries.
// - missing_as_na = false & family == 1 (Poisson/QP): exact factored zero-sum identity.
// - missing_as_na = false & family == 0 (Gaussian): exact ||Y||^2 - 2<Y,mu> + ||mu||^2.
// [[Rcpp::export]]
double tensor_sparse_ordered_loss(
    Rcpp::IntegerVector t_ptr,
    Rcpp::IntegerVector c_idx,
    Rcpp::IntegerVector s_idx,
    Rcpp::NumericVector y_val,
    Rcpp::NumericVector w_val,
    Rcpp::NumericVector mu_nz,
    Rcpp::NumericMatrix bg_cs,
    Rcpp::NumericMatrix T0,
    Rcpp::NumericMatrix C0,
    Rcpp::NumericMatrix S0,
    Rcpp::IntegerVector starts,
    Rcpp::IntegerVector ends,
    Rcpp::NumericVector cfg,
    bool missing_as_na) {
  SpOrdModel M(cfg);
  const int nt = t_ptr.size() - 1;
  const int nc = C0.nrow(), ns = S0.nrow(), k = T0.ncol();
  const int nnz = y_val.size();
  const bool unit_w = (w_val.size() == 1);
  const double w0 = unit_w ? w_val[0] : 1.;
  const double *py = y_val.begin(), *pw = w_val.begin(), *pm = mu_nz.begin(), *bg = bg_cs.begin();

  if (missing_as_na) {
    double acc = 0.;
    for (int p = 0; p < nnz; ++p) {
      const double wp = unit_w ? w0 : pw[p];
      if (wp <= 0.) continue;
      if (!M.valid(pm[p])) return INFINITY;
      acc += wp * M.dev(py[p], pm[p]);
    }
    return acc / M.phi;
  }

  if (M.family == 1) {
    // Exact Poisson/QP deviance: 2/phi * [ sum_{nnz} (y log(y/mu) - y) + sum_{all} mu ]
    double acc = 0.;
    for (int p = 0; p < nnz; ++p) {
      const double yv = py[p], mv = pm[p];
      if (!M.valid(mv)) return INFINITY;
      if (yv > 0.) acc += yv * std::log(yv / mv) - yv;
    }
    double sum_bg = 0.;
    for (int i = 0; i < nc * ns; ++i) sum_bg += bg[i];
    double sum_mu = static_cast<double>(nt) * sum_bg;
    for (int q = 0; q < k; ++q) {
      const int r0 = std::max(0, starts[q] - 1), r1 = std::min(nt - 1, ends[q] - 1);
      double st = 0.;
      for (int t = r0; t <= r1; ++t) st += T0(t, q);
      sum_mu += st * sum_vec(&C0(0, q), nc) * sum_vec(&S0(0, q), ns);
    }
    return std::max(0., 2. * (acc + sum_mu) / M.phi);
  }

  if (M.family == 0) {
    // Exact Gaussian SSE: sum_{nnz} y^2 - 2 sum_{nnz} y*mu + sum_{all} mu^2
    double y2 = 0., ymu = 0.;
    for (int p = 0; p < nnz; ++p) {
      y2 += py[p] * py[p];
      ymu += py[p] * pm[p];
    }
    double bg2 = 0.;
    for (int i = 0; i < nc * ns; ++i) bg2 += bg[i] * bg[i];
    double mu2 = static_cast<double>(nt) * bg2;
    for (int q = 0; q < k; ++q) {
      const int r0 = std::max(0, starts[q] - 1), r1 = std::min(nt - 1, ends[q] - 1);
      double st = 0.;
      for (int t = r0; t <= r1; ++t) st += T0(t, q);
      double bcs = 0.;
      for (int s = 0; s < ns; ++s) {
        const double sv = S0(s, q);
        if (sv == 0.) continue;
        for (int c = 0; c < nc; ++c) bcs += bg[s * nc + c] * C0(c, q) * sv;
      }
      mu2 += 2. * st * bcs;
      for (int q2 = q; q2 < k; ++q2) {
        const int o0 = std::max(r0, std::max(0, starts[q2] - 1));
        const int o1 = std::min(r1, std::min(nt - 1, ends[q2] - 1));
        if (o0 > o1) continue;
        double tt = 0.;
        for (int t = o0; t <= o1; ++t) tt += T0(t, q) * T0(t, q2);
        double cc = dot_vec(&C0(0, q), &C0(0, q2), nc);
        double ss = dot_vec(&S0(0, q), &S0(0, q2), ns);
        mu2 += (q == q2 ? 1. : 2.) * tt * cc * ss;
      }
    }
    return std::max(0., (y2 - 2. * ymu + mu2) / M.phi);
  }

  Rcpp::stop("Structural-zero sparse ordered loss supports Gaussian and Poisson/quasi-Poisson.");
}

// Compute nt x nc positive Pearson residual score matrix directly from CSF fibers
// (zero nt*nc*ns allocation).
// [[Rcpp::export]]
Rcpp::NumericMatrix tensor_sparse_ordered_peaks(
    Rcpp::IntegerVector t_ptr,
    Rcpp::IntegerVector c_idx,
    Rcpp::NumericVector y_val,
    Rcpp::NumericVector w_val,
    Rcpp::NumericVector mu_nz,
    int nc,
    Rcpp::NumericVector cfg) {
  SpOrdModel M(cfg);
  const int nt = t_ptr.size() - 1;
  const bool unit_w = (w_val.size() == 1);
  const double w0 = unit_w ? w_val[0] : 1.;
  const int *tp = t_ptr.begin(), *ci = c_idx.begin();
  const double *py = y_val.begin(), *pw = w_val.begin(), *pm = mu_nz.begin();
  Rcpp::NumericMatrix sc(nt, nc);
  double* psc = sc.begin();
  for (int t = 0; t < nt; ++t) {
    for (int p = tp[t]; p < tp[t + 1]; ++p) {
      const double wp = unit_w ? w0 : pw[p];
      if (wp <= 0.) continue;
      const double diff = py[p] - pm[p];
      if (diff <= 0.) continue;
      const double v = std::max(1e-12, M.var(pm[p]));
      const double z = diff * std::sqrt(wp / (M.phi * v));
      psc[ci[p] * nt + t] += z * z;
    }
  }
  for (int i = 0; i < nt * nc; ++i) psc[i] = std::sqrt(psc[i]);
  return sc;
}

// Zero-copy O(nnz_window) 3-way sparse CSF ordered-mode sweep with optional
// per-mode unimodal / log-concave shape constraints and exact L0 screening.
// [[Rcpp::export]]
Rcpp::List tensor_sparse_ordered_sweep(
    Rcpp::IntegerVector t_ptr,
    Rcpp::IntegerVector c_idx,
    Rcpp::IntegerVector s_idx,
    Rcpp::NumericVector y_val,
    Rcpp::NumericVector w_val,
    Rcpp::NumericVector mu_nz0,
    Rcpp::NumericMatrix bg_cs,
    Rcpp::NumericMatrix T0,
    Rcpp::NumericMatrix C0,
    Rcpp::NumericMatrix S0,
    Rcpp::IntegerVector starts,
    Rcpp::IntegerVector ends,
    Rcpp::NumericVector cfg,
    Rcpp::NumericVector prices,
    bool missing_as_na,
    int sweeps = 4,
    int ncores = 1,
    Rcpp::Nullable<Rcpp::IntegerVector> shape_in = R_NilValue,
    Rcpp::Nullable<Rcpp::IntegerVector> active_q = R_NilValue) {
  SpOrdModel M(cfg);
  const int nt = T0.nrow(), nc = C0.nrow(), ns = S0.nrow(), k = T0.ncol();
  if (k == 0) {
    return Rcpp::List::create(Rcpp::_["T"] = T0, Rcpp::_["C"] = C0,
                              Rcpp::_["S"] = S0, Rcpp::_["mu_nz"] = mu_nz0);
  }
  if (!missing_as_na && M.family != 0 && M.family != 1) {
    Rcpp::stop("Structural-zero sparse ordered sweep supports Gaussian and Poisson/quasi-Poisson.");
  }
  int sh0 = 0, sh1 = 0, sh2 = 0;
  if (shape_in.isNotNull()) {
    Rcpp::IntegerVector sh(shape_in);
    if (sh.size() >= 1) sh0 = sh[0];
    if (sh.size() >= 2) sh1 = sh[1];
    if (sh.size() >= 3) sh2 = sh[2];
  }

  Rcpp::NumericMatrix T = Rcpp::clone(T0), C = Rcpp::clone(C0), S = Rcpp::clone(S0);
  Rcpp::NumericVector mu_nz = Rcpp::clone(mu_nz0);
  const int *tp = t_ptr.begin(), *ci = c_idx.begin(), *si = s_idx.begin();
  const double *py = y_val.begin(), *pw = w_val.begin(), *bg = bg_cs.begin();
  double* pm = mu_nz.begin();
  const bool unit_w = (w_val.size() == 1);
  const double w0 = unit_w ? w_val[0] : 1.;
  const double pT = M.phi * prices[0], pC = M.phi * prices[1], pS = M.phi * prices[2];

  // Shared shaped mode solver (operates on exact delta-deviance & exact g, h).
  auto solve_shaped = [&](int len, double* b_ptr, int sh,
                          auto&& delta_dev, auto&& accum_gh, auto&& commit_fn) -> double {
    std::vector<double> b_old(b_ptr, b_ptr + len), b_cur = b_old;
    std::vector<double> gv(len), hv(len), ub(len), z(len), b_prop(len), b_try(len);
    double d_cur = 0.; // deviance relative to b_old
    if (sh == autoshape::SHAPE_UNIMODAL) {
      int ap0 = 0;
      for (int j = 1; j < len; ++j) if (b_cur[j] > b_cur[ap0]) ap0 = j;
      bool feas = true;
      for (int j = 0; j < ap0; ++j) if (b_cur[j] > b_cur[j + 1] + 1e-8) feas = false;
      for (int j = ap0; j + 1 < len; ++j) if (b_cur[j] < b_cur[j + 1] - 1e-8) feas = false;
      std::vector<double> hw(len);
      for (int it = 0; it < 2; ++it) {
        accum_gh(b_cur, gv, hv, ub);
        double peak_c = 1e-8;
        for (int j = 0; j < len; ++j) if (b_cur[j] > peak_c) peak_c = b_cur[j];
        for (int j = 0; j < len; ++j) {
          if (hv[j] > 0. && std::isfinite(gv[j])) {
            double v = std::max(0., b_cur[j] + gv[j] / hv[j]);
            z[j] = std::min(ub[j], v);
            hw[j] = hv[j];
          } else if (gv[j] < 0. && std::isfinite(gv[j])) {
            // Exact zero-count Poisson scan: pull toward 0 with linear-term curvature
            z[j] = 0.;
            hw[j] = -gv[j] / std::max(b_cur[j], peak_c * 1e-2);
          } else {
            z[j] = b_cur[j];
            hw[j] = 0.;
          }
        }
        autoshape::project_unimodal(z.data(), hw.data(), len, true, b_prop.data());
        for (int j = 0; j < len; ++j) b_prop[j] = std::min(ub[j], b_prop[j]);
        double dp = delta_dev(b_prop);
        if (std::isfinite(dp) && (!feas || dp <= d_cur + 1e-8 * std::max(1., std::abs(d_cur)))) {
          b_cur = b_prop; d_cur = dp; feas = true;
        } else {
          // Try damped free-apex unimodal steps first so apex can shift smoothly
          bool ok_free = false;
          for (double gam_f : {0.5, 0.25, 0.1}) {
            for (int j = 0; j < len; ++j) b_try[j] = std::min(ub[j], std::max(0., b_cur[j] + gam_f * (z[j] - b_cur[j])));
            autoshape::project_unimodal(b_try.data(), hw.data(), len, true, b_prop.data());
            for (int j = 0; j < len; ++j) b_prop[j] = std::min(ub[j], b_prop[j]);
            double df = delta_dev(b_prop);
            if (std::isfinite(df) && (!feas || df <= d_cur + 1e-8 * std::max(1., std::abs(d_cur)))) {
              b_cur = b_prop; d_cur = df; feas = true; ok_free = true; break;
            }
          }
          if (!ok_free && feas) {
            int ap = 0;
            for (int j = 1; j < len; ++j) if (b_cur[j] > b_cur[ap]) ap = j;
            autoshape::project_unimodal_fixed_apex(z.data(), hw.data(), len, ap, true, b_prop.data());
            double gam = 1.0;
            for (int bt = 0; bt < 10; ++bt) {
              for (int j = 0; j < len; ++j) b_try[j] = (1. - gam) * b_cur[j] + gam * b_prop[j];
              double d2 = delta_dev(b_try);
              if (std::isfinite(d2) && d2 <= d_cur + 1e-8 * std::max(1., std::abs(d_cur))) {
                b_cur = b_try; d_cur = d2; break;
              }
              gam *= 0.5;
            }
          }
        }
      }
    } else if (sh == autoshape::SHAPE_LOGCONCAVE) {
      double peak = 0.;
      for (int j = 0; j < len; ++j) peak = std::max(peak, b_cur[j]);
      bool feas = (peak > 0.);
      if (feas) {
        int f1 = -1, f2 = -1;
        for (int j = 0; j < len; ++j) if (b_cur[j] > 0.) { if (f1 < 0) f1 = j; f2 = j; }
        for (int j = f1; j <= f2; ++j) if (b_cur[j] <= 0.) feas = false;
        for (int j = f1; feas && j + 2 <= f2; ++j)
          if (std::log(b_cur[j + 2]) - 2. * std::log(b_cur[j + 1]) + std::log(b_cur[j]) > 1e-6) feas = false;
      }
      if (peak <= 0.) {
        accum_gh(b_cur, gv, hv, ub);
        for (int j = 0; j < len; ++j) z[j] = (hv[j] > 0. && std::isfinite(gv[j])) ? std::min(ub[j], std::max(0., gv[j] / hv[j])) : 0.;
        autoshape::project_unimodal(z.data(), hv.data(), len, true, b_prop.data());
        for (int j = 0; j < len; ++j) peak = std::max(peak, b_prop[j]);
        if (peak <= 0.) return 0.;
        b_cur = b_prop; feas = false;
      }
      int i1 = 0, i2 = len - 1;
      autoshape::init_logconcave_support(b_cur.data(), 0, len - 1, i1, i2);
      accum_gh(b_cur, gv, hv, ub);
      if (i1 > 0 && gv[i1 - 1] > 0.) { --i1; b_cur[i1] = std::max(b_cur[i1], peak * 1e-4); feas = false; }
      if (i2 + 1 < len && gv[i2 + 1] > 0.) { ++i2; b_cur[i2] = std::max(b_cur[i2], peak * 1e-4); feas = false; }
      const int ql = i2 - i1 + 1;
      std::vector<double> eta_lc(ql), g_eta(ql), h_eta(ql), z_eta(ql), eta_prop(ql);
      for (int kk = 0; kk < ql; ++kk) eta_lc[kk] = std::log(std::max(b_cur[i1 + kk], peak * 1e-8));
      if (!feas) {
        std::vector<double> wi(ql, 1.0);
        for (int kk = 0; kk < ql; ++kk) if (hv[i1 + kk] > 0.) wi[kk] = b_cur[i1 + kk] * b_cur[i1 + kk] * hv[i1 + kk] + 1e-12;
        autoshape::project_concave_1d(eta_lc.data(), wi.data(), ql, eta_prop.data());
        eta_lc = eta_prop;
        b_cur.assign(len, 0.);
        for (int kk = 0; kk < ql; ++kk) b_cur[i1 + kk] = std::min(ub[i1 + kk], std::exp(std::min(50., eta_lc[kk])));
        double d0 = delta_dev(b_cur);
        if (std::isfinite(d0)) { d_cur = d0; feas = true; } else { return 0.; }
      }
      for (int it = 0; it < 3; ++it) {
        accum_gh(b_cur, gv, hv, ub);
        for (int kk = 0; kk < ql; ++kk) {
          const int j = i1 + kk;
          const double bj = b_cur[j];
          g_eta[kk] = bj * gv[j];
          // Exact log-parameter curvature: bj^2 * h_j + max(0, -bj * g_j)
          // Strictly positive even on zero-count Poisson scans (where -bj*g_j = bj*lin > 0)!
          h_eta[kk] = bj * bj * hv[j] + std::max(0., -g_eta[kk]);
          double stp = (h_eta[kk] > 1e-18 && std::isfinite(g_eta[kk])) ? (g_eta[kk] / h_eta[kk]) : 0.;
          z_eta[kk] = eta_lc[kk] + std::max(-4., std::min(4., stp));
        }
        autoshape::project_concave_1d(z_eta.data(), h_eta.data(), ql, eta_prop.data());
        double gam = 1.0;
        bool improved = false;
        for (int bt = 0; bt < 10; ++bt) {
          b_try.assign(len, 0.);
          bool ok = true;
          for (int kk = 0; kk < ql; ++kk) {
            double ek = (1. - gam) * eta_lc[kk] + gam * eta_prop[kk];
            if (ek > 50.) { ok = false; break; }
            double v = std::exp(ek);
            if (v > ub[i1 + kk]) { ok = false; break; }
            b_try[i1 + kk] = v;
          }
          if (ok) {
            double dp = delta_dev(b_try);
            if (std::isfinite(dp) && dp <= d_cur + 1e-8 * std::max(1., std::abs(d_cur))) {
              for (int kk = 0; kk < ql; ++kk) eta_lc[kk] = (1. - gam) * eta_lc[kk] + gam * eta_prop[kk];
              b_cur = b_try; d_cur = dp; improved = true; break;
            }
          }
          gam *= 0.5;
        }
        if (!improved) break;
      }
      peak = 0.;
      for (int j = i1; j <= i2; ++j) peak = std::max(peak, b_cur[j]);
      while (i1 < i2 && b_cur[i1] < peak * 1e-7) {
        b_try = b_cur; b_try[i1] = 0.;
        double dp = delta_dev(b_try);
        if (std::isfinite(dp) && dp <= d_cur + 1e-7 * std::max(1., std::abs(d_cur))) {
          b_cur[i1] = 0.; d_cur = dp; ++i1;
        } else break;
      }
      while (i2 > i1 && b_cur[i2] < peak * 1e-7) {
        b_try = b_cur; b_try[i2] = 0.;
        double dp = delta_dev(b_try);
        if (std::isfinite(dp) && dp <= d_cur + 1e-7 * std::max(1., std::abs(d_cur))) {
          b_cur[i2] = 0.; d_cur = dp; --i2;
        } else break;
      }
    }
    return commit_fn(b_old, b_cur);
  };

  // Build greedy interval coloring over requested active components (or all 0..k-1)
  // so components in the same color have strictly disjoint [r0, r1] windows.
  std::vector<int> q_ord;
  if (active_q.isNotNull()) {
    Rcpp::IntegerVector aq(active_q);
    q_ord.reserve(aq.size());
    for (int i = 0; i < aq.size(); ++i) {
      int q = aq[i] - 1;
      if (q >= 0 && q < k) q_ord.push_back(q);
    }
  } else {
    q_ord.resize(k);
    for (int q = 0; q < k; ++q) q_ord[q] = q;
  }
  std::sort(q_ord.begin(), q_ord.end(), [&](int a, int b) {
    if (starts[a] != starts[b]) return starts[a] < starts[b];
    return a < b;
  });
  std::vector<std::vector<int>> colors;
  std::vector<int> color_end;
  for (int q : q_ord) {
    const int r0 = std::max(0, starts[q] - 1);
    const int r1 = std::min(nt - 1, ends[q] - 1);
    if (r0 > r1) continue;
    int col = -1;
    for (int c = 0; c < static_cast<int>(color_end.size()); ++c) {
      if (color_end[c] < r0) { col = c; break; }
    }
    if (col < 0) {
      col = static_cast<int>(colors.size());
      colors.emplace_back();
      color_end.push_back(-1);
    }
    colors[col].push_back(q);
    color_end[col] = r1;
  }
  const int n_thr = std::max(1, ncores);
  const int *pst = starts.begin(), *pen = ends.begin();
  double *pT_all = T.begin(), *pC_all = C.begin(), *pS_all = S.begin();

  for (int sw = 0; sw < sweeps; ++sw) {
    if (sw == 0) Rcpp::checkUserInterrupt();
    double maxchg = 0.;

    for (const auto& grp : colors) {
      const int gsz = static_cast<int>(grp.size());
      double grp_chg = 0.;
#ifdef _OPENMP
      #pragma omp parallel num_threads(n_thr) reduction(max:grp_chg) if (n_thr > 1 && gsz >= 2)
#endif
      {
        std::vector<std::vector<int>> c_entries(nc), s_entries(ns);
        std::vector<int> p_time;
#ifdef _OPENMP
        #pragma omp for schedule(dynamic)
#endif
        for (int gi = 0; gi < gsz; ++gi) {
          const int q = grp[gi];
          const int r0 = std::max(0, pst[q] - 1);
          const int r1 = std::min(nt - 1, pen[q] - 1);
          if (r0 > r1) continue;
          const int wlen = r1 - r0 + 1;
          double* tq = pT_all + static_cast<size_t>(q) * nt;
          double* cq = pC_all + static_cast<size_t>(q) * nc;
          double* sq = pS_all + static_cast<size_t>(q) * ns;
          double q_chg = 0.;

      // Build window index helpers for modes C and S (strictly O(nnz_window))
      for (int c = 0; c < nc; ++c) c_entries[c].clear();
      for (int s = 0; s < ns; ++s) s_entries[s].clear();
      const int p_beg = tp[r0], p_end = tp[r1 + 1];
      p_time.resize(p_end - p_beg);
      for (int t = r0; t <= r1; ++t) {
        for (int p = tp[t]; p < tp[t + 1]; ++p) {
          p_time[p - p_beg] = t;
          c_entries[ci[p]].push_back(p);
          s_entries[si[p]].push_back(p);
        }
      }

      // ===== 1. Update Mode 1: T[r0..r1, q] =====
      {
        const double sumC = sum_vec(cq, nc), sumS = sum_vec(sq, ns);
        const double normC2 = dot_vec(cq, cq, nc), normS2 = dot_vec(sq, sq, ns);
        const double lin_t = sumC * sumS;
        const double h_gauss_t = normC2 * normS2;
        double bg_dot_t = 0.;
        std::vector<double> overlap_t;
        if (!missing_as_na && M.family == 0) {
          for (int s = 0; s < ns; ++s) if (sq[s] != 0.)
            for (int c = 0; c < nc; ++c) bg_dot_t += bg[s * nc + c] * cq[c] * sq[s];
          overlap_t.assign(wlen, bg_dot_t);
          for (int q2 = 0; q2 < k; ++q2) {
            const int o0 = std::max(r0, std::max(0, pst[q2] - 1));
            const int o1 = std::min(r1, std::min(nt - 1, pen[q2] - 1));
            if (o0 > o1) continue;
            const double* t2 = pT_all + static_cast<size_t>(q2) * nt;
            const double* c2 = pC_all + static_cast<size_t>(q2) * nc;
            const double* s2 = pS_all + static_cast<size_t>(q2) * ns;
            const double ccs = dot_vec(c2, cq, nc) * dot_vec(s2, sq, ns);
            if (ccs == 0.) continue;
            for (int t = o0; t <= o1; ++t) overlap_t[t - r0] += t2[t] * ccs;
          }
        }
        if (normC2 > 0. && normS2 > 0.) {
          auto delta_t_single = [&](int k0, double v_new) -> double {
            const int t = r0 + k0;
            const double st = v_new - tq[t];
            if (st == 0.) return 0.;
            if (missing_as_na) {
              double dd = 0.;
              for (int p = tp[t]; p < tp[t + 1]; ++p) {
                const double wp = unit_w ? w0 : pw[p];
                if (wp <= 0.) continue;
                const double mv_new = pm[p] + st * cq[ci[p]] * sq[si[p]];
                if (!M.valid(mv_new)) return INFINITY;
                dd += wp * (M.dev(py[p], mv_new) - M.dev(py[p], pm[p]));
              }
              return dd;
            }
            if (M.family == 1) {
              double log_part = 0.;
              for (int p = tp[t]; p < tp[t + 1]; ++p) {
                const double mv_new = pm[p] + st * cq[ci[p]] * sq[si[p]];
                if (!M.valid(mv_new)) return INFINITY;
                if (py[p] > 0.) log_part += py[p] * std::log(mv_new / pm[p]);
              }
              return 2. * (st * lin_t - log_part);
            }
            // Gaussian structural zeros
            double y_dot = 0.;
            for (int p = tp[t]; p < tp[t + 1]; ++p) y_dot += py[p] * cq[ci[p]] * sq[si[p]];
            const double g0 = y_dot - overlap_t[k0];
            return h_gauss_t * st * st - 2. * g0 * st;
          };

          if (sh0 > 0) {
            auto ddev_t = [&](const std::vector<double>& bc) -> double {
              double dd = 0.;
              for (int k0 = 0; k0 < wlen; ++k0) {
                double d = delta_t_single(k0, bc[k0]);
                if (!std::isfinite(d)) return INFINITY;
                dd += d;
              }
              return dd;
            };
            auto gh_t = [&](const std::vector<double>& bc, std::vector<double>& gv,
                            std::vector<double>& hv, std::vector<double>& ub) {
              for (int k0 = 0; k0 < wlen; ++k0) {
                const int t = r0 + k0;
                const double st = bc[k0] - tq[t];
                double g = 0., h = 0., hi = INFINITY;
                if (missing_as_na) {
                  for (int p = tp[t]; p < tp[t + 1]; ++p) {
                    const double x = cq[ci[p]] * sq[si[p]];
                    if (x == 0.) continue;
                    const double base = pm[p] - tq[t] * x;
                    const double mv = pm[p] + x * st;
                    if (std::isfinite(M.hi)) hi = std::min(hi, (M.hi - base) / x);
                    const double wp = unit_w ? w0 : pw[p];
                    if (wp <= 0.) continue;
                    const double wt = wp / M.var(mv);
                    g += x * wt * (py[p] - mv);
                    h += x * x * wt;
                  }
                } else if (M.family == 1) {
                  g = -lin_t;
                  for (int p = tp[t]; p < tp[t + 1]; ++p) {
                    const double x = cq[ci[p]] * sq[si[p]];
                    if (x == 0.) continue;
                    const double mv = std::max(M.lo, pm[p] + x * st);
                    if (py[p] > 0.) {
                      const double xm = x / mv;
                      g += py[p] * xm;
                      h += py[p] * xm * xm;
                    }
                  }
                } else {
                  double y_dot = 0.;
                  for (int p = tp[t]; p < tp[t + 1]; ++p) y_dot += py[p] * cq[ci[p]] * sq[si[p]];
                  g = y_dot - (overlap_t[k0] + h_gauss_t * st);
                  h = h_gauss_t;
                }
                gv[k0] = g; hv[k0] = h; ub[k0] = hi;
              }
            };
            auto commit_t = [&](const std::vector<double>& bo, const std::vector<double>& bn) -> double {
              double chg = 0.;
              for (int k0 = 0; k0 < wlen; ++k0) {
                const double st = bn[k0] - bo[k0];
                if (st != 0.) {
                  const int t = r0 + k0;
                  for (int p = tp[t]; p < tp[t + 1]; ++p) pm[p] = std::max(M.lo, pm[p] + st * cq[ci[p]] * sq[si[p]]);
                  tq[t] = bn[k0];
                  chg = std::max(chg, std::abs(st));
                }
              }
              return chg;
            };
            q_chg = std::max(q_chg, solve_shaped(wlen, tq + r0, sh0, ddev_t, gh_t, commit_t));
          } else {
            for (int k0 = 0; k0 < wlen; ++k0) {
              const int t = r0 + k0;
              const double old = tq[t];
              double g = 0., h = 0., hi = INFINITY;
              if (missing_as_na) {
                for (int p = tp[t]; p < tp[t + 1]; ++p) {
                  const double x = cq[ci[p]] * sq[si[p]];
                  if (x == 0.) continue;
                  const double base = pm[p] - old * x;
                  if (std::isfinite(M.hi)) hi = std::min(hi, (M.hi - base) / x);
                  const double wp = unit_w ? w0 : pw[p];
                  if (wp <= 0.) continue;
                  const double wt = wp / M.var(pm[p]);
                  g += x * wt * (py[p] - pm[p]);
                  h += x * x * wt;
                }
              } else if (M.family == 1) {
                g = -lin_t;
                for (int p = tp[t]; p < tp[t + 1]; ++p) {
                  const double x = cq[ci[p]] * sq[si[p]];
                  if (x == 0.) continue;
                  if (py[p] > 0.) {
                    const double xm = x / pm[p];
                    g += py[p] * xm;
                    h += py[p] * xm * xm;
                  }
                }
              } else {
                double y_dot = 0.;
                for (int p = tp[t]; p < tp[t + 1]; ++p) y_dot += py[p] * cq[ci[p]] * sq[si[p]];
                g = y_dot - overlap_t[k0];
                h = h_gauss_t;
              }
              double v = old;
              if (h > 0. && std::isfinite(g)) {
                v = std::max(0., std::min(hi, old + g / h));
                double dd = delta_t_single(k0, v);
                for (int bt = 0; bt < 20 && (!std::isfinite(dd) || dd > 1e-12); ++bt) {
                  v = 0.5 * (old + v);
                  dd = delta_t_single(k0, v);
                }
                if (!std::isfinite(dd) || dd > 1e-12) { v = old; dd = 0.; }
                if (pT > 0. && v > 0.) {
                  double dd0 = delta_t_single(k0, 0.);
                  if (std::isfinite(dd0) && (dd0 - dd) <= pT) v = 0.;
                }
              } else if (!missing_as_na && M.family == 1 && g <= 0.) {
                v = 0.;
              }
              const double st = v - old;
              if (st != 0.) {
                for (int p = tp[t]; p < tp[t + 1]; ++p) pm[p] = std::max(M.lo, pm[p] + st * cq[ci[p]] * sq[si[p]]);
                tq[t] = v;
                q_chg = std::max(q_chg, std::abs(st));
              }
            }
          }
        }
      }

      // ===== 2. Update Mode 2: C[0..nc-1, q] =====
      {
        double sumT = 0., normT2 = 0.;
        for (int t = r0; t <= r1; ++t) { sumT += tq[t]; normT2 += tq[t] * tq[t]; }
        const double sumS = sum_vec(sq, ns), normS2 = dot_vec(sq, sq, ns);
        const double lin_c = sumT * sumS;
        const double h_gauss_c = normT2 * normS2;
        std::vector<double> overlap_c;
        if (!missing_as_na && M.family == 0) {
          overlap_c.assign(nc, 0.);
          for (int c = 0; c < nc; ++c) {
            double bs = 0.;
            for (int s = 0; s < ns; ++s) bs += bg[s * nc + c] * sq[s];
            overlap_c[c] = sumT * bs;
          }
          for (int q2 = 0; q2 < k; ++q2) {
            const int o0 = std::max(r0, std::max(0, pst[q2] - 1));
            const int o1 = std::min(r1, std::min(nt - 1, pen[q2] - 1));
            if (o0 > o1) continue;
            const double* t2 = pT_all + static_cast<size_t>(q2) * nt;
            const double* c2 = pC_all + static_cast<size_t>(q2) * nc;
            const double* s2 = pS_all + static_cast<size_t>(q2) * ns;
            double tt = 0.;
            for (int t = o0; t <= o1; ++t) tt += t2[t] * tq[t];
            const double tts = tt * dot_vec(s2, sq, ns);
            if (tts == 0.) continue;
            for (int c = 0; c < nc; ++c) overlap_c[c] += c2[c] * tts;
          }
        }
        if (normT2 > 0. && normS2 > 0.) {
          auto delta_c_single = [&](int c, double v_new) -> double {
            const double st = v_new - cq[c];
            if (st == 0.) return 0.;
            const auto& idxv = c_entries[c];
            if (missing_as_na) {
              double dd = 0.;
              for (int p : idxv) {
                const double wp = unit_w ? w0 : pw[p];
                if (wp <= 0.) continue;
                const double mv_new = pm[p] + st * tq[p_time[p - p_beg]] * sq[si[p]];
                if (!M.valid(mv_new)) return INFINITY;
                dd += wp * (M.dev(py[p], mv_new) - M.dev(py[p], pm[p]));
              }
              return dd;
            }
            if (M.family == 1) {
              double log_part = 0.;
              for (int p : idxv) {
                const double mv_new = pm[p] + st * tq[p_time[p - p_beg]] * sq[si[p]];
                if (!M.valid(mv_new)) return INFINITY;
                if (py[p] > 0.) log_part += py[p] * std::log(mv_new / pm[p]);
              }
              return 2. * (st * lin_c - log_part);
            }
            double y_dot = 0.;
            for (int p : idxv) y_dot += py[p] * tq[p_time[p - p_beg]] * sq[si[p]];
            const double g0 = y_dot - overlap_c[c];
            return h_gauss_c * st * st - 2. * g0 * st;
          };

          if (sh1 > 0) {
            auto ddev_c = [&](const std::vector<double>& bc) -> double {
              double dd = 0.;
              for (int c = 0; c < nc; ++c) {
                double d = delta_c_single(c, bc[c]);
                if (!std::isfinite(d)) return INFINITY;
                dd += d;
              }
              return dd;
            };
            auto gh_c = [&](const std::vector<double>& bc, std::vector<double>& gv,
                            std::vector<double>& hv, std::vector<double>& ub) {
              for (int c = 0; c < nc; ++c) {
                const double st = bc[c] - cq[c];
                const auto& idxv = c_entries[c];
                double g = 0., h = 0., hi = INFINITY;
                if (missing_as_na) {
                  for (int p : idxv) {
                    const double x = tq[p_time[p - p_beg]] * sq[si[p]];
                    if (x == 0.) continue;
                    const double base = pm[p] - cq[c] * x;
                    const double mv = pm[p] + x * st;
                    if (std::isfinite(M.hi)) hi = std::min(hi, (M.hi - base) / x);
                    const double wp = unit_w ? w0 : pw[p];
                    if (wp <= 0.) continue;
                    const double wt = wp / M.var(mv);
                    g += x * wt * (py[p] - mv);
                    h += x * x * wt;
                  }
                } else if (M.family == 1) {
                  g = -lin_c;
                  for (int p : idxv) {
                    const double x = tq[p_time[p - p_beg]] * sq[si[p]];
                    if (x == 0.) continue;
                    const double mv = std::max(M.lo, pm[p] + x * st);
                    if (py[p] > 0.) {
                      const double xm = x / mv;
                      g += py[p] * xm;
                      h += py[p] * xm * xm;
                    }
                  }
                } else {
                  double y_dot = 0.;
                  for (int p : idxv) y_dot += py[p] * tq[p_time[p - p_beg]] * sq[si[p]];
                  g = y_dot - (overlap_c[c] + h_gauss_c * st);
                  h = h_gauss_c;
                }
                gv[c] = g; hv[c] = h; ub[c] = hi;
              }
            };
            auto commit_c = [&](const std::vector<double>& bo, const std::vector<double>& bn) -> double {
              double chg = 0.;
              for (int c = 0; c < nc; ++c) {
                const double st = bn[c] - bo[c];
                if (st != 0.) {
                  for (int p : c_entries[c]) pm[p] = std::max(M.lo, pm[p] + st * tq[p_time[p - p_beg]] * sq[si[p]]);
                  cq[c] = bn[c];
                  chg = std::max(chg, std::abs(st));
                }
              }
              return chg;
            };
            q_chg = std::max(q_chg, solve_shaped(nc, cq, sh1, ddev_c, gh_c, commit_c));
          } else {
            for (int c = 0; c < nc; ++c) {
              const double old = cq[c];
              const auto& idxv = c_entries[c];
              double g = 0., h = 0., hi = INFINITY;
              if (missing_as_na) {
                for (int p : idxv) {
                  const double x = tq[p_time[p - p_beg]] * sq[si[p]];
                  if (x == 0.) continue;
                  const double base = pm[p] - old * x;
                  if (std::isfinite(M.hi)) hi = std::min(hi, (M.hi - base) / x);
                  const double wp = unit_w ? w0 : pw[p];
                  if (wp <= 0.) continue;
                  const double wt = wp / M.var(pm[p]);
                  g += x * wt * (py[p] - pm[p]);
                  h += x * x * wt;
                }
              } else if (M.family == 1) {
                g = -lin_c;
                for (int p : idxv) {
                  const double x = tq[p_time[p - p_beg]] * sq[si[p]];
                  if (x == 0.) continue;
                  if (py[p] > 0.) {
                    const double xm = x / pm[p];
                    g += py[p] * xm;
                    h += py[p] * xm * xm;
                  }
                }
              } else {
                double y_dot = 0.;
                for (int p : idxv) y_dot += py[p] * tq[p_time[p - p_beg]] * sq[si[p]];
                g = y_dot - overlap_c[c];
                h = h_gauss_c;
              }
              double v = old;
              if (h > 0. && std::isfinite(g)) {
                v = std::max(0., std::min(hi, old + g / h));
                double dd = delta_c_single(c, v);
                for (int bt = 0; bt < 20 && (!std::isfinite(dd) || dd > 1e-12); ++bt) {
                  v = 0.5 * (old + v);
                  dd = delta_c_single(c, v);
                }
                if (!std::isfinite(dd) || dd > 1e-12) { v = old; dd = 0.; }
                if (pC > 0. && v > 0.) {
                  double dd0 = delta_c_single(c, 0.);
                  if (std::isfinite(dd0) && (dd0 - dd) <= pC) v = 0.;
                }
              } else if (!missing_as_na && M.family == 1 && g <= 0.) {
                v = 0.;
              }
              const double st = v - old;
              if (st != 0.) {
                for (int p : idxv) pm[p] = std::max(M.lo, pm[p] + st * tq[p_time[p - p_beg]] * sq[si[p]]);
                cq[c] = v;
                q_chg = std::max(q_chg, std::abs(st));
              }
            }
          }
        }
      }

      // ===== 3. Update Mode 3: S[0..ns-1, q] =====
      {
        double sumT = 0., normT2 = 0.;
        for (int t = r0; t <= r1; ++t) { sumT += tq[t]; normT2 += tq[t] * tq[t]; }
        const double sumC = sum_vec(cq, nc), normC2 = dot_vec(cq, cq, nc);
        const double lin_s = sumT * sumC;
        const double h_gauss_s = normT2 * normC2;
        std::vector<double> overlap_s;
        if (!missing_as_na && M.family == 0) {
          overlap_s.assign(ns, 0.);
          for (int s = 0; s < ns; ++s) {
            double bc = 0.;
            for (int c = 0; c < nc; ++c) bc += bg[s * nc + c] * cq[c];
            overlap_s[s] = sumT * bc;
          }
          for (int q2 = 0; q2 < k; ++q2) {
            const int o0 = std::max(r0, std::max(0, pst[q2] - 1));
            const int o1 = std::min(r1, std::min(nt - 1, pen[q2] - 1));
            if (o0 > o1) continue;
            const double* t2 = pT_all + static_cast<size_t>(q2) * nt;
            const double* c2 = pC_all + static_cast<size_t>(q2) * nc;
            const double* s2 = pS_all + static_cast<size_t>(q2) * ns;
            double tt = 0.;
            for (int t = o0; t <= o1; ++t) tt += t2[t] * tq[t];
            const double ttc = tt * dot_vec(c2, cq, nc);
            if (ttc == 0.) continue;
            for (int s = 0; s < ns; ++s) overlap_s[s] += s2[s] * ttc;
          }
        }
        if (normT2 > 0. && normC2 > 0.) {
          auto delta_s_single = [&](int s, double v_new) -> double {
            const double st = v_new - sq[s];
            if (st == 0.) return 0.;
            const auto& idxv = s_entries[s];
            if (missing_as_na) {
              double dd = 0.;
              for (int p : idxv) {
                const double wp = unit_w ? w0 : pw[p];
                if (wp <= 0.) continue;
                const double mv_new = pm[p] + st * tq[p_time[p - p_beg]] * cq[ci[p]];
                if (!M.valid(mv_new)) return INFINITY;
                dd += wp * (M.dev(py[p], mv_new) - M.dev(py[p], pm[p]));
              }
              return dd;
            }
            if (M.family == 1) {
              double log_part = 0.;
              for (int p : idxv) {
                const double mv_new = pm[p] + st * tq[p_time[p - p_beg]] * cq[ci[p]];
                if (!M.valid(mv_new)) return INFINITY;
                if (py[p] > 0.) log_part += py[p] * std::log(mv_new / pm[p]);
              }
              return 2. * (st * lin_s - log_part);
            }
            double y_dot = 0.;
            for (int p : idxv) y_dot += py[p] * tq[p_time[p - p_beg]] * cq[ci[p]];
            const double g0 = y_dot - overlap_s[s];
            return h_gauss_s * st * st - 2. * g0 * st;
          };

          if (sh2 > 0) {
            auto ddev_s = [&](const std::vector<double>& bc) -> double {
              double dd = 0.;
              for (int s = 0; s < ns; ++s) {
                double d = delta_s_single(s, bc[s]);
                if (!std::isfinite(d)) return INFINITY;
                dd += d;
              }
              return dd;
            };
            auto gh_s = [&](const std::vector<double>& bc, std::vector<double>& gv,
                            std::vector<double>& hv, std::vector<double>& ub) {
              for (int s = 0; s < ns; ++s) {
                const double st = bc[s] - sq[s];
                const auto& idxv = s_entries[s];
                double g = 0., h = 0., hi = INFINITY;
                if (missing_as_na) {
                  for (int p : idxv) {
                    const double x = tq[p_time[p - p_beg]] * cq[ci[p]];
                    if (x == 0.) continue;
                    const double base = pm[p] - sq[s] * x;
                    const double mv = pm[p] + x * st;
                    if (std::isfinite(M.hi)) hi = std::min(hi, (M.hi - base) / x);
                    const double wp = unit_w ? w0 : pw[p];
                    if (wp <= 0.) continue;
                    const double wt = wp / M.var(mv);
                    g += x * wt * (py[p] - mv);
                    h += x * x * wt;
                  }
                } else if (M.family == 1) {
                  g = -lin_s;
                  for (int p : idxv) {
                    const double x = tq[p_time[p - p_beg]] * cq[ci[p]];
                    if (x == 0.) continue;
                    const double mv = std::max(M.lo, pm[p] + x * st);
                    if (py[p] > 0.) {
                      const double xm = x / mv;
                      g += py[p] * xm;
                      h += py[p] * xm * xm;
                    }
                  }
                } else {
                  double y_dot = 0.;
                  for (int p : idxv) y_dot += py[p] * tq[p_time[p - p_beg]] * cq[ci[p]];
                  g = y_dot - (overlap_s[s] + h_gauss_s * st);
                  h = h_gauss_s;
                }
                gv[s] = g; hv[s] = h; ub[s] = hi;
              }
            };
            auto commit_s = [&](const std::vector<double>& bo, const std::vector<double>& bn) -> double {
              double chg = 0.;
              for (int s = 0; s < ns; ++s) {
                const double st = bn[s] - bo[s];
                if (st != 0.) {
                  for (int p : s_entries[s]) pm[p] = std::max(M.lo, pm[p] + st * tq[p_time[p - p_beg]] * cq[ci[p]]);
                  sq[s] = bn[s];
                  chg = std::max(chg, std::abs(st));
                }
              }
              return chg;
            };
            q_chg = std::max(q_chg, solve_shaped(ns, sq, sh2, ddev_s, gh_s, commit_s));
          } else {
            for (int s = 0; s < ns; ++s) {
              const double old = sq[s];
              const auto& idxv = s_entries[s];
              double g = 0., h = 0., hi = INFINITY;
              if (missing_as_na) {
                for (int p : idxv) {
                  const double x = tq[p_time[p - p_beg]] * cq[ci[p]];
                  if (x == 0.) continue;
                  const double base = pm[p] - old * x;
                  if (std::isfinite(M.hi)) hi = std::min(hi, (M.hi - base) / x);
                  const double wp = unit_w ? w0 : pw[p];
                  if (wp <= 0.) continue;
                  const double wt = wp / M.var(pm[p]);
                  g += x * wt * (py[p] - pm[p]);
                  h += x * x * wt;
                }
              } else if (M.family == 1) {
                g = -lin_s;
                for (int p : idxv) {
                  const double x = tq[p_time[p - p_beg]] * cq[ci[p]];
                  if (x == 0.) continue;
                  if (py[p] > 0.) {
                    const double xm = x / pm[p];
                    g += py[p] * xm;
                    h += py[p] * xm * xm;
                  }
                }
              } else {
                double y_dot = 0.;
                for (int p : idxv) y_dot += py[p] * tq[p_time[p - p_beg]] * cq[ci[p]];
                g = y_dot - overlap_s[s];
                h = h_gauss_s;
              }
              double v = old;
              if (h > 0. && std::isfinite(g)) {
                v = std::max(0., std::min(hi, old + g / h));
                double dd = delta_s_single(s, v);
                for (int bt = 0; bt < 20 && (!std::isfinite(dd) || dd > 1e-12); ++bt) {
                  v = 0.5 * (old + v);
                  dd = delta_s_single(s, v);
                }
                if (!std::isfinite(dd) || dd > 1e-12) { v = old; dd = 0.; }
                if (pS > 0. && v > 0.) {
                  double dd0 = delta_s_single(s, 0.);
                  if (std::isfinite(dd0) && (dd0 - dd) <= pS) v = 0.;
                }
              } else if (!missing_as_na && M.family == 1 && g <= 0.) {
                v = 0.;
              }
              const double st = v - old;
              if (st != 0.) {
                for (int p : idxv) pm[p] = std::max(M.lo, pm[p] + st * tq[p_time[p - p_beg]] * cq[ci[p]]);
                sq[s] = v;
                q_chg = std::max(q_chg, std::abs(st));
              }
            }
          }
        }
      }
          if (q_chg > grp_chg) grp_chg = q_chg;
        }
      }
      if (grp_chg > maxchg) maxchg = grp_chg;
    }
    if (maxchg < 1e-8) break;
  }

  return Rcpp::List::create(Rcpp::_["T"] = T, Rcpp::_["C"] = C,
                            Rcpp::_["S"] = S, Rcpp::_["mu_nz"] = mu_nz);
}
