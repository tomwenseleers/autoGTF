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

struct OrdModel {
  // Identity-link EDFs: 0 Gaussian, 1 Poisson/QP, 2 Bin/QB, 3 Gamma, 4 IG, 5 NB2.
  int family;
  double theta, lo, hi, phi;
  explicit OrdModel(Rcpp::NumericVector cfg)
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

}  // namespace

// Windowed 3-way nonnegative identity-link CP sweep for ordered-mode additive
// mixtures (shape: nt x nc x ns, where mode 1 is the ordered/time mode).
// Component q is restricted to rows [starts[q], ends[q]] (1-based from R).
// Supports missing values (w == 0), entrywise L0 prices per mode, and OpenMP.
// [[Rcpp::export]]
Rcpp::List tensor_ordered_sweep(
    Rcpp::NumericVector y,
    Rcpp::NumericVector w,
    Rcpp::NumericVector mu0,
    Rcpp::NumericMatrix T0,
    Rcpp::NumericMatrix C0,
    Rcpp::NumericMatrix S0,
    Rcpp::IntegerVector starts,
    Rcpp::IntegerVector ends,
    Rcpp::NumericVector cfg,
    Rcpp::NumericVector prices,
    int sweeps = 4,
    int ncores = 1,
    Rcpp::Nullable<Rcpp::IntegerVector> shape_in = R_NilValue) {

  OrdModel M(cfg);
  int sh0 = 0, sh1 = 0, sh2 = 0;
  if (shape_in.isNotNull()) {
    Rcpp::IntegerVector sh(shape_in);
    if (sh.size() >= 1) sh0 = sh[0];
    if (sh.size() >= 2) sh1 = sh[1];
    if (sh.size() >= 3) sh2 = sh[2];
  }
  const int nt = T0.nrow(), nc = C0.nrow(), ns = S0.nrow(), k = T0.ncol();
  if (k == 0) {
    return Rcpp::List::create(Rcpp::_["T"] = T0, Rcpp::_["C"] = C0,
                              Rcpp::_["S"] = S0, Rcpp::_["mu"] = mu0);
  }
  Rcpp::NumericMatrix T = Rcpp::clone(T0), C = Rcpp::clone(C0), S = Rcpp::clone(S0);
  Rcpp::NumericVector mu = Rcpp::clone(mu0);
  const double *py = y.begin(), *pw = w.begin();
  double *pm = mu.begin();
  const int stride_s = nt * nc;
  if (ncores < 1) ncores = 1;
  const bool use_omp = (ncores > 1) && (static_cast<long long>(nt) * nc * ns >= 4096LL);

  const double pT = M.phi * prices[0];
  const double pC = M.phi * prices[1];
  const double pS = M.phi * prices[2];

  std::vector<int> nz_c, nz_s, nz_t;
  nz_c.reserve(nc);
  nz_s.reserve(ns);

  // Generic shaped update for a nonnegative slice b[0..len-1] given exact
  // deviance evaluator and (g, h, upper) accumulator lambdas.
  auto apply_ord_shape = [&](int len, double* b_ptr, int sh,
                             auto&& eval_dev, auto&& accum_gh, auto&& commit_fn) -> double {
    std::vector<double> b_old(b_ptr, b_ptr + len), b_cur = b_old;
    std::vector<double> gv(len), hv(len), ub(len), z(len), b_prop(len), b_try(len);
    double dev_cur = eval_dev(b_cur);
    if (sh == autoshape::SHAPE_UNIMODAL) {
      int ap0 = 0;
      for (int j = 1; j < len; ++j) if (b_cur[j] > b_cur[ap0]) ap0 = j;
      bool feas = true;
      for (int j = 0; j < ap0; ++j) if (b_cur[j] > b_cur[j + 1] + 1e-8) feas = false;
      for (int j = ap0; j + 1 < len; ++j) if (b_cur[j] < b_cur[j + 1] - 1e-8) feas = false;
      for (int it = 0; it < 2; ++it) {
        accum_gh(b_cur, gv, hv, ub);
        for (int j = 0; j < len; ++j) {
          double v = (hv[j] > 0. && std::isfinite(gv[j])) ? std::max(0., b_cur[j] + gv[j] / hv[j]) : b_cur[j];
          z[j] = std::min(ub[j], v);
        }
        autoshape::project_unimodal(z.data(), hv.data(), len, true, b_prop.data());
        for (int j = 0; j < len; ++j) b_prop[j] = std::min(ub[j], b_prop[j]);
        double dp = eval_dev(b_prop);
        if (std::isfinite(dp) && (!feas || dp <= dev_cur + 1e-9 * std::max(1., std::abs(dev_cur)))) {
          b_cur = b_prop; dev_cur = dp; feas = true;
        } else if (feas) {
          int ap = 0;
          for (int j = 1; j < len; ++j) if (b_cur[j] > b_cur[ap]) ap = j;
          autoshape::project_unimodal_fixed_apex(z.data(), hv.data(), len, ap, true, b_prop.data());
          double gam = 1.0;
          for (int bt = 0; bt < 18; ++bt) {
            for (int j = 0; j < len; ++j) b_try[j] = (1. - gam) * b_cur[j] + gam * b_prop[j];
            double d2 = eval_dev(b_try);
            if (std::isfinite(d2) && d2 <= dev_cur + 1e-9 * std::max(1., std::abs(dev_cur))) {
              b_cur = b_try; dev_cur = d2; break;
            }
            gam *= 0.5;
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
        double d0 = eval_dev(b_cur);
        if (std::isfinite(d0)) { dev_cur = d0; feas = true; } else { return 0.; }
      }
      for (int it = 0; it < 3; ++it) {
        accum_gh(b_cur, gv, hv, ub);
        for (int kk = 0; kk < ql; ++kk) {
          const int j = i1 + kk;
          const double bj = b_cur[j];
          g_eta[kk] = bj * gv[j];
          h_eta[kk] = bj * bj * hv[j];
          double stp = (h_eta[kk] > 1e-18 && std::isfinite(g_eta[kk])) ? (g_eta[kk] / h_eta[kk]) : 0.;
          z_eta[kk] = eta_lc[kk] + std::max(-4., std::min(4., stp));
        }
        autoshape::project_concave_1d(z_eta.data(), h_eta.data(), ql, eta_prop.data());
        double gam = 1.0;
        bool improved = false;
        for (int bt = 0; bt < 18; ++bt) {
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
            double dp = eval_dev(b_try);
            if (std::isfinite(dp) && dp <= dev_cur + 1e-9 * std::max(1., std::abs(dev_cur))) {
              for (int kk = 0; kk < ql; ++kk) eta_lc[kk] = (1. - gam) * eta_lc[kk] + gam * eta_prop[kk];
              b_cur = b_try; dev_cur = dp; improved = true; break;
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
        double dp = eval_dev(b_try);
        if (std::isfinite(dp) && dp <= dev_cur + 1e-8 * std::max(1., std::abs(dev_cur))) {
          b_cur[i1] = 0.; dev_cur = dp; ++i1;
        } else break;
      }
      while (i2 > i1 && b_cur[i2] < peak * 1e-7) {
        b_try = b_cur; b_try[i2] = 0.;
        double dp = eval_dev(b_try);
        if (std::isfinite(dp) && dp <= dev_cur + 1e-8 * std::max(1., std::abs(dev_cur))) {
          b_cur[i2] = 0.; dev_cur = dp; --i2;
        } else break;
      }
    }
    return commit_fn(b_old, b_cur);
  };

  for (int sw = 0; sw < sweeps; ++sw) {
    if (sw == 0) Rcpp::checkUserInterrupt();
    double maxchg = 0.;

    for (int q = 0; q < k; ++q) {
      const int r0 = std::max(0, starts[q] - 1);
      const int r1 = std::min(nt - 1, ends[q] - 1);
      if (r0 > r1) continue;
      double* tq = &T(0, q);
      double* cq = &C(0, q);
      double* sq = &S(0, q);

      // 1. Update time profile tq[r0..r1] (mode 1).
      nz_c.clear();
      for (int c = 0; c < nc; ++c) if (cq[c] > 0.) nz_c.push_back(c);
      nz_s.clear();
      for (int s = 0; s < ns; ++s) if (sq[s] > 0.) nz_s.push_back(s);
      if (!nz_c.empty() && !nz_s.empty()) {
        const int nzc = static_cast<int>(nz_c.size());
        const int nzs = static_cast<int>(nz_s.size());
        if (sh0 > 0) {
          const int wlen = r1 - r0 + 1;
          auto eval_t = [&](const std::vector<double>& bc) -> double {
            double loss = 0.;
            for (int k0 = 0; k0 < wlen; ++k0) {
              const int t = r0 + k0;
              const double dj = bc[k0] - tq[t];
              for (int is = 0; is < nzs; ++is) {
                const int s = nz_s[is];
                const double sv = sq[s];
                const int base_s = s * stride_s + t;
                for (int ic = 0; ic < nzc; ++ic) {
                  const int c = nz_c[ic];
                  const int a = base_s + c * nt;
                  const double mv = pm[a] + cq[c] * sv * dj;
                  if (!M.valid(mv)) return INFINITY;
                  if (pw[a] > 0.) loss += pw[a] * M.dev(py[a], mv);
                }
              }
            }
            return loss;
          };
          auto gh_t = [&](const std::vector<double>& bc, std::vector<double>& gv,
                          std::vector<double>& hv, std::vector<double>& ub) {
            for (int k0 = 0; k0 < wlen; ++k0) {
              const int t = r0 + k0;
              const double dj = bc[k0] - tq[t];
              double g = 0., h = 0., hi = INFINITY;
              for (int is = 0; is < nzs; ++is) {
                const int s = nz_s[is];
                const double sv = sq[s];
                const int base_s = s * stride_s + t;
                for (int ic = 0; ic < nzc; ++ic) {
                  const int c = nz_c[ic];
                  const double x = cq[c] * sv;
                  const int a = base_s + c * nt;
                  const double base = pm[a] - tq[t] * x;
                  const double mv = pm[a] + x * dj;
                  if (std::isfinite(M.hi)) hi = std::min(hi, (M.hi - base) / x);
                  const double wa = pw[a];
                  if (wa <= 0.) continue;
                  const double wt = wa / M.var(mv);
                  g += x * wt * (py[a] - mv);
                  h += x * x * wt;
                }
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
                for (int is = 0; is < nzs; ++is) {
                  const int s = nz_s[is];
                  const double sv = sq[s] * st;
                  const int base_s = s * stride_s + t;
                  for (int ic = 0; ic < nzc; ++ic) pm[base_s + nz_c[ic] * nt] += cq[nz_c[ic]] * sv;
                }
                tq[t] = bn[k0];
                chg = std::max(chg, std::abs(st));
              }
            }
            return chg;
          };
          maxchg = std::max(maxchg, apply_ord_shape(wlen, tq + r0, sh0, eval_t, gh_t, commit_t));
        } else {
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(ncores) reduction(max:maxchg) if (use_omp && (r1 - r0 + 1) >= 16)
#endif
        for (int t = r0; t <= r1; ++t) {
          const double old = tq[t];
          double g = 0., h = 0., loss = 0., zero = 0., upper = INFINITY;
          for (int is = 0; is < nzs; ++is) {
            const int s = nz_s[is];
            const double sv = sq[s];
            const int base_s = s * stride_s + t;
            for (int ic = 0; ic < nzc; ++ic) {
              const int c = nz_c[ic];
              const double x = cq[c] * sv;
              const int a = base_s + c * nt;
              const double mv = pm[a];
              const double base = mv - old * x;
              if (std::isfinite(M.hi)) upper = std::min(upper, (M.hi - base) / x);
              const double wa = pw[a];
              if (wa <= 0.) continue;
              const double v = M.var(mv);
              const double wt = wa / v;
              g += x * wt * (py[a] - mv);
              h += x * x * wt;
              loss += wa * M.dev(py[a], mv);
              if (pT > 0. && old > 0.) zero += M.valid(base) ? wa * M.dev(py[a], base) : INFINITY;
            }
          }
          if (!(h > 0.) || !std::isfinite(g)) continue;
          if (old == 0.) zero = loss;
          double v = std::max(0., std::min(upper, old + g / h));
          double val = loss;
          if (M.family == 0 && !std::isfinite(M.hi)) {
            if (pT > 0. && h * v * v <= pT * (1. + 8e-16)) v = 0.;
          } else {
            for (int bt = 0; bt <= 20; ++bt) {
              val = 0.;
              bool ok = true;
              for (int is = 0; is < nzs && ok; ++is) {
                const int s = nz_s[is];
                const double sv = sq[s];
                const int base_s = s * stride_s + t;
                for (int ic = 0; ic < nzc; ++ic) {
                  const int c = nz_c[ic];
                  const int a = base_s + c * nt;
                  const double cand = pm[a] + cq[c] * sv * (v - old);
                  if (!M.valid(cand)) { ok = false; break; }
                  const double wa = pw[a];
                  if (wa > 0.) val += wa * M.dev(py[a], cand);
                }
              }
              if (ok && std::isfinite(val) && val <= loss) break;
              if (bt == 20) { v = old; val = loss; break; }
              v = 0.5 * (old + v);
            }
            if (pT > 0. && zero - val <= pT) v = 0.;
          }
          const double st = v - old;
          if (st != 0.) {
            for (int is = 0; is < nzs; ++is) {
              const int s = nz_s[is];
              const double sv = sq[s] * st;
              const int base_s = s * stride_s + t;
              for (int ic = 0; ic < nzc; ++ic) {
                const int c = nz_c[ic];
                pm[base_s + c * nt] += cq[c] * sv;
              }
            }
            tq[t] = v;
            maxchg = std::max(maxchg, std::abs(st));
          }
        }
        }
      }

      // 2. Update channel spectrum cq[0..nc-1] (mode 2).
      nz_t.clear();
      for (int t = r0; t <= r1; ++t) if (tq[t] > 0.) nz_t.push_back(t);
      if (!nz_t.empty() && !nz_s.empty()) {
        const int nzt = static_cast<int>(nz_t.size());
        const int nzs = static_cast<int>(nz_s.size());
        if (sh1 > 0) {
          auto eval_c = [&](const std::vector<double>& bc) -> double {
            double loss = 0.;
            for (int c = 0; c < nc; ++c) {
              const double dj = bc[c] - cq[c];
              for (int is = 0; is < nzs; ++is) {
                const int s = nz_s[is];
                const double sv = sq[s];
                const int base_sc = s * stride_s + c * nt;
                for (int it = 0; it < nzt; ++it) {
                  const int t = nz_t[it];
                  const int a = base_sc + t;
                  const double mv = pm[a] + tq[t] * sv * dj;
                  if (!M.valid(mv)) return INFINITY;
                  if (pw[a] > 0.) loss += pw[a] * M.dev(py[a], mv);
                }
              }
            }
            return loss;
          };
          auto gh_c = [&](const std::vector<double>& bc, std::vector<double>& gv,
                          std::vector<double>& hv, std::vector<double>& ub) {
            for (int c = 0; c < nc; ++c) {
              const double dj = bc[c] - cq[c];
              double g = 0., h = 0., hi = INFINITY;
              for (int is = 0; is < nzs; ++is) {
                const int s = nz_s[is];
                const double sv = sq[s];
                const int base_sc = s * stride_s + c * nt;
                for (int it = 0; it < nzt; ++it) {
                  const int t = nz_t[it];
                  const double x = tq[t] * sv;
                  const int a = base_sc + t;
                  const double base = pm[a] - cq[c] * x;
                  const double mv = pm[a] + x * dj;
                  if (std::isfinite(M.hi)) hi = std::min(hi, (M.hi - base) / x);
                  const double wa = pw[a];
                  if (wa <= 0.) continue;
                  const double wt = wa / M.var(mv);
                  g += x * wt * (py[a] - mv);
                  h += x * x * wt;
                }
              }
              gv[c] = g; hv[c] = h; ub[c] = hi;
            }
          };
          auto commit_c = [&](const std::vector<double>& bo, const std::vector<double>& bn) -> double {
            double chg = 0.;
            for (int c = 0; c < nc; ++c) {
              const double st = bn[c] - bo[c];
              if (st != 0.) {
                for (int is = 0; is < nzs; ++is) {
                  const int s = nz_s[is];
                  const double sv = sq[s] * st;
                  const int base_sc = s * stride_s + c * nt;
                  for (int it = 0; it < nzt; ++it) pm[base_sc + nz_t[it]] += tq[nz_t[it]] * sv;
                }
                cq[c] = bn[c];
                chg = std::max(chg, std::abs(st));
              }
            }
            return chg;
          };
          maxchg = std::max(maxchg, apply_ord_shape(nc, cq, sh1, eval_c, gh_c, commit_c));
        } else {
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(ncores) reduction(max:maxchg) if (use_omp && nc >= 16)
#endif
        for (int c = 0; c < nc; ++c) {
          const double old = cq[c];
          double g = 0., h = 0., loss = 0., zero = 0., upper = INFINITY;
          for (int is = 0; is < nzs; ++is) {
            const int s = nz_s[is];
            const double sv = sq[s];
            const int base_sc = s * stride_s + c * nt;
            for (int it = 0; it < nzt; ++it) {
              const int t = nz_t[it];
              const double x = tq[t] * sv;
              const int a = base_sc + t;
              const double mv = pm[a];
              const double base = mv - old * x;
              if (std::isfinite(M.hi)) upper = std::min(upper, (M.hi - base) / x);
              const double wa = pw[a];
              if (wa <= 0.) continue;
              const double wt = wa / M.var(mv);
              g += x * wt * (py[a] - mv);
              h += x * x * wt;
              loss += wa * M.dev(py[a], mv);
              if (pC > 0. && old > 0.) zero += M.valid(base) ? wa * M.dev(py[a], base) : INFINITY;
            }
          }
          if (!(h > 0.) || !std::isfinite(g)) continue;
          if (old == 0.) zero = loss;
          double v = std::max(0., std::min(upper, old + g / h));
          double val = loss;
          if (M.family == 0 && !std::isfinite(M.hi)) {
            if (pC > 0. && h * v * v <= pC * (1. + 8e-16)) v = 0.;
          } else {
            for (int bt = 0; bt <= 20; ++bt) {
              val = 0.;
              bool ok = true;
              for (int is = 0; is < nzs && ok; ++is) {
                const int s = nz_s[is];
                const double sv = sq[s];
                const int base_sc = s * stride_s + c * nt;
                for (int it = 0; it < nzt; ++it) {
                  const int t = nz_t[it];
                  const int a = base_sc + t;
                  const double cand = pm[a] + tq[t] * sv * (v - old);
                  if (!M.valid(cand)) { ok = false; break; }
                  const double wa = pw[a];
                  if (wa > 0.) val += wa * M.dev(py[a], cand);
                }
              }
              if (ok && std::isfinite(val) && val <= loss) break;
              if (bt == 20) { v = old; val = loss; break; }
              v = 0.5 * (old + v);
            }
            if (pC > 0. && zero - val <= pC) v = 0.;
          }
          const double st = v - old;
          if (st != 0.) {
            for (int is = 0; is < nzs; ++is) {
              const int s = nz_s[is];
              const double sv = sq[s] * st;
              const int base_sc = s * stride_s + c * nt;
              for (int it = 0; it < nzt; ++it) {
                const int t = nz_t[it];
                pm[base_sc + t] += tq[t] * sv;
              }
            }
            cq[c] = v;
            maxchg = std::max(maxchg, std::abs(st));
          }
        }
        }
      }

      // 3. Update sample abundances sq[0..ns-1] (mode 3).
      nz_c.clear();
      for (int c = 0; c < nc; ++c) if (cq[c] > 0.) nz_c.push_back(c);
      if (!nz_t.empty() && !nz_c.empty()) {
        const int nzt = static_cast<int>(nz_t.size());
        const int nzc = static_cast<int>(nz_c.size());
        if (sh2 > 0) {
          auto eval_s = [&](const std::vector<double>& bc) -> double {
            double loss = 0.;
            for (int s = 0; s < ns; ++s) {
              const double dj = bc[s] - sq[s];
              const int base_s = s * stride_s;
              for (int ic = 0; ic < nzc; ++ic) {
                const int c = nz_c[ic];
                const double cv = cq[c];
                const int base_sc = base_s + c * nt;
                for (int it = 0; it < nzt; ++it) {
                  const int t = nz_t[it];
                  const int a = base_sc + t;
                  const double mv = pm[a] + tq[t] * cv * dj;
                  if (!M.valid(mv)) return INFINITY;
                  if (pw[a] > 0.) loss += pw[a] * M.dev(py[a], mv);
                }
              }
            }
            return loss;
          };
          auto gh_s = [&](const std::vector<double>& bc, std::vector<double>& gv,
                          std::vector<double>& hv, std::vector<double>& ub) {
            for (int s = 0; s < ns; ++s) {
              const double dj = bc[s] - sq[s];
              double g = 0., h = 0., hi = INFINITY;
              const int base_s = s * stride_s;
              for (int ic = 0; ic < nzc; ++ic) {
                const int c = nz_c[ic];
                const double cv = cq[c];
                const int base_sc = base_s + c * nt;
                for (int it = 0; it < nzt; ++it) {
                  const int t = nz_t[it];
                  const double x = tq[t] * cv;
                  const int a = base_sc + t;
                  const double base = pm[a] - sq[s] * x;
                  const double mv = pm[a] + x * dj;
                  if (std::isfinite(M.hi)) hi = std::min(hi, (M.hi - base) / x);
                  const double wa = pw[a];
                  if (wa <= 0.) continue;
                  const double wt = wa / M.var(mv);
                  g += x * wt * (py[a] - mv);
                  h += x * x * wt;
                }
              }
              gv[s] = g; hv[s] = h; ub[s] = hi;
            }
          };
          auto commit_s = [&](const std::vector<double>& bo, const std::vector<double>& bn) -> double {
            double chg = 0.;
            for (int s = 0; s < ns; ++s) {
              const double st = bn[s] - bo[s];
              if (st != 0.) {
                const int base_s = s * stride_s;
                for (int ic = 0; ic < nzc; ++ic) {
                  const int c = nz_c[ic];
                  const double cv = cq[c] * st;
                  const int base_sc = base_s + c * nt;
                  for (int it = 0; it < nzt; ++it) pm[base_sc + nz_t[it]] += tq[nz_t[it]] * cv;
                }
                sq[s] = bn[s];
                chg = std::max(chg, std::abs(st));
              }
            }
            return chg;
          };
          maxchg = std::max(maxchg, apply_ord_shape(ns, sq, sh2, eval_s, gh_s, commit_s));
        } else {
#ifdef _OPENMP
        #pragma omp parallel for schedule(static) num_threads(ncores) reduction(max:maxchg) if (use_omp && ns >= 4)
#endif
        for (int s = 0; s < ns; ++s) {
          const double old = sq[s];
          double g = 0., h = 0., loss = 0., zero = 0., upper = INFINITY;
          const int base_s = s * stride_s;
          for (int ic = 0; ic < nzc; ++ic) {
            const int c = nz_c[ic];
            const double cv = cq[c];
            const int base_sc = base_s + c * nt;
            for (int it = 0; it < nzt; ++it) {
              const int t = nz_t[it];
              const double x = tq[t] * cv;
              const int a = base_sc + t;
              const double mv = pm[a];
              const double base = mv - old * x;
              if (std::isfinite(M.hi)) upper = std::min(upper, (M.hi - base) / x);
              const double wa = pw[a];
              if (wa <= 0.) continue;
              const double wt = wa / M.var(mv);
              g += x * wt * (py[a] - mv);
              h += x * x * wt;
              loss += wa * M.dev(py[a], mv);
              if (pS > 0. && old > 0.) zero += M.valid(base) ? wa * M.dev(py[a], base) : INFINITY;
            }
          }
          if (!(h > 0.) || !std::isfinite(g)) continue;
          if (old == 0.) zero = loss;
          double v = std::max(0., std::min(upper, old + g / h));
          double val = loss;
          if (M.family == 0 && !std::isfinite(M.hi)) {
            if (pS > 0. && h * v * v <= pS * (1. + 8e-16)) v = 0.;
          } else {
            for (int bt = 0; bt <= 20; ++bt) {
              val = 0.;
              bool ok = true;
              for (int ic = 0; ic < nzc && ok; ++ic) {
                const int c = nz_c[ic];
                const double cv = cq[c];
                const int base_sc = base_s + c * nt;
                for (int it = 0; it < nzt; ++it) {
                  const int t = nz_t[it];
                  const int a = base_sc + t;
                  const double cand = pm[a] + tq[t] * cv * (v - old);
                  if (!M.valid(cand)) { ok = false; break; }
                  const double wa = pw[a];
                  if (wa > 0.) val += wa * M.dev(py[a], cand);
                }
              }
              if (ok && std::isfinite(val) && val <= loss) break;
              if (bt == 20) { v = old; val = loss; break; }
              v = 0.5 * (old + v);
            }
            if (pS > 0. && zero - val <= pS) v = 0.;
          }
          const double st = v - old;
          if (st != 0.) {
            for (int ic = 0; ic < nzc; ++ic) {
              const int c = nz_c[ic];
              const double cv = cq[c] * st;
              const int base_sc = base_s + c * nt;
              for (int it = 0; it < nzt; ++it) {
                const int t = nz_t[it];
                pm[base_sc + t] += tq[t] * cv;
              }
            }
            sq[s] = v;
            maxchg = std::max(maxchg, std::abs(st));
          }
        }
        }
      }
    }
    if (maxchg < 1e-8) break;
  }

  return Rcpp::List::create(Rcpp::_["T"] = T, Rcpp::_["C"] = C,
                            Rcpp::_["S"] = S, Rcpp::_["mu"] = mu);
}
