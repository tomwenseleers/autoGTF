// [[Rcpp::plugins(cpp17)]]
#include <Rcpp.h>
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
    int ncores = 1) {

  OrdModel M(cfg);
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

      // 2. Update channel spectrum cq[0..nc-1] (mode 2).
      nz_t.clear();
      for (int t = r0; t <= r1; ++t) if (tq[t] > 0.) nz_t.push_back(t);
      if (!nz_t.empty() && !nz_s.empty()) {
        const int nzt = static_cast<int>(nz_t.size());
        const int nzs = static_cast<int>(nz_s.size());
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

      // 3. Update sample abundances sq[0..ns-1] (mode 3).
      nz_c.clear();
      for (int c = 0; c < nc; ++c) if (cq[c] > 0.) nz_c.push_back(c);
      if (!nz_t.empty() && !nz_c.empty()) {
        const int nzt = static_cast<int>(nz_t.size());
        const int nzc = static_cast<int>(nz_c.size());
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
    if (maxchg < 1e-8) break;
  }

  return Rcpp::List::create(Rcpp::_["T"] = T, Rcpp::_["C"] = C,
                            Rcpp::_["S"] = S, Rcpp::_["mu"] = mu);
}
