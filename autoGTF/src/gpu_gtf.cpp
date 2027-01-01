// [[Rcpp::plugins(cpp17)]]
// ============================================================================
// gpu_gtf.cpp — Cross-Platform Zero-Dependency OpenCL GPU Backend for autoGTF
// ============================================================================
// Accelerates arbitrary-order (M >= 2) dense CP / GCP / NTF cyclic Fisher
// sweeps across Gaussian, Poisson (log/identity), Binomial (logit), Gamma
// (log/identity), and NB2 (log) using coalesced left/right Kronecker mode
// kernels and persistent GPU caching of (Y, W) across sweeps inside gtf().
// ============================================================================
#include <Rcpp.h>
#include "opencl_tiny.h"
#include <vector>
#include <cmath>
#include <algorithm>
#include <string>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

namespace {

static const char* kGtfGpuKernelSrc = R"OCL(
inline float gtf_mean_d(float e, int link, float* d_out) {
  if (link == 0) { *d_out = 1.0f; return e; }
  if (link == 1) { float m = exp(clamp(e, -30.0f, 30.0f)); *d_out = m; return m; }
  if (link == 4) {
    float a = exp(-fabs(e));
    float m = (e >= 0.0f) ? (1.0f / (1.0f + a)) : (a / (1.0f + a));
    *d_out = a / ((1.0f + a) * (1.0f + a));
    return m;
  }
  *d_out = 1.0f;
  return e;
}

inline float gtf_var(float m, int family, float theta) {
  if (family == 0) return 1.0f;
  if (family == 1) return fmax(m, 1e-10f);
  if (family == 2) return fmax(m * (1.0f - m), 1e-10f);
  if (family == 3) return fmax(m * m, 1e-10f);
  if (family == 4) return fmax(m * m * m, 1e-10f);
  return fmax(m * (1.0f + m / fmax(theta, 1e-6f)), 1e-10f);
}

inline float gtf_dev(float y, float m, int family, float theta) {
  float z = y - m;
  if (family == 0) return z * z;
  if (family == 1) {
    float mp = fmax(m, 1e-10f);
    return 2.0f * ((y > 0.0f ? y * log(y / mp) : 0.0f) - (y - mp));
  }
  if (family == 2) {
    float mp = clamp(m, 1e-7f, 1.0f - 1e-7f);
    return -2.0f * ((y > 0.0f ? y * log(mp) : 0.0f) + (y < 1.0f ? (1.0f - y) * log(1.0f - mp) : 0.0f));
  }
  if (family == 3) {
    float mp = fmax(m, 1e-10f);
    float yp = fmax(y, 1e-10f);
    return 2.0f * ((yp - mp) / mp - log(yp / mp));
  }
  float mp = fmax(m, 1e-10f);
  float th = fmax(theta, 1e-6f);
  return 2.0f * ((y > 0.0f ? y * log(y / mp) : 0.0f) - (y + th) * log((y + th) / (mp + th)));
}

// Arbitrary-order tensor mode-m coordinate update:
// 1 work-group of 128 threads per slice j = 0..nm-1; loops over (r, l) with
// linear index idx = l + j * L + r * (L * nm).
__kernel void gtf_update_mode_col(
    __global const float* Y,
    __global const float* W,
    __global float* eta,
    __global float* b,               // factor column for mode m (length nm)
    __global const float* left_k,    // length L
    __global const float* right_k,   // length R
    const int nm, const int L, const int R,
    const int family, const int link,
    const float theta, const float lo_eta, const float hi_eta,
    const float price, const int positive,
    const float maxx, const float h_full)
{
  int j = get_group_id(0);
  if (j >= nm) return;
  int lid = get_local_id(0);
  int lsz = get_local_size(0);

  __local float sg[128];
  __local float sh[128];
  __local float slb[128];
  __local float sub[128];
  __local float slow[128];
  __local float shigh[128];
  __local float s_delta, s_v, s_loss0, s_zloss;
  __local int   s_need_bt;

  float old = b[j];
  float g = 0.0f, h = 0.0f;
  float lower = positive ? 0.0f : -1e30f;
  float upper = 1e30f;
  float low_e = 1e30f, high_e = -1e30f;
  int gauss_exact = (family == 0 && link == 0 && lo_eta < -1e20f && hi_eta > 1e20f);
  int logcurv = ((family == 1 && link == 1) || (family == 2 && link == 4) ||
                 (family == 5 && link == 1) || (family == 3 && link == 1));
  ulong LR = (ulong)L * (ulong)R;
  ulong stride_r = (ulong)L * (ulong)nm;
  ulong base_j = (ulong)j * (ulong)L;

  for (ulong t = (ulong)lid; t < LR; t += (ulong)lsz) {
    int r = (int)(t / (ulong)L);
    int l = (int)(t - (ulong)r * (ulong)L);
    float x = left_k[l] * right_k[r];
    if (x == 0.0f) continue;
    ulong idx = (ulong)r * stride_r + base_j + (ulong)l;
    float wj = W[idx];
    float e  = eta[idx];
    if (!gauss_exact) {
      float base = e - old * x;
      float l1 = (lo_eta - base) / x;
      float l2 = (hi_eta - base) / x;
      lower = fmax(lower, fmin(l1, l2));
      upper = fmin(upper, fmax(l1, l2));
      if (e < low_e) low_e = e;
      if (e > high_e) high_e = e;
    }
    if (wj <= 0.0f) continue;
    float yj = Y[idx];
    if (gauss_exact) {
      g += wj * x * (yj - e);
      h += wj * x * x;
    } else if (family == 1 && link == 1) {
      float m = exp(clamp(e, -30.0f, 30.0f));
      float wx = x * wj;
      g += wx * (yj - m);
      h += wx * x * m;
    } else if (family == 2 && link == 4) {
      float a = exp(-fabs(e));
      float m = (e >= 0.0f) ? (1.0f / (1.0f + a)) : (a / (1.0f + a));
      float wx = x * wj;
      g += wx * (yj - m);
      h += wx * x * m * (1.0f - m);
    } else if (family == 5 && link == 1) {
      float m = exp(clamp(e, -30.0f, 30.0f));
      float inv = 1.0f / (theta + m);
      float tp = theta * inv, pr = m * inv;
      float wx = x * wj;
      g += wx * tp * (yj - m);
      h += wx * x * (yj + theta) * tp * pr;
    } else if (family == 3 && link == 1) {
      float ye = yj * exp(-clamp(e, -30.0f, 30.0f));
      float wx = x * wj;
      g += wx * (ye - 1.0f);
      h += wx * x * ye;
    } else {
      float d;
      float m = gtf_mean_d(e, link, &d);
      float tp = wj * d / gtf_var(m, family, theta);
      g += x * tp * (yj - m);
      h += x * x * tp * d;
    }
  }

  sg[lid] = g; sh[lid] = h;
  slb[lid] = lower; sub[lid] = upper;
  slow[lid] = low_e; shigh[lid] = high_e;
  barrier(CLK_LOCAL_MEM_FENCE);

  for (int st = lsz >> 1; st > 0; st >>= 1) {
    if (lid < st) {
      sg[lid]   += sg[lid + st];
      sh[lid]   += sh[lid + st];
      slb[lid]   = fmax(slb[lid], slb[lid + st]);
      sub[lid]   = fmin(sub[lid], sub[lid + st]);
      slow[lid]  = fmin(slow[lid], slow[lid + st]);
      shigh[lid] = fmax(shigh[lid], shigh[lid + st]);
    }
    barrier(CLK_LOCAL_MEM_FENCE);
  }

  if (lid == 0) {
    float gt = sg[0], ht = sh[0];
    float lo_b = slb[0], hi_b = sub[0];
    s_delta = 0.0f; s_v = old; s_need_bt = 0;
    if (ht > 0.0f && isfinite(gt) && lo_b <= hi_b) {
      if (gauss_exact) {
        float v = (h_full > 0.0f && ht < 0.005f * h_full) ? ((old * ht + gt) / (ht + 0.02f * h_full)) : (old + gt / ht);
        v = clamp(v, lo_b, hi_b);
        if (price > 0.0f && ht * v * v <= price) v = 0.0f;
        s_v = v; s_delta = v - old;
      } else {
        float v = clamp(old + gt / ht, lo_b, hi_b);
        float st = v - old;
        float rad = maxx * fabs(st);
        int cert = (price == 0.0f && logcurv && rad <= 1.5f &&
                    slow[0] - rad >= lo_eta && shigh[0] + rad <= hi_eta);
        s_v = v; s_delta = st;
        if (!cert) s_need_bt = 1;
      }
    }
  }
  barrier(CLK_LOCAL_MEM_FENCE);

  if (s_need_bt) {
    float l0 = 0.0f, lz = 0.0f;
    for (ulong t = (ulong)lid; t < LR; t += (ulong)lsz) {
      int r = (int)(t / (ulong)L);
      int l = (int)(t - (ulong)r * (ulong)L);
      float x = left_k[l] * right_k[r];
      if (x == 0.0f) continue;
      ulong idx = (ulong)r * stride_r + base_j + (ulong)l;
      float wj = W[idx]; if (wj <= 0.0f) continue;
      float d;
      l0 += wj * gtf_dev(Y[idx], gtf_mean_d(eta[idx], link, &d), family, theta);
      if (price > 0.0f && old != 0.0f) {
        float eb = eta[idx] - old * x;
        lz += (eb >= lo_eta && eb <= hi_eta)
          ? wj * gtf_dev(Y[idx], gtf_mean_d(eb, link, &d), family, theta) : 1e30f;
      }
    }
    sg[lid] = l0; sh[lid] = lz;
    barrier(CLK_LOCAL_MEM_FENCE);
    for (int st = lsz >> 1; st > 0; st >>= 1) {
      if (lid < st) { sg[lid] += sg[lid + st]; sh[lid] += sh[lid + st]; }
      barrier(CLK_LOCAL_MEM_FENCE);
    }
    if (lid == 0) { s_loss0 = sg[0]; s_zloss = (old == 0.0f) ? sg[0] : sh[0]; }
    barrier(CLK_LOCAL_MEM_FENCE);

    float v_try = s_v;
    for (int bt = 0; bt < 16; ++bt) {
      float dv = v_try - old;
      float vl = 0.0f;
      int bad = 0;
      for (ulong t = (ulong)lid; t < LR; t += (ulong)lsz) {
        int r = (int)(t / (ulong)L);
        int l = (int)(t - (ulong)r * (ulong)L);
        float x = left_k[l] * right_k[r];
        if (x == 0.0f) continue;
        ulong idx = (ulong)r * stride_r + base_j + (ulong)l;
        float et = eta[idx] + x * dv;
        if (et < lo_eta || et > hi_eta || !isfinite(et)) { bad = 1; break; }
        float wj = W[idx]; if (wj <= 0.0f) continue;
        float d;
        vl += wj * gtf_dev(Y[idx], gtf_mean_d(et, link, &d), family, theta);
      }
      sg[lid] = bad ? 1e30f : vl;
      barrier(CLK_LOCAL_MEM_FENCE);
      for (int st = lsz >> 1; st > 0; st >>= 1) {
        if (lid < st) sg[lid] += sg[lid + st];
        barrier(CLK_LOCAL_MEM_FENCE);
      }
      if (lid == 0) {
        float tot = sg[0];
        if (isfinite(tot) && tot <= s_loss0 + 1e-6f * fmax(1.0f, s_loss0)) {
          if (price > 0.0f && s_zloss - tot <= price) v_try = 0.0f;
          s_v = v_try; s_delta = v_try - old; s_need_bt = 0;
        } else if (bt == 15) {
          s_v = old; s_delta = 0.0f; s_need_bt = 0;
        } else {
          s_v = 0.5f * (old + v_try);
        }
      }
      barrier(CLK_LOCAL_MEM_FENCE);
      if (!s_need_bt) break;
      v_try = s_v;
    }
  }

  float delta = s_delta;
  if (delta != 0.0f) {
    if (lid == 0) b[j] = s_v;
    for (ulong t = (ulong)lid; t < LR; t += (ulong)lsz) {
      int r = (int)(t / (ulong)L);
      int l = (int)(t - (ulong)r * (ulong)L);
      float x = left_k[l] * right_k[r];
      if (x != 0.0f) eta[(ulong)r * stride_r + base_j + (ulong)l] += x * delta;
    }
  }
}
)OCL";

struct GtfGpuCache {
  const double* y_ptr = nullptr;
  const double* w_ptr = nullptr;
  size_t N = 0;
  double y_sig = 0.0, w_sig = 0.0;
  ocl::cl_mem d_y = nullptr, d_w = nullptr, d_eta = nullptr;
  size_t eta_cap = 0;
  ocl::cl_kernel k_mode = nullptr;

  void release_data() {
    auto& rt = ocl::Runtime::instance();
    if (d_y) { rt.ReleaseMemObject(d_y); d_y = nullptr; }
    if (d_w) { rt.ReleaseMemObject(d_w); d_w = nullptr; }
    if (d_eta) { rt.ReleaseMemObject(d_eta); d_eta = nullptr; eta_cap = 0; }
    y_ptr = nullptr; w_ptr = nullptr; N = 0;
  }

  bool ensure_kernels() {
    auto& rt = ocl::Runtime::instance();
    if (!rt.init()) return false;
    if (k_mode) return true;
    ocl::cl_program prog = rt.get_or_build_program("gtf_gpu_v1", kGtfGpuKernelSrc);
    if (!prog) return false;
    ocl::cl_int err = 0;
    k_mode = rt.CreateKernel(prog, "gtf_update_mode_col", &err);
    return (k_mode != nullptr);
  }

  static double quick_sig(const double* ptr, size_t len) {
    if (len == 0) return 0.0;
    return ptr[0] * 1.13 + ptr[len / 2] * 2.71 + ptr[len - 1] * 3.17 +
           ptr[len / 3] * 0.59 + ptr[(2 * len) / 3] * 1.91;
  }

  void ensure_yw(const double* py, const double* pw, size_t n_tot) {
    auto& rt = ocl::Runtime::instance();
    double ys = quick_sig(py, n_tot);
    double ws = quick_sig(pw, n_tot);
    if (d_y && d_w && N == n_tot && y_ptr == py && w_ptr == pw && y_sig == ys && w_sig == ws) {
      return;
    }
    release_data();
    size_t est_bytes = n_tot * 4 * 3;
    if (est_bytes > (size_t)(0.80 * (double)rt.devices[rt.active_idx].global_mem)) {
      stop("Tensor exceeds 80% of GPU VRAM; falling back to CPU.");
    }
    std::vector<float> fy(n_tot), fw(n_tot);
#ifdef _OPENMP
    #pragma omp parallel for schedule(static) if(n_tot >= 65536)
#endif
    for (size_t i = 0; i < n_tot; ++i) { fy[i] = (float)py[i]; fw[i] = (float)pw[i]; }
    ocl::cl_int err = 0;
    d_y = rt.CreateBuffer(rt.ctx, ocl::CL_MEM_READ_ONLY | ocl::CL_MEM_COPY_HOST_PTR, n_tot * 4, fy.data(), &err);
    if (err != ocl::CL_SUCCESS || !d_y) stop("OpenCL tensor d_y allocation failed.");
    d_w = rt.CreateBuffer(rt.ctx, ocl::CL_MEM_READ_ONLY | ocl::CL_MEM_COPY_HOST_PTR, n_tot * 4, fw.data(), &err);
    if (err != ocl::CL_SUCCESS || !d_w) { release_data(); stop("OpenCL tensor d_w allocation failed."); }
    y_ptr = py; w_ptr = pw; N = n_tot; y_sig = ys; w_sig = ws;
  }

  static GtfGpuCache& instance() {
    static GtfGpuCache c;
    return c;
  }
};

static void build_kron_f(const std::vector<std::vector<float>>& facs,
                         const std::vector<int>& dims,
                         int m_start, int m_end, int q,
                         std::vector<float>& out, std::vector<float>& tmp) {
  out.assign(1, 1.0f);
  for (int l = m_start; l < m_end; ++l) {
    int nl = dims[l];
    int cur = (int)out.size();
    const float* u = facs[l].data() + (size_t)q * nl;
    tmp.resize((size_t)cur * nl);
    for (int a = 0; a < nl; ++a) {
      float ua = u[a];
      float* dst = tmp.data() + (size_t)a * cur;
      for (int b = 0; b < cur; ++b) dst[b] = out[b] * ua;
    }
    out.swap(tmp);
  }
}

} // anonymous namespace

// [[Rcpp::export]]
bool gtf_gpu_available_cpp() {
  return ocl::Runtime::instance().init();
}

// [[Rcpp::export]]
List gtf_gpu_info_cpp() {
  auto& rt = ocl::Runtime::instance();
  bool ok = rt.init();
  int nd = (int)rt.devices.size();
  CharacterVector name(nd), vendor(nd), platform(nd);
  IntegerVector cu(nd), max_wg(nd);
  NumericVector vram_mb(nd), local_kb(nd);
  LogicalVector fp64(nd), active(nd);
  for (int i = 0; i < nd; ++i) {
    const auto& d = rt.devices[i];
    name[i] = d.name; vendor[i] = d.vendor; platform[i] = d.platform_name;
    cu[i] = (int)d.compute_units; max_wg[i] = (int)d.max_wg;
    vram_mb[i] = (double)d.global_mem / (1024.0 * 1024.0);
    local_kb[i] = (double)d.local_mem / 1024.0;
    fp64[i] = d.has_fp64; active[i] = (i == rt.active_idx);
  }
  return List::create(
    Named("available") = ok,
    Named("reason") = ok ? std::string("ok") : rt.last_error,
    Named("devices") = DataFrame::create(
      Named("device") = seq_len(nd),
      Named("name") = name, Named("vendor") = vendor, Named("platform") = platform,
      Named("compute_units") = cu, Named("vram_mb") = vram_mb,
      Named("local_kb") = local_kb, Named("fp64") = fp64, Named("active") = active,
      Named("stringsAsFactors") = false
    )
  );
}

// [[Rcpp::export]]
void gtf_gpu_clear_cache_cpp() {
  GtfGpuCache::instance().release_data();
}

// [[Rcpp::export]]
List tensor_coordinate_sweep_gpu(NumericVector y, NumericVector w, NumericVector eta0,
                                 List factors0, IntegerVector dims_in,
                                 NumericVector cfg, NumericVector prices,
                                 bool positive, int cycles, int mode_sel = 0) {
  auto& rt = ocl::Runtime::instance();
  auto& cache = GtfGpuCache::instance();
  if (!cache.ensure_kernels()) stop("OpenCL GPU unavailable: " + rt.last_error);

  int M = dims_in.size();
  std::vector<int> dims(M);
  size_t N = 1;
  for (int m = 0; m < M; ++m) { dims[m] = dims_in[m]; N *= (size_t)dims[m]; }
  int fam = (int)cfg[0], link = (int)cfg[1];
  float theta = (float)cfg[2];
  float lo_eta = std::isfinite(cfg[3]) ? (float)cfg[3] : -1e30f;
  float hi_eta = std::isfinite(cfg[4]) ? (float)cfg[4] :  1e30f;
  double phi = cfg[5];

  if (!(link == 0 || link == 1 || link == 4) || fam < 0 || fam > 5 || fam == 4) {
    stop("Unsupported family/link on GPU tensor kernel; falling back to CPU.");
  }

  cache.ensure_yw(y.begin(), w.begin(), N);
  ocl::cl_int err = 0;
  if (!cache.d_eta || cache.eta_cap < N) {
    if (cache.d_eta) rt.ReleaseMemObject(cache.d_eta);
    cache.d_eta = rt.CreateBuffer(rt.ctx, ocl::CL_MEM_READ_WRITE, N * 4, nullptr, &err);
    if (err != ocl::CL_SUCCESS || !cache.d_eta) stop("OpenCL tensor d_eta allocation failed.");
    cache.eta_cap = N;
  }

  std::vector<float> feta(N);
  const double* pe0 = eta0.begin();
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) if(N >= 65536)
#endif
  for (size_t i = 0; i < N; ++i) feta[i] = (float)pe0[i];
  rt.EnqueueWriteBuffer(rt.queue, cache.d_eta, ocl::CL_FALSE, 0, N * 4, feta.data(), 0, nullptr, nullptr);

  int k = as<NumericMatrix>(factors0[0]).ncol();
  std::vector<std::vector<float>> facs(M);
  for (int m = 0; m < M; ++m) {
    NumericMatrix fm = as<NumericMatrix>(factors0[m]);
    facs[m].resize((size_t)dims[m] * k);
    for (size_t i = 0; i < facs[m].size(); ++i) facs[m][i] = (float)fm[i];
  }

  std::vector<float> left_k, right_k, tmp_k;
  int pos_i = positive ? 1 : 0;

  for (int pass = 0; pass < cycles; ++pass) {
    for (int m = 0; m < M; ++m) {
      if (mode_sel > 0 && mode_sel != m + 1) continue;
      int nm = dims[m];
      int L = 1, R = 1;
      for (int l = 0; l < m; ++l) L *= dims[l];
      for (int l = m + 1; l < M; ++l) R *= dims[l];
      float price_f = (float)(phi * prices[m]);

      ocl::cl_mem d_b = rt.CreateBuffer(rt.ctx, ocl::CL_MEM_READ_WRITE, (size_t)nm * 4, nullptr, &err);
      ocl::cl_mem d_l = rt.CreateBuffer(rt.ctx, ocl::CL_MEM_READ_ONLY, (size_t)L * 4, nullptr, &err);
      ocl::cl_mem d_r = rt.CreateBuffer(rt.ctx, ocl::CL_MEM_READ_ONLY, (size_t)R * 4, nullptr, &err);
      if (!d_b || !d_l || !d_r) {
        if (d_b) rt.ReleaseMemObject(d_b);
        if (d_l) rt.ReleaseMemObject(d_l);
        if (d_r) rt.ReleaseMemObject(d_r);
        stop("OpenCL tensor mode buffer allocation failed.");
      }

      for (int q = 0; q < k; ++q) {
        build_kron_f(facs, dims, 0, m, q, left_k, tmp_k);
        build_kron_f(facs, dims, m + 1, M, q, right_k, tmp_k);
        float max_l = 0.0f, sq_l = 0.0f, max_r = 0.0f, sq_r = 0.0f;
        for (float v : left_k)  { float a = std::abs(v); if (a > max_l) max_l = a; sq_l += v * v; }
        for (float v : right_k) { float a = std::abs(v); if (a > max_r) max_r = a; sq_r += v * v; }
        float maxx = max_l * max_r;
        float h_full = sq_l * sq_r;
        float* bq = facs[m].data() + (size_t)q * nm;
        if (maxx == 0.0f) { std::fill(bq, bq + nm, 0.0f); continue; }

        rt.EnqueueWriteBuffer(rt.queue, d_b, ocl::CL_FALSE, 0, (size_t)nm * 4, bq, 0, nullptr, nullptr);
        rt.EnqueueWriteBuffer(rt.queue, d_l, ocl::CL_FALSE, 0, (size_t)L * 4, left_k.data(), 0, nullptr, nullptr);
        rt.EnqueueWriteBuffer(rt.queue, d_r, ocl::CL_FALSE, 0, (size_t)R * 4, right_k.data(), 0, nullptr, nullptr);

        rt.SetKernelArg(cache.k_mode, 0, sizeof(cache.d_y), &cache.d_y);
        rt.SetKernelArg(cache.k_mode, 1, sizeof(cache.d_w), &cache.d_w);
        rt.SetKernelArg(cache.k_mode, 2, sizeof(cache.d_eta), &cache.d_eta);
        rt.SetKernelArg(cache.k_mode, 3, sizeof(d_b), &d_b);
        rt.SetKernelArg(cache.k_mode, 4, sizeof(d_l), &d_l);
        rt.SetKernelArg(cache.k_mode, 5, sizeof(d_r), &d_r);
        rt.SetKernelArg(cache.k_mode, 6, sizeof(int), &nm);
        rt.SetKernelArg(cache.k_mode, 7, sizeof(int), &L);
        rt.SetKernelArg(cache.k_mode, 8, sizeof(int), &R);
        rt.SetKernelArg(cache.k_mode, 9, sizeof(int), &fam);
        rt.SetKernelArg(cache.k_mode, 10, sizeof(int), &link);
        rt.SetKernelArg(cache.k_mode, 11, sizeof(float), &theta);
        rt.SetKernelArg(cache.k_mode, 12, sizeof(float), &lo_eta);
        rt.SetKernelArg(cache.k_mode, 13, sizeof(float), &hi_eta);
        rt.SetKernelArg(cache.k_mode, 14, sizeof(float), &price_f);
        rt.SetKernelArg(cache.k_mode, 15, sizeof(int), &pos_i);
        rt.SetKernelArg(cache.k_mode, 16, sizeof(float), &maxx);
        rt.SetKernelArg(cache.k_mode, 17, sizeof(float), &h_full);

        size_t lsz = 128, gsz = (size_t)nm * 128;
        rt.EnqueueNDRangeKernel(rt.queue, cache.k_mode, 1, nullptr, &gsz, &lsz, 0, nullptr, nullptr);
        rt.EnqueueReadBuffer(rt.queue, d_b, ocl::CL_TRUE, 0, (size_t)nm * 4, bq, 0, nullptr, nullptr);
      }

      rt.ReleaseMemObject(d_b);
      rt.ReleaseMemObject(d_l);
      rt.ReleaseMemObject(d_r);
    }
  }

  rt.EnqueueReadBuffer(rt.queue, cache.d_eta, ocl::CL_TRUE, 0, N * 4, feta.data(), 0, nullptr, nullptr);
  NumericVector eta_out(N);
  double* pe_out = eta_out.begin();
#ifdef _OPENMP
  #pragma omp parallel for schedule(static) if(N >= 65536)
#endif
  for (size_t i = 0; i < N; ++i) pe_out[i] = (double)feta[i];

  List facs_out(M);
  for (int m = 0; m < M; ++m) {
    NumericMatrix fm(dims[m], k);
    for (size_t i = 0; i < facs[m].size(); ++i) fm[i] = (double)facs[m][i];
    facs_out[m] = fm;
  }
  return List::create(Named("factors") = facs_out, Named("eta") = eta_out);
}
