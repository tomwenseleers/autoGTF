// ============================================================================
// opencl_tiny.h — Zero-Dependency Cross-Platform Runtime OpenCL 1.2 Loader
// ============================================================================
// Works on Windows (OpenCL.dll), Linux (libOpenCL.so.1 / libOpenCL.so), and
// macOS (/System/Library/Frameworks/OpenCL.framework/OpenCL) with ZERO compile-
// time OpenCL SDK, ZERO -lOpenCL link flags, ZERO nvcc/MSVC requirement, and
// transparent fallback to OpenMP CPU whenever no OpenCL GPU driver is present.
// ============================================================================
#ifndef AUTOGMF_OPENCL_TINY_H
#define AUTOGMF_OPENCL_TINY_H

#include <cstdint>
#include <cstddef>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <map>
#include <algorithm>

#ifdef _WIN32
  #ifndef NOMINMAX
    #define NOMINMAX
  #endif
  #include <windows.h>
  #define CL_API_CALL __stdcall
#else
  #include <dlfcn.h>
  #define CL_API_CALL
#endif

namespace ocl {

typedef int32_t  cl_int;
typedef uint32_t cl_uint;
typedef uint64_t cl_ulong;
typedef cl_uint  cl_bool;
typedef cl_ulong cl_bitfield;
typedef cl_bitfield cl_device_type;
typedef cl_uint  cl_platform_info;
typedef cl_uint  cl_device_info;
typedef cl_bitfield cl_command_queue_properties;
typedef cl_bitfield cl_mem_flags;
typedef cl_uint  cl_program_build_info;
typedef intptr_t cl_context_properties;

typedef struct _cl_platform_id*    cl_platform_id;
typedef struct _cl_device_id*      cl_device_id;
typedef struct _cl_context*        cl_context;
typedef struct _cl_command_queue*  cl_command_queue;
typedef struct _cl_mem*            cl_mem;
typedef struct _cl_program*        cl_program;
typedef struct _cl_kernel*         cl_kernel;
typedef struct _cl_event*          cl_event;

static constexpr cl_int  CL_SUCCESS = 0;
static constexpr cl_bool CL_TRUE    = 1;
static constexpr cl_bool CL_FALSE   = 0;

static constexpr cl_device_type CL_DEVICE_TYPE_GPU = (1ULL << 2);

static constexpr cl_platform_info CL_PLATFORM_VERSION = 0x0901;
static constexpr cl_platform_info CL_PLATFORM_NAME    = 0x0902;

static constexpr cl_device_info CL_DEVICE_MAX_COMPUTE_UNITS   = 0x1002;
static constexpr cl_device_info CL_DEVICE_MAX_WORK_GROUP_SIZE = 0x1004;
static constexpr cl_device_info CL_DEVICE_GLOBAL_MEM_SIZE     = 0x101F;
static constexpr cl_device_info CL_DEVICE_LOCAL_MEM_SIZE      = 0x1023;
static constexpr cl_device_info CL_DEVICE_NAME                = 0x102B;
static constexpr cl_device_info CL_DEVICE_VENDOR              = 0x102C;
static constexpr cl_device_info CL_DEVICE_EXTENSIONS          = 0x1030;

static constexpr cl_mem_flags CL_MEM_READ_WRITE     = (1ULL << 0);
static constexpr cl_mem_flags CL_MEM_WRITE_ONLY     = (1ULL << 1);
static constexpr cl_mem_flags CL_MEM_READ_ONLY      = (1ULL << 2);
static constexpr cl_mem_flags CL_MEM_COPY_HOST_PTR  = (1ULL << 5);

static constexpr cl_program_build_info CL_PROGRAM_BUILD_LOG = 0x1183;

typedef cl_int (CL_API_CALL *pfn_clGetPlatformIDs)(cl_uint, cl_platform_id*, cl_uint*);
typedef cl_int (CL_API_CALL *pfn_clGetPlatformInfo)(cl_platform_id, cl_platform_info, size_t, void*, size_t*);
typedef cl_int (CL_API_CALL *pfn_clGetDeviceIDs)(cl_platform_id, cl_device_type, cl_uint, cl_device_id*, cl_uint*);
typedef cl_int (CL_API_CALL *pfn_clGetDeviceInfo)(cl_device_id, cl_device_info, size_t, void*, size_t*);
typedef cl_context (CL_API_CALL *pfn_clCreateContext)(const cl_context_properties*, cl_uint, const cl_device_id*, void (CL_API_CALL *)(const char*, const void*, size_t, void*), void*, cl_int*);
typedef cl_command_queue (CL_API_CALL *pfn_clCreateCommandQueue)(cl_context, cl_device_id, cl_command_queue_properties, cl_int*);
typedef cl_mem (CL_API_CALL *pfn_clCreateBuffer)(cl_context, cl_mem_flags, size_t, void*, cl_int*);
typedef cl_int (CL_API_CALL *pfn_clEnqueueReadBuffer)(cl_command_queue, cl_mem, cl_bool, size_t, size_t, void*, cl_uint, const cl_event*, cl_event*);
typedef cl_int (CL_API_CALL *pfn_clEnqueueWriteBuffer)(cl_command_queue, cl_mem, cl_bool, size_t, size_t, const void*, cl_uint, const cl_event*, cl_event*);
typedef cl_int (CL_API_CALL *pfn_clEnqueueCopyBuffer)(cl_command_queue, cl_mem, cl_mem, size_t, size_t, size_t, cl_uint, const cl_event*, cl_event*);
typedef cl_program (CL_API_CALL *pfn_clCreateProgramWithSource)(cl_context, cl_uint, const char**, const size_t*, cl_int*);
typedef cl_int (CL_API_CALL *pfn_clBuildProgram)(cl_program, cl_uint, const cl_device_id*, const char*, void (CL_API_CALL *)(cl_program, void*), void*);
typedef cl_int (CL_API_CALL *pfn_clGetProgramBuildInfo)(cl_program, cl_device_id, cl_program_build_info, size_t, void*, size_t*);
typedef cl_kernel (CL_API_CALL *pfn_clCreateKernel)(cl_program, const char*, cl_int*);
typedef cl_int (CL_API_CALL *pfn_clSetKernelArg)(cl_kernel, cl_uint, size_t, const void*);
typedef cl_int (CL_API_CALL *pfn_clEnqueueNDRangeKernel)(cl_command_queue, cl_kernel, cl_uint, const size_t*, const size_t*, const size_t*, cl_uint, const cl_event*, cl_event*);
typedef cl_int (CL_API_CALL *pfn_clFinish)(cl_command_queue);
typedef cl_int (CL_API_CALL *pfn_clReleaseMemObject)(cl_mem);
typedef cl_int (CL_API_CALL *pfn_clReleaseKernel)(cl_kernel);
typedef cl_int (CL_API_CALL *pfn_clReleaseProgram)(cl_program);
typedef cl_int (CL_API_CALL *pfn_clReleaseCommandQueue)(cl_command_queue);
typedef cl_int (CL_API_CALL *pfn_clReleaseContext)(cl_context);

struct DeviceDesc {
  cl_platform_id plat = nullptr;
  cl_device_id   dev  = nullptr;
  std::string platform_name;
  std::string platform_version;
  std::string name;
  std::string vendor;
  cl_uint compute_units = 0;
  size_t  max_wg = 256;
  cl_ulong global_mem = 0;
  cl_ulong local_mem = 0;
  bool has_fp64 = false;
  int score = 0;
};

struct Runtime {
  bool probed = false;
  bool ok = false;
  std::string last_error;

#ifdef _WIN32
  HMODULE lib = nullptr;
#else
  void* lib = nullptr;
#endif

  pfn_clGetPlatformIDs           GetPlatformIDs = nullptr;
  pfn_clGetPlatformInfo          GetPlatformInfo = nullptr;
  pfn_clGetDeviceIDs             GetDeviceIDs = nullptr;
  pfn_clGetDeviceInfo            GetDeviceInfo = nullptr;
  pfn_clCreateContext            CreateContext = nullptr;
  pfn_clCreateCommandQueue       CreateCommandQueue = nullptr;
  pfn_clCreateBuffer             CreateBuffer = nullptr;
  pfn_clEnqueueReadBuffer        EnqueueReadBuffer = nullptr;
  pfn_clEnqueueWriteBuffer       EnqueueWriteBuffer = nullptr;
  pfn_clEnqueueCopyBuffer        EnqueueCopyBuffer = nullptr;
  pfn_clCreateProgramWithSource  CreateProgramWithSource = nullptr;
  pfn_clBuildProgram             BuildProgram = nullptr;
  pfn_clGetProgramBuildInfo      GetProgramBuildInfo = nullptr;
  pfn_clCreateKernel             CreateKernel = nullptr;
  pfn_clSetKernelArg             SetKernelArg = nullptr;
  pfn_clEnqueueNDRangeKernel     EnqueueNDRangeKernel = nullptr;
  pfn_clFinish                   Finish = nullptr;
  pfn_clReleaseMemObject         ReleaseMemObject = nullptr;
  pfn_clReleaseKernel            ReleaseKernel = nullptr;
  pfn_clReleaseProgram           ReleaseProgram = nullptr;
  pfn_clReleaseCommandQueue      ReleaseCommandQueue = nullptr;
  pfn_clReleaseContext           ReleaseContext = nullptr;

  std::vector<DeviceDesc> devices;
  int active_idx = -1;
  cl_context ctx = nullptr;
  cl_command_queue queue = nullptr;
  std::map<std::string, cl_program> programs;

  template<typename T>
  bool load_sym(T& fn, const char* name) {
#ifdef _WIN32
    fn = reinterpret_cast<T>(GetProcAddress(lib, name));
#else
    fn = reinterpret_cast<T>(dlsym(lib, name));
#endif
    return fn != nullptr;
  }

  static std::string to_lower(std::string s) {
    for (char& c : s) if (c >= 'A' && c <= 'Z') c = (char)(c - 'A' + 'a');
    return s;
  }

  bool init() {
    if (probed) return ok;
    probed = true;
    ok = false;

#ifdef _WIN32
    lib = LoadLibraryA("OpenCL.dll");
#elif defined(__APPLE__)
    lib = dlopen("/System/Library/Frameworks/OpenCL.framework/OpenCL", RTLD_LAZY);
#else
    {
      // Try standard Linux ICD loader first, then HPC / EasyBuild / CUDA paths
      // (e.g. VSC KU Leuven modules where EBROOTCUDA / CUDA_HOME provides libOpenCL.so.1)
      std::vector<std::string> candidates = {
        "libOpenCL.so.1",
        "libOpenCL.so",
        "/usr/lib64/libOpenCL.so.1",
        "/usr/lib/x86_64-linux-gnu/libOpenCL.so.1",
        "/usr/local/cuda/lib64/libOpenCL.so.1"
      };
      const char* env_vars[] = {"EBROOTCUDA", "CUDA_HOME", "CUDA_ROOT", "CUDA_PATH", "EBROOTOCL_MIN_ICD"};
      for (const char* ev : env_vars) {
        const char* val = std::getenv(ev);
        if (val && val[0] != '\0') {
          std::string base(val);
          candidates.push_back(base + "/lib64/libOpenCL.so.1");
          candidates.push_back(base + "/lib64/libOpenCL.so");
          candidates.push_back(base + "/lib/libOpenCL.so.1");
          candidates.push_back(base + "/lib/libOpenCL.so");
        }
      }
      for (const auto& path : candidates) {
        lib = dlopen(path.c_str(), RTLD_LAZY);
        if (lib) break;
      }
    }
#endif
    if (!lib) {
      last_error = "OpenCL runtime library not found on system.";
      return false;
    }

    bool syms_ok =
      load_sym(GetPlatformIDs, "clGetPlatformIDs") &&
      load_sym(GetPlatformInfo, "clGetPlatformInfo") &&
      load_sym(GetDeviceIDs, "clGetDeviceIDs") &&
      load_sym(GetDeviceInfo, "clGetDeviceInfo") &&
      load_sym(CreateContext, "clCreateContext") &&
      load_sym(CreateCommandQueue, "clCreateCommandQueue") &&
      load_sym(CreateBuffer, "clCreateBuffer") &&
      load_sym(EnqueueReadBuffer, "clEnqueueReadBuffer") &&
      load_sym(EnqueueWriteBuffer, "clEnqueueWriteBuffer") &&
      load_sym(EnqueueCopyBuffer, "clEnqueueCopyBuffer") &&
      load_sym(CreateProgramWithSource, "clCreateProgramWithSource") &&
      load_sym(BuildProgram, "clBuildProgram") &&
      load_sym(GetProgramBuildInfo, "clGetProgramBuildInfo") &&
      load_sym(CreateKernel, "clCreateKernel") &&
      load_sym(SetKernelArg, "clSetKernelArg") &&
      load_sym(EnqueueNDRangeKernel, "clEnqueueNDRangeKernel") &&
      load_sym(Finish, "clFinish") &&
      load_sym(ReleaseMemObject, "clReleaseMemObject") &&
      load_sym(ReleaseKernel, "clReleaseKernel") &&
      load_sym(ReleaseProgram, "clReleaseProgram") &&
      load_sym(ReleaseCommandQueue, "clReleaseCommandQueue") &&
      load_sym(ReleaseContext, "clReleaseContext");
    if (!syms_ok) {
      last_error = "OpenCL library loaded, but required OpenCL 1.2 symbols are missing.";
      return false;
    }

    cl_uint np = 0;
    if (GetPlatformIDs(0, nullptr, &np) != CL_SUCCESS || np == 0) {
      last_error = "No OpenCL platforms available.";
      return false;
    }
    std::vector<cl_platform_id> plats(np);
    GetPlatformIDs(np, plats.data(), nullptr);

    for (cl_uint i = 0; i < np; ++i) {
      char pname[256] = {0}, pver[256] = {0};
      GetPlatformInfo(plats[i], CL_PLATFORM_NAME, sizeof(pname) - 1, pname, nullptr);
      GetPlatformInfo(plats[i], CL_PLATFORM_VERSION, sizeof(pver) - 1, pver, nullptr);
      std::string pn_l = to_lower(pname);

      cl_uint nd = 0;
      if (GetDeviceIDs(plats[i], CL_DEVICE_TYPE_GPU, 0, nullptr, &nd) != CL_SUCCESS || nd == 0)
        continue;
      std::vector<cl_device_id> devs(nd);
      GetDeviceIDs(plats[i], CL_DEVICE_TYPE_GPU, nd, devs.data(), nullptr);

      for (cl_uint j = 0; j < nd; ++j) {
        DeviceDesc d;
        d.plat = plats[i];
        d.dev  = devs[j];
        d.platform_name = pname;
        d.platform_version = pver;
        char dname[256] = {0}, dvend[256] = {0}, dext[4096] = {0};
        GetDeviceInfo(devs[j], CL_DEVICE_NAME, sizeof(dname) - 1, dname, nullptr);
        GetDeviceInfo(devs[j], CL_DEVICE_VENDOR, sizeof(dvend) - 1, dvend, nullptr);
        GetDeviceInfo(devs[j], CL_DEVICE_MAX_COMPUTE_UNITS, sizeof(d.compute_units), &d.compute_units, nullptr);
        GetDeviceInfo(devs[j], CL_DEVICE_MAX_WORK_GROUP_SIZE, sizeof(d.max_wg), &d.max_wg, nullptr);
        GetDeviceInfo(devs[j], CL_DEVICE_GLOBAL_MEM_SIZE, sizeof(d.global_mem), &d.global_mem, nullptr);
        GetDeviceInfo(devs[j], CL_DEVICE_LOCAL_MEM_SIZE, sizeof(d.local_mem), &d.local_mem, nullptr);
        GetDeviceInfo(devs[j], CL_DEVICE_EXTENSIONS, sizeof(dext) - 1, dext, nullptr);
        d.name = dname;
        d.vendor = dvend;
        d.has_fp64 = (std::strstr(dext, "cl_khr_fp64") != nullptr);

        std::string vn_l = to_lower(d.vendor);
        bool is_wrapper = (pn_l.find("openclon12") != std::string::npos ||
                           pn_l.find("pocl") != std::string::npos ||
                           vn_l.find("microsoft") != std::string::npos);
        int sc = (int)d.compute_units;
        if (!is_wrapper) {
          sc += 10000;
          if (vn_l.find("nvidia") != std::string::npos) sc += 5000;
          else if (vn_l.find("amd") != std::string::npos || vn_l.find("advanced micro") != std::string::npos) sc += 4000;
          else if (vn_l.find("apple") != std::string::npos) sc += 4500;
          else if (vn_l.find("intel") != std::string::npos) sc += 1000;
        }
        if (d.has_fp64) sc += 500;
        d.score = sc;
        devices.push_back(d);
      }
    }

    if (devices.empty()) {
      last_error = "No OpenCL GPU devices detected.";
      return false;
    }

    std::sort(devices.begin(), devices.end(),
              [](const DeviceDesc& a, const DeviceDesc& b) { return a.score > b.score; });

    for (size_t idx = 0; idx < devices.size(); ++idx) {
      cl_int err = CL_SUCCESS;
      cl_context c = CreateContext(nullptr, 1, &devices[idx].dev, nullptr, nullptr, &err);
      if (err != CL_SUCCESS || !c) continue;
      cl_command_queue q = CreateCommandQueue(c, devices[idx].dev, 0, &err);
      if (err != CL_SUCCESS || !q) { ReleaseContext(c); continue; }
      ctx = c;
      queue = q;
      active_idx = (int)idx;
      ok = true;
      last_error.clear();
      return true;
    }

    last_error = "Found OpenCL GPU(s) but failed to create OpenCL context/queue.";
    return false;
  }

  cl_program get_or_build_program(const std::string& key, const char* source,
                                  const char* build_opts = "-cl-mad-enable -cl-fast-relaxed-math") {
    auto it = programs.find(key);
    if (it != programs.end()) return it->second;
    cl_int err = CL_SUCCESS;
    size_t len = std::strlen(source);
    cl_program prog = CreateProgramWithSource(ctx, 1, &source, &len, &err);
    if (err != CL_SUCCESS || !prog) {
      last_error = "clCreateProgramWithSource failed.";
      return nullptr;
    }
    err = BuildProgram(prog, 1, &devices[active_idx].dev, build_opts, nullptr, nullptr);
    if (err != CL_SUCCESS) {
      size_t log_sz = 0;
      GetProgramBuildInfo(prog, devices[active_idx].dev, CL_PROGRAM_BUILD_LOG, 0, nullptr, &log_sz);
      std::string log_s(log_sz + 1, '\0');
      if (log_sz > 0)
        GetProgramBuildInfo(prog, devices[active_idx].dev, CL_PROGRAM_BUILD_LOG, log_sz, &log_s[0], nullptr);
      last_error = "OpenCL JIT build failed: " + log_s;
      ReleaseProgram(prog);
      return nullptr;
    }
    programs[key] = prog;
    return prog;
  }

  static Runtime& instance() {
    static Runtime rt;
    return rt;
  }
};

} // namespace ocl

#endif // AUTOGMF_OPENCL_TINY_H
