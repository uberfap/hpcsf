#include "ecm_gpu.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <windows.h>

/* --------------------------------------------------------------------------
 * Minimal OpenCL 1.2 dynamic-loading ABI (zero external headers/libs needed)
 * -------------------------------------------------------------------------- */
typedef int32_t  cl_int;
typedef uint32_t cl_uint;
typedef uint64_t cl_ulong;
typedef uint64_t cl_bitfield;
typedef cl_bitfield cl_device_type;
typedef cl_bitfield cl_mem_flags;
typedef cl_bitfield cl_command_queue_properties;
typedef cl_uint cl_platform_info;
typedef cl_uint cl_device_info;
typedef cl_uint cl_program_build_info;
typedef cl_uint cl_bool;

typedef struct _cl_platform_id   *cl_platform_id;
typedef struct _cl_device_id     *cl_device_id;
typedef struct _cl_context       *cl_context;
typedef struct _cl_command_queue *cl_command_queue;
typedef struct _cl_mem           *cl_mem;
typedef struct _cl_program       *cl_program;
typedef struct _cl_kernel        *cl_kernel;
typedef struct _cl_event         *cl_event;

#define CL_SUCCESS 0
#define CL_TRUE 1
#define CL_DEVICE_TYPE_GPU (1ULL << 2)
#define CL_DEVICE_TYPE_ALL 0xFFFFFFFFULL
#define CL_DEVICE_NAME 0x102B
#define CL_DEVICE_VENDOR 0x102C
#define CL_DEVICE_MAX_COMPUTE_UNITS 0x1002
#define CL_DEVICE_GLOBAL_MEM_SIZE 0x101F
#define CL_MEM_READ_ONLY  (1ULL << 2)
#define CL_MEM_WRITE_ONLY (1ULL << 1)
#define CL_MEM_COPY_HOST_PTR (1ULL << 5)
#define CL_PROGRAM_BUILD_LOG 0x1183

#define CL_CALL __stdcall

typedef cl_int (CL_CALL *pfn_clGetPlatformIDs)(cl_uint, cl_platform_id *, cl_uint *);
typedef cl_int (CL_CALL *pfn_clGetDeviceIDs)(cl_platform_id, cl_device_type, cl_uint, cl_device_id *, cl_uint *);
typedef cl_int (CL_CALL *pfn_clGetDeviceInfo)(cl_device_id, cl_device_info, size_t, void *, size_t *);
typedef cl_context (CL_CALL *pfn_clCreateContext)(const intptr_t *, cl_uint, const cl_device_id *, void (CL_CALL *)(const char *, const void *, size_t, void *), void *, cl_int *);
typedef cl_command_queue (CL_CALL *pfn_clCreateCommandQueue)(cl_context, cl_device_id, cl_command_queue_properties, cl_int *);
typedef cl_program (CL_CALL *pfn_clCreateProgramWithSource)(cl_context, cl_uint, const char **, const size_t *, cl_int *);
typedef cl_int (CL_CALL *pfn_clBuildProgram)(cl_program, cl_uint, const cl_device_id *, const char *, void (CL_CALL *)(cl_program, void *), void *);
typedef cl_int (CL_CALL *pfn_clGetProgramBuildInfo)(cl_program, cl_device_id, cl_program_build_info, size_t, void *, size_t *);
typedef cl_kernel (CL_CALL *pfn_clCreateKernel)(cl_program, const char *, cl_int *);
typedef cl_mem (CL_CALL *pfn_clCreateBuffer)(cl_context, cl_mem_flags, size_t, void *, cl_int *);
typedef cl_int (CL_CALL *pfn_clSetKernelArg)(cl_kernel, cl_uint, size_t, const void *);
typedef cl_int (CL_CALL *pfn_clEnqueueNDRangeKernel)(cl_command_queue, cl_kernel, cl_uint, const size_t *, const size_t *, const size_t *, cl_uint, const cl_event *, cl_event *);
typedef cl_int (CL_CALL *pfn_clEnqueueReadBuffer)(cl_command_queue, cl_mem, cl_bool, size_t, size_t, void *, cl_uint, const cl_event *, cl_event *);
typedef cl_int (CL_CALL *pfn_clFinish)(cl_command_queue);
typedef cl_int (CL_CALL *pfn_clReleaseMemObject)(cl_mem);
typedef cl_int (CL_CALL *pfn_clReleaseKernel)(cl_kernel);
typedef cl_int (CL_CALL *pfn_clReleaseProgram)(cl_program);
typedef cl_int (CL_CALL *pfn_clReleaseCommandQueue)(cl_command_queue);
typedef cl_int (CL_CALL *pfn_clReleaseContext)(cl_context);

typedef struct {
    HMODULE lib;
    bool loaded;
    pfn_clGetPlatformIDs         clGetPlatformIDs;
    pfn_clGetDeviceIDs           clGetDeviceIDs;
    pfn_clGetDeviceInfo          clGetDeviceInfo;
    pfn_clCreateContext          clCreateContext;
    pfn_clCreateCommandQueue     clCreateCommandQueue;
    pfn_clCreateProgramWithSource clCreateProgramWithSource;
    pfn_clBuildProgram           clBuildProgram;
    pfn_clGetProgramBuildInfo    clGetProgramBuildInfo;
    pfn_clCreateKernel           clCreateKernel;
    pfn_clCreateBuffer           clCreateBuffer;
    pfn_clSetKernelArg           clSetKernelArg;
    pfn_clEnqueueNDRangeKernel   clEnqueueNDRangeKernel;
    pfn_clEnqueueReadBuffer      clEnqueueReadBuffer;
    pfn_clFinish                 clFinish;
    pfn_clReleaseMemObject       clReleaseMemObject;
    pfn_clReleaseKernel          clReleaseKernel;
    pfn_clReleaseProgram         clReleaseProgram;
    pfn_clReleaseCommandQueue    clReleaseCommandQueue;
    pfn_clReleaseContext         clReleaseContext;
} ClApi;

static ClApi g_cl;

static bool _hpcsf_load_opencl(void) {
    if (g_cl.loaded) return g_cl.lib != NULL;
    g_cl.loaded = true;
    HMODULE lib = LoadLibraryA("OpenCL.dll");
    if (!lib) return false;

#define LOAD_SYM(name) do { \
    g_cl.name = (pfn_##name)GetProcAddress(lib, #name); \
    if (!g_cl.name) { FreeLibrary(lib); return false; } \
} while (0)

    LOAD_SYM(clGetPlatformIDs);
    LOAD_SYM(clGetDeviceIDs);
    LOAD_SYM(clGetDeviceInfo);
    LOAD_SYM(clCreateContext);
    LOAD_SYM(clCreateCommandQueue);
    LOAD_SYM(clCreateProgramWithSource);
    LOAD_SYM(clBuildProgram);
    LOAD_SYM(clGetProgramBuildInfo);
    LOAD_SYM(clCreateKernel);
    LOAD_SYM(clCreateBuffer);
    LOAD_SYM(clSetKernelArg);
    LOAD_SYM(clEnqueueNDRangeKernel);
    LOAD_SYM(clEnqueueReadBuffer);
    LOAD_SYM(clFinish);
    LOAD_SYM(clReleaseMemObject);
    LOAD_SYM(clReleaseKernel);
    LOAD_SYM(clReleaseProgram);
    LOAD_SYM(clReleaseCommandQueue);
    LOAD_SYM(clReleaseContext);
#undef LOAD_SYM

    g_cl.lib = lib;
    return true;
}

static bool _hpcsf_pick_gpu_device(cl_device_id *dev_out, hpcsf_gpu_info *info_out) {
    if (!_hpcsf_load_opencl()) return false;
    cl_uint nplat = 0;
    if (g_cl.clGetPlatformIDs(0, NULL, &nplat) != CL_SUCCESS || nplat == 0) return false;
    cl_platform_id plats[16];
    if (nplat > 16) nplat = 16;
    if (g_cl.clGetPlatformIDs(nplat, plats, NULL) != CL_SUCCESS) return false;

    for (cl_uint i = 0; i < nplat; i++) {
        cl_device_id dev = NULL;
        cl_uint ndev = 0;
        if (g_cl.clGetDeviceIDs(plats[i], CL_DEVICE_TYPE_GPU, 1, &dev, &ndev) == CL_SUCCESS && ndev > 0) {
            if (dev_out) *dev_out = dev;
            if (info_out) {
                memset(info_out, 0, sizeof(*info_out));
                info_out->available = true;
                g_cl.clGetDeviceInfo(dev, CL_DEVICE_NAME, sizeof(info_out->device_name), info_out->device_name, NULL);
                g_cl.clGetDeviceInfo(dev, CL_DEVICE_VENDOR, sizeof(info_out->vendor_name), info_out->vendor_name, NULL);
                g_cl.clGetDeviceInfo(dev, CL_DEVICE_MAX_COMPUTE_UNITS, sizeof(info_out->compute_units), &info_out->compute_units, NULL);
                cl_ulong mem = 0;
                g_cl.clGetDeviceInfo(dev, CL_DEVICE_GLOBAL_MEM_SIZE, sizeof(mem), &mem, NULL);
                info_out->global_mem_mb = (uint64_t)(mem / (1024ULL * 1024ULL));
            }
            return true;
        }
    }
    return false;
}

bool hpcsf_ecm_gpu_probe(hpcsf_gpu_info *info) {
    if (info) memset(info, 0, sizeof(*info));
    return _hpcsf_pick_gpu_device(NULL, info);
}

/* --------------------------------------------------------------------------
 * OpenCL C kernel: 32-bit-limb CIOS Montgomery ECM Stage 1 (inversion-free)
 * Compiled with -DNLIMBS=8 (256-bit) or -DNLIMBS=16 (512-bit)
 * -------------------------------------------------------------------------- */
static const char *g_ecm_kernel_src =
"#ifndef NLIMBS\n"
"#define NLIMBS 8\n"
"#endif\n"
"\n"
"typedef struct { uint d[NLIMBS]; } bn_t;\n"
"typedef struct { bn_t x; bn_t z; } pt_t;\n"
"\n"
"inline int bn_ge(const bn_t *a, const bn_t *b) {\n"
"    for (int i = NLIMBS - 1; i >= 0; i--) {\n"
"        if (a->d[i] != b->d[i]) return a->d[i] > b->d[i];\n"
"    }\n"
"    return 1;\n"
"}\n"
"\n"
"inline void hpcsf_mont_add(bn_t *out, const bn_t *a, const bn_t *b, const bn_t *mod) {\n"
"    ulong carry = 0;\n"
"    bn_t s;\n"
"    for (int i = 0; i < NLIMBS; i++) {\n"
"        ulong v = (ulong)a->d[i] + (ulong)b->d[i] + carry;\n"
"        s.d[i] = (uint)v;\n"
"        carry = v >> 32;\n"
"    }\n"
"    if (carry || bn_ge(&s, mod)) {\n"
"        long borrow = 0;\n"
"        for (int i = 0; i < NLIMBS; i++) {\n"
"            long v = (long)(ulong)s.d[i] - (long)(ulong)mod->d[i] + borrow;\n"
"            out->d[i] = (uint)v;\n"
"            borrow = v >> 32;\n"
"        }\n"
"    } else {\n"
"        *out = s;\n"
"    }\n"
"}\n"
"\n"
"inline void hpcsf_mont_sub(bn_t *out, const bn_t *a, const bn_t *b, const bn_t *mod) {\n"
"    long borrow = 0;\n"
"    bn_t d;\n"
"    for (int i = 0; i < NLIMBS; i++) {\n"
"        long v = (long)(ulong)a->d[i] - (long)(ulong)b->d[i] + borrow;\n"
"        d.d[i] = (uint)v;\n"
"        borrow = v >> 32;\n"
"    }\n"
"    if (borrow) {\n"
"        ulong carry = 0;\n"
"        for (int i = 0; i < NLIMBS; i++) {\n"
"            ulong v = (ulong)d.d[i] + (ulong)mod->d[i] + carry;\n"
"            out->d[i] = (uint)v;\n"
"            carry = v >> 32;\n"
"        }\n"
"    } else {\n"
"        *out = d;\n"
"    }\n"
"}\n"
"\n"
"inline void hpcsf_mont_mul(bn_t *out, const bn_t *a, const bn_t *b, const bn_t *mod, uint n0inv) {\n"
"    uint t[NLIMBS + 2];\n"
"    for (int i = 0; i < NLIMBS + 2; i++) t[i] = 0;\n"
"    for (int i = 0; i < NLIMBS; i++) {\n"
"        ulong carry = 0;\n"
"        ulong ai = (ulong)a->d[i];\n"
"        for (int j = 0; j < NLIMBS; j++) {\n"
"            ulong v = (ulong)t[j] + ai * (ulong)b->d[j] + carry;\n"
"            t[j] = (uint)v;\n"
"            carry = v >> 32;\n"
"        }\n"
"        ulong top = (ulong)t[NLIMBS] + carry;\n"
"        t[NLIMBS] = (uint)top;\n"
"        t[NLIMBS + 1] += (uint)(top >> 32);\n"
"\n"
"        uint m = t[0] * n0inv;\n"
"        ulong ml = (ulong)m;\n"
"        ulong v0 = (ulong)t[0] + ml * (ulong)mod->d[0];\n"
"        carry = v0 >> 32;\n"
"        for (int j = 1; j < NLIMBS; j++) {\n"
"            ulong v = (ulong)t[j] + ml * (ulong)mod->d[j] + carry;\n"
"            t[j - 1] = (uint)v;\n"
"            carry = v >> 32;\n"
"        }\n"
"        ulong f = (ulong)t[NLIMBS] + carry;\n"
"        t[NLIMBS - 1] = (uint)f;\n"
"        t[NLIMBS] = t[NLIMBS + 1] + (uint)(f >> 32);\n"
"        t[NLIMBS + 1] = 0;\n"
"    }\n"
"    bn_t r;\n"
"    for (int i = 0; i < NLIMBS; i++) r.d[i] = t[i];\n"
"    if (t[NLIMBS] || bn_ge(&r, mod)) {\n"
"        long borrow = 0;\n"
"        for (int i = 0; i < NLIMBS; i++) {\n"
"            long v = (long)(ulong)r.d[i] - (long)(ulong)mod->d[i] + borrow;\n"
"            out->d[i] = (uint)v;\n"
"            borrow = v >> 32;\n"
"        }\n"
"    } else {\n"
"        *out = r;\n"
"    }\n"
"}\n"
"\n"
"inline void ec_dbl_proj(pt_t *out, const pt_t *p, const bn_t *anum, const bn_t *aden, const bn_t *mod, uint n0inv) {\n"
"    bn_t t1, t2, u, v, d;\n"
"    hpcsf_mont_add(&t1, &p->x, &p->z, mod);\n"
"    hpcsf_mont_sub(&t2, &p->x, &p->z, mod);\n"
"    hpcsf_mont_mul(&u, &t1, &t1, mod, n0inv);\n"
"    hpcsf_mont_mul(&v, &t2, &t2, mod, n0inv);\n"
"    hpcsf_mont_sub(&d, &u, &v, mod);\n"
"    hpcsf_mont_mul(&t1, &u, &v, mod, n0inv);\n"
"    hpcsf_mont_mul(&out->x, &t1, aden, mod, n0inv);\n"
"    hpcsf_mont_mul(&t1, aden, &v, mod, n0inv);\n"
"    hpcsf_mont_mul(&t2, anum, &d, mod, n0inv);\n"
"    hpcsf_mont_add(&u, &t1, &t2, mod);\n"
"    hpcsf_mont_mul(&out->z, &d, &u, mod, n0inv);\n"
"}\n"
"\n"
"inline void ec_add_proj(pt_t *out, const pt_t *p, const pt_t *q, const pt_t *diff, const bn_t *mod, uint n0inv) {\n"
"    bn_t t1, t2, u, v, ap, am, ap2, am2;\n"
"    hpcsf_mont_sub(&t1, &p->x, &p->z, mod);\n"
"    hpcsf_mont_add(&t2, &q->x, &q->z, mod);\n"
"    hpcsf_mont_mul(&u, &t1, &t2, mod, n0inv);\n"
"    hpcsf_mont_add(&t1, &p->x, &p->z, mod);\n"
"    hpcsf_mont_sub(&t2, &q->x, &q->z, mod);\n"
"    hpcsf_mont_mul(&v, &t1, &t2, mod, n0inv);\n"
"    hpcsf_mont_add(&ap, &u, &v, mod);\n"
"    hpcsf_mont_sub(&am, &u, &v, mod);\n"
"    hpcsf_mont_mul(&ap2, &ap, &ap, mod, n0inv);\n"
"    hpcsf_mont_mul(&am2, &am, &am, mod, n0inv);\n"
"    bn_t dx = diff->x, dz = diff->z;\n"
"    hpcsf_mont_mul(&out->x, &dz, &ap2, mod, n0inv);\n"
"    hpcsf_mont_mul(&out->z, &dx, &am2, mod, n0inv);\n"
"}\n"
"\n"
"inline void ec_mul_u32(pt_t *q, uint k, const bn_t *anum, const bn_t *aden, const bn_t *mod, uint n0inv) {\n"
"    if (k <= 1) return;\n"
"    if (k == 2) { pt_t r; ec_dbl_proj(&r, q, anum, aden, mod, n0inv); *q = r; return; }\n"
"    pt_t p = *q;\n"
"    pt_t r0 = p;\n"
"    pt_t r1; ec_dbl_proj(&r1, &p, anum, aden, mod, n0inv);\n"
"    int top = 31 - clz(k);\n"
"    for (int i = top - 1; i >= 0; i--) {\n"
"        pt_t t;\n"
"        if ((k >> i) & 1u) {\n"
"            ec_add_proj(&t, &r0, &r1, &p, mod, n0inv); r0 = t;\n"
"            ec_dbl_proj(&t, &r1, anum, aden, mod, n0inv); r1 = t;\n"
"        } else {\n"
"            ec_add_proj(&t, &r0, &r1, &p, mod, n0inv); r1 = t;\n"
"            ec_dbl_proj(&t, &r0, anum, aden, mod, n0inv); r0 = t;\n"
"        }\n"
"    }\n"
"    *q = r0;\n"
"}\n"
"\n"
"inline void mont_from_u32(bn_t *out, uint v, const bn_t *r2, const bn_t *mod, uint n0inv) {\n"
"    bn_t a;\n"
"    a.d[0] = v;\n"
"    for (int i = 1; i < NLIMBS; i++) a.d[i] = 0;\n"
"    hpcsf_mont_mul(out, &a, r2, mod, n0inv);\n"
"}\n"
"\n"
"__kernel void ecm_stage1(\n"
"    __global const uint *mod_in,\n"
"    __global const uint *r2_in,\n"
"    uint n0inv,\n"
"    __global const uint *pks,\n"
"    uint num_pks,\n"
"    ulong base_sigma,\n"
"    uint num_curves,\n"
"    __global uint *z_out)\n"
"{\n"
"    uint gid = get_global_id(0);\n"
"    if (gid >= num_curves) return;\n"
"    bn_t mod, r2;\n"
"    for (int i = 0; i < NLIMBS; i++) {\n"
"        mod.d[i] = mod_in[i];\n"
"        r2.d[i]  = r2_in[i];\n"
"    }\n"
"    ulong sig64 = base_sigma + (ulong)gid * 0x9E37u + 6u;\n"
"    bn_t sig_raw;\n"
"    sig_raw.d[0] = (uint)(sig64 & 0xFFFFFFFFu);\n"
"    sig_raw.d[1] = (uint)(sig64 >> 32);\n"
"    for (int i = 2; i < NLIMBS; i++) sig_raw.d[i] = 0;\n"
"    bn_t sig; hpcsf_mont_mul(&sig, &sig_raw, &r2, &mod, n0inv);\n"
"    bn_t c3, c4, c5, c16;\n"
"    mont_from_u32(&c3, 3u, &r2, &mod, n0inv);\n"
"    mont_from_u32(&c4, 4u, &r2, &mod, n0inv);\n"
"    mont_from_u32(&c5, 5u, &r2, &mod, n0inv);\n"
"    mont_from_u32(&c16, 16u, &r2, &mod, n0inv);\n"
"    bn_t t1, u, v, u3, v3, vmu, vmu3, upv, anum, aden;\n"
"    hpcsf_mont_mul(&t1, &sig, &sig, &mod, n0inv);\n"
"    hpcsf_mont_sub(&u, &t1, &c5, &mod);\n"
"    hpcsf_mont_mul(&v, &c4, &sig, &mod, n0inv);\n"
"    hpcsf_mont_mul(&t1, &u, &u, &mod, n0inv);\n"
"    hpcsf_mont_mul(&u3, &t1, &u, &mod, n0inv);\n"
"    hpcsf_mont_mul(&t1, &v, &v, &mod, n0inv);\n"
"    hpcsf_mont_mul(&v3, &t1, &v, &mod, n0inv);\n"
"    hpcsf_mont_sub(&vmu, &v, &u, &mod);\n"
"    hpcsf_mont_mul(&t1, &vmu, &vmu, &mod, n0inv);\n"
"    hpcsf_mont_mul(&vmu3, &t1, &vmu, &mod, n0inv);\n"
"    hpcsf_mont_mul(&t1, &c3, &u, &mod, n0inv);\n"
"    hpcsf_mont_add(&upv, &t1, &v, &mod);\n"
"    hpcsf_mont_mul(&anum, &vmu3, &upv, &mod, n0inv);\n"
"    hpcsf_mont_mul(&t1, &u3, &v, &mod, n0inv);\n"
"    hpcsf_mont_mul(&aden, &c16, &t1, &mod, n0inv);\n"
"    pt_t q;\n"
"    q.x = u3;\n"
"    q.z = v3;\n"
"    for (uint i = 0; i < num_pks; i++) {\n"
"        ec_mul_u32(&q, pks[i], &anum, &aden, &mod, n0inv);\n"
"    }\n"
"    for (int i = 0; i < NLIMBS; i++) {\n"
"        z_out[(size_t)gid * NLIMBS + i] = q.z.d[i];\n"
"    }\n"
"}\n";

static uint32_t _hpcsf_inv_mod_2_32(uint32_t a) {
    uint32_t x = a;
    x *= 2u - a * x;
    x *= 2u - a * x;
    x *= 2u - a * x;
    x *= 2u - a * x;
    x *= 2u - a * x;
    return x;
}

bool hpcsf_factor_ecm_gpu(hpcsf_value *factor, const hpcsf_value *n, const hpcsf_prime_table *pt,
                    uint32_t B1, uint32_t num_curves, uint64_t seed,
                    bool *gpu_ran, uint32_t *curves_done_out, bool verbose) {
    if (gpu_ran) *gpu_ran = false;
    if (curves_done_out) *curves_done_out = 0;

    int bits = hpcsf_bitlen(n);
    if (bits > 512 || hpcsf_is_even(n)) return false;
    int nlimbs32 = (bits <= 256) ? 8 : 16;

    cl_device_id dev = NULL;
    hpcsf_gpu_info info;
    if (!_hpcsf_pick_gpu_device(&dev, &info)) return false;

    /* Prepare Montgomery constants for R = 2^(32 * nlimbs32) */
    uint32_t mod32[16] = {0};
    for (int i = 0; i < n->n && (i * 2) < nlimbs32; i++) {
        mod32[i * 2] = (uint32_t)(n->d[i] & 0xFFFFFFFFULL);
        if (i * 2 + 1 < nlimbs32) mod32[i * 2 + 1] = (uint32_t)(n->d[i] >> 32);
    }
    uint32_t n0inv = (uint32_t)(0u - _hpcsf_inv_mod_2_32(mod32[0]));

    hpcsf_value r_bg, one_bg, r2_bg;
    hpcsf_zero(&r_bg);
    hpcsf_set_bit(&r_bg, nlimbs32 * 32);
    hpcsf_mod(&one_bg, &r_bg, n);
    hpcsf_mulmod(&r2_bg, &one_bg, &one_bg, n);

    uint32_t r2_32[16] = {0};
    for (int i = 0; i < r2_bg.n && (i * 2) < nlimbs32; i++) {
        r2_32[i * 2] = (uint32_t)(r2_bg.d[i] & 0xFFFFFFFFULL);
        if (i * 2 + 1 < nlimbs32) r2_32[i * 2 + 1] = (uint32_t)(r2_bg.d[i] >> 32);
    }

    /* Precompute prime powers <= B1 */
    uint32_t *pks = (uint32_t *)malloc(pt->count * sizeof(uint32_t));
    if (!pks) return false;
    uint32_t num_pks = 0;
    for (size_t i = 0; i < pt->count; i++) {
        uint32_t p = pt->primes[i];
        if (p > B1) break;
        uint64_t pk = p;
        while (pk <= B1 / p) pk *= p;
        if (pk <= 0xFFFFFFFFULL) pks[num_pks++] = (uint32_t)pk;
    }

    cl_int err = 0;
    cl_context ctx = g_cl.clCreateContext(NULL, 1, &dev, NULL, NULL, &err);
    if (!ctx || err != CL_SUCCESS) { free(pks); return false; }

    cl_command_queue queue = g_cl.clCreateCommandQueue(ctx, dev, 0, &err);
    if (!queue || err != CL_SUCCESS) {
        g_cl.clReleaseContext(ctx); free(pks); return false;
    }

    size_t src_len = strlen(g_ecm_kernel_src);
    cl_program prog = g_cl.clCreateProgramWithSource(ctx, 1, &g_ecm_kernel_src, &src_len, &err);
    if (!prog || err != CL_SUCCESS) {
        g_cl.clReleaseCommandQueue(queue); g_cl.clReleaseContext(ctx); free(pks); return false;
    }

    char opts[64];
    snprintf(opts, sizeof(opts), "-DNLIMBS=%d -cl-mad-enable", nlimbs32);
    err = g_cl.clBuildProgram(prog, 1, &dev, opts, NULL, NULL);
    if (err != CL_SUCCESS) {
        if (verbose) {
            char logbuf[4096];
            size_t lsz = 0;
            g_cl.clGetProgramBuildInfo(prog, dev, CL_PROGRAM_BUILD_LOG, sizeof(logbuf), logbuf, &lsz);
            fprintf(stderr, "[GPU] OpenCL build failed (%d): %.*s\n", err, (int)lsz, logbuf);
        }
        g_cl.clReleaseProgram(prog); g_cl.clReleaseCommandQueue(queue); g_cl.clReleaseContext(ctx);
        free(pks);
        return false;
    }

    cl_kernel kern = g_cl.clCreateKernel(prog, "ecm_stage1", &err);
    if (!kern || err != CL_SUCCESS) {
        g_cl.clReleaseProgram(prog); g_cl.clReleaseCommandQueue(queue); g_cl.clReleaseContext(ctx);
        free(pks);
        return false;
    }

    if (num_curves == 0) num_curves = 1024;
    size_t z_bytes = (size_t)num_curves * (size_t)nlimbs32 * sizeof(uint32_t);
    uint32_t *z_host = (uint32_t *)malloc(z_bytes);
    if (!z_host) {
        g_cl.clReleaseKernel(kern); g_cl.clReleaseProgram(prog);
        g_cl.clReleaseCommandQueue(queue); g_cl.clReleaseContext(ctx);
        free(pks);
        return false;
    }

    cl_mem b_mod = g_cl.clCreateBuffer(ctx, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, (size_t)nlimbs32 * sizeof(uint32_t), mod32, &err);
    cl_mem b_r2  = g_cl.clCreateBuffer(ctx, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, (size_t)nlimbs32 * sizeof(uint32_t), r2_32, &err);
    cl_mem b_pks = g_cl.clCreateBuffer(ctx, CL_MEM_READ_ONLY | CL_MEM_COPY_HOST_PTR, (size_t)num_pks * sizeof(uint32_t), pks, &err);
    cl_mem b_z   = g_cl.clCreateBuffer(ctx, CL_MEM_WRITE_ONLY, z_bytes, NULL, &err);

    if (!b_mod || !b_r2 || !b_pks || !b_z) {
        if (b_mod) g_cl.clReleaseMemObject(b_mod);
        if (b_r2)  g_cl.clReleaseMemObject(b_r2);
        if (b_pks) g_cl.clReleaseMemObject(b_pks);
        if (b_z)   g_cl.clReleaseMemObject(b_z);
        free(z_host);
        g_cl.clReleaseKernel(kern); g_cl.clReleaseProgram(prog);
        g_cl.clReleaseCommandQueue(queue); g_cl.clReleaseContext(ctx);
        free(pks);
        return false;
    }

    cl_ulong base_sigma = (cl_ulong)(seed ? seed : 0x12345678ULL);
    g_cl.clSetKernelArg(kern, 0, sizeof(cl_mem), &b_mod);
    g_cl.clSetKernelArg(kern, 1, sizeof(cl_mem), &b_r2);
    g_cl.clSetKernelArg(kern, 2, sizeof(uint32_t), &n0inv);
    g_cl.clSetKernelArg(kern, 3, sizeof(cl_mem), &b_pks);
    g_cl.clSetKernelArg(kern, 4, sizeof(uint32_t), &num_pks);
    g_cl.clSetKernelArg(kern, 5, sizeof(cl_ulong), &base_sigma);
    g_cl.clSetKernelArg(kern, 6, sizeof(uint32_t), &num_curves);
    g_cl.clSetKernelArg(kern, 7, sizeof(cl_mem), &b_z);

    size_t local_sz = 64;
    size_t global_sz = ((size_t)num_curves + local_sz - 1) / local_sz * local_sz;
    if (verbose) {
        printf("[GPU] Launching %u ECM Stage-1 curves (B1=%u, %d-bit kernel) on %s\n",
               num_curves, B1, nlimbs32 * 32, info.device_name);
    }

    err = g_cl.clEnqueueNDRangeKernel(queue, kern, 1, NULL, &global_sz, &local_sz, 0, NULL, NULL);
    bool found = false;
    if (err == CL_SUCCESS) {
        err = g_cl.clEnqueueReadBuffer(queue, b_z, CL_TRUE, 0, z_bytes, z_host, 0, NULL, NULL);
        if (err == CL_SUCCESS) {
            if (gpu_ran) *gpu_ran = true;
            if (curves_done_out) *curves_done_out = num_curves;
            hpcsf_value z_bg, g;
            for (uint32_t c = 0; c < num_curves; c++) {
                hpcsf_zero(&z_bg);
                const uint32_t *zp = z_host + (size_t)c * (size_t)nlimbs32;
                for (int i = 0; i < nlimbs32 / 2; i++) {
                    z_bg.d[i] = (uint64_t)zp[i * 2] | ((uint64_t)zp[i * 2 + 1] << 32);
                }
                z_bg.n = nlimbs32 / 2;
                hpcsf_norm(&z_bg);
                hpcsf_gcd(&g, &z_bg, n);
                if (hpcsf_cmp_u64(&g, 1) > 0 && hpcsf_cmp(&g, n) < 0) {
                    hpcsf_copy(factor, &g);
                    found = true;
                    break;
                }
            }
        }
    }

    g_cl.clReleaseMemObject(b_mod);
    g_cl.clReleaseMemObject(b_r2);
    g_cl.clReleaseMemObject(b_pks);
    g_cl.clReleaseMemObject(b_z);
    free(z_host);
    g_cl.clReleaseKernel(kern);
    g_cl.clReleaseProgram(prog);
    g_cl.clReleaseCommandQueue(queue);
    g_cl.clReleaseContext(ctx);
    free(pks);
    return found;
}
