#ifndef PF_ECM_GPU_H
#define PF_ECM_GPU_H

#include "modmath.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    bool available;
    char device_name[128];
    char vendor_name[64];
    uint32_t compute_units;
    uint64_t global_mem_mb;
} GpuInfo;

/* Probes OpenCL.dll at runtime (zero SDK dependency). */
bool ecm_gpu_probe(GpuInfo *info);

/* Runs batched Montgomery ECM Stage 1 on the GPU (supports N up to 512 bits).
 * Returns true if a non-trivial factor is found. If OpenCL or GPU is unavailable,
 * returns false and sets *gpu_ran = false so caller can fall back to CPU cleanly. */
bool factor_ecm_gpu(BigInt *factor, const BigInt *n, const PrimeTable *pt,
                    uint32_t B1, uint32_t num_curves, uint64_t seed,
                    bool *gpu_ran, uint32_t *curves_done_out, bool verbose);

#ifdef __cplusplus
}
#endif

#endif /* PF_ECM_GPU_H */
