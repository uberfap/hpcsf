#ifndef HPCSF_ECM_GPU_H
#define HPCSF_ECM_GPU_H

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
} hpcsf_gpu_info;

/* Probes OpenCL.dll at runtime (zero SDK dependency). */
bool hpcsf_ecm_gpu_probe(hpcsf_gpu_info *info);

/* Runs batched Montgomery ECM Stage 1 on the GPU (supports N up to 512 bits).
 * Returns true if a non-trivial factor is found. If OpenCL or GPU is unavailable,
 * returns false and sets *gpu_ran = false so caller can fall back to CPU cleanly. */
bool hpcsf_factor_ecm_gpu(hpcsf_value *factor, const hpcsf_value *n, const hpcsf_prime_table *pt,
                    uint32_t B1, uint32_t num_curves, uint64_t seed,
                    bool *gpu_ran, uint32_t *curves_done_out, bool verbose);

#ifdef __cplusplus
}
#endif

#endif /* HPCSF_ECM_GPU_H */
