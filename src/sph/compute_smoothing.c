#include <inttypes.h>
/*
 * compute_smoothing.c — adaptive smoothing length computation.
 *
 * Extracted from render_image.c.  Wraps the KERNEL_SMOOTHING ifdef
 * so the call site in main() is a single unconditional line.
 */

#include <stdio.h>
#include <stdlib.h>
#include <time.h>

#include "compute_smoothing.h"
#include "render.h"

#ifndef IMAGE_DIMENSIONX
#define IMAGE_DIMENSIONX 768
#endif

float *compute_smoothing_lengths(const cli_args_t *cfg,
                                 float *x, float *y, float *z,
                                 uint64_t NumPart,
                                 const float *snapshot_h)
{
#ifdef KERNEL_SMOOTHING
    /*
     * Adaptive smoothing lengths for SPH kernel deposit.
     * Not needed for CIC mode — smooth_to_mesh ignores smoothing_length
     * when KERNEL_SMOOTHING is not defined.
     */
    if (NumPart > SIZE_MAX / (3 * sizeof(float))) {
        fprintf(stderr, "compute_smoothing_lengths: particle array size overflow\n");
        return NULL;
    }
    float *smoothing_length = (float *)malloc(sizeof(float) * (size_t)NumPart);
    if (!smoothing_length) {
        fprintf(stderr, "compute_smoothing_lengths: malloc failed\n");
        return NULL;
    }

    uint64_t stored = 0;
    for (uint64_t i = 0; i < NumPart; i++) {
        smoothing_length[i] = snapshot_h[i];
        if (snapshot_h[i] > 0) stored++;
    }
    printf("SPH lengths: %" PRIu64 " from snapshot, %" PRIu64 " require estimation\n",
           stored, NumPart - stored);
    if (stored == NumPart) return smoothing_length;
    /* A cache for a wholly estimated selection cannot replace supplied values. */
    const char *cache = !stored && cfg->sph_cache[0] ? cfg->sph_cache : NULL;

    /* Pass physical voxel size as xmin so find_neighbours can apply
     * a resolution-based h cap.  The y/z min args are unused. */
    float vox_size = (float)cfg->lbox / (float)IMAGE_DIMENSIONX;

    clock_t tstart = clock();

    if (cfg->fast_smooth) {
        find_neighbours_fast(NumPart, smoothing_length, cfg->num_ngb,
                             x, y, z,
                             vox_size, 0.0f, 0.0f, cfg->sph_eta,
                             cache,
                             IMAGE_DIMENSIONX, snapshot_h);
    } else {
        find_neighbours_cached(NumPart, smoothing_length, cfg->num_ngb,
                               x, y, z,
                               vox_size, 0.0f, 0.0f, cfg->sph_eta,
                               cache, snapshot_h);
    }

    clock_t tfinish = clock();
    fprintf(stdout, "find_neighbours - time: %.2f s\n",
            (double)(tfinish - tstart) / CLOCKS_PER_SEC);
    fflush(stdout);

    return smoothing_length;

#else
    (void)cfg; (void)x; (void)y; (void)z;
    (void)NumPart; (void)snapshot_h;
    fprintf(stdout, "CIC deposit mode (no kernel smoothing)\n");
    fflush(stdout);
    return NULL;   /* smooth_to_mesh ignores NULL in CIC mode */
#endif
}
