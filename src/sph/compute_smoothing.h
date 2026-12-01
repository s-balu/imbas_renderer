#ifndef COMPUTE_SMOOTHING_H
#define COMPUTE_SMOOTHING_H

/*
 * compute_smoothing.h — adaptive smoothing length computation.
 *
 * Wraps the KERNEL_SMOOTHING ifdef so the caller doesn't need to
 * repeat it.  In CIC mode (KERNEL_SMOOTHING not defined) the function
 * returns NULL and logs a message; the caller passes NULL straight
 * through to smooth_to_mesh(), which ignores it in that mode.
 */

#include <stdint.h>
#include "args.h"   /* cli_args_t */

/*
 * compute_smoothing_lengths()
 *
 * Copies snapshot kernel scales and estimates only missing (zero) entries.
 * Uses the fast O(N) grid estimator if cfg->fast_smooth is set,
 * otherwise uses the cached exact KNN search.
 *
 * Returns a malloc'd float array of length NumPart that the caller
 * must free, or NULL if compiled without -DKERNEL_SMOOTHING.
 */
float *compute_smoothing_lengths(const cli_args_t *cfg,
                                 float *x, float *y, float *z,
                                 uint64_t NumPart,
                                 const float *snapshot_h);

#endif /* COMPUTE_SMOOTHING_H */
