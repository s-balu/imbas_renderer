#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include "header.h"

/*
 * select_particles: copy particles that are
 *   (a) inside the view volume, AND
 *   (b) of a type whose bit is set in ptype_mask.
 *
 * ptype_mask is a bitmask: bit i set => keep particle type i.
 * Pass -1 (all bits set) to keep all types regardless of species.
 *
 * The selection is done in-place: kept particles are compacted to the
 * front of the x/y/z/ptype arrays.  *NumPartKeep is set to the number
 * of particles that passed.
 * In periodic builds, retain the periodic image nearest the view centre
 * so rotation, decomposition, and deposition use the selected position.
 */
void select_particles(float *x, float *y, float *z, int *ptype, float *snapshot_h,
                      double BoxSize, uint64_t NumPart,
                      float xc, float yc, float zc, float lbox,
                      int ptype_mask, uint64_t *NumPartKeep)
{
    uint64_t i;
    int ix, iy, iz;
    float dx[3];

    fprintf(stdout, "BoxSize: %lf\n", BoxSize);
    fprintf(stdout, "Particle type mask: 0x%x\n", (unsigned)ptype_mask);
    fflush(stdout);

    *NumPartKeep = 0;
    
    fflush(stdout);

    for (i = 0; i < NumPart; i++) {
        /* Skip if this type is not requested */
        if (ptype_mask != -1 && !(ptype_mask & (1 << ptype[i])))
            continue;

        float pos[3] = {x[i], y[i], z[i]};

#ifndef NONPERIODIC
        /* Shift positions by whole simulation boxes, not by the view width. */
        if (BoxSize > 0.0) {
            const float centre[3] = {xc, yc, zc};
            for (int j = 0; j < 3; j++) {
                double delta = (double)pos[j] - centre[j];
                if (delta > 0.5 * BoxSize || delta < -0.5 * BoxSize)
                    pos[j] = (float)((double)pos[j]
                             - BoxSize * floor(delta / BoxSize + 0.5));
            }
        }
#endif

        dx[0] = pos[0] - xc;
        dx[1] = pos[1] - yc;
        dx[2] = pos[2] - zc;

        /* Keep only particles inside the view cube */
        ix = (int)(2.0f * dx[0] / lbox);
        iy = (int)(2.0f * dx[1] / lbox);
        iz = (int)(2.0f * dx[2] / lbox);

        if (ix == 0 && iy == 0 && iz == 0) {
            x    [*NumPartKeep] = pos[0];
            y    [*NumPartKeep] = pos[1];
            z    [*NumPartKeep] = pos[2];
            ptype[*NumPartKeep] = ptype[i];
            if (snapshot_h) snapshot_h[*NumPartKeep] = snapshot_h[i];
            (*NumPartKeep)++;
        }
    }

    fprintf(stdout, "Selected %" PRIu64 " particles (mask 0x%x)\n",
            *NumPartKeep, (unsigned)ptype_mask);
    fflush(stdout);
}
