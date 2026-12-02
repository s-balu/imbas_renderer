#ifndef RENDER_IMAGE_IO_H
#define RENDER_IMAGE_IO_H

/* HDF5 snapshot I/O. */

#include "types.h"   /* struct sim_info, ngb_buf_t */

/* ------------------------------------------------------------------ */
/* sim_info lifecycle                                                   */
/* ------------------------------------------------------------------ */

/* Allocate the dynamic arrays inside h for num_types particle species. */
void sim_info_alloc(struct sim_info *h, int num_types);

/* Free the dynamic arrays inside h (does not free h itself). */
void sim_info_free(struct sim_info *h);

/* ------------------------------------------------------------------ */
/* Neighbour buffer lifecycle                                           */
/* ------------------------------------------------------------------ */

/* Allocate a neighbour buffer sized for num_ngb expected neighbours.
 * cap = 4*num_ngb gives comfortable headroom for the sphere filter. */
ngb_buf_t *ngb_buf_alloc(int num_ngb);
void       ngb_buf_free(ngb_buf_t *buf);

/* ------------------------------------------------------------------ */
/* HDF5 reader                                                          */
/* ------------------------------------------------------------------ */

void read_hdf5_header(const char *root, struct sim_info *header,
                      uint64_t *NumPart);
uint64_t read_hdf5_local_count(const char *root, int files);

void read_particles_from_hdf5(const char *filename,
                              float *x, float *y, float *z,
                              uint64_t *partid,
                              int *ptype, float *snapshot_h, int NumFiles,
                              uint64_t capacity, uint64_t *NumPartRead);

#endif /* RENDER_IMAGE_IO_H */
