#ifndef LOAD_PARTICLES_H
#define LOAD_PARTICLES_H

#include "args.h"
#include "header.h"

typedef struct {
    float *x, *y, *z;
    int *ptype;
    float *snapshot_h;  /* IMBAS kernel scale; zero when unavailable */
    uint64_t count;
} particle_set_t;

int load_snapshot_header(cli_args_t *cfg, struct sim_info *header, uint64_t *total);

/* Start with a zero-initialized set. A successful load replaces its contents. */
int load_particles(const cli_args_t *cfg, const struct sim_info *header,
                   uint64_t total, particle_set_t *particles);
void free_particles(particle_set_t *particles);

#endif
