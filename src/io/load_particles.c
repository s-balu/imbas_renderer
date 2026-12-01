#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <limits.h>

#include "load_particles.h"
#include "args.h"
#include "io.h"
#include "globals.h"   /* ThisTask */


/* Wrap position into [0, L) */
static inline float wrap_pos(float p, float L)
{
    if (p <  0.0f) p += L;
    if (p >= L)    p -= L;
    return p;
}

/* Wrap displacement into (-L/2, +L/2] */
static inline float wrap_disp(float d, float half, float L)
{
    if (d >  half) d -= L;
    if (d < -half) d += L;
    return d;
}

/* ================================================================== */
/* Radix sort helpers for 64-bit ParticleID matching                   */
/* ================================================================== */

/*
 * id_index_t — pairs a ParticleID with its original array index.
 * We sort an array of these by ID, then use the stored index to
 * reorder the position arrays — avoids touching the (large) float
 * arrays during the sort itself.
 */
typedef struct {
    uint64_t id;
    uint64_t idx;   /* original index; preserve large snapshot indices */
} id_index_t;

/*
 * radix_sort_id_index() — stable 8-pass radix sort on the 64-bit id field.
 *
 * Sorts arr[0..n-1] in ascending order of arr[i].id.
 * Uses a temporary buffer of the same size (allocated internally).
 * Returns 0 on success, -1 on malloc failure.
 *
 * Cost: O(8*n) passes, ~8n bytes working space.
 * For n=16M: ~128M iterations, ~128 MB working buffer, ~0.5 s.
 */
static int radix_sort_id_index(id_index_t *arr, uint64_t n)
{
    if (n > SIZE_MAX / sizeof(id_index_t)) return -1;
    id_index_t *tmp = (id_index_t *)malloc(sizeof(id_index_t) * (size_t)n);
    if (!tmp) {
        fprintf(stderr, "radix_sort: malloc failed for %" PRIu64 " elements\n", n);
        return -1;
    }

    /* 8 passes of 8-bit radix sort (8 * 8 = 64 bits) */
    for (int pass = 0; pass < 8; pass++) {
        int shift = pass * 8;

        /* Count occurrences of each byte value */
        uint64_t count[256] = {0};
        for (uint64_t i = 0; i < n; i++)
            count[(arr[i].id >> shift) & 0xFF]++;

        /* Prefix sum → starting positions */
        uint64_t pos[256];
        pos[0] = 0;
        for (int b = 1; b < 256; b++)
            pos[b] = pos[b-1] + count[b-1];

        /* Scatter into tmp */
        for (uint64_t i = 0; i < n; i++) {
            int bucket = (arr[i].id >> shift) & 0xFF;
            tmp[pos[bucket]++] = arr[i];
        }

        /* Swap arr and tmp for next pass */
        id_index_t *swap = arr;
        arr = tmp;
        tmp = swap;

        /*
         * After an even number of swaps the result is back in the
         * original arr pointer.  After odd passes it is in tmp
         * (which now points to what was arr).  We track this with
         * the pass counter and do a final copy if needed.
         */
    }

    /* After 8 (even) passes the result is in the original arr buffer.
     * tmp now points to the working buffer — free it. */
    free(tmp);
    return 0;
}

int load_snapshot_header(cli_args_t      *cfg,
                         struct sim_info *header,
                         uint64_t       *NumPart)
{
    const char *root = (hermite_mode(cfg) || hermite3_mode(cfg))
                     ? cfg->snap_a : cfg->file_root;

    if (ThisTask == 0) {
        if (cfg->xcen > 0 || cfg->lbox > 0) {
            fprintf(stdout, "Centre: (%g|%g|%g)\n",
                    cfg->xcen, cfg->ycen, cfg->zcen);
            fprintf(stdout, "Box Length: %g\n", cfg->lbox);
        }
        fprintf(stdout, "Render configuration:\n");
        render_config_print(&cfg->rcfg);
        if (hermite3_mode(cfg))
            fprintf(stdout,
                    "Interpolation: Catmull-Rom Hermite\n"
                    "  snap_prev = %s\n  snap_a    = %s\n"
                    "  snap_b    = %s\n  snap_next = %s\n",
                    cfg->snap_prev,
                    cfg->snap_a, cfg->snap_b,
                    cfg->snap_next[0] ? cfg->snap_next : "(none — one-sided)");
        else if (hermite_mode(cfg))
            fprintf(stdout, "Interpolation: Hermite (snap_a=%s  snap_b=%s)\n",
                    cfg->snap_a, cfg->snap_b);
        fprintf(stdout, "Reading header...\n");
        fflush(stdout);
    }

    read_hdf5_header(root, header, NumPart);

    if (ThisTask == 0) {
        fprintf(stdout, "Number of particle types in file: %d\n",
                header->num_types);
        for (int i = 0; i < (int)(sizeof(int) * 8); i++) {
            if (cfg->ptype_mask != -1 && !((unsigned)cfg->ptype_mask & (1U << i)))
                continue;
            if (i >= header->num_types || header->nall[i] == 0)
                fprintf(stdout,
                        "Warning: type %d requested but not present\n", i);
        }
        fflush(stdout);
    }

    if (header->BoxSize == 0)
        header->BoxSize = 1.e6;
    else if (cfg->boxunits == 1) {
        cfg->xcen *= header->BoxSize;
        cfg->ycen *= header->BoxSize;
        cfg->zcen *= header->BoxSize;
        cfg->lbox *= header->BoxSize;
    }

    if (ThisTask == 0) {
        fprintf(stdout, "Number of files: %d\n",       header->NumFiles);
        fprintf(stdout, "Number of particles: %" PRIu64 "\n", *NumPart);
        fprintf(stdout, "Time/Expansion Factor: %g\n", header->time);
        fflush(stdout);
    }
    return 0;
}

void free_particles(particle_set_t *particles)
{
    free(particles->x);
    free(particles->y);
    free(particles->z);
    free(particles->ptype);
    free(particles->snapshot_h);
    *particles = (particle_set_t){0};
}

static int allocate_particles(particle_set_t *particles, uint64_t capacity)
{
    if (capacity > SIZE_MAX / sizeof(float) || capacity > SIZE_MAX / sizeof(int))
        return -1;
    size_t n = capacity ? (size_t)capacity : 1;
#ifdef KERNEL_SMOOTHING
    particles->snapshot_h = calloc(n, sizeof(float));
    if (!particles->snapshot_h) return -1;
#endif
    particles->x = malloc(n * sizeof(float));
    particles->y = malloc(n * sizeof(float));
    particles->z = malloc(n * sizeof(float));
    particles->ptype = malloc(n * sizeof(int));
    if (!particles->x || !particles->y || !particles->z || !particles->ptype) {
        free_particles(particles);
        return -1;
    }
    return 0;
}

/* Positions stay in file order. Only the optional ID index is sorted. */
static int read_snapshot(const char *root, int files, uint64_t capacity,
                         particle_set_t *particles, id_index_t **index)
{
    if (capacity > SIZE_MAX / sizeof(id_index_t) ||
        allocate_particles(particles, capacity) != 0)
        return -1;

    uint64_t *ids = NULL;
    if (index) {
        ids = malloc((capacity ? capacity : 1) * sizeof(*ids));
        if (!ids) return -1;
    }
    read_particles_from_hdf5(root, particles->x, particles->y, particles->z,
                             ids, particles->ptype, particles->snapshot_h, files, capacity, &particles->count);
    if (!index || !particles->count) {
        free(ids);
        return 0;
    }

    *index = malloc(particles->count * sizeof(**index));
    if (!*index) {
        free(ids);
        return -1;
    }
    for (uint64_t i = 0; i < particles->count; i++)
        (*index)[i] = (id_index_t){ids[i], i};
    free(ids);
    return radix_sort_id_index(*index, particles->count);
}

static uint64_t match_ids(const id_index_t *reference, uint64_t count,
                          const particle_set_t *source, const id_index_t *index,
                          particle_set_t *matched)
{
    /* Merge the sorted ID indices, writing each match at its reference slot. */
    uint64_t j = 0, matches = 0;
    matched->count = count;
    for (uint64_t i = 0; i < count; i++) {
        uint64_t dst = reference[i].idx;
        while (j < source->count && index[j].id < reference[i].id) j++;
        if (j == source->count || index[j].id != reference[i].id) {
            matched->x[dst] = matched->y[dst] = matched->z[dst] = 0;
            matched->ptype[dst] = -1;
            continue;
        }
        uint64_t src = index[j++].idx;
        matched->x[dst] = source->x[src];
        matched->y[dst] = source->y[src];
        matched->z[dst] = source->z[src];
        matched->ptype[dst] = source->ptype[src];
        if (matched->snapshot_h) matched->snapshot_h[dst] = source->snapshot_h[src];
        matches++;
    }
    return matches;
}

static int load_matched_snapshot(const char *root, const id_index_t *reference,
                                 uint64_t count, particle_set_t *matched)
{
    struct sim_info header = {0};
    particle_set_t source = {0};
    id_index_t *index = NULL;
    uint64_t total = 0;
    read_hdf5_header(root, &header, &total);
    int status = read_snapshot(root, header.NumFiles, total, &source, &index);
    sim_info_free(&header);
    if (status == 0) status = allocate_particles(matched, count);
    if (status == 0) {
        uint64_t matches = match_ids(reference, count, &source, index, matched);
        if (ThisTask == 0)
            printf("%s: matched %" PRIu64 " / %" PRIu64 " particles\n", root, matches, count);
    }
    free(index);
    free_particles(&source);
    return status;
}

typedef struct {
    float h00, h10, h01, h11;
} hermite_basis_t;

static float interpolate_pair(float a, float b, float box, hermite_basis_t h)
{
    float d = wrap_disp(b - a, 0.5f * box, box);
    return wrap_pos(h.h00*a + h.h10*d + h.h01*(a + d) + h.h11*d, box);
}

/* Store tangents at snapshot precision before evaluating the cubic. */
static void interpolate_catmull_axis(float *a, const float *b, float *prev,
                                    const float *right, float *m1, uint64_t count,
                                    float box, hermite_basis_t h)
{
    for (uint64_t i = 0; i < count; i++) {
        prev[i] = 0.5f * wrap_disp(a[i] - prev[i], 0.5f * box, box);
        m1[i] = 0.5f * wrap_disp(right[i] - a[i], 0.5f * box, box);
    }
    for (uint64_t i = 0; i < count; i++)
        a[i] = wrap_pos(h.h00*a[i] + h.h10*prev[i] + h.h01*b[i] + h.h11*m1[i], box);
}

typedef struct {
    particle_set_t b, prev, next;
} companion_snapshots_t;

static int interpolate_particles(const cli_args_t *cfg, float box, particle_set_t *a,
                                 const id_index_t *reference, companion_snapshots_t *inputs)
{
    if (load_matched_snapshot(cfg->snap_b, reference, a->count, &inputs->b) != 0)
        return -1;
    float t = cfg->interp_frac, t2 = t*t, t3 = t2*t;
    hermite_basis_t h = {2*t3 - 3*t2 + 1, t3 - 2*t2 + t,
                         -2*t3 + 3*t2, t3 - t2};

    if (a->snapshot_h) {
        for (uint64_t i = 0; i < a->count; i++) {
            if (inputs->b.ptype[i] < 0 || t == 0) continue;
            float ha = a->snapshot_h[i], hb = inputs->b.snapshot_h[i];
            if (t == 1) a->snapshot_h[i] = hb;
            else a->snapshot_h[i] = ha > 0 && hb > 0 ? (1-t)*ha + t*hb : 0;
        }
    }

    if (hermite3_mode(cfg)) {
        if (load_matched_snapshot(cfg->snap_prev, reference, a->count, &inputs->prev) != 0)
            return -1;
        const particle_set_t *right = &inputs->b;
        if (cfg->snap_next[0]) {
            if (load_matched_snapshot(cfg->snap_next, reference, a->count, &inputs->next) != 0)
                return -1;
            right = &inputs->next;
        }
        float *scratch = NULL;
        if (right == &inputs->b && a->count) {
            scratch = malloc(a->count * sizeof(float));
            if (!scratch) return -1;
        }
        interpolate_catmull_axis(a->x, inputs->b.x, inputs->prev.x, right->x, scratch ? scratch : inputs->next.x,
                                 a->count, box, h);
        interpolate_catmull_axis(a->y, inputs->b.y, inputs->prev.y, right->y, scratch ? scratch : inputs->next.y,
                                 a->count, box, h);
        interpolate_catmull_axis(a->z, inputs->b.z, inputs->prev.z, right->z, scratch ? scratch : inputs->next.z,
                                 a->count, box, h);
        free(scratch);
    } else {
        for (uint64_t i = 0; i < a->count; i++) {
            if (inputs->b.ptype[i] == -1) continue;
            a->x[i] = interpolate_pair(a->x[i], inputs->b.x[i], box, h);
            a->y[i] = interpolate_pair(a->y[i], inputs->b.y[i], box, h);
            a->z[i] = interpolate_pair(a->z[i], inputs->b.z[i], box, h);
        }
    }
    return 0;
}

int load_particles(const cli_args_t *cfg, const struct sim_info *header,
                   uint64_t total, particle_set_t *particles)
{
    particle_set_t result = {0};
    companion_snapshots_t inputs = {0};
    id_index_t *reference = NULL;
    int interpolate = hermite_mode(cfg) || hermite3_mode(cfg);
    const char *root = interpolate ? cfg->snap_a : cfg->file_root;
    int status = read_snapshot(root, header->NumFiles, total, &result,
                               interpolate ? &reference : NULL);
    if (status == 0 && interpolate)
        status = interpolate_particles(cfg, (float)header->BoxSize, &result, reference, &inputs);

    free(reference);
    free_particles(&inputs.next);
    free_particles(&inputs.prev);
    free_particles(&inputs.b);
    if (status == 0) {
        free_particles(particles);
        *particles = result;
    } else {
        free_particles(&result);
    }
    return status;
}
