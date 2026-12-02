#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <png.h>
#include <hdf5.h>

#ifdef ENABLE_MPI
#include <mpi.h>
#endif

#include "header.h"
#include "colormap.h"
#include "args.h"
#include "config.h"
#include "load_particles.h"
#include "compute_smoothing.h"
#include "postprocess.h"
#include "layers.h"

#ifndef IMAGE_DIMENSIONX
#define IMAGE_DIMENSIONX 768
#endif
#ifndef IMAGE_DIMENSIONY
#define IMAGE_DIMENSIONY 768
#endif

/* ------------------------------------------------------------------ */
/* Rodrigues rotation                                                   */
/*                                                                      */
/* Rotates the particle array (x,y,z) around `axis` through the point  */
/* (cx,cy,cz) by `frame * dangle` degrees, writing results to (rx,ry,  */
/* rz).  For frame 0 the angle is 0 so rx/ry/rz == x/y/z exactly.     */
/*                                                                      */
/* Formula: v_rot = v*cos(a) + (k x v)*sin(a) + k*(k.v)*(1-cos(a))    */
/* where k is the unit rotation axis and a is the angle in radians.    */
/* ------------------------------------------------------------------ */
static void rotate_particles(const float *x, const float *y, const float *z,
                             float *rx, float *ry, float *rz,
                             uint64_t n,
                             double cx, double cy, double cz,
                             const float axis[3], float dangle_deg, int frame)
{
    float angle_rad = (float)frame * dangle_deg * (float)M_PI / 180.0f;
    float ca = cosf(angle_rad), sa = sinf(angle_rad);
    float kx = axis[0], ky = axis[1], kz = axis[2];

    for (uint64_t pi = 0; pi < n; pi++) {
        float vx = x[pi] - (float)cx;
        float vy = y[pi] - (float)cy;
        float vz = z[pi] - (float)cz;
        float kdotv = kx*vx + ky*vy + kz*vz;
        float cpx = ky*vz - kz*vy;   /* cross product k x v */
        float cpy = kz*vx - kx*vz;
        float cpz = kx*vy - ky*vx;
        rx[pi] = (float)cx + vx*ca + cpx*sa + kx*kdotv*(1.0f - ca);
        ry[pi] = (float)cy + vy*ca + cpy*sa + ky*kdotv*(1.0f - ca);
        rz[pi] = (float)cz + vz*ca + cpz*sa + kz*kdotv*(1.0f - ca);
    }
}

typedef struct {
    particle_set_t particles;
    float *rotation;
    float *smoothing_length;
} frame_particles_t;

static void free_frame_particles(frame_particles_t *frame)
{
    free_particles(&frame->particles);
    free(frame->rotation);
    free(frame->smoothing_length);
    *frame = (frame_particles_t){0};
}

static int prepare_frame_particles(frame_particles_t *frame, const cli_args_t *cfg,
                                   const struct sim_info *header, uint64_t snapshot_total,
                                   int iter)
{
    free_frame_particles(frame);
    particle_set_t *particles = &frame->particles;
    double xc = cfg->xcen, yc = cfg->ycen, zc = cfg->zcen;
    if (load_particles(cfg, header, snapshot_total, particles) != 0) {
        fprintf(stderr, "Cannot load particles for frame %d\n", iter);
        return -1;
    }
    select_particles(particles->x, particles->y, particles->z, particles->ptype,
                     particles->snapshot_h, header->BoxSize, particles->count, xc, yc, zc,
                     cfg->lbox, cfg->ptype_mask, &particles->count);
#ifdef ENABLE_MPI
    split_across_tasks_as_slabs(&particles->x, &particles->y, &particles->z,
                                &particles->snapshot_h, &particles->count, xc, yc, zc,
                                (float)cfg->lbox, (float)header->BoxSize);
#endif
    uint64_t selected = particles->count;
#ifdef ENABLE_MPI
    MPI_Allreduce(MPI_IN_PLACE, &selected, 1, MPI_UINT64_T, MPI_SUM, MPI_COMM_WORLD);
#endif
    if (!selected) {
        fprintf(stderr, "No particles selected for frame %d\n", iter);
        return -1;
    }
    if (particles->count) {
        if (particles->count <= SIZE_MAX / (3 * sizeof(float)))
            frame->rotation = malloc(3 * particles->count * sizeof(float));
        if (!frame->rotation) {
            fprintf(stderr, "Cannot allocate rotation buffers\n");
            return -1;
        }
        frame->smoothing_length = compute_smoothing_lengths(cfg, particles->x, particles->y,
                                    particles->z, particles->count, particles->snapshot_h);
#ifdef KERNEL_SMOOTHING
        if (!frame->smoothing_length) {
            fprintf(stderr, "Cannot allocate smoothing lengths\n");
            return -1;
        }
#endif
    }
    return 0;
}

/* ------------------------------------------------------------------ */
/* Usage                                                                */
/* ------------------------------------------------------------------ */
static void print_usage(const char *prog)
{
    fprintf(stdout,
        "Usage: %s [-config <file>] -input <file> -output <file> [options]\n"
        "\n"
        "  -config <file>          Load parameters from YAML file (CLI overrides)\n"
        "  -input  <file>          Snapshot root (no extension)\n"
        "  -output <file>          Output image root; frames written as root.NNNN.png\n"
        "  [-units 0|1]            0=simulation units, 1=box-normalised coords\n"
        "  [-xc <val>]             X centre of view volume\n"
        "  [-yc <val>]             Y centre of view volume\n"
        "  [-zc <val>]             Z centre of view volume\n"
        "  [-lbox <val>]           Side length of view volume\n"
        "  [-itmax <N>]            N frames, fixed box (default 1)\n"
        "  [-zoom <N>]             N frames, box shrinks each iter\n"
        "  [-zoom_factor <f>]      Zoom factor per iter, 0<f<1 (default 0.5)\n"
        "  [-rot_dangle <deg>]     Degrees to rotate per frame\n"
        "  [-rot_axis x,y,z]       Rotation axis (default 0,0,1 = z)\n"
        "  [-ptype <N>]            Keep particle type N (repeatable)\n"
        "  [-all_types]            Keep all particle types\n"
        "  [-gas]                  Shorthand: keep type 0\n"
        "  [-dark_matter]          Shorthand: keep type 1\n"
        "  [-stars]                Shorthand: keep type 4\n"
        "\n"
        "Colour / opacity:\n"
        "  [-scene cluster|scattered|filament]  Apply a named preset\n"
        "  [-colormap <name>]      viridis magma inferno plasma hot fire\n"
        "                          ice grayscale coolwarm custom\n"
        "  [-reverse_colormap]     Reverse the palette\n"
        "  [-opacity <val>]        Global opacity [0,1] (default 1)\n"
        "  [-opacity_func <name>]  flat linear sqrt power log threshold\n"
        "  [-opacity_gamma <val>]  Exponent for 'power' function\n"
        "  [-opacity_threshold <v>] Cutoff for 'threshold' function\n"
        "  [-vmin <val>]           Lower density clip (log10 units)\n"
        "  [-vmax <val>]           Upper density clip (log10 units)\n"
        "  [-linear_scale]         Use linear (not log10) density\n"
        "  [-colormap_file <path>] Load custom palette from file\n"
        "  [-bg_color R,G,B[,A]]  Background colour in [0,1]\n"
        "\n"
        "Density scaling (auto-levels on by default):\n"
        "  [-no_auto_levels]       Use fixed vmin/vmax\n"
        "  [-lock_levels]          Auto-level on frame 0, lock for all frames\n"
        "  [-no_inpaint]           Leave empty pixels at background density\n"
        "  [-auto_pct_lo <val>]    Low  clip percentile 0-1 (default 0.001)\n"
        "  [-auto_pct_hi <val>]    High clip percentile 0-1 (default 0.999)\n"
        "\n"
        "Time interpolation:\n"
        "  [-snap_a <file>]        First HDF5 snapshot (t=0)\n"
        "  [-snap_b <file>]        Second HDF5 snapshot (t=1)\n"
        "  [-interp_frac <f>]      Interpolate between snap_a and snap_b, 0<=f<=1\n"
        "\n"
        "Kernel smoothing (requires -DKERNEL_SMOOTHING):\n"
        "  Uses stored GADGET smoothing radii when available; estimates missing values.\n"
        "  [-num_ngb <N>]          Neighbours for h estimate (default 32)\n"
        "  [-sph_eta <val>]        h = eta*dist_Nth_ngb (default 1.2)\n"
        "  [-sph_cache <file>]     Cache smoothing lengths to file\n"
        "  [-fast_smooth]          O(N) grid h estimator vs exact KNN\n"
        "\n"
        "Layers mode (physical grids for tools/colour_layers.py):\n"
        "  [-layers <out.hdf5>]    Write mass and temperature/dispersion grids\n"
        "  [-image_size nx,ny]     Grid size (default 1920,1080); -lbox is the width\n"
        "  [-depth <val>]          Line-of-sight depth (default lbox)\n"
        "  [-spin <deg>] [-tilt <deg>]  View rotation about y, then x\n"
        "  [-layer_ngb <N>]        Neighbours (default 32 stars, 64 others)\n"
        "  [-gas_support <F>]      Arepo gas kernel radius in cell radii (default 2.5)\n"
        "  [-camera <file>]        Lines of: frame spin tilt width [lo hi]\n"
        "  [-frames first,last]    Render only these camera frames\n"
        "  [-sphere <radius>]      Spherical cut instead of the depth slab\n"
        "\n"
        "3-D grid:\n"
        "  [-ngrid_z <N>]          Depth of 3-D density grid (default min(width,256))\n",
        prog);
    fflush(stdout);
}

/* ------------------------------------------------------------------ */
/* main                                                                 */
/* ------------------------------------------------------------------ */
int main(int argc, char *argv[])
{
    /* ---- Configuration: defaults → YAML → CLI ---- */
    cli_args_t cfg;
    cli_args_default(&cfg);

#ifdef ENABLE_MPI
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &ThisTask);
    MPI_Comm_size(MPI_COMM_WORLD, &NTask);
#else
    ThisTask = 0;
    NTask    = 1;
#endif

    if (argc < 2) {
        if (ThisTask == 0) print_usage(argv[0]);
#ifdef ENABLE_MPI
        MPI_Finalize();
#endif
        return 0;
    }

    /* Check to see if there is a configuration file being passed in... */
    for (int k = 1; k < argc - 1; k++) {
        if (strcmp(argv[k], "-config") == 0) {
            snprintf(cfg.config_path, sizeof(cfg.config_path),
                     "%s", argv[k + 1]);
            break;
        }
    }
    /* If yes, load in the parameters */
    if ((cfg.config_path[0] && load_yaml_config(cfg.config_path, &cfg) != 0) ||
        parse_args(argc, argv, &cfg) != 0) {
#ifdef ENABLE_MPI
        MPI_Finalize();
#endif
        return 1;
    }
    const char *interp_error = interpolation_error(&cfg);
    if (interp_error) {
        if (ThisTask == 0) fprintf(stderr, "Error: %s\n", interp_error);
#ifdef ENABLE_MPI
        MPI_Finalize();
#endif
        return 1;
    }

    /* Layers mode writes physical grids and exits */
    if (cfg.layers_file[0]) {
        int status = render_layers(&cfg);
#ifdef ENABLE_MPI
        MPI_Finalize();
#endif
        return status;
    }

    /* Load snapshot header */
    struct sim_info header;
    memset(&header, 0, sizeof(header));
    uint64_t snapshot_total = 0;

    if (load_snapshot_header(&cfg, &header, &snapshot_total) != 0) {
#ifdef ENABLE_MPI
        MPI_Finalize();
#endif
        return 1;
    }

    /* Derive simulation-unit centre */
    double xc = cfg.xcen, yc = cfg.ycen, zc = cfg.zcen;

    frame_particles_t frame = {0};
    int status = 0;
    int moving = (hermite_mode(&cfg) || hermite3_mode(&cfg)) && cfg.itmax > 1;
    /* Cached lengths describe only one set of positions. */
    if (hermite_mode(&cfg) || hermite3_mode(&cfg)) cfg.sph_cache[0] = '\0';

    /* ---- Allocate image buffers ---- */
    float *data        = (float *)calloc(IMAGE_DIMENSIONX * IMAGE_DIMENSIONY,
                                         sizeof(float));
    float *global_data = (float *)calloc(IMAGE_DIMENSIONX * IMAGE_DIMENSIONY,
                                         sizeof(float));

    if (!data || !global_data) {
        fprintf(stderr, "Cannot allocate image buffers\n");
        status = 1;
    }

    /* ---- Render loop ---- */
    /*
     * Modes:
     *   -itmax N              N frames, fixed box
     *   -zoom  N              N frames, box shrinks by zoom_factor each iter
     *   -rot_dangle D         rotate D degrees per frame around rot_axis
     */
    float BoundingBox = (float)cfg.lbox;
    int   n_frames    = (cfg.zoom > 0) ? cfg.zoom : cfg.itmax;
    char  image_file[256] = "";
    clock_t tstart, tfinish;

    for (int iter = 0; !status && iter < n_frames; iter++) {
        memset(data,        0, IMAGE_DIMENSIONX * IMAGE_DIMENSIONY * sizeof(float));
        memset(global_data, 0, IMAGE_DIMENSIONX * IMAGE_DIMENSIONY * sizeof(float));
        
        if (iter == 0 || moving) {
            if (moving) cfg.interp_frac = (float)iter / (float)(cfg.itmax - 1);
            if (prepare_frame_particles(&frame, &cfg, &header, snapshot_total, iter) != 0) {
                status = 1;
                break;
            }
        }

        /* ngrid_z: cap at 256 to avoid enormous allocations at high res */
        int effective_ngrid_z = cfg.ngrid_z > 0
                              ? cfg.ngrid_z
                              : (IMAGE_DIMENSIONX < 256 ? IMAGE_DIMENSIONX : 256);

        /* Cropped and rotated views have clipping boundaries. Only an
         * unrotated full simulation box has matching periodic image edges. */
        int periodic_grid = 0;
#ifndef NONPERIODIC
        double frame_angle = fmod((double)iter * cfg.rot_dangle, 360.0);
        periodic_grid = header.BoxSize > 0.0 &&
                        fabs((double)BoundingBox - header.BoxSize) <= 1e-6 * header.BoxSize &&
                        fabs(frame_angle) < 1e-6;
#endif
        const particle_set_t *particles = &frame.particles;
        if (particles->count) {
            float *rx = frame.rotation;
            float *ry = rx + particles->count;
            float *rz = ry + particles->count;
            rotate_particles(particles->x, particles->y, particles->z, rx, ry, rz,
                             particles->count, xc, yc, zc, cfg.rot_axis, cfg.rot_dangle, iter);
            tstart = clock();
            smooth_to_mesh(particles->count, frame.smoothing_length, particles->snapshot_h, rx, ry, rz,
                           xc, yc, zc, BoundingBox, (float)effective_ngrid_z,
                           IMAGE_DIMENSIONX, IMAGE_DIMENSIONY, periodic_grid, data);
            tfinish = clock();
            fprintf(stdout, "smooth_to_mesh - time: %.2f s\n",
                    (double)(tfinish - tstart) / CLOCKS_PER_SEC);
            fflush(stdout);
        }

#ifdef ENABLE_MPI
        MPI_Reduce(data, global_data,
                   IMAGE_DIMENSIONX * IMAGE_DIMENSIONY,
                   MPI_FLOAT, MPI_SUM, 0, MPI_COMM_WORLD);
#else
        memcpy(global_data, data,
               IMAGE_DIMENSIONX * IMAGE_DIMENSIONY * sizeof(float));
#endif

        if (ThisTask == 0) {
            int npix_g = IMAGE_DIMENSIONX * IMAGE_DIMENSIONY;

            /*
             * Lock levels before inpainting: auto-levels must be computed
             * from pre-inpaint data so inpainted void pixels don't drag
             * vmin down and corrupt the colour scale.
             */
            if (cfg.rcfg.auto_levels && cfg.lock_levels && iter == 0) {
                auto_levels_from_data(&cfg.rcfg, global_data, npix_g);
                fprintf(stdout,
                        "Levels locked (pre-inpaint): vmin=%.3f vmax=%.3f\n",
                        cfg.rcfg.vmin, cfg.rcfg.vmax);
                fflush(stdout);
                cfg.rcfg.auto_levels = 0;   /* freeze for subsequent frames */
            }

            /* After locking levels, compute absolute noise floor in
             * linear density units.
             * vmin is log10 density, so the linear noise floor is
             * 10^vmin * NOISE_FLOOR_FRACTION. Using vmin directly means
             * the threshold tracks the locked colour scale exactly.
             */
            float noise_floor_abs = powf(10.0f, cfg.rcfg.vmin) * NOISE_FLOOR_FRACTION;

            postprocess_frame(global_data, IMAGE_DIMENSIONX, IMAGE_DIMENSIONY,
                              noise_floor_abs, cfg.no_inpaint);

            snprintf(image_file, sizeof(image_file),
                     "%s.%04d.png", cfg.image_file_root, iter);
            write_to_png_ex(image_file,
                            IMAGE_DIMENSIONX, IMAGE_DIMENSIONY,
                            global_data, &cfg.rcfg);
        }

        if (cfg.zoom > 0) BoundingBox *= cfg.zoom_factor;
    }

    free_frame_particles(&frame);
    free(data); free(global_data);
    sim_info_free(&header);

    if (!status) fprintf(stdout, "Finished.\n");
    fflush(stdout);

#ifdef ENABLE_MPI
    if (status) MPI_Abort(MPI_COMM_WORLD, status);
    MPI_Finalize();
#endif
    return status;
}
