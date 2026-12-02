/*
 * args.c — CLI argument parsing for render_image.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#include <limits.h>

#include "args.h"
#include "colormap.h"

/* ------------------------------------------------------------------ */
/* Defaults                                                             */
/* ------------------------------------------------------------------ */

void cli_args_default(cli_args_t *args)
{
    memset(args, 0, sizeof(*args));

    args->ptype_mask  = (1 << 1);   /* dark matter */
    args->xcen        = 0.5;
    args->ycen        = 0.5;
    args->zcen        = 0.5;
    args->itmax       = 1;
    args->zoom_factor = 0.5f;
    args->rot_axis[0] = 0.0f;
    args->rot_axis[1] = 0.0f;
    args->rot_axis[2] = 1.0f;       /* z-axis */
    args->num_ngb     = 32;
    args->sph_eta     = 1.2f;

    args->image_nx    = 1920;
    args->image_ny    = 1080;
    args->frame_last  = -1;

    /* Hermite snapshot paths — all empty by default.
     * memset above zeroes snap_prev/snap_a/snap_b/snap_next,
     * so hermite_mode() and hermite3_mode() both return 0. */

    render_config_default(&args->rcfg);
}

/* ------------------------------------------------------------------ */
/* Scene presets                   */
/* ------------------------------------------------------------------ */

static void apply_scene_preset(cli_args_t *args, const char *scene)
{
    if (strcmp(scene, "cluster") == 0) {
        args->rcfg.auto_pct_lo  = 0.05f;
        args->rcfg.auto_pct_hi  = 1.0f;
        args->rcfg.opacity_func = OPACITY_SQRT;
        args->rcfg.global_alpha = 1.0f;
        args->rcfg.colormap     = CMAP_MAGMA;
        args->rcfg.log_scale    = 1;
    } else if (strcmp(scene, "scattered") == 0) {
        args->rcfg.auto_pct_lo  = 0.10f;
        args->rcfg.auto_pct_hi  = 1.0f;
        args->rcfg.opacity_func = OPACITY_FLAT;
        args->rcfg.global_alpha = 1.0f;
        args->rcfg.colormap     = CMAP_PLASMA;
        args->rcfg.log_scale    = 1;
    } else if (strcmp(scene, "filament") == 0) {
        args->rcfg.auto_pct_lo   = 0.02f;
        args->rcfg.auto_pct_hi   = 1.0f;
        args->rcfg.opacity_func  = OPACITY_POWER;
        args->rcfg.opacity_gamma = 0.5f;
        args->rcfg.global_alpha  = 1.0f;
        args->rcfg.colormap      = CMAP_INFERNO;
        args->rcfg.log_scale     = 1;
    } else {
        fprintf(stderr,
                "Unknown -scene '%s'. Options: cluster, scattered, filament\n",
                scene);
    }
}

/* ------------------------------------------------------------------ */
/* Parser                                                               */
/* ------------------------------------------------------------------ */

typedef enum {
    OPT_RENDER, OPT_REMOVED,
    OPT_SNAP_A,
    OPT_SNAP_B,
    OPT_SNAP_PREV,
    OPT_SNAP_NEXT,
    OPT_INPUT,
    OPT_OUTPUT,
    OPT_UNITS,
    OPT_XC,
    OPT_YC,
    OPT_ZC,
    OPT_LBOX,
    OPT_ITMAX,
    OPT_ZOOM,
    OPT_ZOOM_FACTOR,
    OPT_ROT_DANGLE,
    OPT_ROT_AXIS,
    OPT_PTYPE,
    OPT_SCENE,
    OPT_NUM_NGB,
    OPT_SPH_ETA,
    OPT_SPH_CACHE,
    OPT_INTERP_FRAC,
    OPT_NGRID_Z,
    OPT_ALL_TYPES,
    OPT_GAS,
    OPT_DARK_MATTER,
    OPT_STARS,
    OPT_REVERSE_COLORMAP,
    OPT_LINEAR_SCALE,
    OPT_NO_AUTO_LEVELS,
    OPT_LOCK_LEVELS,
    OPT_NO_INPAINT,
    OPT_FAST_SMOOTH,
    OPT_LAYERS, OPT_IMAGE_SIZE, OPT_DEPTH, OPT_SPIN, OPT_TILT,
    OPT_LAYER_NGB, OPT_GAS_SUPPORT, OPT_CAMERA, OPT_SPHERE, OPT_FRAMES,
} option_id_t;

typedef struct {
    const char *name;
    option_id_t id;
    int is_flag;
} option_t;

static const option_t options[] = {
    {"snap_a", OPT_SNAP_A, 0},
    {"snap_b", OPT_SNAP_B, 0},
    {"snap_prev", OPT_SNAP_PREV, 0},
    {"snap_next", OPT_SNAP_NEXT, 0},
    {"input", OPT_INPUT, 0},
    {"output", OPT_OUTPUT, 0},
    {"units", OPT_UNITS, 0},
    {"xc", OPT_XC, 0},
    {"yc", OPT_YC, 0},
    {"zc", OPT_ZC, 0},
    {"lbox", OPT_LBOX, 0},
    {"itmax", OPT_ITMAX, 0},
    {"zoom", OPT_ZOOM, 0},
    {"zoom_factor", OPT_ZOOM_FACTOR, 0},
    {"rot_dangle", OPT_ROT_DANGLE, 0},
    {"rot_axis", OPT_ROT_AXIS, 0},
    {"ptype", OPT_PTYPE, 0},
    {"scene", OPT_SCENE, 0},
    {"num_ngb", OPT_NUM_NGB, 0},
    {"sph_eta", OPT_SPH_ETA, 0},
    {"sph_cache", OPT_SPH_CACHE, 0},
    {"interp_frac", OPT_INTERP_FRAC, 0},
    {"ngrid_z", OPT_NGRID_Z, 0},
    {"all_types", OPT_ALL_TYPES, 1},
    {"gas", OPT_GAS, 1},
    {"dark_matter", OPT_DARK_MATTER, 1},
    {"stars", OPT_STARS, 1},
    {"reverse_colormap", OPT_REVERSE_COLORMAP, 1},
    {"linear_scale", OPT_LINEAR_SCALE, 1},
    {"no_auto_levels", OPT_NO_AUTO_LEVELS, 1},
    {"lock_levels", OPT_LOCK_LEVELS, 1},
    {"no_inpaint", OPT_NO_INPAINT, 1},
    {"fast_smooth", OPT_FAST_SMOOTH, 1},
    {"layers", OPT_LAYERS, 0},
    {"image_size", OPT_IMAGE_SIZE, 0},
    {"depth", OPT_DEPTH, 0},
    {"spin", OPT_SPIN, 0},
    {"tilt", OPT_TILT, 0},
    {"layer_ngb", OPT_LAYER_NGB, 0},
    {"gas_support", OPT_GAS_SUPPORT, 0},
    {"camera", OPT_CAMERA, 0},
    {"sphere", OPT_SPHERE, 0},
    {"frames", OPT_FRAMES, 0},
    {"colormap", OPT_RENDER, 0},
    {"opacity", OPT_RENDER, 0},
    {"opacity_func", OPT_RENDER, 0},
    {"opacity_gamma", OPT_RENDER, 0},
    {"opacity_threshold", OPT_RENDER, 0},
    {"vmin", OPT_RENDER, 0},
    {"vmax", OPT_RENDER, 0},
    {"colormap_file", OPT_RENDER, 0},
    {"bg_color", OPT_RENDER, 0},
    {"auto_pct_lo", OPT_RENDER, 0},
    {"auto_pct_hi", OPT_RENDER, 0},
    {"snap_dt", OPT_REMOVED, 0},
};

static const option_t *find_option(const char *name)
{
    for (size_t i = 0; i < sizeof(options) / sizeof(options[0]); i++)
        if (strcmp(name, options[i].name) == 0) return &options[i];
    return NULL;
}

static void add_particle_type(cli_args_t *args, int type)
{
    if (type < 0 || type >= (int)(sizeof(int) * CHAR_BIT)) return;
    if (!args->ptype_explicit) {
        args->ptype_mask = 0;
        args->ptype_explicit = 1;
    }
    args->ptype_mask |= 1U << type;
}

static int apply_option(cli_args_t *args, const option_t *option, const char *value)
{
    int enabled = option->is_flag && (strcmp(value, "true") == 0 || strcmp(value, "yes") == 0 ||
                                     strcmp(value, "on") == 0 || strcmp(value, "1") == 0);
    switch (option->id) {
    case OPT_SNAP_A:
        snprintf(args->snap_a, sizeof(args->snap_a), "%s", value);
        break;
    case OPT_SNAP_B:
        snprintf(args->snap_b, sizeof(args->snap_b), "%s", value);
        break;
    case OPT_SNAP_PREV:
        snprintf(args->snap_prev, sizeof(args->snap_prev), "%s", value);
        break;
    case OPT_SNAP_NEXT:
        snprintf(args->snap_next, sizeof(args->snap_next), "%s", value);
        break;
    case OPT_INPUT:
        snprintf(args->file_root, sizeof(args->file_root), "%s", value);
        break;
    case OPT_OUTPUT:
        snprintf(args->image_file_root, sizeof(args->image_file_root), "%s", value);
        break;
    case OPT_UNITS:
        args->boxunits = atoi(value);
        break;
    case OPT_XC:
        args->xcen = atof(value);
        break;
    case OPT_YC:
        args->ycen = atof(value);
        break;
    case OPT_ZC:
        args->zcen = atof(value);
        break;
    case OPT_LBOX:
        args->lbox = atof(value);
        break;
    case OPT_ITMAX:
        args->itmax = atoi(value);
        break;
    case OPT_ZOOM:
        args->zoom = atoi(value);
        break;
    case OPT_ZOOM_FACTOR: {
        float factor = (float)atof(value);
        if (factor > 0 && factor < 1)
            args->zoom_factor = factor;
        else
            fprintf(stderr, "zoom_factor must be in (0,1), got '%s' — ignored\n", value);
        break;
    }
    case OPT_ROT_DANGLE:
        args->rot_dangle = atof(value);
        break;
    case OPT_ROT_AXIS: {
        float x, y, z;
        if (sscanf(value, "%f,%f,%f", &x, &y, &z) == 3) {
            float length = sqrtf(x*x + y*y + z*z);
            if (length > 0) {
                args->rot_axis[0] = x / length;
                args->rot_axis[1] = y / length;
                args->rot_axis[2] = z / length;
                break;
            }
        }
        fprintf(stderr, "rot_axis expects a nonzero x,y,z vector, got '%s' — ignored\n", value);
        break;
    }
    case OPT_PTYPE:
        add_particle_type(args, atoi(value));
        break;
    case OPT_SCENE:
        apply_scene_preset(args, value);
        break;
    case OPT_NUM_NGB:
        args->num_ngb = atoi(value);
        break;
    case OPT_SPH_ETA:
        args->sph_eta = atof(value);
        break;
    case OPT_SPH_CACHE:
        snprintf(args->sph_cache, sizeof(args->sph_cache), "%s", value);
        break;
    case OPT_INTERP_FRAC:
        args->interp_frac = (float)atof(value);
        args->interp_frac_set = 1;
        break;
    case OPT_NGRID_Z:
        args->ngrid_z = atoi(value);
        break;
    case OPT_ALL_TYPES:
        if (enabled) {
            args->ptype_mask = -1;
            args->ptype_explicit = 1;
        }
        break;
    case OPT_GAS:
        if (enabled) add_particle_type(args, 0);
        break;
    case OPT_DARK_MATTER:
        if (enabled) add_particle_type(args, 1);
        break;
    case OPT_STARS:
        if (enabled) add_particle_type(args, 4);
        break;
    case OPT_REVERSE_COLORMAP:
        if (enabled) args->rcfg.reverse = 1;
        break;
    case OPT_LINEAR_SCALE:
        if (enabled) args->rcfg.log_scale = 0;
        break;
    case OPT_NO_AUTO_LEVELS:
        if (enabled) args->rcfg.auto_levels = 0;
        break;
    case OPT_LOCK_LEVELS:
        args->lock_levels = enabled;
        break;
    case OPT_NO_INPAINT:
        args->no_inpaint = enabled;
        break;
    case OPT_FAST_SMOOTH:
        args->fast_smooth = enabled;
        break;

    case OPT_LAYERS:
        snprintf(args->layers_file, sizeof(args->layers_file), "%s", value);
        break;
    case OPT_IMAGE_SIZE:
        if (sscanf(value, "%d,%d", &args->image_nx, &args->image_ny) != 2) {
            fprintf(stderr, "image_size expects nx,ny\n");
            return -1;
        }
        break;
    case OPT_DEPTH:
        args->depth = atof(value);
        break;
    case OPT_SPIN:
        args->spin = atof(value);
        break;
    case OPT_TILT:
        args->tilt = atof(value);
        break;
    case OPT_LAYER_NGB:
        args->layer_ngb = atoi(value);
        break;
    case OPT_GAS_SUPPORT:
        args->gas_support = atof(value);
        break;
    case OPT_CAMERA:
        snprintf(args->camera_file, sizeof(args->camera_file), "%s", value);
        break;
    case OPT_SPHERE:
        args->sphere = atof(value);
        break;
    case OPT_FRAMES:
        if (sscanf(value, "%d,%d", &args->frame_first, &args->frame_last) != 2) {
            fprintf(stderr, "frames expects first,last\n");
            return -1;
        }
        break;
    case OPT_RENDER:
        render_config_parse_arg(&args->rcfg, option->name, value);
        break;
    case OPT_REMOVED:
        fprintf(stderr, "snap_dt is no longer supported; interpolation requires snap_a and snap_b\n");
        return -1;
    }
    return 0;
}

int apply_config_option(cli_args_t *args, const char *name, const char *value)
{
    const option_t *option = find_option(name);
    if (!option) {
        fprintf(stderr, "config: unknown key '%s' — ignored\n", name);
        return 0;
    }
    return apply_option(args, option, value);
}

int parse_args(int argc, char *argv[], cli_args_t *args)
{
    for (int i = 1; i < argc; i++) {
        const char *arg = argv[i];
        if (strcmp(arg, "-config") == 0) {
            if (++i == argc) {
                fprintf(stderr, "Error: -config requires a path\n");
                return -1;
            }
            snprintf(args->config_path, sizeof(args->config_path), "%s", argv[i]);
            continue;
        }
        const option_t *option = arg[0] == '-' ? find_option(arg + 1) : NULL;
        if (!option) {
            fprintf(stderr, "Warning: unknown argument '%s' — ignored\n", arg);
            continue;
        }
        const char *value = "true";
        if (!option->is_flag && option->id != OPT_REMOVED) {
            if (++i == argc) {
                fprintf(stderr, "Error: %s requires a value\n", arg);
                return -1;
            }
            value = argv[i];
        }
        if (apply_option(args, option, value) != 0) return -1;
    }
    return 0;
}

const char *interpolation_error(const cli_args_t *args)
{
    int requested = args->interp_frac_set || args->interp_frac != 0.0f ||
                    args->snap_a[0] || args->snap_b[0] ||
                    args->snap_prev[0] || args->snap_next[0];
    if (!requested) return NULL;
    if (!args->snap_a[0] || !args->snap_b[0])
        return "interpolation requires at least two snapshots: set both -snap_a and -snap_b";
    if (strcmp(args->snap_a, args->snap_b) == 0)
        return "interpolation requires two different snapshots for -snap_a and -snap_b";
    /* Check IEEE float bits: -ffast-math can optimize isfinite() away. */
    uint32_t frac_bits;
    memcpy(&frac_bits, &args->interp_frac, sizeof(frac_bits));
    if ((frac_bits & UINT32_C(0x7f800000)) == UINT32_C(0x7f800000) ||
        args->interp_frac < 0.0f || args->interp_frac > 1.0f)
        return "interp_frac must be in [0,1]";
    if (args->snap_next[0] && !args->snap_prev[0])
        return "snap_next requires snap_prev for Catmull-Rom interpolation";
    return NULL;
}
