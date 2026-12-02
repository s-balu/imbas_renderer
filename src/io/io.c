#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <inttypes.h>
#include <limits.h>

#include <hdf5.h>

#ifdef ENABLE_MPI
#include <mpi.h>
#endif

#include "header.h"

#define MAX_TYPE_PROBE 32

static void snapshot_error(const char *message)
{
    fprintf(stderr, "Snapshot input: %s\n", message);
#ifdef ENABLE_MPI
    MPI_Abort(MPI_COMM_WORLD, 1);
#endif
    exit(EXIT_FAILURE);
}

/* GADGET-4 stores NumPart_Total directly as uint64. HDF5 converts
 * narrower integer attributes to uint64 without truncating large totals. */
static int read_hdf5_counts(hid_t group, const char *name,
                            uint64_t counts[MAX_TYPE_PROBE])
{
    hid_t attr = H5Aopen_name(group, name);
    if (attr < 0) snapshot_error("missing count attribute");
    hid_t space = H5Aget_space(attr);
    hssize_t n = H5Sget_simple_extent_npoints(space);
    int rank = H5Sget_simple_extent_ndims(space);
    H5Sclose(space);
    if (rank != 1 || n < 1 || n > MAX_TYPE_PROBE) {
        H5Aclose(attr);
        snapshot_error("invalid count attribute length");
    }
    memset(counts, 0, MAX_TYPE_PROBE * sizeof(*counts));
    herr_t status = H5Aread(attr, H5T_NATIVE_UINT64, counts);
    H5Aclose(attr);
    if (status < 0) snapshot_error("cannot read count attribute");
    return (int)n;
}

/* All input roots are held in cli_args_t fields of at most 512 bytes. */
static void snapshot_filename(char filename[1024], const char *root, int part)
{
    if (part < 0) {
        snprintf(filename, 1024, "%s.hdf5", root);
        FILE *file = fopen(filename, "rb");
        if (file) {
            fclose(file);
            return;
        }
        part = 0;
    }
    snprintf(filename, 1024, "%s.%d.hdf5", root, part);
}

static void read_scalar_attribute(hid_t group, const char *name, hid_t type, void *value)
{
    hid_t attr = H5Aopen_name(group, name);
    if (attr < 0) snapshot_error(name);
    hid_t space = H5Aget_space(attr);
    if (H5Sget_simple_extent_npoints(space) != 1 ||
        H5Aread(attr, type, value) < 0)
        snapshot_error(name);
    H5Sclose(space);
    H5Aclose(attr);
}

void read_hdf5_header(const char *root, struct sim_info *header,
                       uint64_t *NumPart)
{
    char filename[1024];
    snapshot_filename(filename, root, -1);
    hid_t file = H5Fopen(filename, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (file < 0) snapshot_error(filename);
    hid_t group = H5Gopen(file, "/Header");
    if (group < 0) snapshot_error("missing Header group");

    uint64_t counts[MAX_TYPE_PROBE];
    int num_types = read_hdf5_counts(group, "NumPart_ThisFile", counts);
    sim_info_alloc(header, num_types);
    for (int i = 0; i < num_types; i++) {
        header->npart[i] = counts[i];
        if (ThisTask == 0)
            fprintf(stdout, "Species %d : n_in_file %" PRIu64 "\n",
                    i, header->npart[i]);
    }

    read_scalar_attribute(group, "NumFilesPerSnapshot", H5T_NATIVE_INT, &header->NumFiles);
    if (header->NumFiles < 1) snapshot_error("invalid NumFilesPerSnapshot");

    int total_types = read_hdf5_counts(group, "NumPart_Total", counts);
    if (total_types != num_types)
        snapshot_error("per-file and total type counts differ");
    uint64_t total = 0;
    for (int i = 0; i < num_types; i++) {
        header->nall[i] = counts[i];
        if (counts[i] > UINT64_MAX - total)
            snapshot_error("snapshot particle total exceeds uint64_t range");
        total += counts[i];
    }
    /* NumPart_Total is already global, including for distributed snapshots. */
    *NumPart = total;

    header->redshift = 0;
    if (H5Aexists(group, "Redshift") > 0)
        read_scalar_attribute(group, "Redshift", H5T_NATIVE_DOUBLE, &header->redshift);
    header->time = 1.0 / (1.0 + header->redshift);

    hid_t box_attr = H5Aopen_name(group, "BoxSize");
    if (box_attr < 0) snapshot_error("missing BoxSize");
    hid_t box_space = H5Aget_space(box_attr);
    hssize_t axes = H5Sget_simple_extent_npoints(box_space);
    H5Sclose(box_space);
    double box[3];
    if ((axes != 1 && axes != 3) ||
        H5Aread(box_attr, H5T_NATIVE_DOUBLE, box) < 0)
        snapshot_error("invalid BoxSize attribute");
    if (axes == 3 && (box[0] != box[1] || box[0] != box[2]))
        snapshot_error("renderer requires a cubic BoxSize");
    header->BoxSize = box[0];
    H5Aclose(box_attr);
    H5Gclose(group);
    H5Fclose(file);
}

uint64_t read_hdf5_local_count(const char *root, int files)
{
    uint64_t local_total = 0;
    for (int part = 0; part < files; part++) {
        char shard_root[1024];
        if (files > 1) snprintf(shard_root, sizeof(shard_root), "%s.%d", root, part);
        else snprintf(shard_root, sizeof(shard_root), "%s", root);
        struct sim_info header = {0};
        uint64_t total = 0;
        read_hdf5_header(shard_root, &header, &total);
        for (int type = 0; type < header.num_types; type++) {
            uint64_t count = header.npart[type];
            uint64_t q = count / (uint64_t)NTask;
            uint64_t r = count % (uint64_t)NTask;
            local_total += q + ((uint64_t)ThisTask < r);
        }
        sim_info_free(&header);
    }
    return local_total;
}

/* Read this rank's rows from Coordinates (N x 3) or ParticleIDs (N). */
static void read_dataset_rows(hid_t group, const char *name, hid_t type,
                              int rank, hsize_t rows, hsize_t first, hsize_t count,
                              void *destination)
{
    hid_t dataset = H5Dopen(group, name);
    if (dataset < 0) snapshot_error(name);
    hid_t file_space = H5Dget_space(dataset);
    hsize_t dims[2];
    if (H5Sget_simple_extent_ndims(file_space) != rank ||
        H5Sget_simple_extent_dims(file_space, dims, NULL) < 0 ||
        dims[0] != rows || (rank == 2 && dims[1] != 3))
        snapshot_error(name);

    hsize_t offset[] = {first, 0};
    hsize_t extent[] = {count, 3};
    hid_t memory_space = H5Screate_simple(rank, extent, NULL);
    if (memory_space < 0 ||
        H5Sselect_hyperslab(file_space, H5S_SELECT_SET, offset, NULL, extent, NULL) < 0 ||
        H5Dread(dataset, type, memory_space, file_space, H5P_DEFAULT, destination) < 0)
        snapshot_error(name);
    H5Sclose(memory_space);
    H5Sclose(file_space);
    H5Dclose(dataset);
}

void read_particles_from_hdf5(const char *root, float *x, float *y, float *z,
                              uint64_t *ids, int *ptype, float *snapshot_h, int files,
                              uint64_t capacity, uint64_t *particles_read)
{
    for (int part = 0; part < files; part++) {
        char filename[1024];
        snapshot_filename(filename, root, files > 1 ? part : -1);
        hid_t file = H5Fopen(filename, H5F_ACC_RDONLY, H5P_DEFAULT);
        if (file < 0) snapshot_error(filename);
        hid_t header = H5Gopen(file, "/Header");
        if (header < 0) snapshot_error("missing Header group");
        uint64_t counts[MAX_TYPE_PROBE];
        int types = read_hdf5_counts(header, "NumPart_ThisFile", counts);
        H5Gclose(header);

        for (int type = 0; type < types; type++) {
            /* Divide before multiplying so large row counts remain representable. */
            uint64_t q = counts[type] / (uint64_t)NTask;
            uint64_t r = counts[type] % (uint64_t)NTask;
            uint64_t rank = (uint64_t)ThisTask;
            uint64_t first = q * rank + r * rank / NTask;
            uint64_t end = q * (rank + 1) + r * (rank + 1) / NTask;
            uint64_t n = end - first;
            if (!n) continue;

            uint64_t base = *particles_read;
            if (base > capacity || n > capacity - base || n > SIZE_MAX / (3 * sizeof(float)))
                snapshot_error("particle count exceeds allocated capacity");
            char name[64];
            snprintf(name, sizeof(name), "/PartType%d", type);
            hid_t group = H5Gopen(file, name);
            if (group < 0) snapshot_error(name);

            float (*coords)[3] = malloc(n * sizeof(*coords));
            if (!coords) snapshot_error("cannot allocate coordinate buffer");
            read_dataset_rows(group, "Coordinates", H5T_NATIVE_FLOAT, 2,
                              counts[type], first, n, coords);
            for (uint64_t i = 0; i < n; i++) {
                x[base + i] = coords[i][0];
                y[base + i] = coords[i][1];
                z[base + i] = coords[i][2];
                ptype[base + i] = type;
            }
            free(coords);
            if (snapshot_h) {
                /* GADGET/GIZMO HSML is the support radius; our spline ends at 2h. */
                const char *fields[] = {"SmoothingLength", "KernelMaxRadius", "Hsml", "HSML"};
                for (size_t field = 0; field < sizeof(fields)/sizeof(fields[0]); field++) {
                    htri_t exists = H5Lexists(group, fields[field], H5P_DEFAULT);
                    if (exists < 0) snapshot_error(fields[field]);
                    if (!exists) continue;
                    float *h = snapshot_h + base;
                    read_dataset_rows(group, fields[field], H5T_NATIVE_FLOAT, 1,
                                      counts[type], first, n, h);
                    for (uint64_t i = 0; i < n; i++) {
                        /* Inspect IEEE bits because our build enables -ffast-math. */
                        uint32_t bits;
                        memcpy(&bits, &h[i], sizeof(bits));
                        h[i] = bits < UINT32_C(0x7f800000) ? 0.5f*h[i] : 0;
                    }
                    break;
                }
            }
            if (ids)
                read_dataset_rows(group, "ParticleIDs", H5T_NATIVE_UINT64, 1,
                                  counts[type], first, n, ids + base);
            H5Gclose(group);
            *particles_read += n;
        }
        H5Fclose(file);
    }
}
