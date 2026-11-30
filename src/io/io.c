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

/* ------------------------------------------------------------------ */
/* Helpers                                                              */
/* ------------------------------------------------------------------ */

/* ------------------------------------------------------------------ */
/* HDF5 header reader                                                   */
/*                                                                      */
/* Reads the particle-type array length from NumPart_ThisFile, so the */
/* reader supports the type count recorded by the snapshot writer.     */
/* ------------------------------------------------------------------ */

static int rank_g;
static hsize_t dims_g[2], count_g[2], start_g[2];

static hid_t hdf5_file, hdf5_headergrp, hdf5_grp;
static hid_t hdf5_attribute;
static hid_t hdf5_datatype, hdf5_dataset;
static hid_t hdf5_dataspace_in_file, hdf5_dataspace_in_memory;
static hid_t hdf5_status;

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

void read_hdf5_header(const char *root, struct sim_info *header,
                       uint64_t *NumPart)
{
    char filename[1024];
    snapshot_filename(filename, root, -1);
    hdf5_file = H5Fopen(filename, H5F_ACC_RDONLY, H5P_DEFAULT);
    if (hdf5_file < 0) snapshot_error(filename);
    hdf5_headergrp = H5Gopen(hdf5_file, "/Header");

    uint64_t counts[MAX_TYPE_PROBE];
    int num_types = read_hdf5_counts(hdf5_headergrp, "NumPart_ThisFile", counts);
    sim_info_alloc(header, num_types);
    for (int i = 0; i < num_types; i++) {
        header->npart[i] = counts[i];
        if (ThisTask == 0)
            fprintf(stdout, "Species %d : n_in_file %" PRIu64 "\n",
                    i, header->npart[i]);
    }

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "NumFilesPerSnapshot");
    hdf5_status = H5Aread(hdf5_attribute, H5T_NATIVE_INT, &(header->NumFiles));
    hdf5_status = H5Aclose(hdf5_attribute);

    int total_types = read_hdf5_counts(hdf5_headergrp, "NumPart_Total", counts);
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

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "Redshift");
    hdf5_status = H5Aread(hdf5_attribute, H5T_NATIVE_DOUBLE, &(header->redshift));
    hdf5_status = H5Aclose(hdf5_attribute);

    header->time = 1.0 / (1.0 + header->redshift);

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "BoxSize");
    hid_t box_space = H5Aget_space(hdf5_attribute);
    hssize_t axes = H5Sget_simple_extent_npoints(box_space);
    H5Sclose(box_space);
    double box[3];
    if ((axes != 1 && axes != 3) ||
        H5Aread(hdf5_attribute, H5T_NATIVE_DOUBLE, box) < 0)
        snapshot_error("invalid BoxSize attribute");
    if (axes == 3 && (box[0] != box[1] || box[0] != box[2]))
        snapshot_error("renderer requires a cubic BoxSize");
    header->BoxSize = box[0];
    hdf5_status = H5Aclose(hdf5_attribute);

    hdf5_status = H5Gclose(hdf5_headergrp);
    hdf5_status = H5Fclose(hdf5_file);
}

/* ------------------------------------------------------------------ */
/* HDF5 particle reader                                                 */
/*                                                                      */
/* Iterates over all /PartTypeN groups that actually exist in the file, */
/* so it naturally handles any number of types.                         */
/* ------------------------------------------------------------------ */
void read_particles_from_hdf5(const char *temp, float *x, float *y, float *z,
                              uint64_t *partid,
                              int *ptype, int NumFiles,
                              uint64_t *NThisTask)
{
    int i, nfile;
    hsize_t j, k;
    char filename[1024], groupname[64];
    float *dummy;
    uint64_t *int_dummy;
    
    /* Per-file npart: size up to MAX_TYPE_PROBE */
    uint64_t tmp_npart[MAX_TYPE_PROBE];

    for (nfile = 0; nfile < NumFiles; nfile++) {
        snapshot_filename(filename, temp, NumFiles > 1 ? nfile : -1);

        hdf5_file = H5Fopen(filename, H5F_ACC_RDONLY, H5P_DEFAULT);

        /* Read NumPart_ThisFile to know how many particles of each type */
        hdf5_headergrp = H5Gopen(hdf5_file, "/Header");
        int num_types_in_file = read_hdf5_counts(
            hdf5_headergrp, "NumPart_ThisFile", tmp_npart);
        hdf5_status = H5Gclose(hdf5_headergrp);

        /* Loop over every type slot reported by the header */
        for (i = 0; i < num_types_in_file; i++) {
            if (tmp_npart[i] <= 0) continue;

            uint64_t base_nthistask = *NThisTask;

            /* Divide before multiplying to avoid overflow for large counts. */
            uint64_t q = tmp_npart[i] / (uint64_t)NTask;
            uint64_t r = tmp_npart[i] % (uint64_t)NTask;
            hsize_t start = q * (uint64_t)ThisTask
                          + r * (uint64_t)ThisTask / (uint64_t)NTask;
            hsize_t end = q * (uint64_t)(ThisTask + 1)
                        + r * (uint64_t)(ThisTask + 1) / (uint64_t)NTask;
            hsize_t per_task = end - start;
            if (per_task > SIZE_MAX / (3 * sizeof(float)) ||
                per_task > SIZE_MAX / sizeof(uint64_t) ||
                per_task > UINT64_MAX - *NThisTask)
                snapshot_error("particle read exceeds buffer or index size limits");

            sprintf(groupname, "/PartType%d", i);
            if (H5Lexists(hdf5_file, groupname, H5P_DEFAULT) <= 0) continue;

            hdf5_grp     = H5Gopen(hdf5_file, groupname);
            
            // First read in Coordinates
            hdf5_dataset = H5Dopen(hdf5_grp, "Coordinates");
            hdf5_datatype = H5Tcopy(H5T_NATIVE_FLOAT);

            rank_g    = 2;
            dims_g[1] = 3;
            dims_g[0] = tmp_npart[i];
            hdf5_dataspace_in_file = H5Screate_simple(rank_g, dims_g, NULL);

            dims_g[0] = per_task;
            hdf5_dataspace_in_memory = H5Screate_simple(rank_g, dims_g, NULL);

            start_g[0] = start;
            start_g[1] = 0;
            count_g[0] = per_task;
            count_g[1] = 3;

            hdf5_status = H5Sselect_hyperslab(hdf5_dataspace_in_file,
                                               H5S_SELECT_SET,
                                               start_g, NULL, count_g, NULL);

            dummy = (float *)malloc(3 * sizeof(float) * per_task);
            hdf5_status = H5Dread(hdf5_dataset, hdf5_datatype,
                                   hdf5_dataspace_in_memory,
                                   hdf5_dataspace_in_file,
                                   H5P_DEFAULT, dummy);

            k = 0;
            for (j = 0; j < per_task; j++) {
                x[base_nthistask + j] = dummy[k];
                y[base_nthistask + j] = dummy[k + 1];
                z[base_nthistask + j] = dummy[k + 2];
                ptype[base_nthistask + j] = i;
                k += 3;
            }
            free(dummy);

            hdf5_status = H5Sclose(hdf5_dataspace_in_memory);
            hdf5_status = H5Sclose(hdf5_dataspace_in_file);
            hdf5_status = H5Tclose(hdf5_datatype);
            hdf5_status = H5Dclose(hdf5_dataset);
           
            if (partid != NULL) {
                // And then the ParticleIDs
                hdf5_dataset = H5Dopen(hdf5_grp, "ParticleIDs");
                hdf5_datatype = H5Tcopy(H5T_NATIVE_UINT64);
                
                rank_g    = 1;
                dims_g[1] = 1;
                dims_g[0] = tmp_npart[i];
                hdf5_dataspace_in_file = H5Screate_simple(rank_g, dims_g, NULL);
                
                dims_g[0] = per_task;
                hdf5_dataspace_in_memory = H5Screate_simple(rank_g, dims_g, NULL);
                
                start_g[0] = start;
                start_g[1] = 0;
                count_g[0] = per_task;
                count_g[1] = 1;
                
                hdf5_status = H5Sselect_hyperslab(hdf5_dataspace_in_file,
                                                  H5S_SELECT_SET,
                                                  start_g, NULL, count_g, NULL);
                
                int_dummy = malloc(sizeof(uint64_t) * per_task);
                
                hdf5_status = H5Dread(hdf5_dataset, hdf5_datatype,
                                      hdf5_dataspace_in_memory,
                                      hdf5_dataspace_in_file,
                                      H5P_DEFAULT, int_dummy);
                
                for (j = 0; j < per_task; j++)
                    partid[base_nthistask + j] = int_dummy[j];
                
                free(int_dummy);
                
                hdf5_status = H5Sclose(hdf5_dataspace_in_memory);
                hdf5_status = H5Sclose(hdf5_dataspace_in_file);
                hdf5_status = H5Tclose(hdf5_datatype);
                hdf5_status = H5Dclose(hdf5_dataset);
            }
                            
            hdf5_status = H5Gclose(hdf5_grp);
            
            *NThisTask += per_task;
        }
        hdf5_status = H5Fclose(hdf5_file);
    }

    fflush(stdout);
}
