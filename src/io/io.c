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

void check_input_filenames(char *filename, char *buffer, int isHDF5,
                            int *isDistributed)
{
    FILE *infile;

    if (isHDF5 == 1) {
        SnapFormat = 3;
        if (ThisTask == 0) {
            fprintf(stdout, "Assuming HDF5 input...\n");
            fflush(stdout);
        }
        sprintf(filename, "%s.hdf5", buffer);
    } else {
        sprintf(filename, "%s", buffer);
    }

    if ((infile = fopen(filename, "r")) == NULL) {
        if (isHDF5 == 1)
            sprintf(filename, "%s.0.hdf5", buffer);
        else
            sprintf(filename, "%s.0", buffer);

        if ((infile = fopen(filename, "r")) == NULL) {
            if (ThisTask == 0) {
                fprintf(stdout, "Error: cannot find input file\n");
                fflush(stdout);
            }
#ifdef ENABLE_MPI
            MPI_Finalize();
#endif
            exit(0);
        } else {
            fclose(infile);
            *isDistributed = 1;
            if (ThisTask == 0) {
                fprintf(stdout, "Assuming distributed files...\n");
                fflush(stdout);
            }
        }
    } else {
        fclose(infile);
        if (ThisTask == 0) {
            fprintf(stdout, "Filename: %s\n", filename);
            fflush(stdout);
        }
    }
}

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

static void particle_count_error(const char *message)
{
    fprintf(stderr, "Snapshot particle counts: %s\n", message);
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
    if (attr < 0) particle_count_error("missing count attribute");
    hid_t space = H5Aget_space(attr);
    hssize_t n = H5Sget_simple_extent_npoints(space);
    int rank = H5Sget_simple_extent_ndims(space);
    H5Sclose(space);
    if (rank != 1 || n < 1 || n > MAX_TYPE_PROBE) {
        H5Aclose(attr);
        particle_count_error("invalid count attribute length");
    }
    memset(counts, 0, MAX_TYPE_PROBE * sizeof(*counts));
    herr_t status = H5Aread(attr, H5T_NATIVE_UINT64, counts);
    H5Aclose(attr);
    if (status < 0) particle_count_error("cannot read count attribute");
    return (int)n;
}

void read_hdf5_header(const char *filename, struct sim_info *header,
                       uint64_t *NumPart)
{
    hdf5_file = H5Fopen(filename, H5F_ACC_RDONLY, H5P_DEFAULT);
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
        particle_count_error("per-file and total type counts differ");
    uint64_t total = 0;
    for (int i = 0; i < num_types; i++) {
        header->nall[i] = counts[i];
        if (counts[i] > UINT64_MAX - total)
            particle_count_error("snapshot particle total exceeds uint64_t range");
        total += counts[i];
    }
    /* NumPart_Total is already global, including for distributed snapshots. */
    *NumPart = total;

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "Redshift");
    hdf5_status = H5Aread(hdf5_attribute, H5T_NATIVE_DOUBLE, &(header->redshift));
    hdf5_status = H5Aclose(hdf5_attribute);

    header->time = 1.0 / (1.0 + header->redshift);

    hdf5_attribute = H5Aopen_name(hdf5_headergrp, "BoxSize");
    hdf5_status = H5Aread(hdf5_attribute, H5T_NATIVE_DOUBLE, &(header->BoxSize));
    hdf5_status = H5Aclose(hdf5_attribute);

    hdf5_status = H5Gclose(hdf5_headergrp);
    hdf5_status = H5Fclose(hdf5_file);
}

/* ------------------------------------------------------------------ */
/* Gadget binary header reader                                          */
/*                                                                      */
/* The Gadget binary header block is always 256 bytes and stores       */
/* exactly GADGET_MAX_TYPES (6) entries for npart, massarr, nall.      */
/* After reading we count how many of those type slots are non-zero    */
/* and set header->num_types accordingly.                               */
/* ------------------------------------------------------------------ */
void read_gadget_binary_header(const char *filename, struct sim_info *header,
                                uint64_t *NumPart)
{
    int i;
    
    uint64_t NumPartInFile=0;
    
    FILE *infile;
    int64_t fileoffset;
    int dummy;

    /* Temporary fixed-width buffers matching the on-disk layout */
    uint32_t tmp_npart[GADGET_MAX_TYPES] = {0};
    double tmp_massarr[GADGET_MAX_TYPES] = {0};
    uint32_t tmp_nall [GADGET_MAX_TYPES] = {0};

    infile = fopen(filename, "r");
    fread(&dummy, sizeof(int), 1, infile);
    SnapFormat = (dummy == 8) ? 2 : 1;
    rewind(infile);

    fileoffset = (SnapFormat == 2)
        ? sizeof(int) + 4 * sizeof(char) + 2 * sizeof(int) + sizeof(int)
        : sizeof(int);

    fseek(infile, fileoffset, SEEK_SET);
    fread(tmp_npart, sizeof(int), GADGET_MAX_TYPES, infile);

    fileoffset += GADGET_MAX_TYPES * sizeof(int);
    fseek(infile, fileoffset, SEEK_SET);
    fread(tmp_massarr, sizeof(double), GADGET_MAX_TYPES, infile);

    double tmp_time;
    fread(&tmp_time, sizeof(double), 1, infile);
    header->time = tmp_time;

    fileoffset += GADGET_MAX_TYPES * sizeof(double)
                + 2 * sizeof(double)
                + 2 * sizeof(int);
    fseek(infile, fileoffset, SEEK_SET);
    fread(tmp_nall, sizeof(int), GADGET_MAX_TYPES, infile);

    fileoffset += 7 * sizeof(int);
    fseek(infile, fileoffset, SEEK_SET);
    fread(&(header->NumFiles), sizeof(int),    1, infile);
    fread(&(header->BoxSize),  sizeof(double), 1, infile);

    fclose(infile);

    /*
     * Determine num_types: count how many type slots have any particles
     * in either npart or nall.  Fall back to GADGET_MAX_TYPES if all
     * are zero (shouldn't happen with a valid file).
     */
    int num_types = 0;
    for (i = 0; i < GADGET_MAX_TYPES; i++)
        if (tmp_npart[i] > 0 || tmp_nall[i] > 0)
            num_types = i + 1;
    if (num_types == 0) num_types = GADGET_MAX_TYPES;

    sim_info_alloc(header, num_types);

    for (i = 0; i < num_types; i++) {
        header->npart  [i] = tmp_npart  [i];
        header->nall   [i] = tmp_nall   [i];
        header->massarr[i] = tmp_massarr[i];
        NumPartInFile      += tmp_npart[i];

        if (ThisTask == 0) {
            fprintf(stdout,
                    "Species %d : n_in_file %" PRIu64 ", n_in_snapshot %" PRIu64 "\n",
                    i, header->npart[i], header->nall[i]);
            fflush(stdout);
        }
        *NumPart += header->nall[i];
    }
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
    char filename[256], groupname[64];
    float *dummy;
    uint64_t *int_dummy;
    
    /* Per-file npart: size up to MAX_TYPE_PROBE */
    uint64_t tmp_npart[MAX_TYPE_PROBE];

    for (nfile = 0; nfile < NumFiles; nfile++) {
        if (NumFiles > 1)
            sprintf(filename, "%s.%d.hdf5", temp, nfile);
        else
            sprintf(filename, "%s.hdf5", temp);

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
                particle_count_error("particle read exceeds buffer or index size limits");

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

/* ------------------------------------------------------------------ */
/* Gadget binary particle reader                                        */
/*                                                                      */
/* Uses header->num_types for all loops instead of the hard-coded 6.   */
/* ------------------------------------------------------------------ */
void read_particles_from_gadget_binary(const char *temp, float *x, float *y,
                                       float *z, int *ptype, int NumFiles,
                                       uint64_t *NThisTask)
{
    int i, j, nfile;
    float pos[3];
    uint64_t *pid;
    uint32_t tmp_npart[GADGET_MAX_TYPES];
    char filename[256];
    uint64_t NumPartInFile;
    int64_t fileoffset;
    FILE *infile;
    int blksize;

    *NThisTask = 0;

    for (nfile = 0; nfile < NumFiles; nfile++) {
        if (NumFiles > 1)
            sprintf(filename, "%s.%d", temp, nfile);
        else
            sprintf(filename, "%s", temp);

        infile = fopen(filename, "r");
        fread(&blksize, sizeof(int), 1, infile);
        SnapFormat = (blksize == 8) ? 2 : 1;
        rewind(infile);

        fileoffset = (SnapFormat == 2)
            ? sizeof(int) + 4 * sizeof(char) + 2 * sizeof(int) + sizeof(int)
            : sizeof(int);

        fseek(infile, fileoffset, SEEK_SET);

        NumPartInFile = 0;
        memset(tmp_npart, 0, sizeof(tmp_npart));
        fread(tmp_npart, sizeof(int), GADGET_MAX_TYPES, infile);
        for (i = 0; i < GADGET_MAX_TYPES; i++)
            NumPartInFile += tmp_npart[i];

        /* Skip over the rest of the 256-byte header block plus its
           Fortran record delimiters, then the SnapFormat-2 block
           descriptor if present */
        fileoffset += 256 + sizeof(int);
        if (SnapFormat == 2)
            fileoffset += sizeof(int) + 4 * sizeof(char)
                        + 2 * sizeof(int) + sizeof(int);

        fseek(infile, fileoffset, SEEK_SET);

        fprintf(stdout, "Reading %" PRIu64 " particles from %s on Task %d...\n",
                NumPartInFile, filename, ThisTask);
        fflush(stdout);

        /* Seek to this task's share of the position block */
        fileoffset += (uint64_t)3 * ThisTask
                      * (NumPartInFile / NTask) * sizeof(float);
        fseek(infile, fileoffset, SEEK_SET);

        uint64_t local_n = NumPartInFile / (uint64_t)NTask;
        uint64_t base_nthistask = *NThisTask;
        if (local_n > SIZE_MAX / sizeof(uint64_t))
            particle_count_error("binary particle index array size overflow");
        pid = (uint64_t *)malloc((size_t)local_n * sizeof(uint64_t));

        for (uint64_t particle = (uint64_t)ThisTask * local_n;
             particle < (uint64_t)(ThisTask + 1) * local_n; particle++) {
            fread(&pos, 3 * sizeof(float), 1, infile);
            x[*NThisTask] = pos[0];
            y[*NThisTask] = pos[1];
            z[*NThisTask] = pos[2];
            pid[*NThisTask - base_nthistask] = particle;
            (*NThisTask)++;
        }

        /*
         * Assign particle types: build a cumulative count array from
         * tmp_npart (only up to GADGET_MAX_TYPES, which is what's in
         * the binary file), then determine which type each particle
         * belongs to.
         */
        uint64_t counts[GADGET_MAX_TYPES];
        uint64_t running = 0;
        for (j = 0; j < GADGET_MAX_TYPES; j++) {
            running      += tmp_npart[j];
            counts[j]     = running;
        }

        uint64_t local_count = *NThisTask - base_nthistask;
        for (uint64_t j = 0; j < local_count; j++) {
            int t = 0;
            while (t < GADGET_MAX_TYPES - 1 && counts[t] <= (uint64_t)pid[j])
                t++;
            ptype[base_nthistask + j] = t;
        }

        free(pid);
        fclose(infile);
    }
}
