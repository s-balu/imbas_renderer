# =============================================================================
# imbas_renderer — Config.mk
# =============================================================================

# OpenMP and MPI: 1 enables, 0 disables.
ENABLE_OPENMP ?= 1
ENABLE_MPI    ?= 0

OPT += -DCIC		# Include CIC
OPT += -DCIC_STRIP_HEIGHT=64
OPT += -DMAX_H_DEPOSIT_PX=8
OPT += -DMIN_RHO_FRAC=0.1
OPT += -DIMAGE_DIMENSIONX=1024
OPT += -DIMAGE_DIMENSIONY=1024
#OPT += -DMAX_H_VOXELS=8
#OPT += -DLONG_IDS
#OPT += -DVELOCITIES
#OPT += -DIMAGE
#OPT += -DDEBUG
#OPT += -DSCATTER_DECOMPOSITION
#OPT += -DNONPERIODIC
#OPT += -DKERNEL_SMOOTHING
#OPT += -DSMOOTH_GRID=512

# ---------------------------------------------------------------------------
# Target system  (uncomment exactly one)
# ---------------------------------------------------------------------------
SYSTEM ?= MacBook
#SYSTEM ?= MacPro
#SYSTEM ?= OzSTAR
#SYSTEM ?= Setonix
#SYSTEM ?= Naranjo

