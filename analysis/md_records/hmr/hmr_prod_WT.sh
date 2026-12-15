#!/bin/sh
#PJM -L "rscgrp=small"
#PJM -L "node=2"
#PJM --mpi "proc=8"
#PJM -L "elapse=04:00:00"
#PJM -j
#PJM -S

module switch lang/tcsds-1.2.43

export OMP_NUM_THREADS=12
export PLE_MPI_STD_EMPTYFILE=off

bindir=${GENESIS_BIN:?Set GENESIS_BIN to the GENESIS binary directory}

mpiexec "$bindir/spdyn" INP_hmr_WT
