#!/bin/bash
# =============================================================================
# 04. NMF input preparation and per-sample NMF were run on a Linux server with this bash script (04_nmf.R).
# =============================================================================
set -euo pipefail
export OMP_NUM_THREADS=1    # single-threaded BLAS; parallelism comes from the forked NMF runs

Rscript 04_nmf.R
