#!/bin/bash
# =============================================================================
# 01. inferCNV was run on a Linux server with this bash script (01_inferCNV.R, num_threads = 32).
# =============================================================================
set -e

Rscript 01_inferCNV.R
