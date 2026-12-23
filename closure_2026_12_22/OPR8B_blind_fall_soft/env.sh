# source this from the lane folder: one thread, store kept in this folder
export OPR8B_SCRATCH="$PWD/store" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
