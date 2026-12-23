# source this from the repository's top folder; set KTP1B_TREE to the corrected copy of MGP1's folder first
export WGH1_TREE="${KTP1B_TREE:?}" MGP1_SCRATCH="$PWD/_external_data/ktp1_blind/sc" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
