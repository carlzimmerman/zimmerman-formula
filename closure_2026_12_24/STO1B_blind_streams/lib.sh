cd "$(dirname "${BASH_SOURCE[0]}")"; L=../../_external_data/sto1b; export TMPDIR="$(cd $L/tmp && pwd)" PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
S=.16666666666666666; A=3,6,9,10; B=3,4,5,8
g() { t=$1; m=$2; h=$3; shift 3; python3 -B galrun.py ${t}_$m 4 $m $h "$@"; }
