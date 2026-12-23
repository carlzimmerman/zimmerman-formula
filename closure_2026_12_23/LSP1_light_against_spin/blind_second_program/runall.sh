# four processes at a time, politely
export OPENBLAS_NUM_THREADS=1
for spec in "$@"; do
 set -- $(echo $spec | tr ':' ' ')
 for c in 0 1 2 3; do nice -n 5 python3 -B run.py $1 $2 $3 $4 $c & done
 wait
done
