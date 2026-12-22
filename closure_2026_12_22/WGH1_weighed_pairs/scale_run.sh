#!/bin/bash
# D4: one shift of the simulation's star mass scale through the whole lane. ./scale_run.sh +0.10 <MGP1_SCRATCH holding simbase.npz>
cd "$(dirname "$0")"; export WGH1_SHIFT=$1 WGH1_DRAWS=4 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1; D=../../_external_data/wgh1/scale_$(python3 -c "print(f'{float($1):+.2f}')"); O=$(basename $D)
export MGP1_SCRATCH=$2/$O; mkdir -p $D $O $MGP1_SCRATCH; ln -sf $2/simbase.npz $MGP1_SCRATCH/; ln -sf ../pairs.npz ../sums.npz $D/; cp wgh1_checks.out wgh1_mutate.out $O/
python3 -W ignore -B wgh1_model.py && python3 -W ignore -B wgh1_grade.py real; rm $O/wgh1_checks.out $O/wgh1_mutate.out
python3 -W ignore -B wgh1_score.py prepare; python3 -W ignore -B wgh1_score.py $(python3 -c "import json; j=json.load(open('$O/wgh1_real.json'))['all']; print(j['alpha'], j['total'])") main
