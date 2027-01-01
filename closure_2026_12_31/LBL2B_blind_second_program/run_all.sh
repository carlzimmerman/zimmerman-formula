#!/bin/sh
# everything of this folder, two processes at a time, one core each, no graphics chip.
# counted part (known answers, lone galaxy, five runs): about 20 minutes; all information runs: about an hour and a half more.
# usage: ./run_all.sh [counted]      runs are repeatable digit for digit on the same machine and library
cd "$(dirname "$0")" || exit 1
export VECLIB_MAXIMUM_THREADS=1
./build.sh || exit 1
shasum -a 256 -c FREEZE_CHECK.txt || exit 1
nice -n 10 python3 known_answers.py 0.4 > known_answers.out 2>&1
xargs -P 2 -L 1 nice -n 10 python3 lbl2b.py < jobs_counted.txt
python3 grade.py $(cut -d' ' -f1 jobs_counted.txt) > grades_counted.out
nice -n 10 python3 rule_audit.py > rule_audit.out 2>&1
nice -n 10 python3 books.py > books.out
nice -n 10 python3 label_swap.py > label_swap.out 2>/dev/null
[ "$1" = counted ] && exit 0
xargs -P 2 -L 1 nice -n 10 python3 lbl2b.py < jobs_information.txt
python3 grade.py $(cut -d' ' -f1 jobs_information.txt) > grades_information.out
python3 broken_in_the_middle.py fall_1e10_half_d1 fall_1e11_half_d1 fall_1e11_015_d1 fall_1e11_half_d1_seq fall_1e11_half_d2 fall_1e11_half_d3 fall_1e11_half_h08 fall_1e11_half_h08_n16k > broken_in_the_middle.out
