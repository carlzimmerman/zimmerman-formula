# STO2's third
. "$(dirname "$0")/lib.sh"; python3 -B known2.py || exit 1
shasum gal.c shell.c meet.h model.py grid.py galrun.py groups.py score.py grade.py grade2.py > $L/before_vote2.sha
Q="still=$S both0=1 q=.45"; for m in 3e11 1e11 1e10; do g s2 $m $A $Q; done; g s2 1e9 $B $Q
python3 -B grid.py 4 s2:3; python3 -B groups.py 4 s2:2; python3 -B grade2.py
