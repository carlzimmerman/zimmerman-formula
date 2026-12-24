# the rest of STO2's vote, then the rest of STO1's, then the rows of both
. "$(dirname "$0")/lib.sh"
Q="still=$S both0=1 q=.45"; for m in 3e11 1e11 1e10; do g s2b $m 0,1,2,4,5,7,8,11 $Q; done; g s2b 1e9 0,1,2,6,7,9,10,11 $Q
python3 -B grid.py 4 s2:7; python3 -B groups.py 4 s2:7; python3 -B grade2.py > $L/g2.log 2>&1
python3 -B grid.py 4 vote:3; python3 -B groups.py 4 vote; g vote 1e11 $A still=$S both0=1; g vote 1e10 $A still=$S both0=1; python3 -B grade.py > $L/g1.log 2>&1
for r in "twelfth .08333333333333333" "third .3333333333333333" "none 1e9"; do set -- $r; g $1 3e11 $A still=$2 both0=1; g $1 1e9 $B still=$2 both0=1; done; python3 -B grade.py > $L/g1.log 2>&1
for r in "seed2 seed=2" "q30 q=.3" "q60 q=.6" "wb800 wb=800" "wb1000 wb=1000" "twelfth still=.08333333333333333" "third still=.3333333333333333" "half wid=.025 cap=2e-4 tf=5e-4 ad=.025"; do set -- $r; n=$1; shift
g s2_$n 3e11 $A $Q "$@"; python3 -B grid.py 4 s2_$n:3; python3 -B groups.py 4 s2_$n:2; done; python3 -B grade2.py > $L/g2.log 2>&1
# beside: choice 4 turned round, the old law again for the shares that move
C="still=$S"; for m in 3e11 1e11 1e10; do g s2_choice1 $m $A $C q=.45; g choice1 $m $A $C; done; g s2_choice1 1e9 $B $C q=.45; g choice1 1e9 $B $C
python3 -B grid.py 4 s2_choice1:3 choice1:3 oldlaw:1; python3 -B groups.py 4 s2_choice1:2 choice1:2
for m in 3e11 1e11 1e10; do g oldlaw $m 3,9 both0=1; done; g oldlaw 1e9 3,5 both0=1
python3 -B grade2.py > $L/g2.log 2>&1; python3 -B grade.py > $L/g1.log 2>&1
