# BRK1 known answer 2: planted braking, orphans and halos come back? three draws each -> brk1_mocks.out. Needs brk1_real.py hosts first (numbers of lone hosts set the errors)
cd "$(dirname "$0")"; export OPENBLAS_NUM_THREADS=1 BRK1_FY=.63; T=${TMPDIR:-/tmp}/brk1m; mkdir -p $T; i=0
for a in "0 .5 -.4,-.4,-.4" "0 .5 0,0,0" "0.35 .5 -.3,-.2,-.4" "1 .5 0,0,0" "1 .2 -.2,-.1,-.3" "2.5 .5 0,0,-.1"; do i=$((i+1)); echo "$a $i > $T/$i"; done | xargs -P 4 -I{} sh -c 'python3 -W ignore -B brk1_fit.py mock {}'
{ echo "BRK1 known answer 2: planted f, orphans kept, halos (dex, light to heavy hosts), and what the fit gives back; sky errors from the true number of lone hosts. f in units of an ordinary halo's braking"; cat $T/[1-6] | grep planted; } > brk1_mocks.out; rm -r $T
