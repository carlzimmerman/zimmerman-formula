#!/bin/sh
# at most four processes
nice -n 10 python3 s2_stack.py srccheck > cache/l_src.log 2>&1
nice -n 10 python3 s2_stack.py V8 0/2 > cache/l_v0.log 2>&1 &
nice -n 10 python3 s2_stack.py V8 1/2 > cache/l_v1.log 2>&1 &
nice -n 10 python3 s2_stack.py spec 0/1 > cache/l_s.log 2>&1 &
nice -n 10 python3 s2_stack.py legacy > cache/l_leg.log 2>&1 &
wait
nice -n 10 python3 s2_stack.py specinj 0/1 > cache/l_i.log 2>&1 &
nice -n 10 python3 s2_stack.py phot 0/1 > cache/l_p.log 2>&1 &
nice -n 10 python3 s2_stack.py leg 0/1 > cache/l_l.log 2>&1 &
wait
for i in 0 1 2 3; do nice -n 10 python3 s2_stack.py rand $i/4 > cache/l_r$i.log 2>&1 & done
wait
echo finished
