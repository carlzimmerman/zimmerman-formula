#!/bin/sh
# final look, after the word: attacks. at most 3 at a time
(python3 s21_final.py; python3 s25_why.py; python3 s23_more.py levels) > cache/log_x1 2>&1 &
(python3 s22_attack.py hosts; python3 s23_more.py joint; python3 s23_more.py trend) > cache/log_x2 2>&1 &
(python3 s22_attack.py sky; python3 s24_carriers.py 6) > cache/log_x3 2>&1 &
wait
