#!/bin/bash
# part D on the graphics chip: queueD.sh PID1 PID2 PID3; the short runs start when PID1 and PID2 (GIC3's smaller runs) are done, the long ones when PID3 (GIC3's queue) is
cd "$(dirname "$0")"; L=../../_external_data/slg1/logs; w() { while kill -0 $1 2>/dev/null; do sleep 20; done; }; r() { python3 -W ignore -B slg1_direct.py "$@" >> $L/D_${1%%:*}.log 2>&1; }
w $1; w $2; (r a1:2 a2:2 a3:2 a1:4 a2:4 a3:4) & w $3; (r c:2) & (r k:2 v0:2 v1:2) & wait; echo "queue D done $(date)" >> $L/queueD.log
