#!/bin/sh
# SHK4 controls from an unmodified copy of SHK3's shk3_fluid.py (shk4_contact_copy.py): C-contact = SHK3 main, C-SHK1 = SHK3 c1.
# k_th read from SHK3's shk3_kth_S1.json (SHK1's frozen rule). S1, N_z 400. Outputs runs_ctrl/.
export SHK3_OUTD=runs_ctrl
for arm in main c1; do for fo in canonical alt; do for m in 9.4 10.45; do
  kth=$(python3 -I -c "import json;print(json.load(open('../SHK3_heat_free_held_phase/shk3_kth_S1.json'))['$fo|$m']['k_th'])")
  /usr/bin/time -p nice -n 19 python3 -I -B shk4_contact_copy.py $arm $fo $m 1.5 $kth 400
done; done; done
