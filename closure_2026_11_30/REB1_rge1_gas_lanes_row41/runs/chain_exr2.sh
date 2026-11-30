for m in law adopted Mm Mp memb_P memb_F memb_S inmask_law inmask_adopted; do nice -n 19 python3 -I -B reb1_exr2.py --mode $m > runs/exr2_$m.log 2>&1; done
