#!/usr/bin/env python3
"""DWP1: orbits of every link in one model, kept in $DWP1_SCRATCH. Usage: dwp1_clouds.py <model> <footing or any> <bg> <hcut>"""
import time; from dwp1_lib import *
m, f, bg, hc = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]); t = time.time(); np.save(f"{SC}/clouds_{m}_{f}_{bg}_{hc:.0f}.npy", make_clouds(m, "canonical" if f == "any" else f, bg, hc)); print(m, f, bg, hc, f"{time.time() - t:.0f} s")
