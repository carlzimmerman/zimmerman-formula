#!/usr/bin/env python3
"""CSW: XJ1's third-caustic radius R_3 (physical kpc) on a grid of redshift and lg baryon mass, both footings -> csw_surf.json. Read-only source."""
import os, sys, json
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(os.path.dirname(HERE), "CCF1_cooling_ceiling_forest"))
import numpy as np, ccf1_lib as C
C.XL.install(); z = [round(0.05 * i, 2) for i in range(31)]; lM = [round(11.5 + 0.1 * i, 1) for i in range(41)]
json.dump(dict(z=z, lM=lM, **{ft: [[float(C.XL.surf_kpc(ft, a, m, 7)) for m in lM] for a in z] for ft in C.FOOTS}), open(os.path.join(HERE, "csw_surf.json"), "w"))
