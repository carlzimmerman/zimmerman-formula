#!/usr/bin/env python3
"""NWT33: writes the lens harness's answer to a unit of mass at each radius (NWT14's matrix, its script run read-only with outputs in cache/) and both KiDS stacks.
    nice -n 10 python3 -B nwt33_lens_build.py  -> cache/response.npz, cache/kids.npz (not committed)     Information only; footings never pooled."""
import os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.dont_write_bytecode = True; S = os.path.join(HERE, "..", "NWT14_inverse_profile", "nwt14_response.py"); t = open(S).read()
t = t.replace('"nwt14_response.json"', '"cache/nwt14_response.json"').replace('"nwt14_response.out"', '"cache/nwt14_response.out"'); N = {"__file__": os.path.abspath(__file__), "__name__": "__main__"}
try: exec(compile(t, S, "exec"), N)
except SystemExit as e: assert e.code in (0, None), "NWT14's matrix failed its checks"
N0, NS = N["NS0"], N["NS"]; d, C = N0["RAW"]["D7_as_published"]
np.savez(os.path.join(HERE, "cache", "kids.npz"), dR=d, CR=C, INNER=np.array(N0["GNS"]["INNER"]), hart=N0["GNS"]["hart"](48)); print("stored")
