#!/usr/bin/env python3
"""MWK1 departure D1: KZD1's own main (closure_2026_12_02/KZD1_vertical_force_self_built/kzd1_run.py @ 28e9aac8c0), imported
read-only, with HERE -> kzd1_rerun_<KERNEL>/ in this folder and PRED -> the kernel's rebuilt table. Raw DR4 rows read only.

  nice -n 15 python3 -B mwk1_kzd1_full.py KERNEL      (mono | simple | nu10)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import os, sys, io, json, contextlib, importlib.util
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mwk1_core as C

KERNEL = sys.argv[1]
assert KERNEL in C.KERNELS
spec = importlib.util.spec_from_file_location("kzd1_run", os.path.join(C.ROOT, "closure_2026_12_02/KZD1_vertical_force_self_built/kzd1_run.py"))
KR = importlib.util.module_from_spec(spec)
spec.loader.exec_module(KR)
_, kzp = C.tables(KERNEL)
out = os.path.join(HERE, f"kzd1_rerun_{KERNEL}")
os.makedirs(out, exist_ok=True)
KR.HERE = out
KR.PRED = kzp
DATA = os.path.abspath(os.path.join(C.ROOT, "..", "_external_data", "kzd1_dr4"))
sys.argv = ["kzd1_run.py", "--release", "dr4", "--data", DATA]
KR.main()
