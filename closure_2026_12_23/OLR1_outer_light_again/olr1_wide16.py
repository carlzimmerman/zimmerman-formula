"""OLR1 step 4b: WFI16's row "light to 1 Mpc" and its main row, by WFI16's own functions, with the store named by WFI7_STORE (st_wfi7_old = as published, st_wfi7_new = places that pass the rule). python3 -W ignore -B olr1_wide16.py <old|new>. Needs _external_data/wfi10/env.sh. Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED"""
import os, sys; sys.dont_write_bytecode = True; ME_ = os.path.dirname(os.path.abspath(__file__)); how = sys.argv[1]; REPO = os.path.dirname(os.path.dirname(ME_)); os.environ["WFI7_STORE"] = os.path.join(REPO, "_external_data", "olr1", "wide", f"st_wfi7_{how}"); W16 = os.path.join(REPO, "closure_2026_12_22", "WFI16_light_and_motion_without_a_simulation"); sys.path.insert(0, W16); sys.argv = ["x"]
from wfi16_sky import *
D, _ = skydata(); w = np.load(ST("prep.npz"))["w"]; del OUT[:]
for r in ("main", "light to 1 Mpc"):
    q = line(f"{how}, {r}", three(D, ROWS[r], nb=60 if r != "main" else 400), w); print(f"   S {1 / q['f']:.3f}")
