#!/usr/bin/env python3
"""XFI1 KA2: rerun XF1's hosted run B1_canonical_r0_V1_transmit_hedgehog_coarse_d10 with XF1's own files, byte for byte,
changing only the folder the run writes to (one line, printed), then compare with XF1's stored snap_04.npz.
  python3 xfi1_ka_xf1.py run      -> ka_xf1/parts/<tag>/...
  python3 xfi1_ka_xf1.py compare  -> ka_xf1/ka_xf1.out
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import os, sys, hashlib, json
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
XF1 = os.path.join(REPO, "closure_2026_11_08", "XF1_moving_host_field")
TAG = "B1_canonical_r0_V1_transmit_hedgehog_coarse_d10"
OUT = os.path.join(HERE, "ka_xf1")
ARGS = ["--cell", "B1", "--foot", "canonical", "--row", "0", "--vi", "1", "--start", "hedgehog", "--res", "coarse"]
OLD = 'D = os.path.join(HERE, "parts", tag)'; NEW = 'D = os.path.join(_XFI1_OUT, "parts", tag)'


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


if sys.argv[1] == "run":
    src_p = os.path.join(XF1, "xf1_hydro.py"); src = open(src_p).read()
    assert src.count(OLD) == 1
    for f in ("xf1_hydro.py", "xf1_field.py", "xf1_cells.json"):
        print("sha256", f, sha(os.path.join(XF1, f)), flush=True)
    print("one-line change:", OLD, "->", NEW, flush=True)
    sys.argv = [src_p] + ARGS
    NS = {"__file__": src_p, "__name__": "__main__", "_XFI1_OUT": OUT}
    exec(compile(src.replace(OLD, NEW), src_p, "exec"), NS)
else:
    import numpy as np
    a = np.load(os.path.join(XF1, "parts", TAG, "snap_04.npz")); b = np.load(os.path.join(OUT, "parts", TAG, "snap_04.npz"))
    L = [f"KA2 XF1 hosted row {TAG}: XF1's stored snap_04 vs this rerun"]
    worst = 0.0
    for k in ("q", "u", "v", "s"):
        d = float(np.max(np.abs(a[k] - b[k]))); worst = max(worst, d); L.append(f"  max|diff| {k}: {d:.3e}")
    L.append(f"  t {float(a['t'])} vs {float(b['t'])}")
    L.append(f"KA2 {'PASS' if worst <= 1e-12 else 'FAIL'} (line 1e-12): XF1's printed 'eps sphere +3.505e-04 ... swept 0.9998' rests on these arrays")
    open(os.path.join(OUT, "ka_xf1.out"), "w").write("\n".join(L) + "\n"); print("\n".join(L))
