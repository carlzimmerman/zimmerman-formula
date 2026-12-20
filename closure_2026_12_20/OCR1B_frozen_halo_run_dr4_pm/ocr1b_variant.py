"""OCR1B departure D2 (POST HOC, information only): the exact-id run with a tangential-speed cut on the BHB stars
that enter the anisotropy fit. Runs ocr1_exactid.py's own run() unchanged apart from that.

  python3 -I -B ocr1b_variant.py CUT_KM_S CEP.csv RRL.csv BHB.fits XM.csv
"""
import importlib.util, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
cut = float(sys.argv[1]); args = sys.argv[2:6]
sp = importlib.util.spec_from_file_location("ocr1_exactid", os.path.join(HERE, "ocr1_exactid.py"))
m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m)
_orig = m.hb_sample


def hb_sample_cut(fits_path, xm=None):
    S = _orig(fits_path, xm)
    ok = np.asarray(S["pmok"], bool); idx = np.where(ok)[0]
    P = m.R1["pm_arrays"](S, ok, m.NOM["dfrac"]); vt = np.hypot(P["w"][:, 1], P["w"][:, 2])
    drop = idx[vt > cut]
    m.say(f"  OCR1B D2 (POST HOC, information only): {len(drop)} BHB stars with tangential speed above {cut:g} km/s lose their proper motion for beta; "
          + "speeds " + " ".join(f"{v:.0f}" for v in sorted(vt[vt > cut], reverse=True)) + "; r " + " ".join(f"{S['r'][j]:.1f}" for j in drop))
    ok2 = ok.copy(); ok2[drop] = False; S["pmok"] = ok2
    return S


m.hb_sample = hb_sample_cut
m.run("dr4", *args)
tag = f"_exactid_vt{int(cut)}"
for f in ("ocr1_dr4.out", "ocr1_dr4_results.json", "ocr1_dc_dr4.json", "ocr1_hb_dr4.json", "ocr1_hr_dr4.json"):
    b, e = os.path.splitext(f); os.replace(os.path.join(HERE, f), os.path.join(HERE, b + tag + e))
