#!/usr/bin/env python3
"""OCR1C: the Cepheid a0 fit of A0V1 / OUT1 with the repaired bins. Post hoc, information. MWA0's estimator imported unchanged.
  python3 -B ocr1c_a0fit.py      changes no other lane's file or word. kappa = 1/2 FITTED; footings never pooled; adopts nothing.
"""
import importlib.util, io, contextlib, json, os, sys
import numpy as np
os.environ["MWA0_MUTATE"] = "0"
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); LOG = []
def say(s): print(s); LOG.append(s)
sp = importlib.util.spec_from_file_location("mwa0_run", os.path.join(ROOT, "deepseek_push/AGENTS_2026_12_21_DR4_SWING7/MWA0_a0_from_dr4_curve/mwa0_run.py"))
M0 = importlib.util.module_from_spec(sp); sp.loader.exec_module(M0)
MODEL = M0.Model(M0.load_cfg532(), json.load(open(os.path.join(ROOT, "campaign_fresh_gravity/CFG553_sealed_gaia_dr4_predictions/cfg553_predictions.json"))))
ok = True
for m in ("frozen", "nofar", "clean5"):
    c = json.load(open(os.path.join(HERE, f"ocr1c_{m}_file.json")))["curve"]; R, V, S = (np.array(c[k], float) for k in ("R", "V", "sigma_stat")); k = (R >= 5) & (R <= 60)
    SEG = {"CEP": dict(R=R[k], V=V[k], S=S[k], dropped=[])}
    for f in ("canonical", "alt"):
        r = M0.fit(MODEL, SEG, f, "CEP"); say(f"  {m:<7} [{f:<9}] N {r['N']}: a0 {r['a0_SI']:.4e}, kappa {r['kappa_best']:.4f} +- {r['sigma_kappa']:.4f}, z from this footing {r['z']:+.2f}, chi2 {r['chi2_min']:.1f}" if "chi2_min" in r else f"  {m:<7} [{f}] {r}")
        if m == "frozen" and f == "canonical": ok = abs(r["kappa_best"] - 0.9285) < 1e-3; say(f"  known answer (OUT1 prints kappa 0.9285, a0 1.7382e-10): {'PASS' if ok else 'FAIL'}")
open(os.path.join(HERE, "ocr1c_a0fit.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(0 if ok else 1)
