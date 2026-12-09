#!/usr/bin/env python3
"""BPL1: RHI_MEASURE's band-pass scan with both samples keyed like for like. See FROZEN_CRITERIA.md.
Run: python3 -B bpl1.py   (writes bpl1.out, bpl1.json)"""
import os, sys, math, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(REPO, "deepseek_push", "AGENTS_2026_12_09_WAVE8", "RHI_MEASURE"))
import rhi_measure as M          # noqa: E402  (imports keydata and rhi_assemble)
K, RA = M.K, M.RA
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))

S, faint, gasr, sbq = M.sparc_rows()
SPR = RA.read_sparc_rhi()
A = RA.assemble(); H = A["rows"]
for x in S:
    s = SPR[x["name"]]
    x["RHI"] = s["RHI"]; x["Mb"] = (0.5 * K.load_sparc_cat()[x["name"]]["L36"] + 1.33 * s["MHI"]) * 1e9
rho = np.array([x["R"] / x["RHI"] for x in S if x["RHI"] > 0])
r16, r50, r84 = (float(np.percentile(rho, p)) for p in (16, 50, 84))
P("BPL1  n(SPARC) %d (RHI>0: %d)  n(HUD) %d  rho = R_meas/RHI: p16 %.3f  median %.3f  p84 %.3f"
  % (len(S), len(rho), len(H), r16, r50, r84))
HUDk_cal = np.array([x["k"] / 3.0 for x in H])        # R_HI,cal / rh
P("HUD R_HI,cal/rh median %.2f" % float(np.median(HUDk_cal)))

def hud_at(mult):          # HUD key radius = mult * R_HI,cal
    out = []
    for x in H:
        y = dict(x); k = mult * x["k"] / 3.0
        y["q"] = (x["y"] / M.FEXT) * (3.0 / k) ** 2; y["k_used"] = k; out.append(y)
    return out

A0 = M.A0C
def sparc_at(mult, rows):  # SPARC key at mult * RHI, point mass
    out = []
    for x in rows:
        y = dict(x)
        if x["RHI"] > 0:
            R = mult * x["RHI"] * K.KPC
            y["q"] = K.G * x["Mb"] * K.MSUN / R ** 2 / A0 / M.FEXT
        out.append(y)
    return out

def run(label, Hr, Sr, fr, gr):
    r = M.scan(Hr, Sr, fr, gr)
    q1 = M.canon_q1(Hr)
    mc = M.mc_pass(Hr, Sr, fr, gr, q1, 1e6, 32)
    a = float(1.0 - M.auc([x["q"] for x in Hr], [x["q"] for x in fr]))
    P("  %-34s HUD q_med %8.4f  SPARC-faint q_med %8.4f  AUC %.3f  feasible %5d  best105 %+.3f  MC %.3f"
      % (label, float(np.median([x["q"] for x in Hr])), float(np.median([x["q"] for x in fr])), a,
         r["feasible"], r["best105"], mc))
    return dict(feasible=r["feasible"], best105=r["best105"], auc=a, mc=mc,
                hud_q_med=float(np.median([x["q"] for x in Hr])), faint_q_med=float(np.median([x["q"] for x in fr])))

res = {}
P(); P("K0 reproduction (RHI_MEASURE's routes)")
H3 = [dict(x, q=x["y"] / M.FEXT, k_used=3.0) for x in H]
res["K0_k3"] = run("record 3 rh / SPARC R_meas", H3, S, faint, gasr)
res["K0_cal"] = run("3 R_HI,cal / SPARC R_meas", hud_at(3.0), S, faint, gasr)
P(); P("Like-for-like readings")
for lab, m in (("L1", r50), ("L1lo", r16), ("L1hi", r84)):
    res[lab] = run("%s HUD at %.3f R_HI / SPARC R_meas" % (lab, m), hud_at(m), S, faint, gasr)
for lab, m in (("L2", 3.0), ("L3", 1.0)):
    res[lab] = run("%s both at %.0f R_HI (SPARC point mass)" % (lab, m), hud_at(m),
                   sparc_at(m, S), sparc_at(m, faint), sparc_at(m, gasr))
k0ok = res["K0_k3"]["feasible"] == 0 and res["K0_cal"]["feasible"] == 3915
f1, f2 = res["L1"]["feasible"], res["L2"]["feasible"]
word = ("CONSTRUCTION ARTEFACT" if f1 == 0 and f2 == 0 else
        "SURVIVES LIKE-FOR-LIKE" if f1 > 0 and f2 > 0 else "SPLIT")
P(); P("K0 %s.  WORD: %s" % ("PASS" if k0ok else "FAIL", word))
res.update(word=word, K0=k0ok, rho=dict(p16=r16, p50=r50, p84=r84))
open(os.path.join(HERE, "bpl1.out"), "w").write("\n".join(OUT) + "\n")
json.dump(res, open(os.path.join(HERE, "bpl1.json"), "w"), indent=1)
