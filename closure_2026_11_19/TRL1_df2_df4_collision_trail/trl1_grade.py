"""TRL1 grading under PREDICTIONS_FROZEN.md (sha256 in PREDICTIONS_FROZEN.sha256). Run: python3 -I trl1_grade.py
Measurements (read after the freeze):
  DF9  KCWI stars 6.5 +3.9 -4.3 (Keim et al. 2026, arXiv 2603.15860; broadening + binaries subtracted)
  DF9  2 star clusters 7 +23 -6 (same paper; N = 2 -> NO POWER by the frozen rule)
  LEDA 4014647 KCWI stars 15.8 +- 2.0 (arXiv 2610.07467, "The Rogue One"; NOT broadening-corrected)
  DF2 / DF4 KCWI re-corrected values (Keim 2026): 6.3 +3.1 -3.7 / 7.8 +2.3 -2.0 (reference only; not in the R7 count)
"""
import json, math, hashlib, os
H = os.path.dirname(os.path.abspath(__file__))
P = json.load(open(os.path.join(H, "trl1_predict.json")))
sha = hashlib.sha256(open(os.path.join(H, "PREDICTIONS_FROZEN.md"), "rb").read()).hexdigest()
assert sha == "5e31ecdbb94e0beb65a3a039a7f077e84d80790ef53d95eca54c1cc75f8a9b0d", "frozen file changed"
PE = 0.10 * math.log(10)   # 0.10 dex prediction scatter, fractional

def z(obs, ep, em, pred):
    e = ep if pred > obs else em          # error on the side of the prediction
    et = math.hypot(e, PE * pred)
    return (pred - obs) / et
def lnL(obs, ep, em, pred):
    return -0.5 * z(obs, ep, em, pred) ** 2 - math.log(math.hypot(ep if pred > obs else em, PE * pred))
def grade(nm, obs, ep, em, n_tr=None, note=""):
    p = P[nm]; sN = p["N"][1]
    sB = min(p["B_iso_canonical"][1], p["B_cut_canonical"][1], p["B_iso_alt"][1], p["B_cut_alt"][1])
    zN, zB = z(obs, ep, em, sN), z(obs, ep, em, sB)
    if n_tr is not None and n_tr < 5:
        w = "NO POWER (N < 5)"
    elif abs(zN) <= 2 and zB > 2: w = "NEWTON FAVOURED"
    elif abs(zN) > 2 and abs(zB) <= 2: w = "B FAVOURED"
    elif abs(zN) <= 2 and abs(zB) <= 2: w = "NO POWER"
    else: w = "BOTH FAIL"
    lr = math.exp(lnL(obs, ep, em, sB) - lnL(obs, ep, em, sN))
    print("%-13s %-10s obs %5.1f +%.1f -%.1f | Newton %5.1f (z %+5.2f) | B(lowest) %5.1f (z %+5.2f) | LR B/N %.2e | R7 says %-6s | %s %s"
          % (nm, p["cls"], obs, ep, em, sN, zN, sB, zB, lr, p["R7_prediction"], w, note))
    return dict(obs=[obs, ep, em], newton=sN, B_lowest=sB, zN=round(zN, 3), zB=round(zB, 3), LR_B_over_N=lr,
                cls=p["cls"], R7=p["R7_prediction"], word=w)
print("frozen sha256 verified:", sha[:16])
R = {}
R["DF9_stars"] = grade("DF9", 6.5, 3.9, 4.3)
R["DF9_GC2"] = grade("DF9", 7.0, 23.0, 6.0, n_tr=2)
R["LEDA_stars"] = grade("LEDA4014647", 15.8, 2.0, 2.0, note="(uncorrected for broadening)")
# LEDA with DF4's broadening term (5.4) and binaries (0.6 x 2.87) removed, as Keim 2026 does for DF9 (sensitivity)
s = math.sqrt(15.8 ** 2 - 5.4 ** 2 - (0.6 * 2.87) ** 2)
R["LEDA_stars_corr"] = grade("LEDA4014647", s, 2.0 * 15.8 / s, 2.0 * 15.8 / s, note="(broadening-corrected, sensitivity)")
print("reference (not counted):")
R["DF2_ref"] = grade("DF2", 6.3, 3.1, 3.7)
R["DF4_ref"] = grade("DF4", 7.8, 2.3, 2.0)
# DF9 sensitivity: no prediction scatter, and the uncorrected fit sigma (6.5 with 5.4 and 1.7 added back)
sf = math.sqrt(6.5 ** 2 + 5.4 ** 2 + (0.6 * 2.87) ** 2)
p = P["DF9"]; sB = p["B_iso_canonical"][1]
print("DF9 sensitivity: zB without prediction scatter %.2f; zB if broadening not subtracted (sigma_fit ~ %.1f) %.2f"
      % ((sB - 6.5) / 3.9, sf, (sB - sf) / math.hypot(3.9, PE * sB)))
json.dump(R, open(os.path.join(H, "trl1_grade.json"), "w"), indent=1)
