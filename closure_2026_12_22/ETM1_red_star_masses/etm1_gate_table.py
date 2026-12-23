#!/usr/bin/env python3
"""ETM1: gate G11a's score at the measured early-type shift, read off between etm1_gate.py's runs (smooth curve through the runs). ETM1_TMP=... python3 -B etm1_gate_table.py -> etm1_gate.out / .json. Changes no gate word: fixing the gate is Carl's decision. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, json, glob
import numpy as np
from scipy.interpolate import PchipInterpolator as PC
HERE = os.path.dirname(os.path.abspath(__file__)); TMP = os.environ["ETM1_TMP"]; J = [json.load(open(p)) for p in sorted(glob.glob(os.path.join(TMP, "gate", "*.json")))]; OUT = []; R = dict(runs=J)
def P(s=""): print(s, flush=True); OUT.append(s)
KNOWN = {"law": (187.2, 137.8), "form": (284.7, 274.0), "road": (73.0, 70.1)}; NM = {"law": "the law alone", "form": "form B", "road": "road R24 (law + never-falling share of the cold lump, own neighbours)"}; LINE = 73.68; F = ("canonical", "alt"); fr, v = json.load(open(os.path.join(HERE, "etm1_real.json"))), json.load(open(os.path.join(HERE, "etm1_v.json")))
P(f"Gate G11a (KRR, 48 points, line {LINE}) with another early-type addition than +0.15 dex. No gate word moves.\n")
for a in ("form", "law", "road"):
    K = sorted([j for j in J if j["arm"] == a and not j["bins"] and not j["late"]], key=lambda j: j["add"]); x = np.array([j["add"] for j in K]); P(NM[a]); P("   runs, addition: " + "  ".join(f"{t:+.2f}" for t in x))
    for i, f in enumerate(F):
        y = np.array([j["chi2"][f] for j in K]); P(f"   [{f}] " + " " * (11 - len(f)) + "  ".join(f"{q:.1f}" for q in y)); k = KNOWN[a][i]; q0 = y[np.argmin(np.abs(x - .15))]; P(f"      known answer at +0.15: {q0:.1f} against {k}: {'PASS' if abs(q0 - k) < .15 else 'FAIL'}"); c = PC(x, y); g = np.linspace(x[0], x[-1], 2000); lo = [max(abs(PC(np.delete(x, n), np.delete(y, n))(x[n]) - y[n]) for n in range(1, len(x) - 1))] if len(x) > 3 else [np.nan]
        for nm, D in (("seven ties (frozen)", fr), ("route V (addendum)", v)):
            S, e = D[f"law|{f}"]["S"] if f"law|{f}" in D else D[f"law|{f}|early"]["S"], D[f"law|{f}"]["e"] if f"law|{f}" in D else D[f"law|{f}|early"]["e"]; t = [min(max(s, x[0]), x[-1]) for s in (S - e, S, S + e)]; z = [float(c(s)) for s in t]; R[f"{a}|{f}|{nm}"] = dict(S=S, e=e, at=t, chi2=z); P(f"      {nm}: S - e, S, S + e = {t[0]:+.3f} {t[1]:+.3f} {t[2]:+.3f}: {z[0]:.1f} {z[1]:.1f} {z[2]:.1f} -> at S {'meets' if z[1] <= LINE else 'misses'} the line")
        P(f"      least {float(c(g).min()):.1f} at {g[np.argmin(c(g))]:+.2f}; reading between runs is good to {lo[0]:.1f} (a run left out)" + (f"; line met from {g[c(g) <= LINE].min():+.2f} to {g[c(g) <= LINE].max():+.2f}" if (c(g) <= LINE).any() else "; line met nowhere in this range"))
    for j in J:
        if j["arm"] == a and j["bins"]: P(f"   each bin its own shift {j['bins']}: canonical {j['chi2']['canonical']:.1f}, alt {j['chi2']['alt']:.1f} (made for the footing whose shifts these are)")
    if a == "road": P("   spread of the lump: " + "; ".join(f"{j['add']:+.2f}: {j['chi2']['canonical_puff']:g} / {j['chi2']['alt_puff']:g}" for j in K) + "; law alone on the same neighbours: " + "; ".join(f"{j['add']:+.2f}: {j['chi2']['canonical_law_own_neighbours']:.1f} / {j['chi2']['alt_law_own_neighbours']:.1f}" for j in K))
    P()
P("Information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."); open(os.path.join(HERE, "etm1_gate.out"), "w").write("\n".join(OUT) + "\n"); json.dump(R, open(os.path.join(HERE, "etm1_gate.json"), "w"), indent=1)
