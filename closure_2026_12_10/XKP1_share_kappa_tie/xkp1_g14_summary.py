#!/usr/bin/env python3
"""XKP1 step 5, G14 summary: Delta chi2 of the tie fits (parts/cmb_*.json, xkp1_cmb.py) against the same fit with X free (CSA1's
committed parts/fit_*.json, read-only). The lane's line (FROZEN_CRITERIA.md section 6, information only): G14 under the tie
PASSES iff Delta chi2 <= 4 (objective, tau prior included where the fit has it); else FAILS. Adopts nothing."""
import os, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "../.."))
CP = os.path.join(REPO, "closure_2026_11_19/CSA1_cmb_stronghold_symmetric_audit/parts")
def ref(name):
    r = json.load(open(os.path.join(CP, f"fit_{name}.json"))); chi = r["chi2"]["PA"]
    tp = ((r["pars"]["tau"] - 0.0532) / 0.0066) ** 2 if name.endswith("T") and name != "L6P" else 0.0
    return dict(chi2=chi, objective=chi + tp, X=r["pars"]["oc"] / r["pars"]["ob"], H0=100 * r["pars"]["h"])
L = ["XKP1 G14 under the tie (CSA1 likelihood; X fixed; same footing tie and optimiser)"]; OUT = {}
L6P = ref("L6P")
for fit, lab in (("T4c", "canonical, H-own / H-crit not applicable (X = 16/3)"), ("T4a", "alt, X = 16/3 (H-crit = H-own)"),
                 ("T4cT", "canonical + tau prior, X = 16/3"), ("T4aT", "alt + tau prior, X = 16/3"),
                 ("T4cC", "canonical H-crit, X = (16/3)/Omega_L self-consistent"), ("T5P", "H0 free, X = 16/3"),
                 ("MUT_c", "MUTATE kappa = 1/3, canonical, X = 12")):
    p = os.path.join(HERE, "parts", f"cmb_{fit}.json")
    if not os.path.exists(p): L.append(f"  {fit}: NOT RUN"); continue
    r = json.load(open(p)); R = ref(r["ref"]); d = r["objective"] - R["objective"]
    word = "PASSES" if d <= 4 else "FAILS"; sig = math.sqrt(max(d, 0))
    OUT[fit] = dict(X=r["X"], H0=r["H0"], objective=r["objective"], ref=r["ref"], ref_objective=R["objective"], ref_X=R["X"], dchi2=d,
                    sigma_equiv=sig, word=word, d_vs_L6P=r["chi2_PA"] - L6P["chi2"], nfev=r["nfev"])
    L.append(f"  {fit:5s} [{lab}]: X {r['X']:.4f}, H0 {r['H0']:.2f}, objective {r['objective']:.4f} vs {r['ref']} {R['objective']:.4f}"
             f" (X {R['X']:.4f}) -> Delta chi2 {d:+.3f} (about {sig:.1f} sigma): {word}; chi2 vs L6P {r['chi2_PA'] - L6P['chi2']:+.3f}")
L.append("  (the record's G14 word is PASSES by construction with X fitted; the line above is this lane's, information only)")
print("\n".join(L)); json.dump(OUT, open(os.path.join(HERE, "xkp1_g14_summary.json"), "w"), indent=1)
open(os.path.join(HERE, "xkp1_g14_summary.out"), "w").write("\n".join(L) + "\nexit 0\n")
