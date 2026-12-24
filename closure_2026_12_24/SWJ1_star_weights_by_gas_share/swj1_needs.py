"""SWJ1: what k would each trend need? Uses GSH1's own sample and law forecast; no weighed star mass enters. python3 -B swj1_needs.py -> swj1_needs.json, .out
k: listed star masses too heavy by k dex per unit of x. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); D22 = os.path.join(REPO, "closure_2026_12_22"); sys.path[:0] = [os.path.join(D22, d) for d in ("GSH1_gas_share_of_equal_discs", "APF1_apertif_fresh_outer_speeds", "DSC1_disc_ladder_fair_halos", "DSC2_line_width_ladder")]
import numpy as np, gsh1 as Q
A0 = Q.P.A0; ks = [-.2, 0, .1, .2, .3, .4, .5, .6]; O = {}; L = []
def say(s): print(s, flush=True); L.append(s)
t0 = Q.sample(); say(f"{len(t0['ms'])} discs of GSH1")
def moved(k):
    t = {a: b for a, b in t0.items() if a != "sl"}; t["ms"] = t0["ms"] - k * t0["x"]; t["mb"] = Q.L10(10 ** t["ms"] + 10 ** t["mg"]); t["x"] = t["mg"] - t["ms"] - Q.mid(np.clip(t["mb"], 8.5, 11.5)); t["v"] = t0["v"] + Q.J["lean"] * (t["x"] - t0["x"]); return t
if __name__ == "__main__":
    for ft in A0:
        O[ft] = [Q.beta(t["v"] - Q.fore(t, "law", A0[ft]), t["x"], t["mb"]) for k in ks for t in [moved(k)]]; say(f"{ft}: the law's slope on the discs for k " + ", ".join(f"{k}: {b:+.3f}" for k, b in zip(ks, O[ft]))); O[ft + "_k1"] = float(np.interp(0, O[ft], ks)) if O[ft][-1] > 0 else None; say(f"   k that brings it to zero {O[ft + '_k1']}; to -2 errors of 0.019: {np.interp(-.038, O[ft], ks):.2f}")
    O["ks"] = ks; json.dump(O, open(os.path.join(HERE, "swj1_needs.json"), "w")); open(os.path.join(HERE, "swj1_needs.out"), "w").write("\n".join(L) + "\nSWJ1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n")
