"""OLR1 step 4c: WFI17's factor for fading with distance (c_near) by its own fit, with the light round places that pass the rule for lone galaxies taken off in place of the old random points; then its sum and word with the new factor. python3 -W ignore -B olr1_wide17.py. Needs _external_data/wfi10/env.sh. Nothing is written into WFI17's folder. Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED"""
import os, sys, json; sys.dont_write_bytecode = True; ME_ = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(ME_)); W17 = os.path.join(REPO, "closure_2026_12_22", "WFI17_is_the_light_too_low"); sys.path.insert(0, W17); sys.argv = ["x", "x"]
from wfi17_near import *; import wfi17_near as WN17, shutil, subprocess
D = np.load(os.path.join(EXT, "olr1", "wide", "shift.npz")); mid = np.sqrt((ED[1:] ** 2 + ED[:-1] ** 2) / 2); S = [Survey("kids"), Survey("new")]; LINES = []
def pr(x): print(x, flush=True); LINES.append(x)
def rings2(s):
    o = []
    for c, m, y, e, rn, cr in rings(s): L = np.interp(np.log(m), np.log(mid), D[s.nm + "_l"][c, 0]); T = s.S[c]; o.append((c, m, y + rn - L / T, e, L / T, cr))
    return o
R = {"as published": [rings(s) for s in S], "places that pass the rule": [rings2(s) for s in S]}; J = {}; P0 = json.load(open(os.path.join(W17, "wfi17_near_real.json")))
for how, r in R.items():
    pr(f"== {how}"); J[how] = {}
    for lab, L in (("KiDS", r[0]), ("DECADE", r[1]), ("both", r[0] + r[1])):
        f = nearfit(L); J[how][f"near|{lab}"] = f; by = [(lambda w: np.average([q[2][k] for q in L], weights=w))([1 / q[3][k] ** 2 for q in L]) for k in range(NR)]; fl, inn = nearfit(L, slice(IN, NR)), nearfit(L, slice(0, IN)); on = abs(f["A"]) >= 2 * f["eA"]
        pr(f"{lab:6s}: over the simulated signal by ring {' '.join(f'{a:.2f}' for a in by)}; A {f['A']:+.3f} +- {f['eA']:.3f}; 60 to 300 kpc {inn['a0']:.3f} +- {inn['e0']:.3f}, 300 kpc to 1 Mpc {fl['a0']:.3f} +- {fl['e0']:.3f}; all {f['a0']:.3f}; c_near {f['ai'] / f['a0'] if on else 1.:.3f}" + ("" if on else " (A below 2 errors: 1 by WFI17's own rule)"))
    x = [nearfit([(c, m, y, e) for q in r for c, m, y, e, *_ in q], u) for u in (slice(3, NR), slice(3, IN), slice(IN, NR))]; J[how]["beyond"] = [(q["a0"], q["e0"]) for q in x]
a = max(abs(J["as published"][k][q] - P0[k][q]) for k in ("near|KiDS", "near|DECADE", "near|both") for q in ("A", "eA", "ai", "a0")); pr(f"check (a): WFI17's own numbers come back, largest difference {a:.1e} -> {'PASS' if a < .02 else 'FAIL'}")
T = os.path.join(EXT, "olr1", "wide", "w17"); shutil.rmtree(T, ignore_errors=True); os.makedirs(T)
for f in os.listdir(W17):
    if f.endswith(".json") or f == "wfi17_sum.py": shutil.copy(os.path.join(W17, f), T)
for how in R:
    N = dict(P0); N.update({k: v for k, v in J[how].items()}); json.dump(N, open(os.path.join(T, "wfi17_near_real.json"), "w"), default=float); out = subprocess.run([sys.executable, "-B", os.path.join(T, "wfi17_sum.py")], capture_output=True, text=True).stdout.splitlines(); pr(f"== WFI17's sum, {how}")
    for l in out:
        if l.startswith(("both surveys", "WORD", "KiDS alone", "DECADE alone", "far source", "120 to", "the blind", "c_z with", "no c_near ")) or "c_near)" in l: pr("  " + l)
pr("OLR1; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"); open(os.path.join(ME_, "olr1_wide17.out"), "w").write("\n".join(LINES) + "\n")
