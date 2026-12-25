"""HBM1 scoring by the frozen words, then the looks after the fact."""
import json, os, glob, math, hbm1_lib as L
W = os.path.join(L.REPO, "_external_data", "hbm1"); R = {}
for f in glob.glob(W + "/run_*.json"): r = json.load(open(f)); R[r["lab"]] = r
CAL, ST, GA, H0, DI = .034, .0125, .020, .018, .025; COM = math.sqrt(CAL**2 + ST**2 + GA**2 + H0**2 + DI**2); IND = math.sqrt(CAL**2 + ST**2 + GA**2)
def tot(p): m = p[2]; return m, m - math.hypot(m - p[0], 1.96 * COM), m + math.hypot(p[4] - m, 1.96 * COM)
def show(k): return "%+.3f [%+.3f, %+.3f]" % tot(R[k]["post"]["D"])
def word(ft, j, A="A", B="B"):
    a, b = R[f"{ft}:{A}"], R[f"{ft}:{B}"]; z = abs(a["post"]["D"][2] - b["post"]["D"][2]) / math.sqrt(a["sd"]**2 + b["sd"]**2 + 2 * IND**2)
    return z, ("TWO ANSWERS" if z > 2 else "LOW" if tot(R[f"{ft}:{j}"]["post"]["D"])[2] < -.10 else "REACHES THE LINE")
print(f"errors outside the fit, one sigma: calibration {CAL}, stars {ST}, gas {GA}, Hubble constant {H0}, disc {DI}; together {COM:.3f}")
print("control 3, a0 x 10: %+.3f" % (R["canonical:x10"]["post"]["D"][2] - R["canonical:joint"]["post"]["D"][2]))
for ft in ("canonical", "alt"):
    z, w = word(ft, "joint"); print(f"\n{ft}: A {show(ft+':A')}  B {show(ft+':B')}  apart by {z:.2f} errors; joint {show(ft+':joint')}  -> WORD: {w}")
    for j in ("f1", "noadc", "q02", "q05", "nodet", "sig10", "W20", "f0", "g0", "Astrong"):
        if f"{ft}:{j}" in R: t = tot(R[f"{ft}:{j}"]["post"]["D"]); print(f"   {j:8s} joint {show(ft+':'+j)}  upper end {'below' if t[2] < -.10 else 'AT OR ABOVE'} -0.10")
for k in ("canonical:halo_R1NFW", "canonical:halo_R2DC14"): print("ordinary halo", k, show(k) if k in R else "missing")
print("\nAfter the fact:")
for k in sorted(R):
    if k.startswith(("after", "cal")): p = R[k]["post"]["D"]; print(f"   {k:24s} {show(k)}  (fit alone sd {R[k]['sd']:.3f})")
print("nuisances, canonical joint / A / B (2.5, 50, 97.5):")
for n in ("s", "f", "sig", "rt", "q0"): print("  ", n, *("[%.2f %.2f %.2f]" % tuple(R["canonical:" + j]["post"][n][i] for i in (0, 2, 4)) for j in ("joint", "A", "B")))
print("chain drift, largest:", max((r["diag"]["drift"], k) for k, r in R.items()))
