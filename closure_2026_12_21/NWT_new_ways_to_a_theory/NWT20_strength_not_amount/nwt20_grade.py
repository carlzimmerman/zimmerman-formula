#!/usr/bin/env python3
"""NWT20 grade by the lines of CANDIDATES.md.  NWT20_MUTATE=1 puts the renaming fits (the pull counted in the expansion) in place of branch B."""
import os, sys, json, glob
HERE = os.path.dirname(os.path.abspath(__file__)); MUT = os.environ.get("NWT20_MUTATE") == "1"
F = {os.path.basename(x)[:-5]: json.load(open(x)) for x in glob.glob(os.path.join(HERE, "parts", "*.json"))}
fall = json.load(open(os.path.join(HERE, "nwt20_fall.json"))); con = json.load(open(os.path.join(HERE, "nwt20_controls.json")))
best = {}
for t, d in F.items():
    if t[0] in "stpr" and not (t[0] == "r"): best[d["f"]] = min(best.get(d["f"], (1e99, "")), (d["chi2"], t))
b1 = best[1.0][0]; print("share f  best chi2   Delta   fit   strengths cc(1e4, 2000, 800, 100) cb(3000, 500)")
for f in sorted(best):
    c, t = best[f]; p = F[t]["p"]; print(f"{f:6.3f} {c:11.2f} {c-b1:+9.1f}  {t}  " + " ".join(f"{p[k]:+.3f}" for k in ("cc1", "cc2", "cc3", "cc4")) + " | " + " ".join(f"{p[k]:+.3f}" for k in ("cb1", "cb2")) + f"   ob {p['ob']:.5f} h {p['h']:.3f} ns {p['ns']:.3f} tau {p['tau']:.3f}")
lo = sorted((f, best[f][0] - b1) for f in best if f <= 1.0)
def cross(L):
    for (f1, d1), (f2, d2) in zip(lo, lo[1:]):
        if d1 > L >= d2: return f1 + (f2 - f1) * (d1 ** .5 - L ** .5) / (d1 ** .5 - max(d2, 0) ** .5)
print(f"amount allowed with free strengths: down to f = {cross(9):.3f} (Delta 9), {cross(25):.3f} (Delta 25), straight line in sqrt(Delta)")
for t in ("p0900", "p0500"): print(f"  no extra pull, {t}: Delta {F[t]['chi2'] - F['p1000']['chi2']:+.1f}")
print(f"  naive guess f = 0.5 pulling twice as hard, cosmology not refitted: see run_fits.log, t0500 start")
print("one-sigma errors at f = 1: " + " ".join(f"{k} {v:.3f}" for k, v in F["s1000"]["err"].items()))
rb = min([F["r1000"]["chi2"]] + [b1]) if "r1000" in F else b1; ex = {}
for f, tag in ((0.5, "0500"), (0.185, "0185")):
    d = best[f][0] - b1; c_ = [F[a + tag] for a in "rx" if a + tag in F]; r = min(c_, key=lambda q: q["chi2"]) if c_ else None; dr = r["chi2"] - rb if r else None
    if MUT: d = F["m" + tag]["chi2"] - b1; dr = d
    ex[f] = d > 25 and dr is not None and dr > 25
    print(f"f = {f}: Delta {d:+.1f}; after the rescue (dark radiation free) {dr if dr is None else round(dr, 1)}" + (f", N_eff {r['p']['nur']:.2f}" if r and not MUT else "") + f" -> {'EXCLUDED' if ex[f] else 'ALLOWED'}")
okc = abs(con["KA1"]) < 1 and abs(con["KA2"][0] / con["KA2"][1] - 1) < .05 and abs(con["KA3"]) < 1
w = "NOT EVALUABLE (control)" if not okc else "FAILS AT CMB" if all(ex.values()) and fall["word"] == "C FAILS" else "SURVIVES THE CMB (go on to growth)"
for foot in ("canonical a0 9.3603e-11", "alt a0 1.1312e-10"): print(f"WORD {foot}: {w}")
sys.exit(0 if w == "FAILS AT CMB" else 1)
