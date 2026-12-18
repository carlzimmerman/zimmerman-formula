#!/usr/bin/env python3
"""P1 red team: does a true mass-to-light trend with surface brightness erase the SBeff slope?

Runs the committed p1_rigidity.py unchanged except for one factor: the stellar M/L of each galaxy
(disc 0.5 and bulge 0.7 together) is multiplied by (SBeff / median SBeff)^gamma. gamma = 0 is P1 itself.
The patch is applied to the source text at run time, so this scan cannot drift from p1_rigidity.py.
Information only; no gate word; footings never pooled (this fit has a0 free per galaxy).
Writes p1_ml_trend.json; stdout goes to p1_ml_trend.out.
"""
import json, os, sys, contextlib, io, warnings

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = open(os.path.join(HERE, "p1_rigidity.py")).read()
PATCH = [("Vbar2 = 0.5 * Vd ** 2 + 0.7 * Vb ** 2", "Vbar2 = UF[0] * (0.5 * Vd ** 2 + 0.7 * Vb ** 2)"),
         ("def fit_galaxy(name, rec, noise):\n",
          "UF = [1.0]; SBMED = [None]\ndef fit_galaxy(name, rec, noise):\n    UF[0] = (rec['SBeff'] / SBMED[0]) ** GAMMA\n")]
for a, b in PATCH:
    assert SRC.count(a) == 1, f"patch anchor not unique: {a[:40]}"
    SRC = SRC.replace(a, b)
SRC = SRC.split('if __name__ == "__main__":')[0]   # library part only
warnings.simplefilter("ignore")

GAMMAS = [0.0, 0.05, 0.1, 0.15, 0.2]
rows = []
for gamma in GAMMAS:
    for noise in ("independent", "correlated", "floor"):
        ns = {"__file__": os.path.join(HERE, "p1_rigidity.py"), "__name__": "p1lib", "GAMMA": gamma}
        exec(compile(SRC, "p1_rigidity.py(patched)", "exec"), ns)
        master = ns["parse_master"]()
        base = [g for g, r in master.items() if r["Q"] != 3 and r["Inc"] >= 30.0]
        ns["SBMED"][0] = float(sorted(master[g]["SBeff"] for g in base)[len(base) // 2])
        res = [r for r in (ns["fit_galaxy"](g, master[g], noise) for g in sorted(base)) if r is not None]
        with contextlib.redirect_stdout(io.StringIO()):
            out = ns["hierarchical"](res, noise)
        out.update(gamma=gamma, noise=noise)
        rows.append(out)
        print(f"gamma {gamma:4.2f} {noise:11s} n={out['n']:3d}  beta {out['beta']:+.4f} +- {out['beta_err']:.4f}  "
              f"z {out['z']:+.2f}  sigma_int {out['sigma_int']:.3f}", flush=True)

g0 = {r["noise"]: r for r in rows if r["gamma"] == 0.0}
ref = {"independent": 0.1131, "correlated": 0.1143, "floor": 0.0526}
ok = all(abs(g0[k]["beta"] - v) < 5e-4 for k, v in ref.items())
print(f"[{'PASS' if ok else 'FAIL'}] gamma = 0 reproduces P1 (beta 0.1131 / 0.1143 / 0.0526)")
json.dump(dict(gammas=GAMMAS, rows=rows, reproduces_p1=ok), open(os.path.join(HERE, "p1_ml_trend.json"), "w"), indent=1)
sys.exit(0 if ok else 1)
