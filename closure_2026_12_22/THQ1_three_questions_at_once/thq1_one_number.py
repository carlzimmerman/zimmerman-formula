#!/usr/bin/env python3
"""THQ1 and SBL1 together, after both had their words: does ONE number, all of Simba's halos lighter by the same factor, serve discs and light at once?
discs: THQ1's misfit C of Simba with the halo shift dm held at a value (no penalty for it; 32 draws, all else as frozen).   light: SBL1's chi-square (three classes, reading S) with every halo's
mass times 10^dm at the same overdensity and concentration. Changes no word.   python3 -B thq1_one_number.py disc DM | light DM | table
Information only. Adopts nothing; no gate word moves. kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, os, json; sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(HERE, "cache"); GRID = (0.0, -0.08, -0.14, -0.20, -0.28); f = lambda k, v: os.path.join(D, f"one_{k}_{v}.json"); k = sys.argv[1]
if k == "disc":
    import thq1 as H; v = float(sys.argv[2]); H.skies(); t = H.discs(); st = H.Steps(t); b = H.Model(t, st, "simba", None, dict(H.STD, fix=dict(dm=v)), None, nd=32, es=np.array([.04, .08, .12, .16, .20])); q = b.fit(*H.seen(b, t["v"])); json.dump(dict(C=float(q["C"]), e=float(q["e"]), z={a: float(x) for a, x in zip(b.keys, q["z"])}), open(f(k, v), "w")); print(k, v, round(float(q["C"]), 1), flush=True)
elif k == "light":
    sys.path.insert(0, os.path.join(HERE, "..", "SBL1_simba_by_light")); import sbl1 as S; v = float(sys.argv[2]); J, hist = S.sky(); real = np.load
    def load(p, *a, **kw):
        z = real(p, *a, **kw)
        if os.path.basename(str(p)) != "simba.npz": return z
        z = dict(z); z["tot"] = z["M"] * 10 ** v; return z          # the class's own way to hand in other halo masses: radius follows at the same overdensity, concentration stays
    np.load = load; r, o = S.measure(S.Simba("S", halo="fof"), J, hist); json.dump(r, open(f(k, v), "w")); print(k, v, np.round(r["a"], 3), round(r["f"], 3), round(r["chi2"], 1), flush=True)
else:
    J = {(a, v): json.load(open(f(a, v))) for a in ("disc", "light") for v in GRID if os.path.exists(f(a, v))}; g = [v for v in GRID if ("disc", v) in J and ("light", v) in J]; L = ["One number for Simba: every halo's mass times 10^dm. After the fact, changes no word.", "  dm     discs: C (star-mass error, star scale in errors)      light: measured over predicted, light / middle / heavy; mean; chi-square for 3      sum"]
    for v in g: a, b = J["disc", v], J["light", v]; L.append(f"  {v:+.2f}   {a['C']:6.1f} ({a['e']:.2f}, {a['z'].get('s', 0):+.1f})   {' '.join('%.2f' % x for x in b['a'])}; {b['f']:.2f} +- {b['ef']:.2f}; {b['chi2']:.1f}   {a['C'] + b['chi2']:.1f}")
    if len(g) > 3:
        x = np.array(g); u = np.linspace(min(g), 0, 281)
        for n, y in (("discs", [J["disc", v]["C"] for v in g]), ("light", [J["light", v]["chi2"] for v in g]), ("both", [J["disc", v]["C"] + J["light", v]["chi2"] for v in g])): p = np.polyval(np.polyfit(x, y, 3), u); i = p.argmin(); ok = u[p < p[i] + 1]; L.append(f"  best dm, {n}: {u[i]:+.3f} (within one of the least: {ok.min():+.3f} to {ok.max():+.3f}), least {p[i]:.1f}")
    open(os.path.join(HERE, "thq1_one_number.out"), "w").write("\n".join(L) + "\nAdopts nothing. kappa = 1/2, 5.41 and L* FITTED; not theory closed.\n"); print("\n".join(L))
