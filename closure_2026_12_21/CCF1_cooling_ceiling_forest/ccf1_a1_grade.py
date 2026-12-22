#!/usr/bin/env python3
"""CCF1 ADDENDUM_A1 grader: case CAP (switch at 1.18484 v*(z)) at flux level, main criteria section 5 with seeds 0 to 3, and the addendum's words.
-> ccf1_a1_grade.json / .out. Adopts nothing. kappa = 1/2 FITTED. Footings never pooled."""
import os, sys, json, math
sys.dont_write_bytecode = True
import numpy as np
from scipy.linalg import cho_solve
import ccf1_lib as C
X, ZB, ANCH = C.X, C.ZB, C.ANCH; SD = (0, 1, 2, 3); BR = ("lam_x0.5", "lam_x2", "gam_1.2", "gam_1.6", "tau_x0.9", "tau_x1.1"); FD = X.forest_data(); assert FD["NB"] == 755
cf, lo = FD["CF"]; U = np.tril(cf).T if lo else np.triu(cf); COV = U.T @ U; AS = np.isin(FD["zs"], ANCH); rd = lambda d, f: json.load(open(os.path.join(C.HERE, d, f + ".json"))); OUT = []; RES = dict(lane="CCF1", part="ADDENDUM_A1 flux level", footings={}, note="Adopts nothing. kappa = 1/2 FITTED. Footings never pooled.")
def chi(r, sel=None):
    d = (r - 1) * FD["Pd"]; return float(d @ cho_solve(FD["CF"], d)) if sel is None else float(d[sel] @ np.linalg.solve(COV[np.ix_(sel, sel)], d[sel]))
def P(s): print(s); OUT.append(s)
for ft in C.FOOTS:
    F, KV, ctl, meta, a1 = {}, {}, 0.0, 0.0, {}
    for z in ZB:
        for s in SD:
            m, a = rd("parts", f"prim_z{z:.1f}_s{s}_{ft}_A"), rd("parts_a1", f"prim_z{z:.1f}_s{s}_{ft}"); KV[z] = np.array(m["kv"]); F["R", z, s] = np.array(m["flux"]["R"]["p"]); a1[z, s] = a
            for nm, v in a["flux"].items(): meta = max(meta, abs(v["meanF"] - v["target"])); F[nm if nm != "R" else "R2", z, s] = np.array(v["p"])
            if z in ANCH: ctl = max(ctl, float(np.max(np.abs(F["R2", z, s][1:] / F["R", z, s][1:] - 1))))
    B = {(nm, z, s, b): np.array((rd("parts", f"br_z{z:.1f}_s{s}_{ft}_{b}") if nm == "R" else rd("parts_a1", f"br_z{z:.1f}_s{s}_{ft}_{b}"))["flux"][nm]["p"]) for nm in ("R", "CAP") for z in ANCH for s in (0, 1) for b in BR}
    def pts(f, zs):
        r = np.ones(755)
        for z in zs: q = FD["zs"] == round(z, 2); r[q] = np.interp(np.log(FD["ks"][q]), np.log(KV[z][1:]), f(z)[1:])
        return r
    rat = lambda nm, z, ss, g=lambda n, z, s: F[n, z, s]: sum(g(nm, z, s) for s in ss) / sum(g("R", z, s) for s in ss)
    D = lambda nm, ss, zs=ZB, sel=None, g=lambda n, z, s: F[n, z, s]: chi(pts(lambda z: rat(nm, z, ss, g), zs), sel)
    n = 4; J = lambda j: [s for s in SD if s != j]; d = D("CAP", SD); dj = np.array([D("CAP", J(j)) for j in SD]); se = math.sqrt((n - 1) / n * np.sum((dj - dj.mean()) ** 2))
    def sig(z): r = np.array([rat("CAP", z, J(j)) for j in SD]); return 1 + np.sqrt((n - 1) / n * np.sum((r - r.mean(0)) ** 2, 0))
    dn = chi(pts(sig, ZB)); k6 = True; rows = {}
    for z in ANCH:
        a, r = (sum(np.array(a1[z, s]["P3D"][nm]) for s in SD) for nm in ("CAP", "R")); k = np.array(a1[z, 0]["P3D"]["k"]); g = r > 0
        for i, x in enumerate((1.0, 3.0, 5.0)): v = float(np.interp(math.log(x), np.log(k[g]), a[g] / r[g])); e = a1[z, 0]["expected"][i]; ok = abs(v - e) <= 0.01 + 0.3 * abs(e - 1); rows[f"z{z} k{x:g}"] = [v, e, bool(ok)]; k6 &= ok
    a, t = D("CAP", SD, ANCH, AS), D("TW1", SD, ANCH, AS); a0 = D("CAP", (0, 1), ANCH, AS); fr = {b: d * D("CAP", (0, 1), ANCH, AS, lambda nm, z, s: B[nm, z, s, b]) / a0 for b in BR}
    ka = dict(R_control=ctl <= 1e-6, KA4=meta <= 1e-4, KA5=dn <= 0.1 * max(d, 4.0), KA6=bool(k6), twin=t / a >= 2.5); good = all(ka.values()); lab = "NO VERDICT" if not good else "HOLDS" if d + 2 * se < 4 else "FAILS" if d - 2 * se > 4 else "NO VERDICT"
    cross = [b for b, v in fr.items() if (v > 4) != (d > 4)]; M = json.load(open(os.path.join(C.HERE, f"ccf1_a1_{ft}.json")))["B"]; r, v0 = M["r200c"], M["far-field r200c (v*)"]
    ok = r["sparc_on_law"] and r["xcop_cold"] == r["n_xcop"] and r["rc100_covered"] > v0["rc100_covered"] and lab == "HOLDS"
    word = "SURVIVES" + (" AT A COST (matter level)" if r["matter_word"] == "FAIL" and v0["matter_word"] == "PASS" else "") if ok else "NO VERDICT" if lab == "NO VERDICT" else "CLOSED (flux level)"
    word += f", FRAGILE ({'; '.join(cross)})" if cross else ""
    RES["footings"][ft] = dict(D=d, SE=se, D_jack=dj.tolist(), label=lab, noise=dn, checks={q: bool(w) for q, w in ka.items()}, KA6=rows, R_control=ctl, twin_factor=t / a, brackets=fr, matter=r["matter"], rc100=[v0["rc100_covered"], r["rc100_covered"]], word=word)
    P(f"[{ft}] CAP flux level D {d:.4g} (SE {se:.2g}) -> {lab}; matter level {r['matter']:.4g} {r['matter_word']} (v*: {v0['matter']:.4g} {v0['matter_word']}); RC100 covered {r['rc100_covered']} (v*: {v0['rc100_covered']}); noise {dn:.2g}; R control {ctl:.0e}; twin x {t / a:.3g}; checks {ka}")
    P(f"[{ft}] CAP brackets: " + "; ".join(f"{b} {v:.4g}" for b, v in fr.items())); P(f"[{ft}] ADDENDUM WORD, switch at 1.18484 v*: {word}")
json.dump(RES, open(os.path.join(C.HERE, "ccf1_a1_grade.json"), "w"), indent=1); open(os.path.join(C.HERE, "ccf1_a1_grade.out"), "w").write("\n".join(OUT) + "\nAdopts nothing. kappa = 1/2 FITTED.\n")
