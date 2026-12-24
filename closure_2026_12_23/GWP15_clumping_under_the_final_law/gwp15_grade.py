#!/usr/bin/env python3
"""GWP15 grader (FROZEN_CRITERIA.md sections 3 and 5). Data vector, covariance and interpolation are FWN1R's, as CCF1 grades them. python3 -W ignore -B gwp15_grade.py [seeds] -> gwp15_grade.out / .json, gwp15_MUTATE.out"""
import os, sys, json, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "2"
import numpy as np; from scipy.linalg import cho_solve
import gwp15_lib as G, gwp15_run as W
C, X, ZB, ANCH = G.C, G.X, G.X.ZB, G.X.ANCH; SEEDS = list(range(int(sys.argv[1]) if len(sys.argv) > 1 else 8)); FOUR = SEEDS[:4]; LG, MU, RES = [], [], {}
def P(s, m=False): print(s, flush=True); (MU if m else LG).append(s)
FD = X.forest_data(); assert FD["md5"] == "33d7fc21bfd3d745ed71a0bbe80ca433" and FD["NB"] == 755; cf, lower = FD["CF"]; U = np.tril(cf).T if lower else np.triu(cf); COV = U.T @ U; ASEL = np.isin(FD["zs"], ANCH)
def chi(r, sel=None):
    d = (r - 1.) * FD["Pd"]; return float(d @ cho_solve(FD["CF"], d)) if sel is None else float(d[sel] @ np.linalg.solve(COV[np.ix_(sel, sel)], d[sel]))
rd = lambda st, z, s, ft, g: json.load(open(W.part(st, z, s, ft, g))); old = lambda st, z, s, ft, g: json.load(open(C.HERE + "/parts/%s_z%.1f_s%d_%s_%s.json" % (st, z, s, ft, g)))
MT = {f: json.load(open(G.HERE + "/gwp15_matter_%s.json" % f)) for f in G.FT}; J = G.runs(); xx = np.geomspace(.1, 3, 40); k5 = 0.
for f in G.FT:
    for M in (1e12, 1e13):
        t = {n: np.interp(np.log(xx), np.log(G.XG), G.T_of(n, f, M, 3.0)) for n in ("main", "seed", "fine")}; d = {n: float(np.abs(t[n] - t["main"]).max()) for n in ("seed", "fine")}; k5 = max(k5, *d.values()); P("K5 %s %.0e Msun at z 3: another seed moves T by up to %.3f, steps and nodes half as wide by %.3f" % (f, M, d["seed"], d["fine"]))
P("K5 largest %.3f (line 0.05) -> %s" % (k5, "PASS" if k5 <= .05 else "FAIL"))
for ft in G.FT:
    F, KV, meta, k1, nk, p3, ex, fl = {}, {}, 0., 0., 0, {}, {}, 0.
    for z in ZB:
        for g, SS in (("A", SEEDS), ("B", FOUR), ("C", FOUR)):
            for s in SS:
                d = rd("part", z, s, ft, g); KV[z] = np.array(d["kv"])
                for nm, v in d["flux"].items(): F[nm, z, s] = np.array(v["p"]); meta = max(meta, abs(v["meanF"] - v["target"])); fl = max(fl, d["floored"][nm])
                if "P3D" in d:
                    p3["k", z] = np.array(d["P3D"]["k"])
                    for nm in W.GROUP[g]: p3[nm, z, s] = np.array(d["P3D"][nm]); ex[nm, z] = d["expected"][nm]
                if g == "A" and s < 8: nk += 1; k1 = max(k1, float(np.max(np.abs(F["R", z, s][1:] / np.array(old("prim", z, s, ft, "A")["flux"]["R"]["p"])[1:] - 1))))
    B = {(nm, z, s, b): np.array(v) for b in W.BRK for z in ANCH for s in (0, 1) for nm, v in (("NEW", rd("br", z, s, ft, b)["flux"]["NEW"]["p"]), ("R", old("br", z, s, ft, b)["flux"]["R"]["p"]))}
    get = lambda n, z, s: F[n, z, s]; ra = lambda nm, z, ss, q=get: sum(q(nm, z, s) for s in ss) / sum(q("R", z, s) for s in ss)
    def pts(fn, zs):
        r = np.ones(FD["NB"])
        for z in zs: q = FD["zs"] == round(z, 2); r[q] = np.interp(np.log(FD["ks"][q]), np.log(KV[z][1:]), fn(z)[1:])
        return r
    D = lambda nm, ss, zs=ZB, sel=None, q=get: chi(pts(lambda z: ra(nm, z, ss, q), zs), sel); n = len(SEEDS); d = D("NEW", SEEDS); dj = np.array([D("NEW", [s for s in SEEDS if s != j]) for j in SEEDS]); se = math.sqrt((n - 1) / n * np.sum((dj - dj.mean()) ** 2)); d4 = D("NEW", FOUR)
    def sig(z): rj = np.array([ra("NEW", z, [s for s in SEEDS if s != j]) for j in SEEDS]); return 1. + np.sqrt((n - 1) / n * np.sum((rj - rj.mean(0)) ** 2, 0))
    noise = chi(pts(sig, ZB)); k6, ok6 = [], True
    for z in ANCH:
        a, b = sum(p3["NEW", z, s] for s in SEEDS), sum(p3["R", z, s] for s in SEEDS); g = b > 0
        for i, x in enumerate((1., 3., 5.)): v = float(np.interp(math.log(x), np.log(p3["k", z][g]), a[g] / b[g])); e = ex["NEW", z][i]; ok = abs(v - e) <= .01 + .3 * abs(e - 1); ok6 &= ok; k6.append("z %.1f k %g: %.4f for %.4f%s" % (z, x, v, e, "" if ok else " MISS"))
    m = MT[ft]; known = dict(K1=k1 <= 1e-6, K2=m["K2"], K3=m["K3"], K4=m["K4"], K5=k5 <= .05, K6_flux=meta <= 1e-4, K6_noise=noise <= .1 * max(d, 4.), K6_power=bool(ok6)); a0, t0 = D("NEW", SEEDS, ANCH, ASEL), D("TW1", SEEDS, ANCH, ASEL); s1 = t0 / a0 >= 2.5
    P("\n%s: D %.3f +- %.3f (line 4), %d seeds; the first four alone %.3f; flux power over the reference at k_v 0.003/0.01/0.03 s/km: %s" % (ft, d, se, n, d4, "; ".join("z %.1f %s" % (z, "/".join("%.4f" % np.interp(q, KV[z][1:], ra("NEW", z, SEEDS)[1:]) for q in (.003, .01, .03))) for z in ANCH)))
    P("  by redshift: " + " ".join("%.1f:%.3f" % (z, chi(pts(lambda q: ra("NEW", q, SEEDS), [z]), FD["zs"] == z)) for z in ZB)); P("  K1 reference against CCF1's stored files (%d): %.1e; K6 mean flux %.1e, noise %.3f, floored gas %.1e; power in the box: %s" % (nk, k1, meta, noise, fl, "; ".join(k6))); P("  known answers: " + ", ".join("%s %s" % (a, "PASS" if b else "FAIL") for a, b in known.items()))
    P("%s sabotage 1, the change doubled, at the anchors: %.3f against %.3f, %.2f times -> %s" % (ft, t0, a0, t0 / a0, "bites" if s1 else "DOES NOT BITE"), True); P("%s sabotage 2, all cold mass at the centre, matter level: %.0f -> %s" % (ft, m["cases"]["PT"]["D"], "refused" if m["S2"] else "DOES NOT BITE"), True)
    lab = lambda q, e=0.: "ALLOWS" if q + 2 * e < 4 else "REFUSES" if q - 2 * e > 4 else "NO VERDICT"; good = all(known.values()) and s1 and m["S2"]; word = lab(d, se) if good else "NO VERDICT"; opp = {"ALLOWS": "REFUSES", "REFUSES": "ALLOWS"}.get(word); fr = []
    for nm, say in (("FAST", "halos grew faster"), ("SLOW", "halos grew slower"), ("CALM", "nothing ever breaks free"), ("NOLOW", "no change below 1e12 Msun"), ("CAP", "by hand, no runs"), ("WIDE", "ordinary matter joins at 2 r200c")): q = D(nm, FOUR) * d / d4; fr += [say] * (lab(q) == opp); P("  row %-34s D %.3f (matter level %.0f) %s" % (say, q, m["cases"][nm]["D"], "TURNS IT" if lab(q) == opp else "stands"))
    b0 = D("NEW", (0, 1), ANCH, ASEL)
    for b in W.BRK: q = d * D("NEW", (0, 1), ANCH, ASEL, lambda n_, z, s: B[n_, z, s, b]) / b0; fr += ["gas " + b] * (lab(q) == opp); P("  row %-34s D %.3f %s" % ("gas " + b, q, "TURNS IT" if lab(q) == opp else "stands"))
    cost = word == "ALLOWS" and m["cases"]["NEW"]["D"] > 4 and m["cases"]["Ec3"]["D"] <= 4; W_ = {"ALLOWS": "THE CLUMPING OF MATTER ALLOWS THE FINAL LAW", "REFUSES": "THE CLUMPING OF MATTER REFUSES THE FINAL LAW"}.get(word, "NO VERDICT") + ", AT A COST AT MATTER LEVEL" * cost + (", FRAGILE (%s)" % "; ".join(fr) if fr else "")
    P("  matter level: %.1f, the adopted form %.2f (line 4)" % (m["cases"]["NEW"]["D"], m["cases"]["Ec3"]["D"])); P("  WORD %s: %s" % (ft, W_)); RES[ft] = dict(D=d, SE=se, D4=d4, noise=noise, known=known, sabotage1=t0 / a0, word=W_, matter=m["cases"]["NEW"]["D"])
P("\n" + G.END); open(G.HERE + "/gwp15_grade.out", "w").write("\n".join(LG) + "\n"); open(G.HERE + "/gwp15_MUTATE.out", "w").write("\n".join(MU + [G.END]) + "\n"); json.dump(RES, open(G.HERE + "/gwp15_grade.json", "w"), indent=1)
