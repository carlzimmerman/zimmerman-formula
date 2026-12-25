"""Gathers the forecasts of the boxes (FORECASTS.out, before any reading) and, once the readings are on disk, the words."""
import sys, json, glob, os, math; import numpy as np; HERE = os.path.dirname(os.path.abspath(__file__)); BX = ("TNG100", "TNG300", "EAGLE", "Simba"); END = "Information only; adopts nothing; kappa = 1/2, 5.41 and L* are FITTED; footings never pooled."
def fore(ft, row="main"):
    F = {b: json.load(open(os.path.join(HERE, "forecast_%s_%s.json" % (ft, b)))) for b in BX}; o = {}
    for w in ("halos", "law"):
        k = "%s|%s|0.12" % (w, row); k = k if k in F["TNG100"] else "%s|main|0.12" % w; v = np.array([np.mean(F[b][k]) for b in BX]); e = np.array([np.std(F[b][k], ddof=1) / len(F[b][k]) ** .5 for b in BX]); sh = np.mean([(np.mean(F[b]["%s|main|0.16" % w]) - np.mean(F[b]["%s|main|0.08" % w])) / 2 for b in BX]); o[w] = dict(m=v.mean(), e=math.hypot(v.std(ddof=1), sh), v=v, draws=e, spread=v.std(ddof=1), half=sh)
    return o, F
def word(b, eb, f):
    mh, ml = ((b - f[w]["m"]) / math.hypot(eb, f[w]["e"]) for w in ("halos", "law")); H, L_ = abs(mh) < 2, abs(ml) < 2; W = "CANNOT TELL" if H and L_ else "THE DISC KNOWS ITS HALO" if H else "THE DISC DOES NOT KNOW IT" if L_ else "NEITHER"; lose = abs(ml) if H else abs(mh); return mh, ml, W + (", strict" if W.startswith("THE") and lose > 3 else "")
if __name__ == "__main__" and sys.argv[1] == "forecast":
    for ft in ("canonical", "alt"):
        f, F = fore(ft); print("LOV1 blind second program, forecasts,", ft)
        for w in ("halos", "law"): q = f[w]; print("  %-5s b %+.3f +- %.3f (boxes %s; draw error of each %s; spread %.3f, half change star errors 0.08 to 0.16 %+.3f)" % (w, q["m"], q["e"], dict(zip(BX, q["v"].round(3))), q["draws"].round(3), q["spread"], q["half"]))
        g = f["halos"]["v"] - f["law"]["v"]; print("  5. halos less law in each box", dict(zip(BX, g.round(3))), "->", "PASS" if (g > .25).all() else "FAIL"); print("  halo world, share of hosts whose own scatter is already larger than a real host's:", {b: round(float(np.mean(F[b]["halos|clipped"])), 2) for b in BX}, "; shrunk to it instead: b", {b: round(float(np.mean(F[b]["halos|squeeze|0.12"])), 3) for b in BX}); print("  pairs, hosts:", {b: np.mean(F[b]["halos|n"], 0).round().tolist() for b in BX})
        for r in ("plain", "lone300", "lone1000", "drop03", "win600", "win1000", "near200", "far100", "cut5", "small05", "nogas", "third03", "floorsame", "floorfine"): q, _ = fore(ft, r); print("    %-10s halos %+.3f +- %.3f   law %+.3f +- %.3f" % (r, q["halos"]["m"], q["halos"]["e"], q["law"]["m"], q["law"]["e"]))
    print(END)
elif __name__ == "__main__":
    for ft in ("canonical", "alt"):
        r = json.load(open(os.path.join(HERE, "read_%s_main.json" % ft))); f, _ = fore(ft); mh, ml, W = word(r["b"], r["err"], f); print("LOV1 blind second program,", ft, "| lone", r["nl"], "hosts", r["nh"], "companions", r["nc"]); print("  b = %+.3f +- %.3f (shuffles %.3f, hosts %.3f, cubes %.3f, fit's own %.3f); halos %+.3f +- %.3f missed by %+.2f; law %+.3f +- %.3f missed by %+.2f -> %s" % (r["b"], r["err"], r["shuffle"], r["hosts"], r["cubes"], r["own"], f["halos"]["m"], f["halos"]["e"], mh, f["law"]["m"], f["law"]["e"], ml, W)); ch = []; n = 0
        for q in sum((json.load(open(p)) for p in sorted(glob.glob(os.path.join(HERE, "read_%s_rows_*.json" % ft)))), []):
            f, _ = fore(ft, q["name"]); a, b, w = word(q["b"], q["err"], f); own = q["name"].startswith("x_"); n += not own; print("    %-12s b %+.3f +- %.3f  halos %+.2f (%+.2f)  law %+.2f (%+.2f)  n %d  %s%s" % (q["name"], q["b"], q["err"], f["halos"]["m"], a, f["law"]["m"], b, q["nc"], w, " (shown, not counted)" if own else "")); ch += [q["name"]] if not own and w.replace(", strict", "") != W.replace(", strict", "") else []
        print("  counted rows", n, "| rows that change the word:", ch or "none", "->", "FRAGILE" if ch else "holds")
    print(END)
