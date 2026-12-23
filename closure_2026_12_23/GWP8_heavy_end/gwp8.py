"""GWP8 voting runs and grade (FROZEN_CRITERIA.md 4dcaa7a34c).
  python3 -W ignore -B gwp8.py run N [control]       control: only the runs without push, for known answer KA3
  python3 -W ignore -B gwp8.py grade                 -> gwp8_grade.out / .json (asks for ALL PASS in gwp8_check.out)
Runs lie in _external_data/gwp8/gal. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from gwp8_lib import *; import time, gwp8_ladder as D; from concurrent.futures import ProcessPoolExecutor; LG = []
def P(s=""): print(s, flush=True); LG.append(s)
def one(a):
    p = path(*a); t = time.time()
    if os.path.exists(p): return p
    o = galaxy(*a); o["sec"] = time.time() - t; json.dump(o, open(p + ".tmp", "w")); os.replace(p + ".tmp", p); return p
jobs = lambda f, x: [(f, x, b, s, h) for s in (1, 0, 2) for b in range(6) for h in range(4)]
def needs(f, x, lad, shift=0.): return [lad.need(f, b, HB[f][b], RW, up(f, x, b, shift)) for b in range(6)]
def step_a(f, x):
    """what the same setting did for groups, clusters and galaxies of 1e11 Msun: GWP7's step A, or GWP4 for OWN"""
    if x == .7071: g = json.load(open(HERE8 + "/../GWP4_switch_from_an_action/" + ("gwp4_grade.json" if f == "canonical" else "gwp4_grade_alt_own.json"))); return ["groups miss (GWP4)"], None, g
    import gwp7_scan as S; gm = [sorted(S.GG.miss(f, S.ld("c", f, x, "group%d" % st, e)["q"], st) for st in (1, 2)) for e in S.EE]; ga = [a <= .1 and b >= -.1 for a, b in gm]; w = S.G.word(f, lambda k, e: S.ld("c", f, x, k, e), 100., .2); n = sum(S.ld("g", f, x, 1e11, i)["on"] for i in range(12)); return ["groups miss"] * (not (ga[0] and (ga[1] or ga[2]))) + ["clusters " + w[0]] * (w[0] != "FITS") + ["1e11 Msun, %d of 12" % n] * (n < 10), gm[0], None
def look(f, shift=0., var="main", own=.15):
    lad = {r: D.Ladder(r, var) for r in "MS"}; o = {}
    for x in (0,) + XS[f]:
        q = {}
        for r in "MS": N = needs(f, x, lad[r], shift); a, l, p, z = lad[r].chi(f, N, own); q[r] = dict(N=N, chi=a, law=l, p=p, z=z.tolist())
        o[x] = q; ok = [r for r in "MS" if q[r]["p"] > .01]; q["word"] = "FITS THE LADDER" if len(ok) == 2 else "FITS ROW %s ONLY" % ok[0] if ok else "MISSES"
    return o
def lane(f, o):
    """(word, x) by the frozen lines: the largest good x"""
    good = [x for x in XS[f] if o[x]["word"] == "FITS THE LADDER" and not step_a(f, x)[0]]; return ("ONE SETTING CARRIES EVERY SIZE", good[0], good) if good else ("NO SETTING", None, [])
if __name__ == "__main__":
    if sys.argv[1] == "run":
        only = sys.argv[-1] == "control"; assert only or "ALL PASS" in open(HERE8 + "/gwp8_check.out").read(); J = [a for z in ([jobs(f, 0) for f in FT] if only else [jobs(f, XS[f][i]) for i in range(3) for f in FT]) for a in z if not os.path.exists(path(*a))]; t = time.time()
        with ProcessPoolExecutor(int(sys.argv[2])) as ex:
            for i, p in enumerate(ex.map(one, J)):
                if (i + 1) % 36 == 0: print("run", i + 1, "of", len(J), "%.0f s" % (time.time() - t), flush=True)
        print("done", len(J), "%.0f s" % (time.time() - t)); sys.exit()
    F2 = lambda v: " ".join("%5.2f" % x for x in v); OUT = {}; known = "ALL PASS" in open(HERE8 + "/gwp8_check.out").read()
    P("Star masses needed under the law by the companions of lone red galaxies, bins of log star mass 10.3 10.6 10.9 11.1 11.3 11.5 11.8; ordinary matter held %s Msun (canonical); cold over ordinary %s" % (" ".join("%.1e" % m for m in MB["canonical"]), F2(c / m for c, m in zip(COLD, MB["canonical"]))))
    for f in FT:
        o = look(f); lad = {r: D.Ladder(r) for r in "MS"}; P("\n%s" % f)
        for r in "MS": q = o[0][r]; P("  row %s (lone by %s): measured %s | law alone %s, chi-square %.1f" % (r, {"M": "magnitude", "S": "star mass"}[r], F2(np.exp(lad[r].d["lN_" + f][0])), F2(np.exp(lad[r].d["lH_" + f][0])), q["law"]))
        for x in (0,) + XS[f]:
            q = o[x]; A = step_a(f, x) if x else ([], None, None); P("  %-34s M %s chi-square %5.1f, p %.3f, law less model %+5.1f | S %s %5.1f, p %.3f, %+5.1f | %s%s" % ("no push at all (ordinary halos)" if not x else "x %.3f, %.0f km/s today%s" % (XV(x), W4.SC["OWN", f] * math.sqrt(2) * XV(x), " OWN" if x == .7071 else ""), F2(q["M"]["N"]), q["M"]["chi"], q["M"]["p"], q["M"]["law"] - q["M"]["chi"], F2(q["S"]["N"]), q["S"]["chi"], q["S"]["p"], q["S"]["law"] - q["S"]["chi"], q["word"], "" if not x else "; other sizes: " + ("all right" if not A[0] else ", ".join(A[0]))))
        w, x, good = lane(f, o); weak = False
        if x: a, b = step_a(f, x)[1]; weak = b - a > .3 or abs(a + b) / 2 > .1; P("  groups at x %.3f, measured over model at history 0.4: %+.2f and %+.2f dex%s" % (x, a, b, ": WEAK" if weak else ""))
        fr = []
        for tx, k in (("supply 0.15 dex up", dict(shift=.15)), ("supply 0.15 dex down", dict(shift=-.15)), ("companions 30 to 200 kpc", dict(var="r200")), ("orbits +0.25", dict(var="b+")), ("orbits -0.25", dict(var="b-")), ("0.10 per bin", dict(own=.1))):
            v = look(f, **k); y = lane(f, v)[0]; fr += [tx] * (y != w); P("    %-26s %s: %s" % (tx, "; ".join("x %.3f M %.1f S %.1f %s" % (XV(u), v[u]["M"]["chi"], v[u]["S"]["chi"], v[u]["word"].lower()) for u in XS[f]), "TURNS IT" if y != w else "stands"))
        P("  WORD %s: %s" % (f, "NOT EVALUABLE" if not known else w + (" (x %s%s%s)" % (", ".join("%.3f" % XV(u) for u in good), ", a number chosen by hand" if x != .7071 else "", ", WEAK" if weak else "") if x else "") + (", FRAGILE (%s)" % "; ".join(fr) if fr else ", not fragile"))); OUT[f] = dict(word=w, x=good, weak=bool(weak), fragile=fr, rows={str(u): o[u] for u in o})
    P("\n" + END); json.dump(OUT, open(HERE8 + "/gwp8_grade.json", "w"), indent=0); open(HERE8 + "/gwp8_grade.out", "w").write("\n".join(LG) + "\n")
