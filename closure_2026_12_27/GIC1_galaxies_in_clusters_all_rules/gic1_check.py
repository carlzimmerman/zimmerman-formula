"""GIC1 known answers (FROZEN_CRITERIA.md section 4), in parts that do not need each other.   python3 -W ignore -B gic1_check.py 1|2|3|4|5 FOOTING | all (joins the parts into gic1_check.out)"""
import gic1 as g, sys, json, math, time, numpy as np, os
P = g.BIG + "/check"; os.makedirs(P, exist_ok=True); OLDC = g.OLD + "/c/%s_1e11_%s.json"; R = lambda z: [math.log10(sum(o[w][0] for w in ("stars", "calm", "free"))) for o in z["out"]]
def say(ok, s): s = ("PASS " if ok else "FAIL ") + s; print(s, flush=True); return s
def part(k, f):
    if k == "1":
        L = []
        for o in ("alone", "round500"): z = g.one(f, "1e11", o, 20000, "_off", on=False, lam=0.); a = json.load(open(OLDC % (f, o))); d = g.last(z) - g.C.last(a); L.append(d)
        return say(max(map(abs, L)) < .003, "(1) %s, no meetings, 20,000 charges: test C's stored runs come back within %+.4f (alone) and %+.4f dex (round orbit), line 0.003" % (f, *L))
    if k == "2":
        L = {}
        for gn in g.GAL: z = g.one(f, gn, "alone"); r = R(z); L[gn] = max(abs(q - r[0]) for q in r)
        return say(max(L.values()) < .02, "(2) %s, alone with meetings, 5 billion years: moves by at most %s dex, line 0.02" % (f, ", ".join("%.4f (%s)" % (d, a) for a, d in L.items())))
    if k == "3":
        S = g.Sea(g.C.Cluster()); q = np.random.default_rng(3); W = []
        for r, V in ((150., 1500.), (500., 1100.), (1500., 500.)):
            sg = np.interp(r, S.r, S.sig); u = q.normal(size=(2000000, 3)) * sg; u[:, 0] -= V; share = float(((u * u).sum(1) >= 810000).mean()); dr = .01 * r; rho = (S.c.M(r + dr) - S.c.M(r - dr)) / (8 * math.pi * r * r * dr); want = 500 * 2.0889e-10 * 200 / .97779 * 6 / 7 * rho * share; x = np.tile([r, 0, 0.], (4000000, 1)); hit = -math.log(1 - (q.random(len(x)) < S.odds(x, np.tile([0, V, 0.], (len(x), 1)), .004)).mean()) / .004; W.append((r, V, sg, share, want, float(hit / want - 1)))
        return say(max(abs(w[-1]) for w in W) < .03, "(3) hits by the cluster per billion years against drawn numbers: " + "; ".join("%.0f kpc at %.0f km/s (random speed %.0f, share fast %.2f): %.2f, off by %+.3f" % w for w in W) + ", line 0.03")
    if k == "4":
        q = np.random.default_rng(4); n = 30000; L = 20.; x = q.random((n, 3)) * L; v = q.normal(size=(n, 3)) * 60.; m = np.full(n, 5e10 / n); law = g.Rules(foot=f); law.born(n); law.kind[:] = 1; law.up(); law.kx = g.KV / g.TU; calm = np.ones(n, bool); t = g.cKDTree(x, boxsize=L); d, nb = t.query(x, 17, workers=4); rho = 5e10 / L ** 3; E0 = (v * v).sum(); p0 = v.mean(0); T = 0.
        for _ in range(15): law.meet(x, v, calm, m, np.arange(n), np.full(n, rho), nb[:, 1:], .002, None); T += .002
        got, want = -math.log((v * v).sum() / E0) / T, law.kx * rho * .15 * 1.85 / 2; return say(abs(got / want - 1) < .05 and calm.all() and np.abs(v.mean(0) - p0).max() < 1e-9, "(4) warmth of a cloud falls by %.2f per billion years, textbook %.2f, off by %+.3f, line 0.05; nothing broke, its own motion kept" % (got, want, got / want - 1))
    if k == "5":
        a = g.one(f, "1e11", "alone", 20000, "_all", hold=False); z = g.one(f, "1e11", "round500", 20000, "_all", hold=False); d = g.last(z) - g.last(a); return say(d > .075, "(5) sabotage, %s, every charge that is hit breaks, round orbit, 20,000: %+.3f dex, must be over +0.075; %.2f of the charge broken" % (f, d, 1 - z["out"][-1]["left"]))
if sys.argv[1] != "all": k, f = sys.argv[1], sys.argv[2]; open("%s/%s_%s.txt" % (P, k, f), "w").write(part(k, f) + "\n")
else:
    S = [open("%s/%s_%s.txt" % (P, k, f)).read().strip() for k in "12345" for f in g.FT if k not in "34" or f == "canonical"]; S += ["ALL PASS" if all(s.startswith("PASS") for s in S) else "%d FAILED" % sum(not s.startswith("PASS") for s in S), g.END]; open(g.HERE + "/gic1_check.out", "w").write("\n".join(S) + "\n"); print("\n".join(S))
