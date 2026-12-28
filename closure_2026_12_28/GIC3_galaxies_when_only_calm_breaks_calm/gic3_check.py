"""GIC3 known answers (FROZEN_CRITERIA.md section 4).   python3 -W ignore -B gic3_check.py 1|2|3|4|5|6 [SET] | all"""
import gic3 as g, sys, json, math, os, numpy as np
P = g.BOX + "/check"; os.makedirs(P, exist_ok=True); R = lambda z: [math.log10(sum(o[w][0] for w in ("stars", "calm", "free"))) for o in z["out"]]
def say(ok, s): s = ("PASS " if ok else "FAIL ") + s; print(s, flush=True); return s
def part(k, st):
    if k == "1": z = g.one("canonical", "1e11", "round500", 80000, "_draw1_c0", draw=1, calm=dict(part=0.)); d = g.last(z) - g.last(json.load(open(g.TOP + "/_external_data/gic1/canonical_1e11_round500_80000_nosea.json"))); return say(abs(d) < .01, "(1) no calm charge in the cluster, GIC1's draw: its look comes back within %+.4f dex, line 0.01" % d)
    if k == "2":
        L = {}
        for gn, N in [(gn, g.num(st, gn, "")) for gn in g.GAL] + ([("1e11", 160000)] if st != "alt5" else []): r = R(g.one(st, gn, "alone", N)); L["%s with %d" % (gn, N)] = max(abs(q - r[0]) for q in r)
        return say(max(L.values()) < .02, "(2) %s, alone for 5 billion years: moves by at most %s dex, line 0.02" % (st, ", ".join("%.4f (%s)" % (d, a) for a, d in L.items())))
    if k == "3":
        S = g.Calm("canonical", g.LOOSE["canonical"]); q = np.random.default_rng(3); W = []
        for r, V in ((150., 1500.), (500., 1100.), (1500., 500.)):
            sg = np.interp(r, S.r, S.sig); dr = .01 * r; rho = (S.c.M(r + dr) - S.c.M(r - dr)) / (8 * math.pi * r * r * dr) * 6 / 7; lo = np.interp(r / 1600, [.05, .15, .25, .35, .45, .6, .85, 1.25], g.LOOSE["canonical"]); f1, f2 = (float(S.fast(np.array([V]), h * sg)[0]) for h in (1.25, 1.)); want = 500 * 2.0889e-10 * 200 / .97779 * rho * (lo * f1 + .18 * .7 * f2); n = 4000000; x = np.tile([r, 0, 0.], (n, 1)); v = np.tile([0, V, 0.], (n, 1)); c = {}; b = S.hit(x, v, np.arange(n), np.zeros(n, bool), .7, 1., .004, q, None, 0., c); got = -math.log(1 - c["hit"] / n) / .004 * len(b) / c["hit"]; W.append((r, V, want, got / want - 1))
        return say(max(abs(w[-1]) for w in W) < .03, "(3) breaking by the cluster's calm charge per billion years, formula against drawn numbers: " + "; ".join("%.0f kpc at %.0f km/s: %.3f, off by %+.3f" % w for w in W) + ", line 0.03")
    if k == "4":
        S = g.Calm("canonical", (1.,) * 8, gal=0., still=True); q = np.random.default_rng(4); n = 200000; x = np.tile([300., 0, 0.], (n, 1)); v = np.tile([0, 600., 0.], (n, 1)); c = {}; b = 0
        for _ in range(50): b += len(S.hit(x, v, np.arange(n), np.zeros(n, bool), 1., 1., .004, q, None, 0., c))
        got = -math.log(v[:, 1].mean() / 600) / .2; want = .075 * 500 * 2.0889e-10 * 200 / .97779 * 6 / 7 * np.interp(300., S.r, S.rho); return say(abs(got / want - 1) < .05 and b == 0, "(4) a stream at 600 km/s slows by %.3f per billion years, textbook %.3f, off by %+.3f, line 0.05; broke %d" % (got, want, got / want - 1, b))
    if k == "5":
        N = {}
        for new in (True, False):
            g.ns["NEW"] = new; g.C.NC = 20000; x, v, m, _ = g.C.build("canonical", *g.GAL["1e11"]); n = len(m); cold = np.arange(8000, n); calm = np.zeros(n, bool); calm[cold[::2]] = True; v[:] = 0.; v[calm, 0] = 1500.; law = g.ns["Rules"](foot="canonical"); law.born(n); law.kind[calm] = 1; law.up(); law.kx = g.KV / g.TU; d, nb = g.ns["cKDTree"](x[cold]).query(x[calm], 17); rho = 16 * m[-1] / (4 / 3 * math.pi * np.maximum(d[:, -1], .3) ** 3); k0 = calm.sum(); law.meet(x, v, calm, m, np.flatnonzero(calm), rho, cold[nb[:, 1:]], .01, None); N[new] = int(k0 - calm.sum())
        g.ns["NEW"] = True; return say(N[True] == 0 and N[False] > 100, "(5) half the galaxy's charge broken by hand, the calm half thrown through it at 1500 km/s: %d of %d break; under the old rule %d" % (N[True], k0, N[False]))
    if k == "6": a, z = g.one("canonical", "1e11", "alone", 20000), g.one("canonical", "1e11", "round500", 20000, "_all", sea="all", calm=dict(gal=0.)); d = g.last(z) - g.last(a); return say(d > .075, "(6) sabotage, all of the cluster's cold charge calm and loose, round orbit, 20,000: %+.3f dex, must be over +0.075; %.2f of the galaxy's charge broken" % (d, 1 - z["out"][-1]["left"]))
g.LOOSE["all"] = (1.,) * 8
if sys.argv[1] != "all": k, st = sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else ""; s = part(k, st); open("%s/%s%s.txt" % (P, k, st), "w").write(s + "\n")
else:
    S = [open("%s/%s.txt" % (P, k)).read().strip() for k in ("1", "2canonical", "2alt5", "2alt4", "3", "4", "5", "6")]; S += ["ALL PASS" if all(s.startswith("PASS") for s in S) else "%d FAILED" % sum(not s.startswith("PASS") for s in S), g.END3]; open(g.ME + "/gic3_check.out", "w").write("\n".join(S) + "\n"); print("\n".join(S))
