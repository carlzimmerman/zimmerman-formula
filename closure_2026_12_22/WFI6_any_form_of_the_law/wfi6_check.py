"""WFI6 known answers on the simulation: KA1, KA2, KA3 and the reading of a planted law, ring by ring. Reads no sky speed (only the blue share by star mass). kappa = 1/2, 5.41 and L* are FITTED."""
import json, numpy as np, wfi6_lib as L, wfi6_mock as K
out = []; say = lambda t: (print(t, flush=True), out.append(t)); fm = lambda v: " ".join(f"{x:.2f}" for x in v)
P = K.load(); sh = K.share(L.sky()); zero = [np.zeros(len(p["lm"]), bool) for p in P]
v = []
M = L.draws(P, 40); B0 = K.colours(P, sh, "random", 0); y, _ = L.pullratio(L.measure(P, L.CL, M, blue=B0)); C = L.block(L.shrink(y[1:].reshape(40, -1)), np.repeat(range(3), 4)); one = L.draws(P, 0)
gm = lambda y: L.gls(y.ravel(), C)[0][0]
for s in range(20): v.append(gm(L.pullratio(L.measure(P, L.CL, one, blue=K.colours(P, sh, "random", s)))[0][0]))
v = np.exp(v); ka1 = abs(v.mean() - 1) < .05; say(f"KA1 colours at random: R {v.mean():.3f}, scatter {v.std():.3f} (20 draws): {'PASS' if ka1 else 'FAIL'}")
q = {}
for ft in L.A0:
    p = [-2 * gm(L.pullratio(L.measure(K.world(P, ft, 2.3, b, 1.15), L.CL, one, blue=b))[0][0]) / np.log(10) for b in (K.colours(P, sh, "random", s) for s in range(100, 106))]; q[ft] = float(np.mean(p)); say(f"KA2 law on {ft}, 1.15 star masses round blue and 2.3 round red hosts: price read {np.mean(p):.3f} +- {np.std(p) / 6 ** .5:.3f} dex, planted 0.301: {'PASS' if abs(np.mean(p) - .301) < .05 else 'FAIL'}")
cal = {}
for nm, ed in (("classes", L.CL), ("bins", L.FB)):
    n = len(ed) - 1; m = L.measure(P, ed, one, match=False, blue=zero); a, b = L.profile(m["N"][0, 0]); g = K.truepull(P, ed); c = np.array([m["s2"][0, 0, i] / L.s2ring(g[i], a[i], b[i]) for i in range(n)])[:, :4]; cal[f"halo {nm}"] = c.tolist(); say(f"KA3 {nm}: pull read over true pull, simulation's own halos (rows star mass, columns rings): " + " | ".join(fm(x) for x in c) + f"; ring means {fm(c.mean(0))}")
    for ft in L.A0:
        for N in (2., 3.5, 7.):
            m = L.measure(K.world(P, ft, N), ed, one, match=False, blue=zero); a, b = L.profile(m["N"][0, 0]); c = np.array([m["s2"][0, 0, i] / L.s2ring(L.law(N * 10 ** m["lm"][0, i, :4].mean(), L.RR, ft), a[i], b[i]) for i in range(n)])[:, :4]; cal[f"law {ft} {N:g} {nm}"] = c.tolist()
            if ft == "canonical" or N == 3.5: say(f"    the law planted, {ft}, {N:g} star masses, {nm}: " + " | ".join(fm(x) for x in c) + f"; ring means {fm(c.mean(0))}")
c = np.array(cal["halo classes"]); ka3 = np.abs(c.mean(0) - 1).max() < .15; say(f"KA3: {'within 15 per cent in every ring' if ka3 else 'misses 15 per cent in a ring: the correction is put in for steps 2 and 4 (frozen rule)'}")
json.dump(dict(ka1=bool(ka1), ka2=bool(all(abs(x - .301) < .05 for x in q.values())), ka3=bool(ka3), cal=cal), open("wfi6_check.json", "w"), indent=0); open("wfi6_check.out", "w").write("\n".join(out) + "\n")
