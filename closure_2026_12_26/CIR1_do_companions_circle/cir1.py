"""CIR1: do companions on opposite sides of a galaxy move against each other (claim A, 2014, lone galaxies) or together (claim B, 2024, rich systems)? Rules: FROZEN_CRITERIA.md.
python3 -B cir1.py count            numbers of pairs; no sense of motion is formed
python3 -B cir1.py known NAME       random | discs | old22 | oldgroups | sphere um tng
python3 -B cir1.py read A|B         the reading
python3 -B cir1.py rows A|B i n     the other fair choices, those with number % n == i (to run side by side) -> cir1_rows_*.json
python3 -B cir1.py words            puts the frozen words to the numbers"""
from cir1_lib import *; from scipy.spatial import cKDTree; import json, glob, time
import cir1_rules as RU
def patch(u): return np.floor(np.degrees(np.arctan2(u[:, 1], u[:, 0])) % 360 / 15) * 100 + np.floor((u[:, 2] + 1) / .15)
def offsets(u, i, l, D): e = np.array([-u[i, 1], u[i, 0], 0]); e /= np.linalg.norm(e); w = u[l] - u[i]; return np.stack([w @ e, w @ np.cross(u[i], e)], 1) * D * 1e3
# ------------------------------------------------------------- claim A
_L = {}
def list_a():
    if not _L: z = np.load(os.path.join(S, "list.npz")); _L.update({k: z[k] for k in z.files}); _L["T"] = cKDTree(_L["u"]); _L["D"] = DA(_L["cz"] / C)
    return _L
def table_a(cut, speeds=None, Q=None, inside="drop", ell=1.5, area=True, two=False, massed=False, sdss=False, zmax=None, **ch):
    """rows: host, angle, same (+1) or against (-1), host mass, all three redshifts in SDSS, patch, first, second, companions of this host"""
    Q = Q or list_a(); c = {**CUT[cut], **ch}; u, cz, m, D = Q["u"], Q["cz"], Q["m"], Q["D"]; zm = zmax or c["z"][1]; flag = {"drop": Q["inside"], "atlas": Q["inside"] & ~Q["atlas"], "keep": 0 * Q["inside"] > 0}[inside]; use = Q["old"] if sdss else np.ones(len(cz), bool); P = patch(u); out = []
    h = np.where(use & (m > c["m"][0]) & (m < c["m"][1]) & (cz > c["z"][0] * C) & (cz < zm * C) & ~flag & (Q["area"] if area else True))[0]
    for i, l in zip(h, Q["T"].query_ball_point(u[h], 2 * np.sin(np.minimum(max(c["iso"], c["R"][1]) / 1e3 / D[h], .6) / 2), workers=4)):
        l = np.array(l); l = l[(l != i) & use[l]]; dv = (cz[l] - cz[i]) / (1 + cz[i] / C); q = np.abs(dv) < c["isov"]; l, dv = l[q], dv[q]
        if len(l) < 2: continue
        x = offsets(u, i, l, D[i]); R = np.hypot(*x.T)
        if not lone(m[i], l, R, dv, m, c): continue
        k = comps(m[i], l, R, dv, m, c) & ~flag[l]
        if massed: k &= np.isfinite(m[l])
        if np.isfinite(Q["r26"][i]) and inside != "keep":
            t = np.radians(Q["pa"][i]) if np.isfinite(Q["pa"][i]) else 0.; ba = max(Q["ba"][i], .2) if np.isfinite(Q["ba"][i]) else 1.; a_, b_ = x[:, 0] * np.sin(t) + x[:, 1] * np.cos(t), x[:, 0] * np.cos(t) - x[:, 1] * np.sin(t); k &= np.hypot(a_, b_ / ba) / D[i] / 1e3 * 206265 > ell * Q["r26"][i]
        if two and k.sum() > 2: j = np.where(k)[0]; j = j[np.argsort(-np.where(np.isfinite(m[l[j]]), m[l[j]], 0), kind="stable")[:2]]; k = np.zeros(len(l), bool); k[j] = True
        if k.sum() < 2: continue
        l, x, dv = l[k], x[k], dv[k]
        if speeds: dv = speeds(i, x, dv)
        op, sg, a, b = pairs(x, dv); out.append(np.stack([np.full(len(op), i), op, sg, np.full(len(op), m[i]), Q["old"][i] & Q["old"][l[a]] & Q["old"][l[b]], np.full(len(op), P[i]), l[a], l[b], np.full(len(op), len(dv))], 1))
    return np.vstack(out)
ang = lambda a, lo, hi: (a >= lo) & (a < hi)
def say_a(T, k, w=None):
    hit = T[:, 2] < 0; f = lambda b, minus=None: share(T[:, 0], T[:, 5], hit, k & ang(T[:, 1], *b), minus=None if minus is None else k & ang(T[:, 1], *minus), w=w); return {**{"%d-%d" % b: f(b) for b in RU.BA}, "D": f((0, 15), (60, 120))}
# ------------------------------------------------------------- claim B
def list_b(kind="desi"):
    if kind == "desi": z = np.load(os.path.join(S, "bgs.npz")); return {k: z[k] for k in z.files}
    z = np.load(os.path.join(X, "sup2", "sdss.npz")); k = z["z"] < .08; return dict(u=xyz(z["ra"][k], z["dec"][k]), z=z["z"][k], m=z["lm"][k], old=np.ones(k.sum(), bool))
def table_b(Q, speeds=None, zr=(.01, .15), mag=False, edge=False, shadow=False, central=False, desi=False, **ch):
    """rows: host, angle, dv first, dv second, host redshift, old (z below 0.065 and all three redshifts in SDSS), patch, host mass"""
    c = {**RB, **ch}; u, z, m = Q["u"], Q["z"], Q["m"]; D = DA(z); use = Q["desi"] if desi else np.ones(len(z), bool); T = cKDTree(u); P = patch(u); out = []; h = np.where(use & (m > c["m"][0]) & (m < c["m"][1]) & (z > zr[0]) & (z < zr[1]))[0]
    if central: h = h[~Q["sat"][h]]
    if edge or shadow: t0 = cKDTree(np.vstack([u, Q["u0"]])); ts = cKDTree(Q["u0"])
    for i, l in zip(h, T.query_ball_point(u[h], 2 * np.sin(np.minimum(max(c["iso2"], c["R"][1]) / 1e3 / D[h], .6) / 2), workers=4)):
        l = np.array(l); l = l[(l != i) & use[l]]; dv = (z[l] - z[i]) * C / (1 + z[i]); q = np.abs(dv) < c["isov"]; l, dv = l[q], dv[q]
        if len(l) < 2: continue
        x = offsets(u, i, l, D[i]); R = np.hypot(*x.T); s = m
        if mag:
            v = Q["Mr"]; near = np.abs(dv) < c["isov"]
            if ((v[l] < v[i]) & (R < c["iso2"]) & near).any() or ((v[l] < v[i] + 1) & (R < c["iso1"]) & near).any(): continue
            t = pick_b(99., m[l], x, R, dv, c)
        else: t = pick_b(m[i], m[l], x, R, dv, c)
        if t is None: continue
        if edge:
            e = np.array([-u[i, 1], u[i, 0], 0]); e /= np.linalg.norm(e); n = np.cross(u[i], e); g = np.arange(8) * np.pi / 4; r = 1 / D[i]; w = u[i] + r * (np.cos(g)[:, None] * e + np.sin(g)[:, None] * n)
            if (t0.query(w)[0] > .1 / 57.3).any(): continue
        if shadow:
            j = np.array(ts.query_ball_point(u[i], 1 / D[i]), int)
            if len(j): r0 = np.linalg.norm(Q["u0"][j] - u[i], axis=1) * D[i] * 1e3; n0 = np.abs(Q["z0"][j] - z[i]) * C / (1 + z[i]) < c["isov"]; bad = n0 & ((Q["m0"][j] > m[i]) | (r0 < c["iso1"]) & (Q["m0"][j] > m[i] - c["gap"]))
            if len(j) and bad.any(): continue
        a, b = t[:, 0].astype(int), t[:, 1].astype(int); d = dv if speeds is None else speeds(i, x, dv); o = Q["old"]; out.append(np.stack([np.full(len(t), i), t[:, 2], d[a], d[b], np.full(len(t), z[i]), (z[i] < .065) & o[i] & o[l[a]] & o[l[b]], np.full(len(t), P[i]), np.full(len(t), m[i])], 1))
    return np.vstack(out)
def say_b(T, k): hit = T[:, 2] * T[:, 3] > 0; f = lambda b, minus=None: share(T[:, 0], T[:, 6], hit, k & ang(T[:, 1], *b), minus=None if minus is None else k & ang(T[:, 1], *minus)); return {**{"%d-%d" % b: f(b) for b in RU.BB}, "0-40 less 60-120": f((0, 40), (60, 120))}
show = lambda q: " ".join("%s: %.3f+-%.3f (%d)" % (a, v[0], v[1], v[2]) for a, v in q.items())
# ------------------------------------------------------------- known answers
def known(nm):
    r = np.random.default_rng(11); flip = lambda i, x, dv: np.abs(dv) * r.choice([-1, 1], len(dv))
    if nm == "random":
        T = table_a("wide", speeds=flip); print("claim A, signs drawn by lot:", show(say_a(T, T[:, 0] > -1))); T = table_b(list_b(), speeds=flip); print("claim B, signs drawn by lot:", show(say_b(T, T[:, 0] > -1)))
    if nm == "discs":
        def turn(i, x, dv):
            g = np.random.default_rng(int(i)); p = g.uniform()
            if p > .25: return np.abs(dv) * g.choice([-1, 1], len(dv))
            a = g.uniform(0, 2 * np.pi); return 200 * (x @ [np.cos(a), np.sin(a)]) / np.hypot(*x.T) + g.normal(0, 17, len(dv))
        T = table_a("wide", speeds=turn); q = say_a(T, T[:, 0] > -1); print("claim A, one host in four given a turning pattern (made: D about 0.25 x 0.46 = 0.11):", show(q)); T = table_b(list_b(), speeds=lambda i, x, dv: turn(i, x, dv)); print("claim B with the same (made: 0-90 about 0.5 - 0.25 x 0.25 = 0.44):", show(say_b(T, T[:, 0] > -1)))
    if nm == "old22":
        T = table_a("claim", inside="keep", area=False, sdss=True); k = T[:, 1] < 8; print("claim A's rules on SDSS redshifts alone, nothing dropped: within 8 degrees %d pairs, %d against each other" % (k.sum(), (T[k, 2] < 0).sum())); L = list_a(); t = L["T"]; A = np.genfromtxt(os.path.join(HERE, "ibata2014_table1.csv"), delimiter=",", skip_header=1); ix = [t.query(xyz(A[:, c], A[:, c + 1]))[1] for c in (2, 5, 9)]; n = 0
        for a, i, j, l in zip(A, *ix):
            q = np.where((T[:, 0] == i) & np.isin(T[:, 6], (j, l)) & np.isin(T[:, 7], (j, l)))[0]; v = [(L["cz"][w] - L["cz"][i]) / (1 + L["cz"][i] / C) for w in (j, l)]; n += len(q); print("  pair %2d: 2014 speeds %5.0f %5.0f | our list %5.0f %5.0f | %s | %s" % (a[0], a[8], a[12], *v, "against" if v[0] * v[1] < 0 else "same way", "found by our rules" if len(q) else "not taken by our rules"))
        print("  taken by our rules %d of 22" % n)
    if nm == "oldgroups":
        T = table_b(list_b("sdss"), zr=(.02, .065)); print("claim B's rules on SDSS alone, z 0.02 to 0.065: systems", len(T), show(say_b(T, T[:, 0] > -1)))
        for n, v in {**VB, "masses 0.2 higher": dict(m=(11.2, 11.7), sat=10.28), "masses 0.15 higher": dict(m=(11.15, 11.65), sat=10.23), "masses 0.2 lower": dict(m=(10.8, 11.3), sat=9.88)}.items():
            if n != "main": T = table_b(list_b("sdss"), zr=(.02, .065), **v); q = say_b(T, T[:, 0] > -1); print("  %-32s systems %5d | 0-90 %.3f+-%.3f (%d) | 0-40 %.3f+-%.3f | 60-120 %.3f+-%.3f | 90-180 %.3f+-%.3f" % (n, len(T), *q["0-90"], *q["0-40"][:2], *q["60-120"][:2], *q["90-180"][:2]))
    if nm == "sphere":
        import cir1_sky as K; hit = lambda T: T[:, 2] * T[:, 3] > 0
        for w in sys.argv[3:]:
            A = []
            for c in range(8): Q = K.sky3(w, 9.9, corner=c); T = table_b(dict(u=Q["u"], z=Q["z"], m=Q["m"], old=0 * Q["m"] > 1), zr=(.01, Q["zmax"])); T[:, [0, 6]] += 1e7 * c; A.append(T)
            T = np.vstack(A); q = say_b(T, T[:, 0] > -1); f = np.array([hit(t[t[:, 1] < 90]).mean() for t in A]); print(w, "as a real sky from its eight corners: systems", len(T), show(q), "| 0-90 corner by corner", " ".join("%.3f" % v for v in f))
# ------------------------------------------------------------- the reading
if __name__ == "__main__":
    t0 = time.time(); md = sys.argv[1]
    if md == "count":
        for cut in CUT: T = table_a(cut); new = T[:, 4] == 0; print("claim A,", cut, "rules: hosts", len(np.unique(T[:, 0])), "pairs", len(T), "|", "; ".join("%d-%d deg %d, new %d" % (b + (ang(T[:, 1], *b).sum(), (ang(T[:, 1], *b) & new).sum())) for b in RU.BA))
        T = table_b(list_b()); new = T[:, 5] == 0; print("claim B: systems", len(T), "new", new.sum(), "|", "; ".join("%d-%d deg new %d" % (b + ((ang(T[:, 1], *b) & new).sum(),)) for b in RU.BB))
    if md == "known": known(sys.argv[2])
    if md == "read":
        J = {}
        if sys.argv[2] == "A":
            for cut in CUT:
                T = table_a(cut); new = T[:, 4] == 0; w = 1 / np.maximum(T[:, 8] - 1, 1)
                for n, k, wt in (("new pairs", new, None), ("pairs SDSS could see", ~new, None), ("all pairs", new | True, None), ("new, hosts below 11.0", new & (T[:, 3] < 11), None), ("new, hosts above 11.0", new & (T[:, 3] >= 11), None), ("new, each companion once", new, w)): J["%s, %s" % (cut, n)] = q = say_a(T, k, wt); print("%-32s" % ("%s, %s" % (cut, n)), show(q), flush=True)
        else:
            T = table_b(list_b()); new = T[:, 5] == 0
            for n, k in (("new systems", new), ("old systems", ~new), ("new, z below 0.10", new & (T[:, 4] < .1)), ("new, z 0.10 to 0.15", new & (T[:, 4] >= .1)), ("new, hosts below 11.2", new & (T[:, 7] < 11.2)), ("new, hosts above 11.2", new & (T[:, 7] >= 11.2))): J[n] = q = say_b(T, k); print("%-24s" % n, show(q), flush=True)
        json.dump(J, open("cir1_read_%s.json" % sys.argv[2], "w"))
    if md == "rows":
        w, i, n = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]); J = {}; R = RU.ROWS_A if w == "A" else RU.ROWS_B
        for nm in list(R)[i::n]:
            if w == "A": cut, ch = R[nm]; T = table_a(cut, **ch); q = say_a(T, T[:, 4] == 0)
            else: T = table_b(list_b(), **R[nm]); q = say_b(T, T[:, 5] == 0)
            J[nm] = q; print("%-44s" % nm, show(q), "%.0fs" % (time.time() - t0), flush=True)
        json.dump(J, open("cir1_rows_%s_%d.json" % (w, i), "w"))
    if md == "words": RU.words()
    print("%.0fs" % (time.time() - t0)); print(END)
