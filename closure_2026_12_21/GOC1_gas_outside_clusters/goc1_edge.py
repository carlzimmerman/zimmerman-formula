#!/usr/bin/env python3
"""GOC1, after the blind program found it: the map fades out over about 70 arcmin next to its blank areas. The same stacks with every pixel within 90 arcmin of a blank area thrown out.
    python3 goc1_edge.py -> goc1_edge.out (about 25 s, 6 workers).   After the fact; the graded word stays the one of goc1.out."""
import sys; ARG = sys.argv[1:]; sys.argv = ["x"]
from goc1 import *; from scipy.spatial import cKDTree; from multiprocessing import Pool; import time
T0 = time.time(); FAR = 90.0; ST = 16                                                  # one 8 x 8 pixel patch per 16 x 16 pixels (8 arcmin)
xyz = lambda ra, de: np.stack([np.cos(np.radians(de)) * np.cos(np.radians(ra)), np.cos(np.radians(de)) * np.sin(np.radians(ra)), np.sin(np.radians(de))], -1)
def scan(a):
    r0, r1 = a; M = YMap(); o = []
    for r in range(r0, r1, ST):
        if r + 8 > M.NR: break
        q = M.cut(r, r + 8, 0, NX).astype(float).reshape(8, NX // ST, ST)[:, :, :8]; o.append((r, q.std(axis=(0, 2))))
    return o
def tree(pool):
    rows = sum(pool.map(scan, [(a, min(a + 640, 8041)) for a in range(0, 8041, 640)]), []); R = np.array([r for r, _ in rows]); S = np.array([s for _, s in rows]); de = (R + 3.5 - 7559.5) / 120; ra = ((21600 - np.arange(0, NX, ST) - 3.5) / 120) % 360; return S, ra, de
def initw(p): global KT, _M; KT = cKDTree(p); _M = YMap()
XM = np.concatenate([np.linspace(a, b, 4)[:3] + (b - a) / 6 for a, b in zip(XE[:-1], XE[1:])]); KA = np.repeat(np.arange(NB), 3)
def good(ra, de, th):
    """is at least 90 % of every annulus more than FAR arcmin from the nearest blank area? (24 directions x 3 radii per annulus)"""
    f = np.arange(24) * 2 * np.pi / 24; d = de + (XM[:, None] * th / 60) * np.sin(f); a = ra + (XM[:, None] * th / 60) * np.cos(f) / np.cos(np.radians(de)); s, _ = KT.query(xyz(a, d)); g = 2 * np.degrees(np.arcsin(np.clip(s / 2, 0, 1))) * 60 > FAR; g &= (d < 3.9) & (d > -62.9); return min(g[KA == k].mean() for k in range(NB)) >= .9
def onplace(i): return good(C["ra"][i], C["de"][i], C["th"][i])
IS = select(C, zlo=.034)
def empty(i):
    rs = np.random.default_rng([20261221, 7, int(i)]); th = C["th"][i]                  # same draws as goc1_extract.py, first place that also passes the edge cut
    for _ in range(60):
        k = IS[rs.integers(len(IS))]; ang, sep = rs.uniform(0, 2 * np.pi), rs.uniform(2, 5); d2 = C["de"][k] + sep * math.sin(ang); r2 = (C["ra"][k] + sep * math.cos(ang) / math.cos(math.radians(C["de"][k]))) % 360
        if -61 < d2 < 3 and good(r2, d2, th):
            r = annuli(_M, r2, d2, th)
            if r is not None and r[1].min() >= .9: return r
    return None
def solve0(d, Ci, X): X = X[:-1]; F = X @ Ci @ X.T; a = np.linalg.solve(F, X @ Ci @ d); r = d - a @ X; return np.r_[a, 0.0], float(r @ Ci @ r)
if __name__ == "__main__":
    P("Written after goc1.out and the blind program were read. Changes no word.")
    with Pool(6) as p: S, ra, de = tree(p)
    bl = S < 1e-7; A_ = np.cos(np.radians(de))[:, None] * np.ones_like(S); P(f"1. Blank (scatter below 1e-7): {100 * (A_ * bl).sum() / A_.sum():.0f} % of the area on disk")
    ii, jj = np.where(bl); BP = xyz(ra[jj], de[ii]); near = cKDTree(xyz(*np.meshgrid(ra, de))[~bl].reshape(-1, 3)); e_ = near.query(BP)[0] < math.radians(.4); BP = BP[e_]                                   # blank cells at the border are enough
    rs = np.random.default_rng(3); ok = np.argwhere(~bl); ok = ok[rs.choice(len(ok), 60000)]; D = cKDTree(BP).query(xyz(ra[ok[:, 1]], de[ok[:, 0]]))[0] * 180 / np.pi * 60; s_ = S[ok[:, 0], ok[:, 1]]; ref = np.median(s_[D > 150]); P("   pixel scatter against distance from the blank areas (arcmin: share of the full scatter): " + ", ".join(f"{a}: {np.median(s_[(D > a - 5) & (D <= a + 5)]) / ref:.2f}" for a in (10, 20, 30, 40, 50, 60, 70, 80, 90, 120)))
    with Pool(6, initw, (BP,)) as p: keep = np.zeros(len(C["ra"]), bool); keep[IS] = p.map(onplace, IS, chunksize=40); r = p.map(empty, IS, chunksize=20)
    o = np.array([x is not None for x in r]); RY = {int(i): x[0] for i, x in zip(IS, r) if x is not None}; ar = np.diff(XE ** 2) / XE[-1] ** 2; YP = np.array([x[0] for x in r if x is not None]); WP = np.array([(C["th"][i] / x[2]) ** 2 for i, x in zip(IS, r) if x is not None]); y0 = float(WP @ (YP @ ar) / WP.sum()); rb = np.random.default_rng(8); BK = [rb.integers(len(WP), size=len(WP)) for _ in range(500)]; ey0 = float(np.std([WP[k] @ (YP[k] @ ar) / WP[k].sum() for k in BK])); py = WP @ YP / WP.sum(); epy = np.std([WP[k] @ YP[k] / WP[k].sum() for k in BK], axis=0); P(f"   clusters kept {keep[IS].sum()} of {len(IS)}; empty places found for {o.sum()}   [{time.time() - T0:.0f} s]"); P(f"   the map's level at the empty places, one number: {y0:.2e} +- {ey0:.1e}; by annulus minus that, in its errors: " + " ".join(f"{(a - y0) / b:+.1f}" for a, b in zip(py, epy)))
    def cutS(kind, lab, **k): S = stack(kind, lab, **k); g = keep[S.i]; return Stack(C, S.i[g], S.T[g], S.w[g])
    def rnd(S): g = np.array([int(i) in RY for i in S.i]); w = S.w[g] / S.w[g].sum(); return w @ (np.array([RY[int(i)] for i in S.i[g]]) / C["A"][S.i[g]][:, None])
    def zfit(S, zero, **k):
        if zero == "free": return fit(S, **k)
        lev = rnd(S)[None, :] if zero == "random" else {"level": y0, "level +": y0 + ey0, "level -": y0 - ey0}[zero] / C["A"][S.i][:, None]; g = fit.__globals__; o_ = g["solve"]; g["solve"] = solve0; q = fit(Stack(C, S.i, S.T - lev, S.w), **k); g["solve"] = o_; return q
    def tot(S, **k):
        """zero level from the map, its own error added (read, X-ray gas inside)"""
        q, up = zfit(S, "level", **k), zfit(S, "level +", **k); f = lambda o: np.array([o["q"][0], o["q"][1], o["q"][1] - o["q"][0], o["q"][1] - o["fx"] / CB, o["q"][0] / (o["fx"] / CB)]); b = np.array([q["b"][:, 0], q["b"][:, 1], q["b"][:, 1] - q["b"][:, 0], q["b"][:, 1] - q["fxb"] / CB, q["b"][:, 0] / (q["fxb"] / CB)]).std(1); return q, f(q), np.hypot(b, f(up) - f(q))
    J = json.load(open(os.path.join(HERE, "blind", "blind.json"))) if os.path.exists(os.path.join(HERE, "blind", "blind.json")) else {}
    P("\n2. The frozen fit with the edge cut, and the zero level free or taken from empty places with the same cut"); R = {}
    for lab in BINS:
        S_ = cutS("real", lab)
        for zero in ("free", "level", "random"): R[lab, zero] = q = zfit(S_, zero); s = summary(q); P(line(f"{lab}, zero {zero}", s) + f"   neighbours {b2p(s['neigh'], s['z']):.2f} +- {b2p(s['e_neigh'], s['z']):.2f}"); d = q["q"][1] - q["fx"] / CB; e = (q["b"][:, 1] - q["fxb"] / CB).std(); P(f"      against the X-ray gas inside ({q['fx'] / CB:.3f}): {d:+.3f} +- {e:.3f} ({d / e:.1f} sigma); weighed over X-ray inside {q['q'][0] / (q['fx'] / CB):.2f} +- {(q['b'][:, 0] / (q['fxb'] / CB)).std():.2f}")
        q, v, e = tot(S_); w_ = S_.w / S_.w.sum(); lv = float(w_ @ (y0 / C["A"][S_.i])); a_ = fit(S_, n=300)["a"][-1]; P(f"      WITH the level's own error: s_in {v[0]:.3f} +- {e[0]:.3f}, s_out {v[1]:.3f} +- {e[1]:.3f}, out - in {v[2]:+.3f} +- {e[2]:.3f} ({v[2] / e[2]:.1f} sigma), against X-ray inside {v[3]:+.3f} +- {e[3]:.3f} ({v[3] / e[3]:.1f} sigma), weighed over X-ray {v[4]:.2f} +- {e[4]:.2f}; level in these units {lv:+.4f}, the free fit's constant {a_:+.4f}")
        if J.get("real"): b = J["real"][lab]; s = summary(R[lab, "free"]); P(f"      blind program: N {b['n']}  s_in {b['s_in']:.3f}  s_out {b['s_out']:.3f}  out - in {b['diff']:+.3f} ({b['sig_diff']:.1f} sigma); mine minus blind {(s['s_in'] - b['s_in']) / b['e_in']:+.2f} and {(s['s_out'] - b['s_out']) / b['e_out']:+.2f} sigma")
    for zero in ("free", "level"): r_ = {l: (R[l, zero]["q"][0] / (R[l, zero]["fx"] / CB), (R[l, zero]["b"][:, 0] / (R[l, zero]["fxb"] / CB)).std()) for l in BINS}; Q = r_["light"][0] / r_["heavy"][0]; eQ = Q * math.sqrt((r_["light"][1] / r_["light"][0]) ** 2 + (r_["heavy"][1] / r_["heavy"][0]) ** 2 + (.05 * math.log(10) * 5 / 3) ** 2); P(f"  part 2 with the edge cut, zero {zero}: Q {Q:.2f} +- {eQ:.2f} (1 = X-ray gas right, 1.38 = 0.14 dex too low): {'X-RAY GAS SOUND' if Q + 2 * eQ <= 1.38 and abs(Q - 1) <= 2 * eQ else 'NO POWER'}")
    P("\n3. Light bin with the edge cut, sweeps (zero free); word by the frozen rule"); prim = summary(R["light", "free"]); tb = summary(fit(cutS("real", "light"), turb=True)); P(f"   primary {word(prim, tb)}")
    for n, k, kind in (("turbulence bracket", dict(turb=True), "real"), ("concentration x 0.7", dict(cf=.7), "real"), ("concentration x 1.4", dict(cf=1.4), "real"), ("true mass 0.75 of catalogue", dict(m=.75), "real"), ("true mass 1.1 of catalogue", dict(m=1.1), "real"), ("neighbours all the way in", dict(rx=0.0), "real"), ("last shell 2-6", dict(shells="last 2-6"), "real"), ("dust-deprojected map", {}, "dust"), ("other clusters masked", {}, "masked")):
        S_ = cutS(kind, "light"); k = dict(k); cf = k.pop("cf", 1.0); P(line(n, summary(fit(S_, c5=cf * c500(S_.M, S_.z), **k))))
    if J.get("real"): a, b = J["real"]["light"], J["real"]["middle"]; wa, wb = a["e_diff"] ** -2, b["e_diff"] ** -2; blindD = ((a["diff"] * wa + b["diff"] * wb) / (wa + wb), (wa + wb) ** -.5)
    P("\n4. Light and middle bins together (0.5 to 2.5e14)"); S_ = cutS("real", "light", lohi=(.5e14, 2.5e14))
    for zero in ("free", "random"): q = zfit(S_, zero); P(line(f"zero {zero}", summary(q))); d = q["q"][1] - q["fx"] / CB; e = (q["b"][:, 1] - q["fxb"] / CB).std(); P(f"      against the X-ray gas inside ({q['fx'] / CB:.3f}): {d:+.3f} +- {e:.3f} ({d / e:.1f} sigma)")
    if J.get("real"): P(f"  blind program, its light and middle bins averaged: out - in {blindD[0]:+.3f} +- {blindD[1]:.3f} ({blindD[0] / blindD[1]:.1f} sigma)")
    q, v, e = tot(S_); P(f"  zero from the map's level, its error added: s_in {v[0]:.3f} +- {e[0]:.3f}, s_out {v[1]:.3f} +- {e[1]:.3f}, out - in {v[2]:+.3f} +- {e[2]:.3f} ({v[2] / e[2]:.1f} sigma), against X-ray inside {v[3]:+.3f} +- {e[3]:.3f} ({v[3] / e[3]:.1f} sigma); chi2 {q['x2']:.1f}/8"); q, v, e = tot(S_, turb=True); P(f"      the same with turbulence: s_in {v[0]:.3f} +- {e[0]:.3f}, s_out {v[1]:.3f} +- {e[1]:.3f}, out - in {v[2]:+.3f} ({v[2] / e[2]:.1f} sigma), against X-ray inside {v[3]:+.3f} ({v[3] / e[3]:.1f} sigma)")
    q = fit(S_, turb=True); P(line("zero free, turbulence", summary(q))); P(f"   [{time.time() - T0:.0f} s]"); open(os.path.join(HERE, "goc1_edge.out"), "w").write("\n".join(OUT) + "\n")
