#!/usr/bin/env python3
"""DSC2 addendum A2: the law against two complete simulated skies, Simba and UniverseMachine. Rules: ADDENDUM_A2.md
  python3 -B dsc2_skies.py build                 reads the two big catalogues once, keeps what is needed outside the repository
  python3 -B dsc2_skies.py check                 made-up speeds only
  python3 -B dsc2_skies.py run                   (refuses unless the addendum is committed)
  python3 -B dsc2_skies.py variants 1-3|4-6|7-9|10-11
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, math, json, subprocess; sys.dont_write_bytecode = True
import dsc2_spread as Z, numpy as np
from scipy.spatial import cKDTree
from scipy.interpolate import RegularGridInterpolator as RG
X, D, P, ES, LN = Z.X, Z.D, Z.P, Z.ES, Z.LN; CACHE = os.path.join(X.REPO, "_external_data", "dsc2", "skies.npz"); SK = ("simba", "um"); L10 = np.log10
def build():
    import h5py; E = os.path.join(X.REPO, "_external_data"); f = h5py.File(os.path.join(E, "simba_m100n1024_s50_caesar", "m100n1024_140.hdf5"), "r"); g, h = f["galaxy_data"], f["halo_data/dicts"]; q = lambda k: g["dicts/masses." + k][:].astype(float); i = g["parent_halo_index"][:]; ms, hi, d = q("stellar"), q("HI"), q("dm_30kpc"); m25, m5 = (h["virial_quantities." + a][:].astype(float)[i] for a in ("m2500c", "m500c")); sh = (h["masses.dm"][:].astype(float) / h["masses.total"][:].astype(float))[i]
    k = g["central"][:].astype(bool) & (ms > 10 ** 8.8) & (hi > 0) & (d > 0) & (m25 > 0); rc = 3 * (0.068 ** 2 * (0.3 * 1.19202867 ** 3 + 0.7)) / (8 * math.pi * P.G); r25, r5 = (3 * m25[k] / (4 * math.pi * 2500 * rc)) ** (1 / 3), (3 * m5[k] / (4 * math.pi * 500 * rc)) ** (1 / 3); near = abs(L10(r25 / 30)) < 0.12; mo, ro = np.where(near, m5[k], m25[k]), np.where(near, r5, r25); S(f"Simba: {int(k.sum())} central galaxies; r2500 median {np.median(r25):.0f} kpc; {near.mean():.2f} of them have r2500 within 30 per cent of 30 kpc: there r500 fixes the slope")
    dt = np.dtype([("id", "i8"), ("descid", "i8"), ("upid", "i8"), ("flags", "i4"), ("ud", "f4"), ("pos", "f4", 6)] + [(a, "f4") for a in "vmp lvmp mp m v r rank1 rank2 ra rarank auv sm icl sfr osm osfr ouv empty".split()]); assert dt.itemsize == 128
    u = np.memmap(os.path.join(E, "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin"), dt, "r"); j = np.flatnonzero((u["upid"] == -1) & (u["sm"] > 10 ** 8.2)); a = u[j]; sf = L10(np.maximum(a["sfr"].astype(float), 1e-9) / a["sm"]); a, sf = a[sf > -11], sf[sf > -11]; thin = (a["sm"] > 10 ** 10) | (np.arange(len(a)) % 5 == 0); a, sf = a[thin], sf[thin]
    z = 0.1865; hh = 0.678; om = 0.307 * (1 + z) ** 3 / (0.307 * (1 + z) ** 3 + 0.693); dv = 18 * math.pi ** 2 + 82 * (om - 1) - 39 * (om - 1) ** 2; rz = 3 * (0.1 * hh) ** 2 * (0.307 * (1 + z) ** 3 + 0.693) / (8 * math.pi * P.G); M = a["m"].astype(float) / hh; Rv = (3 * M / (4 * math.pi * dv * rz)) ** (1 / 3); ratio = a["v"].astype(float) / np.sqrt(P.G * M / Rv)
    c = np.linspace(2.17, 60, 4000); top = np.sqrt(0.2162 * c / P.mn(c)); cv = np.interp(np.clip(ratio, top[0], top[-1]), top, c); rs = Rv / cv; rho = M / P.mn(cv); w = np.linspace(1, 200, 8000); den = 3 * P.mn(w) / w ** 3; c2 = np.interp(-(200 * P.RHOC * 4 * math.pi * rs ** 3 / rho), -den, w); M2 = rho * P.mn(c2)       # the same physical halo, listed by 200 times today's critical density
    S(f"UniverseMachine: {len(a)} central star-forming galaxies kept (one in five below 10^10); overdensity {dv:.0f}; concentration median {np.median(cv):.1f} (virial), {np.median(c2):.1f} (200, today); M200 over virial mass {np.median(M2 / M):.2f}; at the lower edge of concentration {np.mean(ratio < top[0]):.3f}")
    np.savez(CACHE, sm=L10(ms[k]), hi=L10(hi[k]), d30=L10(d[k]), md25=L10(mo * sh[k]), r25=L10(ro), kap=g["dicts/rotation.stellar_kappa_rot"][:].astype(float)[k], us=L10(a["sm"].astype(float)), uM=L10(M2), uc=L10(c2), usf=sf)
class Sky:
    """middle values and galaxies of one sky: dark mass at 30 kpc and its slope for Simba, halo mass and concentration for UniverseMachine"""
    def __init__(s, kind, turning=False, busy=False, ap=30.0):
        C = np.load(CACHE); s.kind = kind
        if kind == "simba":
            k = C["kap"] > 0.5 if turning else np.ones(len(C["sm"]), bool); a, b = C["sm"][k], C["hi"][k]; y1 = C["d30"][k]; y2 = np.clip((C["md25"][k] - y1) / (C["r25"][k] - L10(ap)), 0.4, 2.0); s.ap = ap; s.x = np.stack([a, b], 1); gx, gy = np.arange(8.0, 12.01, 0.1), np.arange(7.5, 11.21, 0.1); s.tree = cKDTree(s.x); s.y = np.stack([y1, y2], 1); T = np.empty((len(gx), len(gy), 2))
            for i, u in enumerate(gx):
                for j, v in enumerate(gy):
                    d, n = s.tree.query([u, v], 60); w = np.exp(-0.5 * (d / max(0.12, d[24])) ** 2); q = s.x[n] - [u, v]; A = np.stack([np.ones(60), q[:, 0], q[:, 1]], 1); H = (A.T * w) @ A + np.diag([0, 0.15 * w.sum() * 0.02, 0.15 * w.sum() * 0.02]); T[i, j] = np.linalg.solve(H, (A.T * w) @ s.y[n])[0]
            s.g = RG((gx, gy), T, bounds_error=False, fill_value=None); s.mid = lambda ms, mh: s.g(np.stack([np.clip(ms, 8, 12), np.clip(mh, 7.5, 11.2)], -1))
        else:
            k = C["usf"] > (-10.5 if busy else -11); o = np.argsort(C["us"][k]); s.x = C["us"][k][o]; s.y = np.stack([C["uM"][k][o], C["uc"][k][o]], 1); gx = np.arange(8.3, 11.81, 0.05); T = []
            for u in gx: d = abs(s.x - u); h = max(0.06, np.partition(d, 60)[60]); n = np.flatnonzero(d < 3 * h); w = np.exp(-0.5 * (d[n] / h) ** 2); A = np.stack([np.ones(len(n)), s.x[n] - u], 1); T.append(np.linalg.solve((A.T * w) @ A + np.diag([0, 1e-6]), (A.T * w) @ s.y[n])[0])
            T = np.array(T); s.mid = lambda ms, mh: np.stack([np.interp(ms, gx, T[:, 0]) + np.maximum(ms - gx[-1], 0) * (T[-1, 0] - T[-5, 0]) / 0.2, np.interp(ms, gx, T[:, 1])], -1)
        s.res = s.y - s.mid(s.x[:, 0] if kind == "simba" else s.x, s.x[:, 1] if kind == "simba" else None)
    def some(s, ms, mh, rng):
        """how a galaxy drawn at random among the like ones lies from the middle"""
        if s.kind == "simba": n = s.tree.query(np.stack([ms, mh], 1), 25)[1]; return s.res[n[np.arange(len(ms)), rng.integers(0, 25, len(ms))]]
        return s.res[np.clip(np.searchsorted(s.x, ms) + rng.integers(-20, 21, len(ms)), 0, len(s.x) - 1)]
    def logv(s, T, dm=0.0, dc=0.0, res=0.0):
        q = s.mid(L10(T["Ms"]), L10(T["Mg"] / 1.33)) + res; b = np.maximum(T["st"] + T["gs"], 1.0); r = T["r"]
        if s.kind == "simba": dark = P.G * 10 ** (q[..., 0] + dm + q[..., 1] * L10(r / s.ap)) / r
        else: M = 10 ** (q[..., 0] + dm); c = 10 ** (q[..., 1] + dc); Rv = (3 * M / (800 * math.pi * P.RHOC)) ** (1 / 3); dark = P.G * P.X5 / (1 + P.X5) * M * P.mn(np.minimum(r, Rv) * c / Rv) / P.mn(c) / r
        return 0.5 * L10(b + dark)
SKY = {}; FREE = [1.0]; old_fore = D.fore
def fore(T, model, a0, dm=0.0, dc=0.0, **k): return SKY[model].logv(T, dm * FREE[0], dc * FREE[0]) if model in SKY else old_fore(T, model, a0, dm=dm, dc=dc, **k)
D.fore = fore; old_draw = Z.draw
def draw(t, model, a0, e, rng, o, rr=1.0, p1=None):
    if model not in SKY: return old_draw(t, model, a0, e, rng, o, rr, p1)
    n = len(t["ms"]); d = t["sd"] * rng.normal(size=n); ms = 10 ** (t["ms"] + e * e * X.crowd(t["ms"]) + e * rng.normal(size=n) - 2 * d); mg = 10 ** (t["mg"] - 2 * d); r = t["r"] * rr * 10 ** -d; T = dict(r=r, Ms=ms, Mg=mg, st=1.12 * P.G * ms / r, gs=1.28 * P.G * mg / r); s = SKY[model]
    return s.logv(T, res=s.some(L10(ms), L10(mg / 1.33), rng)) + X.W0["p1"] * (t["sw"] * rng.normal(size=n) + np.radians(o["tilt"]) / np.tan(np.radians(t["inc"])) / LN * rng.normal(size=n))
Z.draw = draw
def grade(t, B0, ft, o, rng, say, rr=1.0, M=40):
    B = dict(law=Z.Both(t, "law", P.A0[ft], o, rr), **B0); R = {m: b(t["v"]) for m, b in B.items()}; out = dict(n=len(t["v"]), mb=B["law"].mb); fl = [B["law"].fake(rng, R["law"]["i"], R["law"]["sd"]) for _ in range(M)]; cl = [B["law"](x)["C"] for x in fl]; say(f"  [{ft}] {out['n']} discs; log ordinary mass   " + " ".join(f"{a:6.2f}" for a in B["law"].mb)); say(f"  [{ft}] measured spread           " + " ".join(f"{a:6.3f}" for a in R["law"]["sd"]))
    for m, r in R.items(): q = B[m].F[r["i"]](t["v"]); out[m] = dict(r, smin=B[m].S[r["i"]], miss=q["m"], pulls=q["pulls"]); say(f"  [{ft}] {m:6s} smallest spread    " + " ".join(f"{a:6.3f}" for a in B[m].S[r["i"]])); say(f"  [{ft}] {m:6s} median miss as is  " + " ".join(f"{a:+.3f}" for a in q["m"]) + " | after shared errors " + " ".join(f"{a:+.3f}" for a in q["r"])); say(f"  [{ft}] {m:6s} star-mass error {r['e']:.2f}; line {r['line']:.1f} + spread {r['pen']:.1f} = {r['C']:.1f}; over e " + " ".join(f"{a:.0f}" for a in r["all"]) + " | " + " ".join(f"{k} {b:+.1f}" for k, b in q["pulls"].items()))
    for m in SK:
        G = R[m]["C"] - R["law"]["C"]; gl = np.percentile([B[m](x)["C"] - c for x, c in zip(fl, cl)], [2.5, 97.5]); gh = np.percentile([B[m](x)["C"] - B["law"](x)["C"] for x in (B[m].fake(rng, R[m]["i"], R[m]["sd"]) for _ in range(M))], [2.5, 97.5]); w = "LAW NEARER" if G > 10 and G > gh[1] else "HALO NEARER" if G < -10 and G < gl[0] else "CANNOT TELL"; out[m].update(G=G, if_law=gl.tolist(), if_sky=gh.tolist(), word=w); say(f"  [{ft}] law ahead of {m:6s} by {G:+7.1f} (law true {gl[0]:+.0f} to {gl[1]:+.0f}, this sky true {gh[0]:+.0f} to {gh[1]:+.0f}): {w}")
    out["law"]["limit"] = float(np.percentile(cl, 97.5)); ws = [out[m]["word"] for m in SK]; out["word"] = "LAW AHEAD OF BOTH SKIES" if ws == ["LAW NEARER"] * 2 else "A SKY IS AHEAD" if "HALO NEARER" in ws else "NO CHOICE"; say(f"  [{ft}] law alone {R['law']['C']:.1f}, made-up samples below {out['law']['limit']:.1f}; WORD: {out['word']}"); return out
V = {0: ("as frozen", {}, {}, {}, 1.0, 1.0), 1: ("Simba: turning galaxies only", {}, {}, dict(turning=True), 1.0, 1.0), 2: ("UniverseMachine: most star-forming", {}, {}, dict(busy=True), 1.0, 1.0), 3: ("no halo freedom", {}, {}, {}, 1.0, 0.0), 4: ("halo freedom doubled", {}, {}, {}, 1.0, 2.0), 5: ("above 10^10 only", dict(mmin=10.0), {}, {}, 1.0, 1.0), 6: ("SDSS star masses (McGaugh)", dict(mass="msM"), {}, {}, 1.0, 1.0), 7: ("ring at 0.7 of the radius", {}, {}, {}, 0.7, 1.0), 8: ("ring at 1.4 of the radius", {}, {}, {}, 1.4, 1.0), 9: ("Simba's 30 kpc comoving", {}, {}, dict(ap=30 / 1.192), 1.0, 1.0), 10: ("tilt error 4 deg", {}, dict(tilt=4.0), {}, 1.0, 1.0), 11: ("error of the spread doubled", {}, dict(serr=2.0), {}, 1.0, 1.0)}
def setup(j): lab, kt, ko, ks, rr, fr = V[j]; t = Z.ready(**dict(dict(mmin=9.5), **kt)); FREE[0] = fr; SKY.update(simba=Sky("simba", turning=ks.get("turning", False), ap=ks.get("ap", 30.0)), um=Sky("um", busy=ks.get("busy", False))); o = dict(Z.STD, **ko); return lab, t, o, rr, {m: Z.Both(t, m, None, o, rr) for m in SK}
def ok(): q = lambda *a: subprocess.run(["git", "-C", X.HERE, *a], capture_output=True, text=True).stdout.strip(); return bool(q("log", "-1", "--format=%h", "--", "ADDENDUM_A2.md")) and not q("status", "--porcelain", "--", "ADDENDUM_A2.md")
if __name__ == "__main__":
    S = say = P.Out(); c = sys.argv[1]; R = {}
    if c == "build": build(); X.save(R, say, "dsc2_skies_build")
    elif c == "check":
        lab, t, o, rr, B = setup(0); rng = np.random.default_rng(4); say("known answers, no measured speed used")
        for m in SK:
            s = SKY[m]; y = s.res; say(f"  {m}: galaxies minus their middle value, median " + " / ".join(f"{np.median(y[:, i]):+.3f}" for i in (0, 1)) + "; robust spread " + " / ".join(f"{1.4826 * np.median(abs(y[:, i] - np.median(y[:, i]))):.3f}" for i in (0, 1)))
            for a, g in ((9.5, 9.6), (10.3, 9.9), (10.9, 10.1)): T = dict(Ms=np.array([10 ** a]), Mg=np.array([1.33 * 10 ** g]), r=np.array([30.0]), st=np.array([0.0]), gs=np.array([0.0])); say(f"    star mass {a}, hydrogen {g}: middle " + ", ".join(f"{v:.2f}" for v in s.mid(np.array([a]), np.array([g]))[0]) + f"; dark speed at 30 kpc {10 ** s.logv(T)[0]:.0f} km/s")
        B["law"] = Z.Both(t, "law", P.A0["canonical"], o); flat = np.zeros(len(B["law"].mb))
        for tr in ("law",) + SK: q = [{m: b(x)["C"] for m, b in B.items()} for x in (B[tr].fake(rng, 3, flat + 0.045) for _ in range(6))]; say(f"  truth {tr:6s} (star-mass error 0.10, spread at least 0.045): law ahead of " + "; ".join(f"{m} " + " ".join(f"{a[m] - a['law']:+.0f}" for a in q) for m in SK))
        X.save(R, say, "dsc2_skies_check")
    elif not ok(): print("the addendum is not committed: nothing is run")
    elif c == "run":
        lab, t, o, rr, B = setup(0)
        for ft in P.A0: R[ft] = grade(t, B, ft, o, np.random.default_rng(2601), say)
        X.save(R, say, "dsc2_skies")
    elif c == "variants":
        lo, hi = map(int, sys.argv[2].split("-"))
        for j in range(lo, hi + 1):
            lab, t, o, rr, B = setup(j)
            for ft in P.A0: q = R[f"u{j}|{ft}"] = grade(t, B, ft, o, np.random.default_rng(2700 + j), lambda *_: None, rr); say(f"  [{ft:9s}] u{j:<2d} {lab:36s} {q['n']}: {q['word']:24s} " + "; ".join(f"{m} {q[m]['G']:+.0f} {q[m]['word'][:4]} (line {q[m]['line']:.0f}, spread {q[m]['pen']:.0f}, e {q[m]['e']:.2f})" for m in SK) + f" | law {q['law']['C']:.0f}/{q['law']['limit']:.0f} e {q['law']['e']:.2f}")
        X.save(R, say, "dsc2_skies_variants_" + sys.argv[2])
