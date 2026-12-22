#!/usr/bin/env python3
"""SUN1: can the Sun's speed or its distance from the centre close the outer-disc excess over form B? (FROZEN_CRITERIA.md, 2f09481d77)
  python3 -B sun1.py CEP.csv BIAS.csv CEH1_GIANTS.npz        ceh1.py is executed unedited; only the solar frame changes.
kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing."""
import json, math, os, sys
from multiprocessing import get_context
os.environ["CEH1_MUTATE"] = "PH"; here = os.path.dirname(os.path.abspath(__file__)); C1, GD = (os.path.join(here, "..", x) for x in ("CEH1_high_outer_cepheids", "GDL1_giant_density_length"))
src = open(os.path.join(C1, "ceh1.py")).read(); a = src.split("\nT = cep_table(); base")[0]; b = src.split("# ---------------------------------------------------------------- giants\n")[1].split("    Gp, vr, det = gap(g, T, detail=True)")[0]; __file__ = os.path.join(C1, "ceh1.py")
exec(compile(a, "ceh1.py", "exec")); T = cep_table(); exec(compile(b, "ceh1.py", "exec")); LOG.clear(); BAD.clear()
JG, KC, VG = (json.load(open(os.path.join(p, f))) for p, f in ((GD, "gdl1_data.json"), (C1, "ceh1.json"), (GD, "gdl1_v.json"))); IO, SO, II, SI = JG["inv"], math.hypot(JG["stat"], JG["syst"]), JG["Q"]["INNER"]["inv"], JG["Q"]["INNER"]["stat"]; H0 = h; Gfull = G
K4, MU = 4.740470463, 6.411; BASE = (8.122, 245.6); FT = ("canonical", "alt"); SG = dict(giants=VG["V3_canonical"]["giants_sys"], ceph=VG["V3_canonical"]["ceph_sys"]); BO = KC["b_out"]
def vs(R0): return K4 * MU * R0
def setf(R0, V, U=12.9): O.R0 = R0; O.VSUN = np.array([U, V, 7.78]); O.P0, O.RM = O.R1["frame_affine"](R0, O.ZSUN); CF.update(r0=R0, vsun=(U, V, 7.78))
def gv(q, i, tilt=1.0): return math.sqrt(max(q["vp2"] - q["vR2"] * (1 - q["R"] * i - q["R"] / H0) - tilt * (q["vR2"] - q["vz2"]), 0))
def W(gg, a_, b_): return np.where((gg["R"] >= a_) & (gg["R"] < b_) & (abs(gg["az"]) < 30))[0]
def cep_speeds(T, nb=0): r = curve(T, nb=nb); return [(x["R"], cvc(x, x["R"]), x["e"]) for x in r]
def exc(rows, R0, f, k=2, zone="OUT"): rr = rows[4:] if zone == "OUT" else rows[:3]; return float(np.mean([v - fb(f, R * 8.122 / R0, k) for R, v in rr]))
def add_rot(T, dv, rmin=0.0):
    ph, _ = O.phihat(T["pos"]); o = [(P, o_ + (P @ ph[i]) * dv * (T["R"][i] >= rmin), E_) for i, (P, o_, E_) in enumerate(T["obs"])]; return dict(T, obs=o)

# ------------------------------------------------ S2: the Sun's velocity freed together with the rotation curve
BED = np.array([6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16.5, 18.])
def sunfit(T, sel=None, jk=True, it=3):
    sel = np.ones(len(T["R"]), bool) if sel is None else sel; ph, rh = O.phihat(T["pos"]); zh = np.array([0, 0, 1.]); ob = T["obs"]; B = []
    for a_, b_ in zip(BED[:-1], BED[1:]):
        i = np.where((T["R"] >= a_) & (T["R"] < b_) & sel)[0]
        if len(i) >= 15: f = fitbin(T, i); B.append([np.array(f["idx"]), f["s"]])
    nb = len(B); de = np.zeros(3)
    def parts(j, i, s):                                   # one star's contribution to the normal equations
        P, o_, E_ = ob[i]; A = np.zeros((len(o_), 3 * nb + 3)); A[:, 3 * j] = P @ rh[i]; A[:, 3 * j + 1] = P @ ph[i]; A[:, 3 * j + 2] = P @ zh; A[:, -3:] = -P; C_ = np.linalg.inv(E_ + s * s * np.eye(len(o_))); return A.T @ C_ @ A, A.T @ C_ @ o_
    for _ in range(it):
        S_ = [(i, *parts(j, i, s)) for j, (ix, s) in enumerate(B) for i in ix]; F = sum(x[1] for x in S_); r = sum(x[2] for x in S_); th = np.linalg.solve(F, r); de = th[-3:]
        oc = [(P, o_ + P @ de, E_) for P, o_, E_ in ob]
        for x in B: x[1] = O.disc_bin_fit(oc, ph, rh, x[0])["s"]
    out = dict(V=float(O.VSUN[1] + de[1]), U=float(O.VSUN[0] + de[0]), se=float(math.sqrt(np.linalg.inv(F)[-2, -2])), N=len(S_), rot=[float(x) for x in th[1:-3:3]])
    if jk:
        az = np.array([T["phi"][x[0]] for x in S_]); q = np.quantile(az, np.linspace(0, 1, 11)); c = np.clip(np.searchsorted(q, az, "right") - 1, 0, 9); v = []
        for k in range(10): m = c == k; F1 = F - sum(S_[i][1] for i in np.where(m)[0]); r1 = r - sum(S_[i][2] for i in np.where(m)[0]); v.append(np.linalg.solve(F1, r1)[-2])
        out["jk"] = float(math.sqrt(.9 * np.sum((np.array(v) - np.mean(v)) ** 2)))
    return out
def mock(T, Vt, seed):
    """Cepheids at the real positions, flat rotation, scatter 11 km/s, 6 % distance errors, a Sun at Vt; analysed with the base frame."""
    g_ = np.random.default_rng(seed); ph, _ = O.phihat(T["pos"]); n = len(T["R"]); S0 = np.array([12.9, Vt, 7.78]); obs, pos = [], np.zeros((n, 3))
    for i, (P, o_, E_) in enumerate(T["obs"]):
        ea, no = P[-2:]; nn = np.cross(ea, no); d = T["d"][i]; v = 225 * ph[i] + 11 * g_.standard_normal(3) - S0; f = 1 + .06 * g_.standard_normal(); vt = np.array([v @ ea, v @ no]) * f + .1 * d * g_.standard_normal(2); E2 = np.diag((.1 * d) ** 2 + (.06 * vt) ** 2); ot = vt + np.array([ea @ O.VSUN, no @ O.VSUN]); pos[i] = O.P0 + d * f * nn
        obs.append((P, np.concatenate([[v @ nn + 2 * g_.standard_normal() + nn @ O.VSUN], ot]), np.block([[np.array([[4.]]), np.zeros((1, 2))], [np.zeros((2, 1)), E2]])) if len(o_) == 3 else (P, ot, E2))
    return sunfit(dict(T, obs=obs, pos=pos, R=np.hypot(pos[:, 0], pos[:, 1])), jk=False, it=2)["V"]
def giant_sun():
    """Giants: cell means (0.5 kpc x 5 degrees); rotation and radial motion free per radius, the Sun's in-plane velocity free."""
    global G; q = Gfull["plx"] / Gfull["eplx"] > 10; G = {k: v[q] for k, v in Gfull.items()}; gg = giants(); G = Gfull; rows = []
    for i, r in enumerate(np.arange(6, 18, .5)):
        for a_ in range(-60, 60, 5):
            j = np.where((gg["R"] >= r) & (gg["R"] < r + .5) & (gg["az"] >= a_) & (gg["az"] < a_ + 5))[0]
            if len(j) >= 100: t = math.radians(gg["az"][j].mean()); rows.append((i, a_, t, gg["vp"][j].mean(), gg["vR"][j].mean(), gg["vp"][j].var() / len(j) + 9, gg["vR"][j].var() / len(j) + 9))
    def fit(rows):
        F, r = np.zeros((50, 50)), np.zeros(50)
        for i, _, t, vp, vR, e1, e2 in rows:
            for x, y, e, c in ((i, vp, e1, (-math.sin(t), math.cos(t))), (24 + i, vR, e2, (-math.cos(t), -math.sin(t)))): A = np.zeros(50); A[x] = 1; A[48:] = -np.array(c); F += np.outer(A, A) / e; r += A * y / e
        u_ = np.diag(F) > 0; return np.linalg.solve(F[np.ix_(u_, u_)], r[u_])[-2:]
    d = fit(rows); jk = [fit([x for x in rows if (x[1] + 60) // 12 != k])[1] for k in range(10)]; return dict(V=float(O.VSUN[1] + d[1]), U=float(O.VSUN[0] + d[0]), jk=float(math.sqrt(.9 * np.sum((np.array(jk) - np.mean(jk)) ** 2))), cells=len(rows))

# ------------------------------------------------ jobs
def job(x):
    kind, nm, kw = x; setf(*kw.get("f", BASE)); np.random.seed(1)
    if kind == "frame":
        t = cep_table(k=kw.get("k", 1.)); ce = [(R, v) for R, v, _ in cep_speeds(t)]; gg = giants(kw.get("dfac", 1.)); Q_ = [mom(gg, W(gg, *e)) for e in EDG]; gi = lambda io=IO, ii=II, tilt=1.: [(q["R"], gv(q, ii if q["R"] < 12 else io, tilt)) for q in Q_]
        o = dict(ceph=ce, giants=gi());
        if nm == "base": o.update(gh=[gi(io=IO + s * SO) for s in (1, -1)], gi=[gi(ii=II + s * SI) for s in (1, -1)], gt=gi(tilt=0.), stat=[e for *_, e in cep_speeds(t, 100)])
        return kind, nm, o
    if kind == "ceph": return kind, nm, [(R, v) for R, v, _ in cep_speeds(add_rot(cep_table(k=kw.get("k", 1.)), *kw["rot"]) if "rot" in kw else cep_table(k=kw.get("k", 1.)))]
    if kind == "sun": t = cep_table(k=kw.get("k", 1.)); t = add_rot(t, *kw["rot"]) if "rot" in kw else t; s = (np.abs(t["phi"]) < kw.get("az", 999)) & (t["R"] >= kw.get("lo", 0)) & (t["R"] < kw.get("hi", 99)); return kind, nm, sunfit(t, s)
    if kind == "mock": t = cep_table(); return kind, nm, [mock(t, kw["V"], 100 * int(kw["V"]) + i) for i in kw["seeds"]]
    if kind == "gsun": return kind, nm, giant_sun()
FR = {"base": BASE, "GRAVITY 2021": (8.275, vs(8.275)), "GRAVITY 2019": (8.178, vs(8.178)), "Keck": (7.946, vs(7.946)), "masers": (8.15, 247.), "VERA": (7.92, 30.17 * 7.92), "speed 230": (8.122, 230.)}
SV = {"GRAVITY 2021": math.hypot(K4 * MU * math.hypot(.009, .033), K4 * .008 * 8.275), "GRAVITY 2019": math.hypot(K4 * MU * math.hypot(.013, .022), K4 * .008 * 8.178), "Keck": math.hypot(K4 * MU * math.hypot(.050, .032), K4 * .008 * 7.946), "masers": 4.}
J = [("frame", n, dict(f=f)) for n, f in FR.items()] + [("frame", "dist 0.94", dict(dfac=.94)), ("gsun", "giants", {})] + [("frame", f"speed {v}", dict(f=(8.122, v))) for v in (215., 220., 225., 235., 240.6)] + [("mock", f"{v}{'ab'[i]}", dict(V=v, seeds=range(10 * i, 10 * i + 10))) for v in (230., 255.) for i in range(2)]
J += [("ceph", "zp+", dict(k=1 / (BO[0] + BO[2]))), ("ceph", "zp-", dict(k=1 / (BO[0] - BO[2]))), ("ceph", "k1.02", dict(k=1.02)), ("ceph", "M1", dict(rot=(10.,))), ("ceph", "M2", dict(rot=(10., 12.)))]
J += [("sun", n, kw) for n, kw in {"base": {}, "distances x 0.96": dict(k=.96), "distances x 1.04": dict(k=1.04), "R0 7.946": dict(f=(7.946, vs(7.946))), "R0 8.275": dict(f=(8.275, vs(8.275))), "azimuth < 45": dict(az=45), "R 6-11": dict(hi=11), "R 11-18": dict(lo=11), "M1": dict(rot=(10.,))}.items()]
with get_context("fork").Pool(5) as p: RES = {(k, n): v for k, n, v in p.imap_unordered(job, J, chunksize=1)}
R_ = {}; fr = {n: RES["frame", n] for n in FR}
say("SUN1. Information; adopts nothing. kappa = 1/2, 5.41, L* FITTED; footings never pooled."); w = {k: 1 / v ** 2 for k, v in SG.items()}; wm = lambda o, R0, f, k=2, z="OUT": sum(w[t] * exc(o[t], R0, f, k, z) for t in w) / sum(w.values())
say("\n== S1 the excess over form B in every published frame (12-18 kpc, km/s) =="); b0 = fr["base"]
for n, (R0, V) in FR.items(): o = fr[n]; R_[f"E {n}"] = {f: [exc(o[t], R0, f, k, z) for t in ("ceph", "giants") for k, z in ((2, "OUT"), (4, "OUT"), (2, "IN"))] for f in FT}; say(f"  {n:<13} R0 {R0:.3f}, Sun {V:.1f}: " + "; ".join(f"{f} s = 1 Cepheids {exc(o['ceph'], R0, f):+.1f}, giants {exc(o['giants'], R0, f):+.1f}, over the band top {exc(o['ceph'], R0, f, 4):+.1f}, {exc(o['giants'], R0, f, 4):+.1f}" for f in FT))
for t, k in (("ceph", "ceph"), ("giants", "giants")):
    for f in FT: check(f"KA1 {t} {f}: {exc(b0[t], 8.122, f, 4):+.2f} against GDL1's {VG['V3_' + f][k]:+.2f}", abs(exc(b0[t], 8.122, f, 4) - VG["V3_" + f][k]) < .05)
resp = {t: (exc(b0[t], 8.122, "alt") - exc(fr["speed 230"][t], 8.122, "alt")) / 15.6 for t in w}; ra = sum(w[t] * resp[t] for t in w) / sum(w.values()); say(f"  response: 1 km/s of solar speed moves the Cepheids by {resp['ceph']:.3f} and the giants by {resp['giants']:.3f} km/s"); need = {}
for f in FT:
    for nm, k in (("a, s = 1", 2), ("b, top of the band", 4)):
        E0 = wm(b0, 8.122, f, k); vg = sorted([(v, wm(RES["frame", f"speed {v}"], 8.122, f, k)) for v in (215., 220., 225., 235., 240.6)] + [(230., wm(fr["speed 230"], 8.122, f, k)), (245.6, E0)]); assert vg[0][1] < 0 and all(x[1] < y[1] for x, y in zip(vg, vg[1:])); vn = float(np.interp(0, [e for _, e in vg], [v for v, _ in vg])); lin = 245.6 - E0 / ra; pl = {n: (FR[n][1] - vn) / SV[n] for n in SV}; own = {n: wm(fr[n], FR[n][0], f, k) / (ra * SV[n]) for n in SV}; X_ = np.array([[FR[n][0], wm(fr[n], FR[n][0], f, k)] for n in ("Keck", "GRAVITY 2019", "GRAVITY 2021")]); c = np.polyfit(X_[:, 0], X_[:, 1], 1); rn = -c[1] / c[0]
        ap = min(abs(v) for v in pl.values()); wd = "CANNOT CLOSE" if ap >= 3 else ("CAN CLOSE" if ap <= 2 else "PARTLY"); need[f, k] = vn; R_[f"S1 {f} {k}"] = dict(E=E0, need=vn, linear=lin, grid=vg, R0=rn, pulls=pl, own=own, word=wd)
        say(f"  [{f}] target {nm}: excess {E0:+.1f}, needs a Sun at {vn:.1f} km/s (solved on a grid; {lin:.1f} by straight line; or R0 {rn:.2f} kpc with the Sgr A* motion, extrapolated). Pulls: " + ", ".join(f"{n} {v:+.1f}" for n, v in pl.items()) + f" sigma (each at its own R0: " + ", ".join(f"{v:+.1f}" for v in own.values()) + f"). SOURCES: {wd}")
say("\n== S2 the Sun's motion from our own stars (no Sgr A*) =="); s0 = RES["sun", "base"]; br = ("distances x 0.96", "distances x 1.04", "R0 7.946", "R0 8.275", "azimuth < 45", "R 6-11", "R 11-18")
for n in ("base",) + br: x = RES["sun", n]; say(f"  Cepheids, {n:<17} N {x['N']}: Sun {x['V']:.1f} +- {x['jk']:.1f} (jackknife; {x['se']:.1f} formal), inward {x['U']:.1f}")
sy = max(abs(RES["sun", n]["V"] - s0["V"]) for n in br); st = math.hypot(s0["jk"], sy); gs = RES["gsun", "giants"]; say(f"  Cepheids: {s0['V']:.1f} +- {s0['jk']:.1f} (stat) +- {sy:.1f} (syst).  Giants ({gs['cells']} cells): {gs['V']:.1f} +- {gs['jk']:.1f}, inward {gs['U']:.1f} (information)"); R_["S2"] = dict(V=s0["V"], jk=s0["jk"], sy=sy, giants=gs, all={n: RES["sun", n]["V"] for n in br}); OW = {}
for f in FT: pu = (s0["V"] - need[f, 2]) / st; OW[f] = "AGAINST" if abs(pu) >= 3 else ("ALLOWED" if abs(pu) <= 2 else "WEAK"); say(f"  [{f}] needed {need[f, 2]:.1f}: {pu:+.1f} sigma. OWN STARS: {OW[f]}"); R_[f"S2 {f}"] = (pu, OW[f])
for v in (230., 255.): m = np.array(RES["mock", f"{v}a"] + RES["mock", f"{v}b"]); check(f"KA2 mock Sun at {v:.0f}: {m.mean():.1f} +- {m.std() / math.sqrt(20):.1f} (one sample +- {m.std():.1f})", abs(m.mean() - v) < 2 * m.std() / math.sqrt(20)); R_[f"KA2 {v}"] = (m.mean(), m.std())
say("\n== S3 the shape: excess at 12-18 minus excess at 8-11 kpc =="); D = lambda rows, f, R0=8.122: exc(rows, R0, f) - exc(rows, R0, f, 2, "IN"); se = b0["stat"]; sc = math.hypot(math.sqrt(sum(x * x for x in se[4:])) / 5, math.sqrt(sum(x * x for x in se[:3])) / 3); SH = {}
for f in FT:
    z_ = .5 * abs(D(RES["ceph", "zp+"], f) - D(RES["ceph", "zp-"], f)); dc, ec = D(b0["ceph"], f), math.hypot(sc, z_); p_ = [.5 * abs(D(b0["gh"][0], f) - D(b0["gh"][1], f)), .5 * abs(D(b0["gi"][0], f) - D(b0["gi"][1], f)), abs(D(RES["frame", "dist 0.94"]["giants"], f) - D(b0["giants"], f)), abs(D(b0["gt"], f) - D(b0["giants"], f))]; dg, eg = D(b0["giants"], f), math.sqrt(sum(x * x for x in p_))
    SH[f] = "SHAPE REMAINS" if dc >= 5 and dc >= 3 * ec else ("SHAPE GONE" if dc < 2 * ec and dg < 2 * eg else "SHAPE UNCLEAR"); R_[f"S3 {f}"] = dict(ceph=dc, ceph_e=ec, zp=z_, stat=sc, giants=dg, giants_e=eg, parts=p_, word=SH[f])
    say(f"  [{f}] Cepheids {exc(b0['ceph'], 8.122, f, 2, 'IN'):+.1f} inside, {exc(b0['ceph'], 8.122, f):+.1f} outside: D = {dc:+.1f} +- {ec:.1f} ({dc / ec:.1f} sigma); giants {exc(b0['giants'], 8.122, f, 2, 'IN'):+.1f}, {exc(b0['giants'], 8.122, f):+.1f}: D = {dg:+.1f} +- {eg:.1f} ({dg / eg:.1f} sigma). {SH[f]}")
    say(f"      D in the other frames (Cepheids / giants): " + ", ".join(f"{n} {D(fr[n]['ceph'], f, FR[n][0]):+.1f} / {D(fr[n]['giants'], f, FR[n][0]):+.1f}" for n in FR if n != "base"))
say("\n== S4 best case for form B, 8-18 kpc: solar speed, baryon scale and Cepheid distances all free =="); sg = S.sg; Rs = np.array([x[0] for x in b0["ceph"]] + [x[0] for x in b0["giants"]]); Vv = np.array([x[1] for x in b0["ceph"]] + [x[1] for x in b0["giants"]]); rv_ = np.array([(a_[1] - b_[1]) / 15.6 for t in ("ceph", "giants") for a_, b_ in zip(b0[t], fr["speed 230"][t])]); kv = np.array([(a_[1] - b_[1]) / .02 for a_, b_ in zip(RES["ceph", "k1.02"], b0["ceph"])] + [0.] * 9); er = np.hypot(3., np.array(se + [.5] * 9))
for f in FT:
    Mo = S.curve("RMv", f, Rs); best = None
    for free in (True, False):
        best = None
        for i, s_ in enumerate(sg): A = np.stack([rv_ / er, kv / er] if free else [np.zeros(18), kv / er], 1); A = np.vstack([A, [0, 1 / .07]]); y = np.append((Mo[i] - Vv) / er, 0); p_, *_ = np.linalg.lstsq(A, y, rcond=None); c2 = float(np.sum((y - A @ p_) ** 2)); best = (c2, s_, p_) if best is None or c2 < best[0] else best
        c2, s_, p_ = best; R_[f"S4 {f} {'free' if free else 'fixed'}"] = (c2, s_, 245.6 + p_[0], 1 + p_[1]); say(f"  [{f}] solar speed {'free' if free else 'held at 245.6'}: chi2 {c2:.1f} for 18 bins, s {s_:.3f}, Sun {245.6 + p_[0]:.1f} km/s, Cepheid distances x {1 + p_[1]:.3f}; left over (Cepheids) " + " ".join(f"{v:+.0f}" for v in (Vv + rv_ * p_[0] + kv * p_[1] - Mo[int(np.argmin(abs(sg - s_)))])[:9]))
dm = float(np.median(T["d"][(T["R"] >= 12) & (T["R"] < 18)])); say(f"\n== S5 == a spin error of {(245.6 - need['canonical', 2]) / (K4 * dm):.2f} mas/yr at {dm:.1f} kpc would mimic the canonical shift; one of 0.01 mas/yr moves the speeds by {.01 * K4 * dm:.1f} km/s"); LW = {}
for f in FT: sw = R_[f"S1 {f} 2"]["word"]; LW[f] = "THE SUN CANNOT CLOSE IT" if sw == "CANNOT CLOSE" and SH[f] != "SHAPE GONE" else ("THE SUN CLOSES IT" if sw == "CAN CLOSE" and OW[f] != "AGAINST" else "PARTLY"); say(f"  LANE WORD [{f}]: {LW[f]}")
R_["words"] = LW; say("\n== checks =="); sh_ = lambda n: {t: exc(b0[t], 8.122, "canonical") - exc(RES["frame", n][t], 8.122, "canonical") for t in w}; big, small = sh_("speed 230"), sh_("speed 240.6"); k3 = {t: big[t] - 15.6 / 5 * small[t] for t in w}; check("KA3 linear response: 15.6 km/s step against 3.12 times a 5 km/s step, " + ", ".join(f"{t} {big[t]:.2f} against {15.6 / 5 * small[t]:.2f}" for t in w), max(abs(v) for v in k3.values()) < .5)
d1, d2, d0 = (D(x, "canonical") for x in (RES["ceph", "M1"], RES["ceph", "M2"], b0["ceph"])); m1 = RES["sun", "M1"]["V"]; check(f"M1 +10 km/s at all radii: D moves {d1 - d0:+.2f}, the fitted Sun {m1 - s0['V']:+.2f}", abs(d1 - d0) < .5 and abs(m1 - s0["V"]) < 1); check(f"M2 +10 km/s beyond 12 kpc: D moves {d2 - d0:+.2f}", abs(d2 - d0 - 10) < .5)
say(f"\nchecks failed: {len(BAD)}; {time.time() - t0:.0f} s"); json.dump(R_, open(os.path.join(here, "sun1.json"), "w"), indent=1, default=float); open(os.path.join(here, "sun1.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1 if BAD else 0)
