#!/usr/bin/env python3
"""NCM1: can streaming hide the outer-disc excess over form B? (FROZEN_CRITERIA.md, adecf58924)
  python3 -B ncm1.py CEP.csv BIAS.csv CEH1_GIANTS.npz      sun1.py (and through it ceh1.py, ocr1.py, mwd1_run.py) is executed unedited; the balance and the kick fit are ncm1_core.py, proven in ncm1_sim.py.
theta = azimuth in the direction of rotation (giants: minus their az), u = mean outward speed. kappa = 1/2, 5.41, L* FITTED; footings never pooled; adopts nothing."""
import json, math, os, sys
from multiprocessing import get_context
_h = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, _h); import ncm1_core as Q
_p = os.path.join(_h, "..", "SUN1_solar_motion_test", "sun1.py"); exec(compile(open(_p).read().split("# ------------------------------------------------ jobs")[0], _p, "exec")); HERE_ = _h; EDG = Q.EDG
WT = {k: 1 / v ** 2 for k, v in SG.items()}; WT = {k: v / sum(WT.values()) for k, v in WT.items()}; TR = ("ceph", "giants"); RAD = math.pi / 180
def reweight(T, V0=225.):            # SUN1's repaired weight (sun1_ka2.py)
    ph, _ = O.phihat(T["pos"]); ob = []
    for i, (P, o_, E_) in enumerate(T["obs"]): vo = o_[-2:] - P[-2:] @ O.VSUN; vm = P[-2:] @ (V0 * ph[i] - O.VSUN); E2 = E_.copy(); E2[-2:, -2:] += np.diag((.06 * vm) ** 2 - (.06 * vo) ** 2); ob.append((P, o_, E2))
    return dict(T, obs=ob)
# ------------------------------------------------ Cepheids: ring fits with cubics in azimuth for all three velocity components
def gls(T, idx, th, s=None, deg=3):
    """GLS of (u, V, vz) as polynomials in theta at intrinsic scatter s (profiled if None). Returns coefficients, covariance, s."""
    ph, rh = O.phihat(T["pos"]); zh = np.array([0, 0, 1.]); K = [(ii, np.concatenate([np.einsum("nij,nj,nk->nik", P, a, np.vander(th[ii], deg + 1, increasing=True)) for a in (rh[ii], ph[ii], np.tile(zh, (len(ii), 1)))], 2), o, E) for ii, P, o, E in O.pack(T["obs"], idx).values()]
    def solve(s):
        F = 0; r = 0; ld = 0; I_ = []
        for ii, A, o, E in K: C_ = E + s * s * np.eye(o.shape[1]); I = np.linalg.inv(C_); I_.append(I); F = F + np.einsum("nki,nkl,nlj->ij", A, I, A); r = r + np.einsum("nki,nkl,nl->i", A, I, o); ld += np.linalg.slogdet(C_)[1].sum()
        x = np.linalg.solve(F, r); q = sum(np.einsum("nk,nkl,nl->", o - A @ x, I, o - A @ x) for (ii, A, o, E), I in zip(K, I_)); return .5 * (q + ld), x, F
    if s is None: s = O.minimize_scalar(lambda s: solve(s)[0], bounds=(1., 80.), method="bounded", options=dict(xatol=1e-3)).x
    _, x, F = solve(s); return x, np.linalg.inv(F), s
def ring_ids(T): return [np.array(fitbin(T, np.where((T["R"] >= a) & (T["R"] < b))[0])["idx"]) for a, b in EDG]
def vweight(T, i, s): ph, _ = O.phihat(T["pos"]); return np.array([(P @ ph[j]) @ np.linalg.inv(E + s * s * np.eye(len(o))) @ (P @ ph[j]) for j in i for P, o, E in [T["obs"][j]]])
def cep_b(T, ids, keep=None, deg=3, shuffle=None):
    o = {q: [] for q in ("R", "V", "u", "g", "c", "raw2", "old2")}; th = T["phi"] * RAD
    for i in ids:
        i = i if keep is None else i[keep[i]]; t = th.copy()
        if shuffle is not None: t[i] = th[shuffle.permutation(i)]
        x0, _, s0 = gls(T, i, 0 * t, None, 0); m = t[i].mean(); x, _, s = gls(T, i, t - m, None, deg); w = vweight(T, i, s); z_ = t[i] - m; c = x[:deg + 1]; Vt = np.vander(z_, deg + 1, increasing=True) @ x[deg + 1:2 * deg + 2]; R = float(np.median(T["R"][i])); dr = R / 3 + R / H0
        [o[q].append(v) for q, v in zip(o, (R, np.average(Vt, weights=w), np.average(np.vander(z_, deg + 1, increasing=True) @ c, weights=w), sum(j * c[j] * np.average(z_ ** (j - 1), weights=w) for j in range(1, deg + 1)), 0., x0[1] ** 2 + s0 ** 2 * dr, np.average(Vt ** 2, weights=w) + s ** 2 * dr))]
    return {q: np.array(v, float) for q, v in o.items()}
# ------------------------------------------------ giants
def giants_x(dfac=1.):               # giants() plus the vR-vphi noise covariance: the same draws with vR replaced by vR + vphi
    gg = giants(dfac); tc = M.to_cyl; M.to_cyl = lambda *a: (lambda r: (r[0], r[1], r[2], r[3] + r[4], r[4], r[5]))(tc(*a))
    try: g2 = giants(dfac)
    finally: M.to_cyl = tc
    gg["CRp"] = (g2["K"]["CRR"] - gg["K"]["CRR"] - gg["K"]["Cpp"]) / 2; gg["th"] = -gg["az"] * RAD; return gg
def gi_b(gg, hw=30., keep=None, deg=3, shuffle=None):
    o = {q: [] for q in ("R", "V", "u", "g", "c", "raw2", "old2")}; k0 = np.abs(gg["az"]) < hw; k0 = k0 if keep is None else k0 & keep
    for a, b in EDG:
        i = np.where((gg["R"] >= a) & (gg["R"] < b) & k0)[0]; t = gg["th"][i]; t = shuffle.permutation(t) if shuffle is not None else t; h_ = II if a < 12 else IO; q = mom(gg, i); u, g_, fu = Q.mean_slope(t, gg["vR"][i], deg=deg); V, _, fv = Q.mean_slope(t, gg["vp"][i], deg=deg); c = Q.mean_slope(t, (gg["vR"][i] - fu) * (gg["vp"][i] - fv) - gg["CRp"][i], deg=deg)[1]
        q2 = dict(q, vR2=float(np.mean((gg["vR"][i] - fu) ** 2 - gg["K"]["CRR"][i]))); [o[k].append(v) for k, v in zip(o, (q["R"], V, u, g_, c, gv(q, h_) ** 2, gv(q2, h_) ** 2))]
    return {q: np.array(v, float) for q, v in o.items()}
# ------------------------------------------------ cells
RINGS = (8, 9, 10, 12, 13, 14, 15, 16, 17)
def cep_cells(T, dth, rings):
    ids = np.concatenate([np.array(fitbin(T, np.where((T["R"] >= r) & (T["R"] < r + 1))[0])["idx"]) for r in rings]); o = []
    for r in rings:
        q = ids[(T["R"][ids] >= r) & (T["R"][ids] < r + 1)]; s = gls(T, q, 0 * T["phi"], None, 0)[2]
        for a in range(-60, 60, dth):
            i = q[(T["phi"][q] >= a) & (T["phi"][q] < a + dth)]
            if len(i) >= 5: x, C_, _ = gls(T, i, 0 * T["phi"], s, 0); R = T["R"][i].mean(); vc = math.sqrt(x[1] ** 2 + s * s * (R / 3 + R / H0)); o.append((R, T["phi"][i].mean() * RAD, x[0], vc, C_[0, 0], C_[1, 1], C_[0, 1], s, len(i), 0.))
    return np.array(o)
def gi_cells(gg, dth, rings):
    o = []; tt = gg["th"] / RAD
    for r in rings:
        for a in range(-60, 60, dth):
            i = np.where((gg["R"] >= r) & (gg["R"] < r + 1) & (tt >= a) & (tt < a + dth))[0]
            if len(i) >= 100: q = mom(gg, i); u = gg["vR"][i].mean(); q["vR2"] -= u * u; C_ = np.cov(gg["vR"][i], gg["vp"][i]) / len(i); vc = gv(q, II if r < 12 else IO); o.append((q["R"], gg["th"][i].mean(), u, vc, C_[0, 0], C_[1, 1], C_[0, 1], math.sqrt(q["vR2"]), len(i), q["vR2"] * q["R"] / (2 * vc)))
    return np.array(o)
def dist_col(q, slope):              # change of (u, V_c - model) per unit fractional distance error, at a cell of radius R and azimuth theta
    R, t, u, V = q[:, 0], q[:, 1], q[:, 2], q[:, 3]; R0, (U, Vs, _) = O.R0, O.VSUN; dx, dy = R * np.cos(t) - R0, R * np.sin(t); d = np.hypot(dx, dy); nx, ny = dx / d, dy / d; vx, vy = u * np.cos(t) - V * np.sin(t) + U, u * np.sin(t) + V * np.cos(t) - Vs; vr = vx * nx + vy * ny; tx, ty = vx - vr * nx, vy - vr * ny
    dR, dt = d * (nx * np.cos(t) + ny * np.sin(t)), d * (-nx * np.sin(t) + ny * np.cos(t)) / R; return tx * np.cos(t) + ty * np.sin(t) + V * dt, -tx * np.sin(t) + ty * np.cos(t) - u * dt - slope(R) * dR
# ------------------------------------------------ jobs
def plant(th, m): return 30 / m * np.sin(m * th), 15 * np.cos(m * th)      # static streaming worth +15 km/s of forward speed at the anticentre (w = half of du/dtheta), m arms
def job(x):
    t, nm, kw = x; setf(BASE[0], BASE[1] + kw.get("dV", 0)); r = {}
    if t == "ceph":
        T_ = reweight(cep_table(k=kw.get("k", 1.))); ids = ring_ids(T_); r["b"] = cep_b(T_, ids)
        if nm == "base":
            al = np.concatenate(ids); qn = np.quantile(T_["phi"][al], np.linspace(0, 1, 11)); sc = np.clip(np.searchsorted(qn, T_["phi"], "right") - 1, 0, 9); r["jk"] = [cep_b(T_, ids, sc != k) for k in range(10)]; r["lin"] = cep_b(T_, ids, deg=1); r["n"] = [len(i) for i in ids]; r["edges"] = qn.tolist()
            r["c20"], r["c10"] = cep_cells(T_, 20, range(12, 18)), cep_cells(T_, 10, RINGS); g_ = np.random.default_rng(3); r["shuffle"] = [cep_b(T_, ids, shuffle=g_)["g"] for _ in range(20)]
            ph, rh = O.phihat(T_["pos"]); r["plant"] = {m: cep_b(dict(T_, obs=[(P, o + P @ (u1[i] * rh[i] + w1[i] * ph[i]), E) for i, (P, o, E) in enumerate(T_["obs"])]), ids) for m in (1, 2, 3) for u1, w1 in [plant(T_["phi"] * RAD, m)]}
    else:
        gg = giants_x(kw.get("dfac", 1.)); r["b"] = gi_b(gg)
        if nm == "base":
            sc = np.clip(((gg["th"] / RAD + 30) // 6).astype(int), 0, 9); r["jk"] = [gi_b(gg, keep=sc != k) for k in range(10)]; r["lin"] = gi_b(gg, deg=1); r["n"] = [len(W(gg, *e)) for e in EDG]; r["w45"], r["w60"] = gi_b(gg, 45.), gi_b(gg, 60.); r["c20"], r["c10"] = gi_cells(gg, 20, range(12, 18)), gi_cells(gg, 10, RINGS)
            g_ = np.random.default_rng(4); r["shuffle"] = [gi_b(gg, shuffle=g_)["g"] for _ in range(8)]; r["plant"] = {m: gi_b(dict(gg, vR=gg["vR"] + u1, vp=gg["vp"] + w1)) for m in (1, 2, 3) for u1, w1 in [plant(gg["th"], m)]}
    return t, nm, r
def fbv(f, R, k=2): return np.interp(R, S.Rc, FB[f][k])
def Ez(b, f, mem=None, zone="OUT"): e = Q.corrected(b, mem) - fbv(f, b["R"]); return float(e[4:].mean() if zone == "OUT" else e[:3].mean())
def Dz(b, f, mem=None): return Ez(b, f, mem) - Ez(b, f, mem, "IN")
def jks(v): v = np.array(v); return float(math.sqrt(.9 * np.sum((v - v.mean()) ** 2)))
def mname(m): return f"one pattern at {m[1]:.0f} km/s/kpc" if m[0] == "P" else f"free waves, factor {m[1]:+.2f}"

if __name__ == "__main__":
    t1 = time.time(); J = [("giants", n, k) for n, k in (("base", {}), ("V+", dict(dV=5.)), ("V-", dict(dV=-5.)), ("d-", dict(dfac=.94)), ("d+", dict(dfac=1.06)))] + [("ceph", n, k) for n, k in (("base", {}), ("V+", dict(dV=5.)), ("V-", dict(dV=-5.)), ("d-", dict(k=.96)), ("d+", dict(k=1.04)))]
    with get_context("fork").Pool(5) as p: Z_ = {(t, n): r for t, n, r in p.imap_unordered(job, J, chunksize=1)}
    B = {t: Z_[t, "base"]["b"] for t in TR}; JK = {t: Z_[t, "base"]["jk"] for t in TR}; OUT = {}; LOG.clear(); BAD.clear()
    say("NCM1. Information; adopts nothing. kappa = 1/2, 5.41, L* FITTED; footings never pooled. V_c^2 = V^2 + drift - R u du/dR - (V - Op R) du/dtheta - d(sigma_Rtheta)/dtheta\n\n== KA1 without the new terms ==")
    ref = {t: json.load(open(os.path.join(_h, "..", "SUN1_solar_motion_test", n))) for t, n in (("ceph", "sun1_ka2.json"), ("giants", "sun1.json"))}
    for f in FT:
        for t, v in (("ceph", ref["ceph"][f"curve {f}"][2]), ("giants", ref["giants"]["E base"][f][3])): check(f"KA1 {t} {f}: {Ez(B[t], f):+.2f} against SUN1's {v:+.2f}", abs(Ez(B[t], f) - v) < .05)
    say("\n== what the stars show (theta along rotation; slopes in km/s per radian; errors from ten azimuth sectors) ==")
    for t in TR:
        b = B[t]; eg = np.array([[j["g"] for j in JK[t]]])[0]; eg = np.sqrt(.9 * ((eg - eg.mean(0)) ** 2).sum(0)); zm = b["g"][4:].mean(); ez = jks([j["g"][4:].mean() for j in JK[t]]); zi = b["g"][:3].mean(); ei = jks([j["g"][:3].mean() for j in JK[t]]); OUT[f"{t} bins"] = {k: v.tolist() for k, v in b.items()}; OUT[f"{t} slope"] = dict(out=zm, e_out=ez, inn=zi, e_in=ei, err=eg.tolist(), linear=Z_[t, "base"]["lin"]["g"].tolist())
        say(f"  {t:<6} R      " + " ".join(f"{x:6.1f}" for x in b["R"]) + f"\n         N      " + " ".join(f"{x:6d}" for x in Z_[t, 'base']['n']) + f"\n         u      " + " ".join(f"{x:+6.1f}" for x in b["u"]) + "\n         slope  " + " ".join(f"{x:+6.1f}" for x in b["g"]) + "\n         +-     " + " ".join(f"{x:6.1f}" for x in eg) + ("\n         stress " + " ".join(f"{x:+6.0f}" for x in b["c"]) if t == "giants" else ""))
        say(f"         mean slope {zm:+.1f} +- {ez:.1f} at 12-18 kpc, {zi:+.1f} +- {ei:.1f} at 8-11 (straight-line fits {Z_[t, 'base']['lin']['g'][4:].mean():+.1f}, {Z_[t, 'base']['lin']['g'][:3].mean():+.1f}); a static pattern would need about {2 * Ez(b, 'canonical'):+.0f} (canonical), {2 * Ez(b, 'alt'):+.0f} (alt)")
    # ---- T1
    say("\n== T1 how much of the excess the missing terms remove =="); W1 = {}; H = lambda t, b, m: Ez(b, "canonical") - Ez(b, "canonical", m); HJ = lambda get, m: sum(WT[t] * H(t, get(t), m) for t in TR)
    tab = {m: HJ(lambda t: B[t], m) for m in Q.MEMBERS}; mx = max(tab, key=tab.get); hm = tab[mx]; vz_ = lambda n, t: WT[t] * abs(H(t, Z_[t, n + "+"]["b"], mx) - H(t, Z_[t, n + "-"]["b"], mx)) / 2
    parts = dict(sectors=math.hypot(*[WT[t] * jks([H(t, j, mx) for j in JK[t]]) for t in TR]), sun=abs(HJ(lambda t: Z_[t, "V+"]["b"], mx) - HJ(lambda t: Z_[t, "V-"]["b"], mx)) / 2, dist_ceph=vz_("d", "ceph"), dist_giants=vz_("d", "giants"), azimuth=WT["giants"] * max(abs(H("giants", Z_["giants", "base"][w], mx) - H("giants", B["giants"], mx)) for w in ("w45", "w60"))); sH = math.sqrt(sum(v * v for v in parts.values()))
    for m in [("P", 0.), ("P", 15.), ("P", 25.), ("P", 35.), ("P", 45.)] + [x for x in Q.MEMBERS if x[0] == "W"]: say(f"  {mname(m):<30} removes {tab[m]:+.1f} km/s (Cepheids {H('ceph', B['ceph'], m):+.1f}, giants {H('giants', B['giants'], m):+.1f})")
    say(f"  most: {mname(mx)}: H_max {hm:+.1f} +- {sH:.1f} (" + ", ".join(f"{k} {v:.1f}" for k, v in parts.items()) + ")"); OUT["T1"] = dict(members=[[m[0], m[1], v] for m, v in tab.items()], best=list(mx), H=hm, s=sH, parts=parts); EO = {}
    for f in FT: EO[f] = sum(WT[t] * Ez(B[t], f) for t in TR); n = (EO[f] - hm) / sH; W1[f] = "CANNOT HIDE IT" if n >= 2 else ("COULD HIDE IT" if n <= 1 else "PARTLY"); OUT[f"T1 {f}"] = dict(E=EO[f], n=n, word=W1[f]); say(f"  [{f}] joint excess {EO[f]:+.1f}; left at best {EO[f] - hm:+.1f} = {n:.1f} sigma. T1: {W1[f]}")
    # ---- T2
    say("\n== T2 the shape: outer minus inner excess after the correction =="); W2 = {}
    for f in FT:
        r = {t: [(m, Dz(B[t], f, m), jks([Dz(j, f, m) for j in JK[t]])) for m in Q.MEMBERS] for t in TR}; d0 = {t: (Dz(B[t], f), jks([Dz(j, f) for j in JK[t]])) for t in TR}; lo = min(r["ceph"], key=lambda x: x[1]); ls = min(r["ceph"], key=lambda x: x[1] / x[2]); ok = all(d >= 5 and d >= 3 * e for _, d, e in r["ceph"]); hid = [a[0] for a, b in zip(r["ceph"], r["giants"]) if a[1] < 2 * a[2] and b[1] < 2 * b[2]]
        W2[f] = "SHAPE SURVIVES" if ok else ("SHAPE HIDDEN" if hid else "SHAPE UNCLEAR"); OUT[f"T2 {f}"] = dict(raw=d0, ceph=[[m[0], m[1], d, e] for m, d, e in r["ceph"]], giants=[[m[0], m[1], d, e] for m, d, e in r["giants"]], hidden=[list(m) for m in hid], word=W2[f])
        say(f"  [{f}] without the terms: Cepheids {d0['ceph'][0]:+.1f} +- {d0['ceph'][1]:.1f}, giants {d0['giants'][0]:+.1f} +- {d0['giants'][1]:.1f}. Smallest for the Cepheids {lo[1]:+.1f} +- {lo[2]:.1f} ({mname(lo[0])}); least significant {ls[1]:+.1f} +- {ls[2]:.1f} = {ls[1] / ls[2]:.1f} sigma ({mname(ls[0])}); members that hide it in both tracers: {len(hid)} of {len(Q.MEMBERS)}" + (f" ({', '.join(mname(m) for m in hid[:6])}{' ...' if len(hid) > 6 else ''})" if hid else "") + f". T2: {W2[f]}")
        say("      at " + "; ".join(f"{mname(m)}: Cepheids {a:+.1f} +- {b:.1f}, giants {c:+.1f} +- {d:.1f}" for (m, a, b), (_, c, d) in zip(r["ceph"], r["giants"]) if m in (("P", 0.), ("P", 25.), ("P", 45.), ("W", math.sqrt(2)), ("W", -math.sqrt(2)))))
    # ---- T3
    say("\n== T3 the size of the in-and-out motion, 12-18 kpc =="); bg = {f: Q.background(lambda R, f=f: fbv(f, R)) for f in FT}
    for t in TR:
        q = Z_[t, "base"]["c20"]; rm = math.sqrt(max(np.mean(q[:, 2] ** 2 - q[:, 4]), 0)); tt = np.linspace(0, 60, 6001); ml = tt[np.argmin([np.sum(np.log(x * x + q[:, 4]) + q[:, 2] ** 2 / (x * x + q[:, 4])) for x in tt])]; OUT[f"T3 {t}"] = dict(rms=rm, ml=ml, cells=len(q)); say(f"  {t}: rms {rm:.1f} km/s in {len(q)} cells (maximum likelihood {ml:.1f}); largest " + ", ".join(f"{q[i, 2]:+.0f} at {q[i, 0]:.0f} kpc, {q[i, 1] / RAD:+.0f} deg" for i in np.argsort(-abs(q[:, 2]))[:3]))
        for f in FT: need = math.sqrt(2) * EO[f]; w = "TOO QUIET" if rm < need / 2 else ("LOUD ENOUGH" if rm >= need else "BETWEEN"); k = float(bg[f][1](15.)); dt = math.atan(rm / need) / k / Q.GYR * 1000; P_ = 2 * math.pi / k / Q.GYR * 1000; OUT[f"T3 {t} {f}"] = dict(need=need, word=w, window=dt, period=P_); say(f"      [{f}] needed {need:.1f}: {w}; the disc would have to be within {dt:.0f} Myr of its turning point, in a cycle of {P_:.0f} Myr ({200 * dt / P_:.0f} % of the time)")
    # ---- T4
    say("\n== T4 one past kick, T = 10 to 1000 Myr =="); W4 = {}; ages = np.arange(.01, 1.001, .01); DD = {f: sum(WT[t] * Dz(B[t], f) for t in TR) for f in FT}
    for f in FT:
        q = np.concatenate([Z_[t, "base"]["c10"] for t in TR]); ic = np.concatenate([np.full(len(Z_[t, "base"]["c10"]), t == "ceph") for t in TR]); sl = lambda R, f=f: (fbv(f, R + .1) - fbv(f, R - .1)) / .2; du, dE = dist_col(q, sl); z0 = np.zeros(len(q)); out = q[:, 0] >= 12
        c = dict(R=q[:, 0], th=q[:, 1], u=q[:, 2], E=q[:, 3] - fbv(f, q[:, 0]), C=np.array([[[a, d], [d, b]] for a, b, d in q[:, 4:7]]), a=q[:, 7] / bg[f][1](q[:, 0]))
        ex = [(np.sin(c["th"]), np.cos(c["th"])), (-np.cos(c["th"]), np.sin(c["th"])), (du * ic, dE * ic), (du * ~ic, dE * ~ic), (z0, q[:, 9] * out), (z0, q[:, 9] * ~out), (z0, (fbv(f, q[:, 0], 3) - fbv(f, q[:, 0], 1)) / .105)]; pr = [5., 2., .07, .06, SO, SI, .06]; no = Q.kick_fit(c, None, bg[f], ex, pr, kick=False); sc = Q.scan_ages(c, bg[f], ex, pr, ages, DD[f]); W4[f], hid = Q.kick_word(sc); wl, hl = Q.kick_word(sc, "word_larger_error"); best = min(sc, key=lambda x: x["chi2"])
        OUT[f"T4 {f}"] = dict(D=DD[f], no_kick=dict(off=no["off"], se=no["se"], chi2=no["chi2"], n=no["n"]), scan=sc, word=W4[f], word_larger_error=wl, hides=hid, hides_larger=hl, cells=[int(ic.sum()), int((~ic).sum())])
        OUT[f"cells {f}"] = dict(R=c["R"].tolist(), th=c["th"].tolist(), u=c["u"].tolist(), E=c["E"].tolist(), C=q[:, 4:7].tolist(), a=c["a"].tolist(), ceph=ic.tolist(), ex=np.array(ex).tolist(), pr=[float(x) for x in pr])
        say(f"  [{f}] {int(ic.sum())} Cepheid and {int((~ic).sum())} giant cells. Without a kick the offset beyond 12 kpc is {no['off']:+.1f} +- {no['se']:.1f}, chi2 {no['chi2']:.0f} for {no['n']} numbers; D / 3 = {DD[f] / 3:.1f}")
        for x in sc:
            if round(x["T"] * 100) in (1, 3, 5, 8, 10, 12, 15, 20, 30, 40, 60, 80, 100): say(f"      kick {x['T'] * 1000:4.0f} Myr ago: offset still needed {x['off']:+5.1f} +- {x['jk']:.1f} (sectors; formal {x['formal']:.1f}), chi2 {x['chi2']:.0f}, {x['chi2_no_offset']:.0f} without an offset: {x['word']}")
        cnt = {w: sum(x["word"] == w for x in sc) for w in ("EXCLUDED", "UNDECIDED", "HIDES IT")}; say(f"      ages excluded / undecided / hiding it: {cnt['EXCLUDED']} / {cnt['UNDECIDED']} / {cnt['HIDES IT']} of {len(sc)}; best fit {best['T'] * 1000:.0f} Myr. T4: {W4[f]}" + (f" (ages {', '.join(f'{1000 * x:.0f}' for x in hid)})" if hid else "") + f"; with the larger of the two errors: {wl}")
    say("\n== LANE WORD ==")
    for f in FT: LW = "STREAMING CANNOT HIDE IT" if W1[f] == "CANNOT HIDE IT" and W4[f] in ("NO KICK FOUND", "ONLY A FRESH KICK") else ("STREAMING COULD HIDE IT" if W1[f] == "COULD HIDE IT" or W4[f] == "A KICK COULD HIDE IT" else "PARTLY"); OUT[f"word {f}"] = LW; say(f"  [{f}] {LW}   (T1 {W1[f]}; T2 {W2[f]}; T3 " + ", ".join(f"{t} {OUT[f'T3 {t} {f}']['word']}" for t in TR) + f"; T4 {W4[f]})")
    say("\n== mutations on the real stars ==")
    for t in TR:
        r = Z_[t, "base"]; pl = {m: [Ez(r["plant"][m], "canonical", q) - Ez(B[t], "canonical", q) for q in (None, ("P", 0.))] for m in (1, 2, 3)}
        for m in (1, 2): check(f"M2 {t}: static {m}-armed streaming of 15 km/s planted: uncorrected excess {pl[m][0]:+.1f}, corrected {pl[m][1]:+.2f} (within 1)", abs(pl[m][1]) < 1)
        say(f"      (three arms, information: {pl[3][0]:+.1f}, {pl[3][1]:+.2f})"); s_ = np.array([x[4:].mean() for x in r["shuffle"]]); check(f"M3 {t}: azimuths shuffled, zone-mean slope {s_.mean():+.2f} +- {s_.std(ddof=1) / math.sqrt(len(s_)):.2f} ({len(s_)} shuffles, one gives +- {s_.std(ddof=1):.1f})", abs(s_.mean()) < 3 * s_.std(ddof=1) / math.sqrt(len(s_))); OUT[f"M {t}"] = dict(plant={str(m): v for m, v in pl.items()}, shuffle=s_.tolist())
    say(f"\nchecks failed: {len(BAD)}{': ' + '; '.join(BAD) if BAD else ''}; {time.time() - t1:.0f} s after loading"); json.dump(OUT, open(os.path.join(HERE_, "ncm1.json"), "w"), indent=1, default=float); open(os.path.join(HERE_, "ncm1.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1 if BAD else 0)
