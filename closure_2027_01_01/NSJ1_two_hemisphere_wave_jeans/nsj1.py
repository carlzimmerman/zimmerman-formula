#!/usr/bin/env python3
"""NSJ1: a wave-aware north + south Jeans estimator (one even potential, per-hemisphere density, dispersion and mean
vertical motion, the advection / breathing term kept, the bending acceleration removed by the hemisphere average),
on MPD6's Gaia DR4 giants (FROZEN_CRITERIA.md, 0b41dfe894).

    python3 -I -B nsj1.py mocks                      calibration + mock families -> nsj1_mocks_SABOTAGE_none.out
    NSJ1_SAB=S1|S2|S3|S5|S6 python3 -I -B nsj1.py mocks      sabotage runs -> nsj1_mocks_SABOTAGE_<S>.out
    python3 -I -B nsj1.py data DATA_DIR              mocks again, K2, then the DR4 measurement -> nsj1.out, nsj1_results.json

Units: kpc, km/s; Phi in km^2/s^2. Self-built; information only; adopts nothing; no gate word moves;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "2"
import sys, json, math, time, importlib.util
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MPD6D = os.path.join(ROOT, "closure_2027_01_01", "MPD6_low_latitude_dr4_jeans")
MPD3D = os.path.join(ROOT, "closure_2027_01_01", "MPD3_own_dr4_jeans_potential_at_400_pc")
MPD5D = os.path.join(ROOT, "closure_2027_01_01", "MPD5_round_reading_at_400_pc")
SAB = os.environ.get("NSJ1_SAB", "")
MODE = sys.argv[1] if len(sys.argv) > 1 else "mocks"
LOG = []
T0 = time.time()


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); sys.modules[name] = m
    s.loader.exec_module(m); return m


M = load("mpd6_mod", os.path.join(MPD6D, "mpd6.py"))      # MPD6 unchanged: tracer, fine_volume, read_rows, pot, truth
K = M.K
M.say = say
M.set_edges(0.025)
BASE = dict(M.BASE)
MINV, MINN = 0.0005, 30
DLNR, HSIG = -1.0 / 2.6, 3.5
OMEGA_B, OMEGA_1 = 161.0, 80.5                              # km/s/kpc
SEG_MIN = {"canonical": 341.6, "alt": 361.1}
FULL_MIN = {"canonical": 376.1, "alt": 397.7}
W21 = (301.8, 6.0)
LINE = 0.10
WSUN0 = 7.8
DEF = dict(deg=4, zfit=0.6, nseg=3, nfull=4, m1deg=3, tilt=True, nglob=6, sglob=4)


# ---------------------------------------------------------------- per-hemisphere moments (page section 2)
def hemi_moments(S, cfg, hemi, w=None, dvz=0.0, raw=False, vscale=1.0):
    E = K.SL_EDGES; nb = len(E) - 1
    a = np.abs(S["R"] - cfg["R0"]) <= cfg["half_width"]
    a &= (S["z"] > 0) if hemi == "north" else (S["z"] < 0)
    iz = np.searchsorted(E, S["az"]) - 1
    a &= (iz >= 0) & (iz < nb)
    W = np.ones(S["N"]) if w is None else w
    dR = S["R"] - cfg["R0"]
    gd = np.exp(dR / cfg["hR_w"]) if cfg["grad_corr"] else np.ones(S["N"])
    gk = np.exp(dR / cfg["h_sigma"]) if cfg["grad_corr"] else np.ones(S["N"])
    Nd = np.bincount(iz[a], weights=(W * gd)[a], minlength=nb)
    k = a & S["kin"]; Wk = W[k]; izk = iz[k]; f = np.sqrt(gk[k]); sg = S["sgn"][k]
    wv = (S["vz"][k] + dvz) * vscale * sg * f; vR = S["vR"][k] * f
    Nk = np.bincount(izk, weights=Wk, minlength=nb)

    def mean(x):
        return np.bincount(izk, weights=Wk * x, minlength=nb) / np.maximum(Nk, 1e-12)
    m1 = mean(wv); m2 = mean(wv ** 2); m4 = mean(wv ** 4)
    err2 = mean(S["evz2"][k] * f ** 2)
    s2 = (m2 - err2) if raw else (m2 - m1 ** 2 - err2)
    if raw:
        m1 = np.zeros_like(m1)
    es2 = np.sqrt(np.maximum(m4 - m2 ** 2, 1e-6) / np.maximum(Nk, 1))
    em1 = np.sqrt(np.maximum(m2 - m1 ** 2, 1e-6) / np.maximum(Nk, 1))
    x = vR * wv; mx = mean(x); mx2 = mean(x ** 2)
    vRw = mx - mean(S["evRvz"][k] * sg * f ** 2)
    evRw = np.sqrt(np.maximum(mx2 - mx ** 2, 1e-6) / np.maximum(Nk, 1))
    return dict(Nd=Nd, Nk=Nk, m1=m1, em1=em1, s2=s2, es2=es2, vRw=vRw, evRw=evRw)


def valid_h(m, V):
    return (V > MINV) & (m["Nd"] >= MINN) & (m["Nk"] >= MINN) & (m["s2"] > 0)


def wpoly(x, y, wt, powers):
    A = np.stack([x ** p for p in powers], 1)
    c = np.linalg.lstsq(A * wt[:, None], y * wt, rcond=None)[0]
    return c, powers


def pev(c, powers, z, der=0):
    out = np.zeros_like(z, dtype=float)
    for ci, p in zip(c, powers):
        if der == 0:
            out += ci * z ** p
        elif p >= 1:
            out += ci * p * z ** (p - 1)
    return out


def tilt_k(mid, ok, m):
    o = ok & (mid <= 0.6 + 1e-9)
    wt = 1 / m["evRw"][o] ** 2
    return float(np.sum(wt * mid[o] * m["vRw"][o]) / np.sum(wt * mid[o] ** 2))


# ---------------------------------------------------------------- estimators (page section 3)
def measure(mN, mS, VN, VS, o=None, sab=""):
    """Returns J1/J2 for Seg and Full, halves, bending nuisance and breathing systematic; None if not evaluable."""
    o = dict(DEF, **(o or {}))
    mid = K.SL_MID
    if sab == "S2":
        VN = np.ones_like(VN); VS = np.ones_like(VS)
    H = {}
    for h, m, V in (("N", mN, VN), ("S", mS, VS)):
        ok = valid_h(m, V)
        if (ok & (mid < 0.4)).sum() < 6 or mid[ok].min() > 0.05 + 1e-9:
            return None
        H[h] = dict(m=m, V=V, ok=ok)
    res = {}
    for q, (a, b) in (("Seg", (0.1, 0.4)), ("Full", (0.0, 0.4))):
        zz = np.linspace(a, b, 401)
        E = {}; m1f = {}; kk = {}
        for h in ("N", "S"):
            m, V, ok = H[h]["m"], H[h]["V"], H[h]["ok"]
            o2 = ok & (mid <= o["zfit"] + 1e-9)
            cs, ps = wpoly(mid[o2], m["s2"][o2], 1 / m["es2"][o2], list(range(0, o["deg"] + 1, 2)))
            if q == "Seg":
                on = ok & (mid >= a - 0.075 - 1e-9) & (mid <= b + 0.075 + 1e-9); pn = list(range(0, o["nseg"] + 1))
            else:
                on = ok & (mid <= b + 0.075 + 1e-9); pn = list(range(0, o["nfull"] + 1))
            cn, _ = wpoly(mid[on], np.log(m["Nd"][on] / V[on]), np.sqrt(m["Nd"][on]), pn)
            om = ok & (mid <= 0.6 + 1e-9)
            cm, pm = wpoly(mid[om], m["m1"][om], 1 / m["em1"][om], list(range(0, o["m1deg"] + 1)))
            s2 = pev(cs, ps, zz); dln = pev(cn, pn, zz, 1); m1 = pev(cm, pm, zz)
            val = -np.trapz(s2 * dln, zz)
            if sab != "S1":
                val -= (s2[-1] - s2[0])
            val -= (m1[-1] ** 2 - m1[0] ** 2) / 2
            k = tilt_k(mid, ok, m); kk[h] = k
            if o["tilt"]:
                val -= k * (DLNR - 1.0 / HSIG) * (b * b - a * a) / 2
            E[h] = float(val); m1f[h] = m1
        m1br = 0.5 * (m1f["N"] + m1f["S"])
        Wb = OMEGA_B * np.trapz(np.abs(m1br), zz); Wb1 = OMEGA_1 * np.trapz(np.abs(m1br), zz)
        J1 = E["N"] if sab == "S5" else 0.5 * (E["N"] + E["S"])
        # J2: one global fit across the plane in signed z
        zc, lnn, wn, s2v, es2v, vb, evb, okn, oks, okv = [], [], [], [], [], [], [], [], [], []
        for h, sgn in (("N", 1.0), ("S", -1.0)):
            m, V, ok = H[h]["m"], H[h]["V"], H[h]["ok"]
            zc.append(sgn * mid[ok]); lnn.append(np.log(m["Nd"][ok] / V[ok])); wn.append(np.sqrt(m["Nd"][ok]))
            s2v.append(m["s2"][ok]); es2v.append(m["es2"][ok]); vb.append(sgn * m["m1"][ok]); evb.append(m["em1"][ok])
        zc = np.concatenate(zc); lnn = np.concatenate(lnn); wn = np.concatenate(wn); s2v = np.concatenate(s2v)
        es2v = np.concatenate(es2v); vb = np.concatenate(vb); evb = np.concatenate(evb)
        g1 = np.abs(zc) <= 0.475 + 1e-9; g2 = np.abs(zc) <= o["zfit"] + 1e-9; g3 = np.abs(zc) <= 0.6 + 1e-9
        cN, pN = wpoly(zc[g1], lnn[g1], wn[g1], list(range(0, o["nglob"] + 1)))
        cS2, pS2 = wpoly(zc[g2], s2v[g2], 1 / es2v[g2], list(range(0, o["sglob"] + 1)))
        cV, pV = wpoly(zc[g3], vb[g3], 1 / evb[g3], list(range(0, o["m1deg"] + 1)))
        side = {}
        for h, sgn in (("N", 1.0), ("S", -1.0)):
            z = sgn * zz                                       # from a to b in height, signed
            s2 = pev(cS2, pS2, z); dln = pev(cN, pN, z, 1); v = pev(cV, pV, z)
            val = -np.trapz(s2 * dln, z)
            if sab != "S1":
                val -= (s2[-1] - s2[0])
            val -= (v[-1] ** 2 - v[0] ** 2) / 2
            if o["tilt"]:
                val -= kk[h] * (DLNR - 1.0 / HSIG) * (b * b - a * a) / 2
            side[h] = float(val)
        vodd = 0.5 * (pev(cV, pV, zz) - pev(cV, pV, -zz))
        Wb2 = OMEGA_B * np.trapz(np.abs(vodd), zz)
        J2 = side["N"] if sab == "S5" else 0.5 * (side["N"] + side["S"])
        res[q] = dict(J1=float(J1), J2=float(J2), EN=E["N"], ES=E["S"], B=0.5 * (E["N"] - E["S"]), Wb=float(Wb),
                      Wb1=float(Wb1), Wb2=float(Wb2), J2N=side["N"], J2S=side["S"], kN=kk["N"], kS=kk["S"])
    return res


def vols(cfg):
    cn = dict(cfg, hemi="north"); cs = dict(cfg, hemi="south")
    return M.fine_volume(cn), M.fine_volume(cs)


def run_measure(S, cfg, VN, VS, w=None, o=None, sab="", dvz=0.0, raw=False):
    mN = hemi_moments(S, cfg, "north", w, dvz, raw); mS = hemi_moments(S, cfg, "south", w, dvz, raw)
    return measure(mN, mS, VN, VS, o, sab)


# ---------------------------------------------------------------- mocks (page section 6)
UNIT_MYR = 977.79


def population(phi400, D, seed, n=2_000_000):
    rng = np.random.default_rng(seed)
    P = M.pot(phi400, D)
    sig = np.array([14.0, 22.0, 40.0]); wts = np.array([0.5, 0.35, 0.15])
    zg = np.linspace(-3.0, 3.0, 60001)
    comp = wts[None, :] * np.exp(-P(np.abs(zg))[:, None] / sig[None, :] ** 2)
    nu = comp.sum(1); cdf = np.cumsum(nu); cdf /= cdf[-1]
    z = np.interp(rng.uniform(size=n), cdf, zg)
    pw = wts[None, :] * np.exp(-P(np.abs(z))[:, None] / sig[None, :] ** 2); pw /= pw.sum(1, keepdims=True)
    c = (rng.uniform(size=n)[:, None] > np.cumsum(pw, 1)).sum(1)
    vz = rng.normal(0, 1, n) * sig[c]
    return z, vz, rng


def evolve(z, v, phi400, D, t_gyr):
    Kp = (phi400 - M.FG * 0.16) / (math.sqrt(0.16 + D * D) - D)
    acc = lambda q: -(Kp * q / np.sqrt(q * q + D * D) + 2 * M.FG * q)
    nst = int(round(t_gyr * 1000)); dt = 1.0 / UNIT_MYR
    z = z.copy(); v = v.copy()
    if nst == 0:
        return z, v
    v += 0.5 * dt * acc(z)
    for i in range(nst):
        z += dt * v
        a = acc(z)
        v += (dt if i < nst - 1 else 0.5 * dt) * a
    return z, v


def observe(zp, vp, cfg, rng, n_target=300_000, sab=""):
    edges = np.arange(-0.86, 0.86 + 1e-9, 0.002); nbin = len(edges) - 1
    ib = np.searchsorted(edges, zp) - 1
    inr = (ib >= 0) & (ib < nbin)
    order = np.argsort(ib[inr], kind="stable"); vs = vp[inr][order]
    cnt = np.bincount(ib[inr], minlength=nbin); start = np.concatenate([[0], np.cumsum(cnt)[:-1]])
    pmax = cnt.max(); dm = cfg["d_max"]
    Rs, zs, vzs = [], [], []; n = 0
    while n < n_target:
        u = rng.uniform(-dm, dm, size=(1_000_000, 3)); r = np.linalg.norm(u, axis=1); s = (r <= dm) & (r > 1e-6)
        u, r = u[s], r[s]
        b = np.degrees(np.arcsin(u[:, 2] / r)); l = np.degrees(np.arctan2(u[:, 1], u[:, 0]))
        x, y, z, _, _, _ = K.galactocentric(l, b, r, 0 * l, 0 * l, 0 * l, cfg)
        R = np.hypot(x, y); a = np.abs(R - cfg["R0"]) <= cfg["half_width"]
        R, z = R[a], z[a]
        jb = np.searchsorted(edges, z) - 1
        jb = np.clip(jb, 0, nbin - 1)
        acc = rng.uniform(size=len(z)) * pmax < cnt[jb]
        R, z, jb = R[acc], z[acc], jb[acc]
        idx = start[jb] + np.floor(rng.uniform(size=len(jb)) * cnt[jb]).astype(np.int64)
        Rs.append(R); zs.append(z); vzs.append(vs[idx]); n += len(z)
    R = np.concatenate(Rs)[:n_target]; z = np.concatenate(zs)[:n_target]; vz = np.concatenate(vzs)[:n_target]
    vR = rng.normal(0, 35.0, len(z))
    if sab == "S3":
        vz, vR = 1.2 * vz, 1.2 * vR
    N = len(z)
    return dict(R=R, z=z, az=np.abs(z), sgn=np.sign(z), vR=vR, vz=vz, vphi=np.full(N, 220.0), evz2=np.zeros(N),
                evRvz=np.zeros(N), kin=np.ones(N, bool), N=N)


def make_mock(phi400, D, seed, cfg, wave=None, sab=""):
    z, v, rng = population(phi400, D, seed)
    if wave is not None:
        kind, amp, t = wave
        if kind == "bend":
            v = v + amp
        elif kind == "breath":
            v = v * amp
        z, v = evolve(z, v, phi400, D, t)
    return observe(z, v, cfg, rng, sab=sab)


def calibrate(cfg, VN, VS):
    best = None
    tA = M.truth(300.0, 0.2, "Seg")
    for t in (0.3, 0.2, 0.1):
        for V0 in range(2, 31, 2):
            S = make_mock(300.0, 0.2, 11, cfg, ("bend", float(V0), t))
            r = run_measure(S, cfg, VN, VS)
            if r is None:
                say(f"   calibration t {t} Gyr, V0 {V0}: not evaluable"); continue
            ratio = abs(r["Seg"]["EN"] - r["Seg"]["ES"]) / tA
            say(f"   calibration t {t} Gyr, V0 {V0:2d} km/s: E_N {r['Seg']['EN']:.1f}, E_S {r['Seg']['ES']:.1f}, "
                f"|E_N - E_S|/truth {ratio:.3f}, J1 {r['Seg']['J1']:.1f} (truth {tA:.1f})")
            if best is None or ratio > best[2]:
                best = (t, float(V0), ratio)
            if ratio >= 0.25:
                say(f"   calibration: first pair reaching 0.25: t_w {t} Gyr, V0 {V0} km/s")
                return t, float(V0), ratio, True
    say(f"   calibration: no pair reaches 0.25; largest ratio {best[2]:.3f} at t_w {best[0]}, V0 {best[1]}")
    return best[0], best[1], best[2], False


def run_mocks(sab=""):
    cfg = dict(BASE); VN, VS = vols(cfg)
    calp = os.path.join(HERE, "nsj1_calibration.json")
    if (sab or MODE == "data") and os.path.exists(calp):
        cal = json.load(open(calp)); t_w, V0 = cal["t_w"], cal["V0"]; say(f"   calibration read: t_w {t_w}, V0 {V0}")
    else:
        t_w, V0, ratio, reached = calibrate(cfg, VN, VS)
        json.dump(dict(t_w=t_w, V0=V0, ratio=ratio, reached=reached), open(calp, "w"), indent=1)
    fam = [("A0", 300.0, 0.2, None), ("B0", 450.0, 0.2, None), ("C0", 380.0, 0.1, None),
           ("Aw", 300.0, 0.2, ("bend", V0, t_w)), ("Bw", 450.0, 0.2, ("bend", V0, t_w)),
           ("Cw", 380.0, 0.1, ("bend", V0, t_w)), ("Ab", 300.0, 0.2, ("breath", 1.10, t_w))]
    seeds = (11, 12, 13, 14, 15)
    if sab in ("S1", "S2", "S3"):
        fam = fam[:3]; seeds = (11,)
    elif sab == "S5":
        fam = fam[3:6]; seeds = (11,)
    elif sab == "S6":
        fam = fam[3:4]; seeds = (11,)
    est = ("J1", "J2")
    res = {}; floor = {(e, q): 0.0 for e in est for q in ("Seg", "Full")}; ok = True; bite = False
    for name, t4, Dm, wave in fam:
        rows = []
        for sd in seeds:
            S = make_mock(t4, Dm, sd, cfg, wave, sab=sab)
            r = run_measure(S, cfg, VN, VS, sab=sab, raw=(sab == "S6"))
            p6 = M.estimate_seg(S, cfg, M.fine_volume(cfg)); p6f = M.estimate_full(S, cfg, M.fine_volume(cfg))
            rows.append((r, None if p6 is None else p6["val"], None if p6f is None else p6f["val"]))
        res[name] = {}
        for q in ("Seg", "Full"):
            t = M.truth(t4, Dm, q)
            for e in est:
                g = np.array([np.nan if r is None else r[q][e] for r, _, _ in rows])
                bias = float(np.nanmean(g) / t - 1) if np.isfinite(g).any() else float("nan")
                good = bool(np.isfinite(bias) and abs(bias) <= LINE); ok &= good
                if np.isfinite(bias):
                    floor[(e, q)] = max(floor[(e, q)], abs(bias))
                if e == "J1" and q == "Seg" and np.isfinite(bias) and abs(bias) > LINE:
                    bite = True
                res[name][f"{e}_{q}"] = dict(truth=t, got=g.tolist(), bias=bias)
                say(f"   {name:2s} {q:4s} {e}: truth {t:.1f}, got {np.round(g, 1).tolist()}, mean bias {bias * 100:+.2f} %"
                    + (f", scatter {np.nanstd(g, ddof=1) / t * 100:.2f} %" if len(g) > 1 else "") + f": {'PASS' if good else 'FAIL'}")
            EN = np.array([np.nan if r is None else r[q]["EN"] for r, _, _ in rows])
            ES = np.array([np.nan if r is None else r[q]["ES"] for r, _, _ in rows])
            Wb = np.array([np.nan if r is None else r[q]["Wb"] for r, _, _ in rows])
            Wb2 = np.array([np.nan if r is None else r[q]["Wb2"] for r, _, _ in rows])
            p6 = np.array([np.nan if (v if q == "Seg" else f) is None else (v if q == "Seg" else f) for _, v, f in rows])
            say(f"        info {q}: north half {np.nanmean(EN) / t * 100 - 100:+.1f} %, south half {np.nanmean(ES) / t * 100 - 100:+.1f} %, "
                f"MPD6 pooled {np.nanmean(p6) / t * 100 - 100:+.1f} %, W_b (J1) {np.nanmean(Wb):.1f}, W_b (J2) {np.nanmean(Wb2):.1f}")
            res[name][f"info_{q}"] = dict(EN=EN.tolist(), ES=ES.tolist(), mpd6=p6.tolist(), Wb=Wb.tolist(), Wb2=Wb2.tolist())
            if name == "Ab" and q == "Seg" and not sab:
                for e, W in (("J1", Wb), ("J2", Wb2)):
                    g = np.array(res[name][f"{e}_Seg"]["got"])
                    err = abs(np.nanmean(g) - t); lim = max(LINE * t, float(np.nanmean(W)))
                    cg = err <= lim; ok &= bool(cg)
                    say(f"   coverage {e}-Seg on Ab: |mean error| {err:.1f} <= max(10 % truth, mean W_b) {lim:.1f}: {'PASS' if cg else 'FAIL'}")
    if "A0" in res and "B0" in res:
        sep = np.nanmean(res["B0"]["J1_Seg"]["got"]) - np.nanmean(res["A0"]["J1_Seg"]["got"])
        sep2 = np.nanmean(res["B0"]["J2_Seg"]["got"]) - np.nanmean(res["A0"]["J2_Seg"]["got"])
        g = sep > 100 and sep2 > 100; ok &= bool(g)
        say(f"   Seg B0 - A0 = {sep:.1f} (J1), {sep2:.1f} (J2) (> 100): {'PASS' if g else 'FAIL'}")
    if sab:
        say(f"SABOTAGE {sab}: J1-Seg beyond 10 % on at least one family: {'BITES' if bite else 'DOES NOT BITE'}")
    say(f"K1 (sabotage {sab or 'none'}): {'PASS' if ok else 'FAIL'}; floor " +
        ", ".join(f"{e}-{q} {floor[(e, q)] * 100:.2f} %" for e in est for q in ("Seg", "Full")))
    return ok, floor, res, dict(t_w=t_w, V0=V0)


# ---------------------------------------------------------------- data
def word_odf(n):
    return ("OUR WAVE-AWARE JEANS MEASUREMENT EXCLUDES THE FLATTENED SHAPE" if n >= 3 else
            "OUR WAVE-AWARE JEANS MEASUREMENT ALLOWS THE FLATTENED SHAPE" if n < 2 else "CANNOT TELL")


def word_set(ns):
    a = np.abs(np.array(ns))
    return "EXCLUDES" if a.min() >= 3 else ("ALLOWS" if a.min() < 2 else "CANNOT TELL")


def short(w):
    return "EXCLUDES" if "EXCLUDES" in w else ("ALLOWS" if "ALLOWS" in w else w)


def models():
    mj = json.load(open(os.path.join(MPD3D, "mpd3_models.json")))
    m5 = json.load(open(os.path.join(MPD5D, "mpd5_results.json")))
    bar = mj["baryons alone"]
    out = {"baryons": {k: dict(Seg=v["seg"], Full=v["phi04"]) for k, v in bar.items()}}
    for foot in ("canonical", "alt"):
        out[f"RMv_{foot}"] = {}
        for e in m5["RMv"][foot]:
            k = "|".join(e["key"]); sh = e["Phi400"] - bar[k]["phi04"]
            out[f"RMv_{foot}"][k] = dict(Full=e["Phi400"], Seg=bar[k]["seg"] + 15 / 16 * sh, share=sh, segb=bar[k]["seg"])
    for hm in m5["H"]:
        out[f"halo_{hm}"] = {}
        for e in m5["H"][hm]:
            k = "|".join(e["key"]); sh = e["Phi400"] - bar[k]["phi04"]
            out[f"halo_{hm}"][k] = dict(Full=e["Phi400"], Seg=bar[k]["seg"] + 15 / 16 * sh, share=sh, segb=bar[k]["seg"])
    return out


def run_data(data, floor):
    T, k2, n0 = M.read_rows(data)
    say(f"K2 (MPD6's rows and hashes): {'PASS' if k2 else 'FAIL'}")
    if not k2:
        return dict(word="NOT EVALUABLE", K2=False)
    prepared = {}

    def S_of(cfg, verbose=False):
        key = (cfg["bias_mult"], cfg["b_min"], cfg["m0_lo"], cfg["m0_hi"], cfg["zsun"], cfg["ext_scale"], cfg["a_cap"], cfg["d_max"])
        if key not in prepared:
            prepared[key] = M.tracer(T, cfg, verbose)
        return prepared[key]

    base = dict(BASE)
    S0 = S_of(base, True); VN, VS = vols(base)
    mN = hemi_moments(S0, base, "north"); mS = hemi_moments(S0, base, "south")
    say(f"   tracer stars {S0['N']}, with single-star RVs {int(S0['kin'].sum())}")
    say("      slice  | north: N, kin, m1, sigma, ok | south: N, kin, m1, sigma, ok | m1_br, m1_bend")
    okN = valid_h(mN, VN); okS = valid_h(mS, VS)
    for i, zm in enumerate(K.SL_MID):
        say(f"      {zm:.4f} | {mN['Nd'][i]:7.0f} {mN['Nk'][i]:7.0f} {mN['m1'][i]:+6.2f}+-{mN['em1'][i]:.2f} {math.sqrt(max(mN['s2'][i], 0)):5.1f} {'ok' if okN[i] else '- '} | "
            f"{mS['Nd'][i]:7.0f} {mS['Nk'][i]:7.0f} {mS['m1'][i]:+6.2f}+-{mS['em1'][i]:.2f} {math.sqrt(max(mS['s2'][i], 0)):5.1f} {'ok' if okS[i] else '- '} | "
            f"{0.5 * (mN['m1'][i] + mS['m1'][i]):+6.2f} {0.5 * (mN['m1'][i] - mS['m1'][i]):+6.2f}")
    r0 = measure(mN, mS, VN, VS)
    if r0 is None:
        say("NOT EVALUABLE (page section 2)"); return dict(word="NOT EVALUABLE", K2=True)
    for q in ("Seg", "Full"):
        r = r0[q]
        say(f"   base {q}: J1 {r['J1']:.1f} (E_N {r['EN']:.1f}, E_S {r['ES']:.1f}, bending nuisance B {r['B']:+.1f}); "
            f"J2 {r['J2']:.1f} (sides {r['J2N']:.1f} / {r['J2S']:.1f}); W_b {r['Wb']:.1f} (J1), {r['Wb2']:.1f} (J2); "
            f"with omega 80.5: {r['Wb1']:.1f}; tilt k N {r['kN']:.1f} S {r['kS']:.1f}")
    # bootstrap
    rng = np.random.default_rng(1); bs = {(e, q): [] for e in ("J1", "J2") for q in ("Seg", "Full")}
    for i in range(200):
        w = np.bincount(rng.integers(0, S0["N"], S0["N"]), minlength=S0["N"]).astype(float)
        r = run_measure(S0, base, VN, VS, w=w)
        if r is not None:
            for (e, q) in bs:
                bs[(e, q)].append(r[q][e])
    stat = {k: float(np.std(v, ddof=1)) for k, v in bs.items()}
    say(f"   bootstrap {len(bs[('J1', 'Seg')])} of 200 evaluable; stat " + ", ".join(f"{e}-{q} {stat[(e, q)]:.1f}" for (e, q) in stat))

    def var(**kv):
        c = dict(base); c.update(kv); return c
    SYS = [("a parallax bias x0 / x2", [(var(bias_mult=0.0), {}, 0.0), (var(bias_mult=2.0), {}, 0.0)]),
           ("b |b| >= 5", [(var(b_min=5.0), {}, 0.0)]),
           ("c M0 [-1,0] / [0,1]", [(var(m0_hi=0.0), {}, 0.0), (var(m0_lo=0.0), {}, 0.0)]),
           ("d z_sun 0 / 27 pc", [(var(zsun=0.0), {}, 0.0), (var(zsun=0.027), {}, 0.0)]),
           ("e fit forms (s2 6, ln nu -1, m1 1, m1 5)", [(base, dict(deg=6, sglob=6), 0.0), (base, dict(nseg=2, nfull=3, nglob=5), 0.0),
                                                         (base, dict(m1deg=1), 0.0), (base, dict(m1deg=5), 0.0)]),
           ("f s2 fit to 0.5 / 0.7", [(base, dict(zfit=0.5), 0.0), (base, dict(zfit=0.7), 0.0)]),
           ("g tilt off", [(base, dict(tilt=False), 0.0)]),
           ("h2 W_sun 6.8 / 8.8", [(base, {}, -1.0), (base, {}, +1.0)]),
           ("i half-width 0.3", [(var(half_width=0.3), {}, 0.0)]),
           ("j extinction x0.8 / x1.2", [(var(ext_scale=0.8), {}, 0.0), (var(ext_scale=1.2), {}, 0.0)]),
           ("k cap A <= 1.5", [(var(a_cap=1.5), {}, 0.0)]),
           ("l d <= 0.6 kpc", [(var(d_max=0.6), {}, 0.0)]),
           ("m 50-pc slices", [(var(width=0.05), {}, 0.0)])]
    sysv = {(e, q): {} for e in ("J1", "J2") for q in ("Seg", "Full")}; sysvals = {}
    for name, items in SYS:
        vals = []
        for c, kw, dvz in items:
            if c["width"] != 0.025:
                M.set_edges(c["width"])
            vn, vs_ = vols(c)
            r = run_measure(S_of(c), c, vn, vs_, o=kw, dvz=dvz)
            if c["width"] != 0.025:
                M.set_edges(0.025)
            vals.append(r)
        sysvals[name] = [None if r is None else {q: {e: r[q][e] for e in ("J1", "J2")} for q in ("Seg", "Full")} for r in vals]
        for (e, q) in sysv:
            sh = [abs(r[q][e] - r0[q][e]) for r in vals if r is not None]
            sysv[(e, q)][name] = max(sh) if sh else None
        say(f"   sys {name:42s}: " + " / ".join("NOT EVALUABLE" if r is None else
            f"J1 {r['Seg']['J1']:.1f} J2 {r['Seg']['J2']:.1f} (Full {r['Full']['J1']:.1f}, {r['Full']['J2']:.1f})" for r in vals))
    for q in ("Seg", "Full"):
        sysv[("J1", q)]["h breathing W_b"] = r0[q]["Wb"]; sysv[("J2", q)]["h breathing W_b"] = r0[q]["Wb2"]
    out = dict(K2=k2, rows=n0, N=S0["N"], base=r0, stat={f"{e}_{q}": v for (e, q), v in stat.items()},
               sysvals=sysvals, est={})
    MOD = models()
    for q in ("Seg", "Full"):
        for e in ("J1", "J2"):
            val = r0[q][e]; fl = floor[(e, q)] * val
            tot = math.sqrt(stat[(e, q)] ** 2 + sum(v ** 2 for v in sysv[(e, q)].values() if v is not None) + fl ** 2)
            say(f"\n{e}-{q} = {val:.1f} +- {stat[(e, q)]:.1f} (stat) +- {tot:.1f} (total) km^2/s^2")
            say("   shifts: " + ", ".join(f"{k.split(' ')[0]} {v:.1f}" for k, v in sysv[(e, q)].items() if v is not None) + f", floor {fl:.1f}")
            o = dict(val=val, stat=stat[(e, q)], sys=sysv[(e, q)], floor=fl, total=tot, words={})
            MIN = SEG_MIN if q == "Seg" else FULL_MIN
            for foot in ("canonical", "alt"):
                n = (MIN[foot] - val) / tot
                o["words"][f"ODF1_{foot}"] = dict(n=n, word=word_odf(n), model=MIN[foot])
                say(f"   ODF1 {foot}: smallest {MIN[foot]} -> n = {n:+.2f} (stat only {(MIN[foot] - val) / stat[(e, q)]:+.1f}): {word_odf(n)}")
            for mk in [k for k in MOD if k != "baryons"] + ["halo_all"]:
                if mk == "halo_all":
                    ns = [(MOD[h][c][q] - val) / tot for h in MOD if h.startswith("halo_") for c in MOD[h]]
                    keys = [f"{h}:{c}" for h in MOD if h.startswith("halo_") for c in MOD[h]]
                else:
                    ns = [(MOD[mk][c][q] - val) / tot for c in MOD[mk]]; keys = list(MOD[mk])
                ns = np.array(ns); wd = word_set(ns)
                heavy = [keys[i] for i in np.where(ns >= 3)[0]]; light = [keys[i] for i in np.where(ns <= -3)[0]]
                allowed = [keys[i] for i in np.where(np.abs(ns) < 2)[0]]
                im = int(np.argmin(np.abs(ns)))
                o["words"][mk] = dict(word=wd, n_min_abs=float(ns[im]), at=keys[im], too_heavy=heavy, too_light=light,
                                      allowed=allowed, n_all=ns.tolist())
                if mk.startswith("RMv") or mk == "halo_all":
                    say(f"   {mk}: most generous {keys[im]} n = {ns[im]:+.2f}; allowed {len(allowed)}, too heavy {len(heavy)}, "
                        f"too light {len(light)} of {len(ns)}: {wd}")
                    if mk.startswith("RMv"):
                        say(f"      allowed counts: {allowed}")
                if q == "Seg" and mk.startswith("RMv"):
                    for fac in (1.0, 0.8):
                        nsf = [(MOD[mk][c]["segb"] + fac * MOD[mk][c]["share"] - val) / tot for c in MOD[mk]]
                        say(f"      check: share x {fac}: word {word_set(nsf)} (min |n| {min(abs(x) for x in nsf):.2f})")
            nb = [(MOD["baryons"][c][q] - val) / tot for c in MOD["baryons"]]
            say(f"   baryons alone: n from {min(nb):+.2f} to {max(nb):+.2f}; allowed on {sum(abs(x) < 2 for x in nb)} of 25")
            out["est"][f"{e}_{q}"] = o
    # headline rule
    head = {}
    for mk in ("ODF1_canonical", "ODF1_alt", "RMv_canonical", "RMv_alt", "halo_all"):
        w1 = short(out["est"]["J1_Seg"]["words"][mk]["word"]); w2 = short(out["est"]["J2_Seg"]["words"][mk]["word"])
        head[mk] = w1 if w1 == w2 else "CANNOT TELL (split)"
        w1f = short(out["est"]["J1_Full"]["words"][mk]["word"]); w2f = short(out["est"]["J2_Full"]["words"][mk]["word"])
        say(f"HEADLINE {mk}: {head[mk]} (J1-Seg {w1}, J2-Seg {w2}); Full: J1 {w1f}, J2 {w2f}")
    out["headline"] = head
    say("\nInformation:")
    for e in ("J1", "J2"):
        s = out["est"][f"{e}_Full"]
        say(f"   {e}-Full against Widmark+2021 {W21[0]} +- {W21[1]}: {(s['val'] - W21[0]) / math.hypot(s['total'], W21[1]):+.2f} sigma (combined)")
    say(f"   MPD6 pooled base 242.5 (Seg), halves 270.8 / 205.5; here E_N {r0['Seg']['EN']:.1f}, E_S {r0['Seg']['ES']:.1f}")
    return out


if __name__ == "__main__":
    say(f"NSJ1; frozen page 0b41dfe894; sabotage {SAB or 'none'}; mode {MODE}")
    ok, floor, mres, cal = run_mocks(SAB)
    if MODE == "mocks":
        open(os.path.join(HERE, f"nsj1_mocks_SABOTAGE_{SAB or 'none'}.out"), "w").write("\n".join(LOG) + "\n")
    elif MODE == "data":
        if SAB or not ok:
            say("mocks failed or a sabotage is set: the data are not read")
            open(os.path.join(HERE, "nsj1.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1)
        R = run_data(sys.argv[2], floor)
        R["mock_floor_frac"] = {f"{e}_{q}": v for (e, q), v in floor.items()}; R["mocks"] = mres; R["calibration"] = cal
        say(f"run time {time.time() - T0:.0f} s")
        json.dump(R, open(os.path.join(HERE, "nsj1_results.json"), "w"), indent=1, default=float)
        open(os.path.join(HERE, "nsj1.out"), "w").write("\n".join(LOG) + "\n")
    say(f"run time {time.time() - T0:.0f} s")
