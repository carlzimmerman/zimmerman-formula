#!/usr/bin/env python3
"""MPD6: our own vertical Jeans measurement of Phi(R0, 0.4) - Phi(R0, 0.1) (scored) and Phi(R0, 0.4) - Phi(R0, 0)
(second line) from a Gaia DR4 sample made for the first 400 pc (FROZEN_CRITERIA.md, 6f70399c8e).

    python3 -I -B mpd6.py mocks                  K1 (families A, B, C, Ad; five seeds) -> mpd6_mocks_SABOTAGE_none.out
    MPD6_SAB=S1|S2|S3|S4 python3 -I -B mpd6.py mocks     sabotage runs -> mpd6_mocks_SABOTAGE_<S>.out
    python3 -I -B mpd6.py data DATA_DIR          K1 again, K2, then the DR4 measurement -> mpd6.out, mpd6_results.json

Units: kpc, km/s; Phi in km^2/s^2. Self-built; information only; adopts nothing; no gate word moves;
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "2"
import sys, json, math, time, hashlib, importlib.util, re
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
KZD = os.path.join(ROOT, "closure_2026_12_02", "KZD1_vertical_force_self_built")
MPD3 = os.path.join(ROOT, "closure_2027_01_01", "MPD3_own_dr4_jeans_potential_at_400_pc")
SAB = os.environ.get("MPD6_SAB", "")
MODE = sys.argv[1] if len(sys.argv) > 1 else "mocks"
LOG = []
T0 = time.time()


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); sys.modules[name] = m
    s.loader.exec_module(m); return m


sys.path.insert(0, KZD)
K = load("kzd1_core", os.path.join(KZD, "kzd1_core.py"))


def set_edges(width):
    K.SL_EDGES = np.round(np.arange(0.0, 0.8 + 1e-9, width), 4)
    K.SL_MID = 0.5 * (K.SL_EDGES[1:] + K.SL_EDGES[:-1])


set_edges(0.025)
MIN_VOL, MIN_N = 0.001, 30
DLNR, HSIG = -1.0 / 2.6, 3.5
FG = 2 * math.pi * 4.30091e-6 * 0.01e9                      # 2 pi G x 0.01 Msun/pc^3 in km^2/s^2/kpc^2
SEG_MIN = {"canonical": 341.6, "alt": 361.1}
FULL_MIN = {"canonical": 376.1, "alt": 397.7}
W21 = (301.8, 6.0)
MPD3_SEG = (236.7, 13.7, 76.4)
LINE = 0.10

BASE = dict(K.BASE_CFG)
BASE.update(b_min=0.0, d_max=0.8, M_lo=-50.0, M_hi=50.0, half_width=0.5, hemi="both", zsun=0.0208, bias_mult=1.0)
BASE.update(m0_lo=-1.0, m0_hi=1.0, a_cap=2.5, ext_scale=1.0, width=0.025)


# ---------------------------------------------------------------- estimators (page section 3)
def moments(S, cfg, w=None):
    return K.slice_moments(S, cfg["R0"], cfg, w)


def valid(Nd, Nk, vz2, V):
    return (V > MIN_VOL) & (Nd >= MIN_N) & (Nk >= MIN_N) & (vz2 > 0)


def _common(S, cfg, V, w, sab):
    Nd, Nk, vz2, evz2, vRvz, evRvz = moments(S, cfg, w)
    MID = K.SL_MID
    ok = valid(Nd, Nk, vz2, V)
    if (ok & (MID < 0.4)).sum() < 6 or MID[ok].min() > 0.05 + 1e-9:
        return None
    Vu = np.ones_like(V) if sab == "S2" else V
    return Nd, Nk, vz2, evz2, vRvz, evRvz, MID, ok, Vu


def s2fit(MID, ok, vz2, evz2, deg, zfit):
    o2 = ok & (MID <= zfit + 1e-9)
    A = np.stack([MID[o2] ** (2 * k) for k in range(deg // 2 + 1)], 1)
    c = np.linalg.lstsq(A / evz2[o2, None], vz2[o2] / evz2[o2], rcond=None)[0]
    return (lambda z: sum(c[k] * z ** (2 * k) for k in range(len(c)))), o2


def tiltk(MID, o2, vRvz, evRvz):
    wt = 1 / evRvz[o2] ** 2
    return float(np.sum(wt * MID[o2] * vRvz[o2]) / np.sum(wt * MID[o2] ** 2))


def estimate_seg(S, cfg, V, w=None, deg=4, zfit=0.6, ndeg=3, tilt=True, sab=""):
    c = _common(S, cfg, V, w, sab)
    if c is None:
        return None
    Nd, Nk, vz2, evz2, vRvz, evRvz, MID, ok, Vu = c
    a, b = 0.1, 0.4
    s2, o2 = s2fit(MID, ok, vz2, evz2, deg, zfit)
    on = ok & (MID >= a - 0.075 - 1e-9) & (MID <= b + 0.075 + 1e-9)
    cn = np.polyfit(MID[on], np.log(Nd[on] / Vu[on]), ndeg, w=np.sqrt(Nd[on]))
    zz = np.linspace(a, b, 301); dln = np.polyval(np.polyder(cn), zz)
    seg = -np.trapz(s2(zz) * dln, zz)
    if sab != "S1":
        seg -= (s2(b) - s2(a))
    k = tiltk(MID, o2, vRvz, evRvz)
    if tilt:
        seg -= k * (DLNR - 1.0 / HSIG) * (b * b - a * a) / 2
    return dict(val=float(seg), k=k, s2_01=float(s2(a)), s2_04=float(s2(b)))


def estimate_full(S, cfg, V, w=None, deg=4, zfit=0.6, ndeg=6, tilt=True, sab=""):
    c = _common(S, cfg, V, w, sab)
    if c is None:
        return None
    Nd, Nk, vz2, evz2, vRvz, evRvz, MID, ok, Vu = c
    a, b = 0.0, 0.4
    s2, o2 = s2fit(MID, ok, vz2, evz2, deg, zfit)
    on = ok & (MID <= b + 0.075 + 1e-9)
    X = np.stack([MID[on] ** (2 * k) for k in range(ndeg // 2 + 1)], 1); sw = np.sqrt(Nd[on])
    cn = np.linalg.lstsq(X * sw[:, None], np.log(Nd[on] / Vu[on]) * sw, rcond=None)[0]
    zz = np.linspace(a, b, 401)
    dln = sum(2 * k * cn[k] * zz ** (2 * k - 1) for k in range(1, len(cn)))
    val = -np.trapz(s2(zz) * dln, zz)
    if sab != "S1":
        val -= (s2(b) - s2(a))
    k = tiltk(MID, o2, vRvz, evRvz)
    if tilt:
        val -= k * (DLNR - 1.0 / HSIG) * (b * b - a * a) / 2
    return dict(val=float(val), k=k)


EST = {"Seg": estimate_seg, "Full": estimate_full}


# ---------------------------------------------------------------- volume (MPD3's D1, this lane's cuts)
_FV = {}


def fine_volume(cfg, n=1_000_000, seed=5):
    E = K.SL_EDGES; MID = K.SL_MID
    key = (cfg["R0"], cfg["zsun"], cfg["b_min"], cfg["d_max"], cfg["half_width"], cfg["hemi"], tuple(E))
    if key in _FV:
        return _FV[key]
    rng = np.random.default_rng(seed); V = np.zeros(len(MID)); dm = cfg["d_max"]
    for i in range(len(MID)):
        for sg in (1.0, -1.0):
            lo, hi = (E[i], E[i + 1]) if sg > 0 else (-E[i + 1], -E[i])
            zl, zh = lo - cfg["zsun"] - 0.01, hi - cfg["zsun"] + 0.01
            if zl > dm or zh < -dm:
                continue
            zl, zh = max(zl, -dm), min(zh, dm)
            rmax = dm
            x = rng.uniform(-rmax, rmax, n); y = rng.uniform(-rmax, rmax, n); zz = rng.uniform(zl, zh, n)
            d = np.sqrt(x * x + y * y + zz * zz); b = np.degrees(np.arcsin(zz / np.maximum(d, 1e-12)))
            l = np.degrees(np.arctan2(y, x))
            X = K.galactocentric(l, b, d, 0 * l, 0 * l, 0 * l, cfg)
            R = np.hypot(X[0], X[1]); zg = X[2]
            k = (d <= dm) & (np.abs(b) >= cfg["b_min"]) & (np.abs(R - cfg["R0"]) <= cfg["half_width"]) & (zg >= lo) & (zg < hi)
            if cfg["hemi"] == "north": k &= zg > 0
            elif cfg["hemi"] == "south": k &= zg < 0
            V[i] += k.mean() * (2 * rmax) ** 2 * (zh - zl)
    _FV[key] = V
    return V


# ---------------------------------------------------------------- mocks (page section 6)
def pot(phi400, D):
    Kp = (phi400 - FG * 0.16) / (math.sqrt(0.16 + D * D) - D)
    return lambda z: Kp * (np.sqrt(z * z + D * D) - D) + FG * z * z


def truth(phi400, D, est):
    P = pot(phi400, D)
    return float(P(0.4) - P(0.1)) if est == "Seg" else float(P(0.4))


def dust_A(l, b, d, zsun, a0=1.5, hd=0.1, nstep=60):
    s = np.linspace(0, 1, nstep)[None, :] * d[:, None]
    zz = zsun + s * np.sin(np.radians(b))[:, None]
    f = a0 * np.exp(-np.abs(zz) / hd)
    return np.trapz(f, s, axis=1)


def mock(phi400, cfg, n_target=300_000, seed=11, D=0.2, dust=False, sab=""):
    Phi = pot(phi400, D)
    sig = np.array([14.0, 22.0, 40.0]); wts = np.array([0.5, 0.35, 0.15])
    rng = np.random.default_rng(seed); dm = cfg["d_max"]
    keep = {"R": [], "z": []}; n = 0
    while n < n_target:
        u = rng.uniform(-dm, dm, size=(1_000_000, 3)); r = np.linalg.norm(u, axis=1); s = (r <= dm) & (r > 1e-6)
        u, r = u[s], r[s]
        b = np.degrees(np.arcsin(u[:, 2] / r)); l = np.degrees(np.arctan2(u[:, 1], u[:, 0]))
        x, y, z, _, _, _ = K.galactocentric(l, b, r, 0 * l, 0 * l, 0 * l, cfg)
        R = np.hypot(x, y); a = np.abs(R - cfg["R0"]) <= cfg["half_width"]
        R, z, l, b, r = R[a], z[a], l[a], b[a], r[a]
        p = (wts[None, :] * np.exp(-Phi(np.abs(z))[:, None] / sig[None, :] ** 2)).sum(1) / wts.sum()
        acc = rng.uniform(size=len(p)) < p
        R, z, l, b, r = R[acc], z[acc], l[acc], b[acc], r[acc]
        if dust:
            A = dust_A(l, b, r, cfg["zsun"])
            comp = rng.uniform(size=len(A)) < 0.6
            M0 = np.where(comp, rng.normal(0.45, 0.2, len(A)), rng.uniform(-2.0, 4.5, len(A)))
            q = (M0 + A <= 4.0) & (M0 + A >= -1.5)
            Aest = np.zeros_like(A) if sab == "S4" else A + rng.normal(0, 0.15, len(A))
            M0e = M0 + A - Aest
            t = q & (M0e >= -1.0) & (M0e <= 1.0) & (Aest <= 2.5)
            R, z = R[t], z[t]
        keep["R"].append(R); keep["z"].append(z); n += len(z)
    R = np.concatenate(keep["R"])[:n_target]; z = np.concatenate(keep["z"])[:n_target]
    pw = wts[None, :] * np.exp(-Phi(np.abs(z))[:, None] / sig[None, :] ** 2); pw /= pw.sum(1, keepdims=True)
    c = (rng.uniform(size=len(z))[:, None] > np.cumsum(pw, 1)).sum(1)
    vz = rng.normal(0, 1, len(z)) * sig[c]; vR = rng.normal(0, 35.0, len(z))
    if sab == "S3":
        vz, vR = 1.2 * vz, 1.2 * vR
    N = len(z)
    return dict(R=R, z=z, az=np.abs(z), sgn=np.sign(z), vR=vR, vz=vz, vphi=np.full(N, 220.0), evz2=np.zeros(N),
                evRvz=np.zeros(N), kin=np.ones(N, bool), N=N)


FAM = (("A", 300.0, 0.2, False), ("B", 450.0, 0.2, False), ("C", 380.0, 0.1, False), ("Ad", 300.0, 0.2, True))


def run_mocks(sab=""):
    cfg = dict(BASE); V = fine_volume(cfg)
    seeds = (11,) if sab else (11, 12, 13, 14, 15)
    fams = FAM if sab in ("", "S4") else FAM[:3]
    if sab == "S4":
        fams = FAM[3:]
    res = {e: {} for e in EST}; floor = {e: 0.0 for e in EST}; ok = True
    for name, t4, Dm, dust in fams:
        vals = {e: [] for e in EST}
        for sd in seeds:
            S = mock(t4, cfg, D=Dm, seed=sd, dust=dust, sab=sab)
            for e, f in EST.items():
                r = f(S, cfg, V, sab=sab); vals[e].append(np.nan if r is None else r["val"])
        for e in EST:
            t = truth(t4, Dm, e); r = np.array(vals[e]); bias = float(np.nanmean(r) / t - 1) if np.isfinite(r).any() else float("nan")
            g = bool(np.isfinite(bias) and abs(bias) <= LINE); ok &= g
            if np.isfinite(bias):
                floor[e] = max(floor[e], abs(bias))
            res[e][name] = dict(truth=t, got=r.tolist(), bias=bias)
            say(f"   {e:4s} mock {name:2s}: truth {t:.1f}, got {np.round(r, 1).tolist()}, mean bias {bias * 100:+.2f} %"
                + (f", scatter {np.nanstd(r, ddof=1) / t * 100:.2f} %" if len(r) > 1 else "") + f": {'PASS' if g else 'FAIL'}")
    if "A" in res["Seg"] and "B" in res["Seg"]:
        sep = np.nanmean(res["Seg"]["B"]["got"]) - np.nanmean(res["Seg"]["A"]["got"])
        g = sep > 100; ok &= bool(g); say(f"   Seg B - A = {sep:.1f} (> 100): {'PASS' if g else 'FAIL'}")
    say(f"K1 (sabotage {sab or 'none'}): {'PASS' if ok else 'FAIL'}; floor Seg {floor['Seg'] * 100:.2f} %, Full {floor['Full'] * 100:.2f} %")
    return ok, floor, res


# ---------------------------------------------------------------- data
COLS_NUM = ["source_id", "ra", "dec", "l", "b", "parallax", "parallax_error", "tentative_parallax_bias", "pmra", "pmdec",
            "pmra_error", "pmdec_error", "pmra_pmdec_corr", "parallax_pmra_corr", "parallax_pmdec_corr", "phot_g_mean_mag",
            "bp_rp", "ag", "ebpminrp", "ruwe", "radial_velocity", "radial_velocity_error", "rv_renormalised_gof",
            "rv_chisq_pvalue", "rv_nb_stat_transits_robust"]


def read_rows(data):
    import pandas as pd
    log = open(os.path.join(HERE, "mpd6_fetch.log")).read()
    want = {f: h for h, f in re.findall(r"range \d\d: OK rows \d+ = COUNT \d+; sha256 ([0-9a-f]{64}); file (\S+);", log)}
    tot = re.findall(r"TOTAL rows on disk (\d+); total COUNT (-?\d+); (MATCH|MISMATCH)", log)
    bad = 0; frames = []
    for f, h in sorted(want.items()):
        raw = open(os.path.join(data, f), "rb").read(); bad += hashlib.sha256(raw).hexdigest() != h
        frames.append(pd.read_csv(os.path.join(data, f), dtype={"radial_velocity_origin": str, "extinction_origin": str}))
    df = pd.concat(frames, ignore_index=True); n0 = len(df); ndup = int(df["source_id"].duplicated().sum())
    k2 = (len(want) == 24) and bad == 0 and ndup == 0 and bool(tot) and tot[-1][2] == "MATCH" and int(tot[-1][0]) == n0
    say(f"K2 rows: {len(want)} range files, {bad} hash mismatches, {n0} rows, {ndup} duplicate source_id, "
        f"total COUNT {tot[-1][1] if tot else '?'}: {'PASS' if k2 else 'FAIL'}")
    T = {c: df[c].to_numpy(dtype=float) for c in COLS_NUM if c != "source_id"}
    T["source_id"] = df["source_id"].to_numpy(dtype=np.int64)
    T["radial_velocity_origin"] = df["radial_velocity_origin"].fillna("").to_numpy(dtype=str)
    return T, k2, n0


def tracer(T, cfg, verbose=False):
    w = T["parallax"] - cfg["bias_mult"] * np.nan_to_num(T["tentative_parallax_bias"])
    good = (w > 0) & np.isfinite(T["ag"]) & np.isfinite(T["ebpminrp"])
    A = cfg["ext_scale"] * T["ag"]; E = cfg["ext_scale"] * T["ebpminrp"]
    with np.errstate(all="ignore"):
        d = 1.0 / w; M0 = T["phot_g_mean_mag"] + 5 * np.log10(w) - 10 - A
    base = good & (d <= cfg["d_max"]) & (M0 >= cfg["m0_lo"]) & (M0 <= cfg["m0_hi"]) & (T["bp_rp"] - E >= 0.9) & \
        (T["ruwe"] < 1.4) & (T["parallax"] / T["parallax_error"] >= 10)
    m = base & (A <= cfg["a_cap"])
    if verbose:
        say(f"   rows with null ag/ebpminrp dropped: {int((~(np.isfinite(T['ag']) & np.isfinite(T['ebpminrp']))).sum())}; "
            f"tracer before the cap {int(base.sum())}, dropped by A > {cfg['a_cap']}: {int((base & ~m).sum())} "
            f"({(base & ~m).sum() / max(base.sum(), 1) * 100:.2f} %); tracer {int(m.sum())}")
    sub = {k: v[m] for k, v in T.items()}
    kc = dict(cfg); kc.update(M_lo=-50.0, M_hi=50.0, dered=False)
    return K.prepare(sub, kc)


def word(n):
    return ("OUR LOW-LATITUDE JEANS MEASUREMENT EXCLUDES THE FLATTENED SHAPE" if n > 3 else
            "OUR LOW-LATITUDE JEANS MEASUREMENT ALLOWS THE FLATTENED SHAPE" if n < 2 else "CANNOT TELL")


def run_data(data, floor):
    T, k2, n0 = read_rows(data)
    if not k2:
        say("K2 FAILS: NOT EVALUABLE"); return dict(word="NOT EVALUABLE", K2=False)
    prepared = {}

    def S_of(cfg, verbose=False):
        key = (cfg["bias_mult"], cfg["b_min"], cfg["m0_lo"], cfg["m0_hi"], cfg["zsun"], cfg["ext_scale"], cfg["a_cap"], cfg["d_max"])
        if key not in prepared:
            prepared[key] = tracer(T, cfg, verbose)
        return prepared[key]

    base = dict(BASE)
    S0 = S_of(base, True); V0 = fine_volume(base)
    Nd, Nk, vz2, evz2, vRvz, evRvz = moments(S0, base)
    say(f"   tracer stars in the sample {S0['N']}, with single-star RVs {int(S0['kin'].sum())}")
    for i, zm in enumerate(K.SL_MID):
        say(f"      slice {zm:.4f}: N {Nd[i]:8.0f} kin {Nk[i]:8.0f} V {V0[i]:.4f} <vz2>^0.5 {math.sqrt(max(vz2[i], 0)):5.1f} "
            f"{'ok' if valid(Nd, Nk, vz2, V0)[i] else '-'}")
    out = dict(K2=k2, rows=n0, N=S0["N"], est={})
    for e, f in EST.items():
        e0 = f(S0, base, V0)
        if e0 is None:
            say(f"{e}: NOT EVALUABLE (page section 3)"); out["est"][e] = dict(word="NOT EVALUABLE"); continue
        say(f"\n{e}: base {e0['val']:.1f} km^2/s^2" + (f" (<v_z^2>^0.5 at 0.1 / 0.4 kpc {math.sqrt(e0['s2_01']):.1f} / {math.sqrt(e0['s2_04']):.1f}; tilt k {e0['k']:.1f})" if e == "Seg" else f" (tilt k {e0['k']:.1f})"))
        rng = np.random.default_rng(1); bs = []
        for i in range(200):
            w = np.bincount(rng.integers(0, S0["N"], S0["N"]), minlength=S0["N"]).astype(float)
            r = f(S0, base, V0, w=w)
            if r is not None:
                bs.append(r["val"])
        stat = float(np.std(bs, ddof=1)); say(f"   bootstrap {len(bs)} of 200 evaluable, stat {stat:.1f}")

        def var(**kv):
            c = dict(base); c.update(kv); return c
        alt_form = dict(ndeg=2) if e == "Seg" else dict(ndeg=4)
        SYS = [("a parallax bias x0 / x2", [(var(bias_mult=0.0), {}), (var(bias_mult=2.0), {})]),
               ("b |b| >= 5", [(var(b_min=5.0), {})]),
               ("c M0 [-1,0] / [0,1]", [(var(m0_hi=0.0), {}), (var(m0_lo=0.0), {})]),
               ("d z_sun 0 / 27 pc", [(var(zsun=0.0), {}), (var(zsun=0.027), {})]),
               ("e sextic s2 / lower ln nu", [(base, dict(deg=6)), (base, alt_form)]),
               ("f s2 fit to 0.5 / 0.7", [(base, dict(zfit=0.5)), (base, dict(zfit=0.7))]),
               ("g tilt off", [(base, dict(tilt=False))]),
               ("h north / south", [(var(hemi="north"), {}), (var(hemi="south"), {})]),
               ("i half-width 0.3", [(var(half_width=0.3), {})]),
               ("j extinction x0.8 / x1.2", [(var(ext_scale=0.8), {}), (var(ext_scale=1.2), {})]),
               ("k cap A <= 1.5", [(var(a_cap=1.5), {})]),
               ("l d <= 0.6 kpc", [(var(d_max=0.6), {})]),
               ("m 50-pc slices", [(var(width=0.05), {})])]
        sysv = {}; vals_all = {}
        for name, items in SYS:
            vals = []
            for c, kw in items:
                if c["width"] != 0.025:
                    set_edges(c["width"])
                r = f(S_of(c), c, fine_volume(c), **kw)
                if c["width"] != 0.025:
                    set_edges(0.025)
                vals.append(None if r is None else r["val"])
            sh = [abs(v - e0["val"]) for v in vals if v is not None]
            sysv[name] = max(sh) if sh else None; vals_all[name] = vals
            say(f"   sys {name:28s}: " + " / ".join("NOT EVALUABLE" if v is None else f"{v:.1f}" for v in vals)
                + (f"  shift {sysv[name]:.1f}" if sysv[name] is not None else "  (left out)"))
        fl = floor[e] * e0["val"]
        tot = math.sqrt(stat ** 2 + sum(v ** 2 for v in sysv.values() if v is not None) + fl ** 2)
        say(f"   sigma_tot = sqrt(stat {stat:.1f}^2 + systematics + floor {fl:.1f}^2) = {tot:.1f}")
        say(f"   {e} = {e0['val']:.1f} +- {stat:.1f} (stat) +- {tot:.1f} (total) km^2/s^2")
        MIN = SEG_MIN if e == "Seg" else FULL_MIN
        o = dict(val=e0["val"], stat=stat, sys=sysv, sysvals=vals_all, floor=fl, total=tot, base=e0, boot_n=len(bs), words={})
        for foot in ("canonical", "alt"):
            n = (MIN[foot] - e0["val"]) / tot; o["words"][foot] = dict(n=n, word=word(n), model=MIN[foot])
            say(f"   {foot}: ODF1's smallest {MIN[foot]} -> n = {n:+.2f} (stat only {(MIN[foot] - e0['val']) / stat:+.1f}): {word(n)}")
        out["est"][e] = o
    # information
    mj = json.load(open(os.path.join(MPD3, "mpd3_models.json")))
    bseg = [v["seg"] for v in mj["baryons alone"].values()]; bphi = [v["phi04"] for v in mj["baryons alone"].values()]
    say("\nInformation:")
    if "val" in out["est"].get("Seg", {}):
        s = out["est"]["Seg"]
        say(f"   Seg against baryons alone {min(bseg):.1f} to {max(bseg):.1f}: n from {(min(bseg) - s['val']) / s['total']:+.2f} to {(max(bseg) - s['val']) / s['total']:+.2f}")
        say(f"   Seg against Widmark+2021 in mock A's shape ({truth(W21[0], 0.2, 'Seg'):.1f}): {(truth(W21[0], 0.2, 'Seg') - s['val']) / s['total']:+.2f} sigma_tot")
        say(f"   Seg against MPD3's {MPD3_SEG[0]} +- {MPD3_SEG[2]}: difference {s['val'] - MPD3_SEG[0]:+.1f}")
    if "val" in out["est"].get("Full", {}):
        s = out["est"]["Full"]
        say(f"   Full against baryons alone {min(bphi):.1f} to {max(bphi):.1f}; against Widmark+2021 {W21[0]} +- {W21[1]}: "
            f"{(s['val'] - W21[0]) / math.hypot(s['total'], W21[1]):+.2f} sigma (combined)")
    out["baryons_seg"] = [min(bseg), max(bseg)]; out["baryons_phi04"] = [min(bphi), max(bphi)]
    return out


if __name__ == "__main__":
    say(f"MPD6; frozen page 6f70399c8e; sabotage {SAB or 'none'}; mode {MODE}")
    ok, floor, mres = run_mocks(SAB)
    if MODE == "mocks":
        open(os.path.join(HERE, f"mpd6_mocks_SABOTAGE_{SAB or 'none'}.out"), "w").write("\n".join(LOG) + "\n")
    elif MODE == "data":
        if SAB or not ok:
            say("mocks failed or a sabotage is set: the data are not read")
            open(os.path.join(HERE, "mpd6.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1)
        R = run_data(sys.argv[2], floor); R["mock_floor_frac"] = floor; R["mocks"] = mres
        say(f"run time {time.time() - T0:.0f} s")
        json.dump(R, open(os.path.join(HERE, "mpd6_results.json"), "w"), indent=1, default=float)
        open(os.path.join(HERE, "mpd6.out"), "w").write("\n".join(LOG) + "\n")
