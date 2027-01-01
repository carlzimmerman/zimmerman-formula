#!/usr/bin/env python3
"""MPD3: our own vertical Jeans measurement of Phi(R0, 400 pc) - Phi(R0, 0) from KZD1's Gaia DR4 giants
(FROZEN_CRITERIA.md, 2fbbb717b0; departure D1 in DEPARTURES.md: fine volume, mock C).

    python3 -I -B mpd3.py mocks                      K1 on the two mocks -> mpd3_mocks_SABOTAGE_none.out
    MPD3_SAB=S1|S2|S3 python3 -I -B mpd3.py mocks    sabotage runs on the mocks
    python3 -I -B mpd3.py data DATA_DIR              K1 again, then the DR4 measurement -> mpd3.out, mpd3_results.json

Units: kpc, km/s; K_z/2piG in Msun/pc^2; Phi in km^2/s^2. Self-built; information only; adopts nothing; no gate word
moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "2"
import sys, json, math, time, hashlib, importlib.util
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import curve_fit

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
KZD = os.path.join(ROOT, "closure_2026_12_02", "KZD1_vertical_force_self_built")
SAB = os.environ.get("MPD3_SAB", "")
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
# page section 1: slices 0.00 to 1.50 kpc in 0.05 (KZD1's functions read these module globals)
K.SL_EDGES = np.round(np.arange(0.0, 1.5 + 1e-9, 0.05), 3)
K.SL_MID = 0.5 * (K.SL_EDGES[1:] + K.SL_EDGES[:-1])
MID = K.SL_MID
TWO_PI_G = K.TWO_PI_G
MIN_VOL, MIN_N = 0.001, 30
DLNR, HSIG = -1.0 / 2.6, 3.5
PHI_MIN = {"canonical": 376.1, "alt": 397.7}                 # MPD2 way S, most generous case
W21 = {"W-A": (301.8, 6.0), "W-B": (312.9, 11.2)}
INFO = {"baryons alone McMillan (MPD2)": 308.0, "predicted halo McMillan (MPD1, lowest)": 338.7}
KZD1_05 = (46.56, 4.03)


# ---------------------------------------------------------------- fit forms
def sech2pair(z, l1, h1, l2, h2):
    return np.logaddexp(l1 + np.log(np.cosh(z / (2 * h1)) ** -2), l2 + np.log(np.cosh(z / (2 * h2)) ** -2))


def fit_form(z, y, sy, form):
    best = None
    if form == "F1":
        f = sech2pair; starts = ((0.1, 0.4), (0.15, 0.6), (0.2, 0.9), (0.08, 0.3))
    else:
        f = K._dexp; starts = ((0.3, 0.9), (0.25, 1.2), (0.4, 1.5), (0.2, 0.7))
    for h1, h2 in starts:
        p0 = [y[0] + 0.3, h1, y[0] - 1.5, h2]
        try:
            p, _ = curve_fit(f, z, y, p0=p0, sigma=sy, maxfev=20000, bounds=([-50, 0.02, -50, 0.02], [50, 20, 50, 20]))
        except Exception:
            continue
        r = float(np.sum(((y - f(z, *p)) / sy) ** 2))
        if best is None or r < best[1]:
            best = (p, r)
    return (f, best[0]) if best else None


def estimate(S, cfg, V, form="F1", zup=1.2, tilt=True, w=None, verbose=False):
    """Phi400 and K_z at a few heights from one star set; None if not evaluable (page section 2)."""
    Nd, Nk, vz2, evz2, vRvz, evRvz = K.slice_moments(S, cfg["R0"], cfg, w)
    Vu = np.ones_like(V) if SAB == "S2" else V
    ok = (V > MIN_VOL) & (Nd >= MIN_N) & (Nk >= MIN_N) & (vz2 > 0) & (MID <= zup + 1e-9)
    if verbose:
        for i in range(len(MID)):
            if MID[i] < 0.6:
                say(f"      slice {MID[i]:.3f}: N {Nd[i]:8.0f} kin {Nk[i]:8.0f} V {V[i]:.4f} <vz2>^0.5 {math.sqrt(max(vz2[i], 0)):5.1f} {'ok' if ok[i] else '-'}")
    if (ok & (MID < 0.4)).sum() < 6 or MID[ok].min() > 0.1 + 1e-9:
        return None
    z = MID[ok]; lnu = np.log(Nd[ok] / Vu[ok]); snu = 1 / np.sqrt(Nd[ok])
    lP = lnu + np.log(vz2[ok]); sP = np.sqrt(snu ** 2 + (evz2[ok] / vz2[ok]) ** 2)
    a, b = fit_form(z, lnu, snu, form), fit_form(z, lP, sP, form)
    if a is None or b is None:
        return None
    wt = 1 / evRvz[ok] ** 2; k = float(np.sum(wt * z * vRvz[ok]) / np.sum(wt * z ** 2))

    def kz(zz):
        e = 1e-4
        ln = a[0](zz, *a[1]); lp = b[0](zz, *b[1])
        dln = (a[0](zz + e, *a[1]) - a[0](np.abs(zz - e), *a[1])) / (2 * e)
        dlp = (b[0](zz + e, *b[1]) - b[0](np.abs(zz - e), *b[1])) / (2 * e)
        s2 = np.exp(lp - ln)
        if SAB == "S1":
            out = -s2 * dln
        else:
            out = -s2 * dlp
        if tilt:
            out = out - k * zz * (DLNR - 1.0 / HSIG)
        return out
    zs = np.linspace(1e-4, 0.4, 401)
    phi = float(np.trapz(kz(zs), zs))
    return dict(Phi400=phi, Kz={f"{h:.1f}": float(kz(np.array([h]))[0] / TWO_PI_G) for h in (0.1, 0.2, 0.4, 0.5)},
                nvalid=int(ok.sum()), nbelow04=int((ok & (MID < 0.4)).sum()), zlow=float(MID[ok].min()), k=k)


def estimate_seg(S, cfg, V, w=None, deg=4, zfit=0.8, ndeg=3, tilt=True, a=0.1, b=0.4):
    """D2: Seg = Phi(0.4) - Phi(0.1), form-free; None if not evaluable."""
    Nd, Nk, vz2, evz2, vRvz, evRvz = K.slice_moments(S, cfg["R0"], cfg, w)
    Vu = np.ones_like(V) if SAB == "S2" else V
    ok = (V > MIN_VOL) & (Nd >= MIN_N) & (Nk >= MIN_N) & (vz2 > 0)
    if (ok & (MID < 0.4)).sum() < 6 or MID[ok].min() > 0.1 + 1e-9:
        return None
    o2 = ok & (MID <= zfit + 1e-9)
    A = np.stack([MID[o2] ** (2 * k) for k in range(deg // 2 + 1)], 1)
    c = np.linalg.lstsq(A / evz2[o2, None], vz2[o2] / evz2[o2], rcond=None)[0]
    s2 = lambda z: sum(c[k] * z ** (2 * k) for k in range(len(c)))
    on = ok & (MID >= a - 0.075 - 1e-9) & (MID <= b + 0.075 + 1e-9)
    cn = np.polyfit(MID[on], np.log(Nd[on] / Vu[on]), ndeg, w=np.sqrt(Nd[on]))
    zz = np.linspace(a, b, 301); dln = np.polyval(np.polyder(cn), zz)
    seg = -np.trapz(s2(zz) * dln, zz)
    if SAB != "S1":
        seg -= (s2(b) - s2(a))
    wt = 1 / evRvz[o2] ** 2; k = float(np.sum(wt * MID[o2] * vRvz[o2]) / np.sum(wt * MID[o2] ** 2))
    if tilt:
        seg -= k * (DLNR - 1.0 / HSIG) * (b * b - a * a) / 2
    return dict(Seg=float(seg), k=k, s2_01=float(s2(a)), s2_04=float(s2(b)))


def seg_truth(phi400, D):
    F = 2 * math.pi * 4.30091e-6 * 0.01e9; Kp = (phi400 - F * 0.16) / (math.sqrt(0.16 + D * D) - D)
    P = lambda z: Kp * (math.sqrt(z * z + D * D) - D) + F * z * z
    return P(0.4) - P(0.1)


SEG_MIN = {"canonical": 341.6, "alt": 361.1}                 # D2: mpd3_models.out, smallest of 25 counts


# ---------------------------------------------------------------- mocks (page section 5)
def mock(phi400, cfg, n_target=200_000, seed=2, D=0.2):
    F = 2 * math.pi * 4.30091e-6 * 0.01e9
    Kp = (phi400 - F * 0.16) / (math.sqrt(0.16 + D * D) - D)
    Phi = lambda z: Kp * (np.sqrt(z * z + D * D) - D) + F * z * z
    sig = np.array([14.0, 22.0, 40.0]); wts = np.array([0.5, 0.35, 0.15])
    rng = np.random.default_rng(seed); dm = cfg["d_max"]
    keep = {k: [] for k in ("R", "z")}; n = 0
    while n < n_target:
        u = rng.uniform(-dm, dm, size=(2_000_000, 3)); r = np.linalg.norm(u, axis=1); u = u[(r <= dm) & (r > 1e-6)]; r = np.linalg.norm(u, axis=1)
        b = np.degrees(np.arcsin(u[:, 2] / r)); s = np.abs(b) >= cfg["b_min"]; u, r, b = u[s], r[s], b[s]
        l = np.degrees(np.arctan2(u[:, 1], u[:, 0]))
        x, y, z, _, _, _ = K.galactocentric(l, b, r, 0 * l, 0 * l, 0 * l, cfg)
        R = np.hypot(x, y); a = np.abs(R - cfg["R0"]) <= cfg["half_width"]
        R, z = R[a], z[a]
        p = (wts[None, :] * np.exp(-Phi(np.abs(z))[:, None] / sig[None, :] ** 2)).sum(1) / wts.sum()
        acc = rng.uniform(size=len(p)) < p
        keep["R"].append(R[acc]); keep["z"].append(z[acc]); n += int(acc.sum())
    R = np.concatenate(keep["R"])[:n_target]; z = np.concatenate(keep["z"])[:n_target]
    pw = wts[None, :] * np.exp(-Phi(np.abs(z))[:, None] / sig[None, :] ** 2); pw /= pw.sum(1, keepdims=True)
    c = (rng.uniform(size=len(z))[:, None] > np.cumsum(pw, 1)).sum(1)
    vz = rng.normal(0, 1, len(z)) * sig[c]; vR = rng.normal(0, 35.0, len(z))
    if SAB == "S3":
        vz, vR = 1.2 * vz, 1.2 * vR
    N = len(z)
    return dict(R=R, z=z, az=np.abs(z), sgn=np.sign(z), vR=vR, vz=vz, vphi=np.full(N, 220.0), evz2=np.zeros(N), evRvz=np.zeros(N),
                kin=np.ones(N, bool), N=N)


_FV = {}


def fine_volume(cfg, n=1_000_000, seed=5):
    """D1: effective volume per slice (kpc^3), 1e6 points per slice and sign in a box enclosing it, KZD1's cuts."""
    if FROZEN_VOLUME:
        return K.eff_volume(cfg, [cfg["R0"]])[0]
    key = (cfg["R0"], cfg["zsun"], cfg["b_min"], cfg["d_max"], cfg["half_width"], cfg["hemi"])
    if key in _FV:
        return _FV[key]
    rng = np.random.default_rng(seed); E = K.SL_EDGES; V = np.zeros(len(MID)); dm = cfg["d_max"]
    cot = 1.0 / math.tan(math.radians(cfg["b_min"]))
    for i in range(len(MID)):
        for sg in (1.0, -1.0):
            lo, hi = (E[i], E[i + 1]) if sg > 0 else (-E[i + 1], -E[i])
            zl, zh = lo - cfg["zsun"] - 0.01, hi - cfg["zsun"] + 0.01
            rmax = min(max(abs(zl), abs(zh)) * cot, dm) + 0.01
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


FROZEN_VOLUME = os.environ.get("MPD3_FROZEN_VOLUME", "0") == "1"


def run_mocks():
    cfg = dict(K.BASE_CFG)
    V = fine_volume(cfg)
    ok = True; got = {}
    say("Frozen estimator (form F1, full Phi400, D1 volume), seed as on the page; information with D2:")
    for name, target, Dm, sd in (("A", 300.0, 0.2, 2), ("B", 450.0, 0.2, 2), ("C", 380.0, 0.1, 3)):
        S = mock(target, cfg, D=Dm, seed=sd)
        e = estimate(S, cfg, V, verbose=(name == "A" and not SAB))
        got[name] = None if e is None else e["Phi400"]
        say(f"   K1 as frozen, mock {name}: " + ("NOT EVALUABLE" if e is None else f"Phi400 {e['Phi400']:.1f} vs {target} ({(e['Phi400'] / target - 1) * 100:+.2f} %)"))
    f1floor = max(abs(got[n] / t - 1) for n, t in (("A", 300.0), ("B", 450.0), ("C", 380.0)) if got[n] is not None)
    say(f"   frozen estimator floor {f1floor * 100:.2f} % (K1 as frozen: {'PASS' if f1floor <= 0.05 else 'FAIL'})")
    say("D2 segment estimator, Phi(0.4) - Phi(0.1):")
    seeds = (11,) if SAB else (11, 12, 13, 14, 15)
    floor = 0.0
    for name, target, Dm in (("A", 300.0, 0.2), ("B", 450.0, 0.2), ("C", 380.0, 0.1)):
        t = seg_truth(target, Dm); r = []
        for sd in seeds:
            e = estimate_seg(mock(target, cfg, D=Dm, seed=sd), cfg, V)
            r.append(np.nan if e is None else e["Seg"])
        r = np.array(r); bias = r.mean() / t - 1; floor = max(floor, abs(bias))
        g = abs(bias) <= 0.10; ok &= bool(g)
        say(f"   mock {name}: truth {t:.1f}, got {np.round(r, 1).tolist()}, mean bias {bias * 100:+.2f} %"
            + (f", scatter {r.std(ddof=1) / t * 100:.2f} %" if len(r) > 1 else "") + f": {'PASS' if g else 'FAIL'}")
    say(f"K1 with D2 (sabotage {SAB or 'none'}): {'PASS' if ok else 'FAIL'}; floor {floor * 100:.2f} %")
    return ok, floor, f1floor


# ---------------------------------------------------------------- data
KZD1_HASHES = None


def check_rows(data):
    txt = open(os.path.join(KZD, "kzd1_dr4.out")).read().splitlines()
    want = {}
    for ln in txt:
        p = ln.split()
        if len(p) == 3 and p[0].startswith("kzd1_dr4_chunk") and p[1] == "sha256":
            want[p[0]] = p[2]
    bad = 0
    for f, h in want.items():
        hh = hashlib.sha256(open(os.path.join(data, f), "rb").read()).hexdigest()
        bad += hh != h
    return len(want), bad


def run_data(data, floor, f1floor):
    nf, bad = check_rows(data)
    KR = load("kzd1_run_ro", os.path.join(KZD, "kzd1_run.py"))
    T, fs, nrows, ndup = KR.load("dr4", data)
    k2 = (bad == 0) and nf == 48 and nrows == 825362 and ndup == 0
    say(f"K2 rows: {nf} chunk files, {bad} hash mismatches, {nrows} rows, {ndup} duplicates: {'PASS' if k2 else 'FAIL'}")
    base = dict(K.BASE_CFG)
    prepared = {}

    def S_of(cfg):
        key = (cfg["bias_mult"], cfg["b_min"], cfg["M_lo"], cfg["M_hi"], cfg["zsun"])
        if key not in prepared:
            prepared[key] = K.prepare(T, cfg)
        return prepared[key]

    def est(cfg, **kw):
        V = fine_volume(cfg)
        return estimate(S_of(cfg), cfg, V, **kw)

    say("\nBase (slices below 0.6 kpc), frozen estimator as information:")
    V0 = fine_volume(base); S0 = S_of(base)
    f1 = estimate(S0, base, V0, verbose=True)
    if f1 is not None:
        say(f"   frozen F1: Phi400 {f1['Phi400']:.1f}; K_z/2piG at 0.1 / 0.2 / 0.4 / 0.5 = " + " / ".join(f"{f1['Kz'][h]:.1f}" for h in ("0.1", "0.2", "0.4", "0.5")))
    e0 = estimate_seg(S0, base, V0)
    if e0 is None:
        say("NOT EVALUABLE (page section 2)"); return dict(word="NOT EVALUABLE", K2=k2)
    say(f"Base D2 segment: Seg_J = Phi(0.4) - Phi(0.1) = {e0['Seg']:.1f} km^2/s^2 (<v_z^2>^0.5 at 0.1 / 0.4 kpc {math.sqrt(e0['s2_01']):.1f} / {math.sqrt(e0['s2_04']):.1f} km/s; tilt k {e0['k']:.1f})")
    rng = np.random.default_rng(1); bs = []
    for i in range(200):
        w = np.bincount(rng.integers(0, S0["N"], S0["N"]), minlength=S0["N"]).astype(float)
        e = estimate_seg(S0, base, V0, w=w)
        if e is not None:
            bs.append(e["Seg"])
    stat = float(np.std(bs, ddof=1))
    say(f"Bootstrap: {len(bs)} of 200 evaluable, stat {stat:.1f}")

    def var(**kv):
        c = dict(base); c.update(kv); return c

    def est(cfg, **kw):
        return estimate_seg(S_of(cfg), cfg, fine_volume(cfg), **kw)
    SYS = [("a parallax bias x0 / x2", [(var(bias_mult=0.0), {}), (var(bias_mult=2.0), {})]),
           ("b |b| >= 30", [(var(b_min=30.0), {})]),
           ("c M_G [-1,0] / [0,1]", [(var(M_hi=0.0), {}), (var(M_lo=0.0), {})]),
           ("d z_sun 0 / 27 pc", [(var(zsun=0.0), {}), (var(zsun=0.027), {})]),
           ("e sextic s2 / quadratic ln nu", [(base, dict(deg=6)), (base, dict(ndeg=2))]),
           ("f s2 fit to 0.6 / 1.2", [(base, dict(zfit=0.6)), (base, dict(zfit=1.2))]),
           ("g tilt off", [(base, dict(tilt=False))]),
           ("h north / south", [(var(hemi="north"), {}), (var(hemi="south"), {})]),
           ("i half-width 0.3", [(var(half_width=0.3), {})])]
    sysv = {}
    for name, items in SYS:
        vals = []
        for c, kw in items:
            e = est(c, **kw); vals.append(None if e is None else e["Seg"])
        sh = [abs(v - e0["Seg"]) for v in vals if v is not None]
        sysv[name] = max(sh) if sh else None
        say(f"   sys {name:30s}: " + " / ".join("NOT EVALUABLE" if v is None else f"{v:.1f}" for v in vals)
            + (f"  shift {sysv[name]:.1f}" if sysv[name] is not None else "  (left out)"))
    fl = floor * e0["Seg"]
    tot = math.sqrt(stat ** 2 + sum(v ** 2 for v in sysv.values() if v is not None) + fl ** 2)
    say(f"sigma_tot = sqrt(stat {stat:.1f}^2 + systematics + floor {fl:.1f}^2) = {tot:.1f}")
    say(f"\nSeg_J = {e0['Seg']:.1f} +- {stat:.1f} (stat) +- {tot:.1f} (total) km^2/s^2")
    out = dict(Seg=e0["Seg"], stat=stat, sys=sysv, floor=fl, total=tot, base=e0, frozen_F1=f1, boot_n=len(bs), K2=k2, words={})
    say("Words (with D1 and D2; as frozen the lane is NOT SOUND):")
    for foot in ("canonical", "alt"):
        n = (SEG_MIN[foot] - e0["Seg"]) / tot
        wd = ("OUR JEANS MEASUREMENT EXCLUDES THE FLATTENED SHAPE" if n > 3 else
              "OUR JEANS MEASUREMENT ALLOWS THE FLATTENED SHAPE" if n < 2 else "CANNOT TELL")
        out["words"][foot] = dict(n=n, word=wd)
        say(f"   {foot}: ODF1's smallest segment {SEG_MIN[foot]} -> n_J = {n:+.2f}: {wd}")
    say("Information:")
    say(f"   baryons alone segment 211.2 to 280.8 (McMillan 280.8): McMillan {(280.8 - e0['Seg']) / tot:+.2f} sigma_tot")
    say(f"   Widmark+2021 301.8 +- 6.0 is a full Phi400; mock A's shape puts its segment near {seg_truth(301.8, 0.2):.0f}")
    if f1 is not None:
        say(f"   frozen F1 full Phi400 {f1['Phi400']:.1f} (mock floor of that estimator {f1floor * 100:.1f} %); K_z/2piG at 0.5 kpc {f1['Kz']['0.5']:.1f} beside KZD1's {KZD1_05[0]} +- {KZD1_05[1]}")
    return out


if __name__ == "__main__":
    say(f"MPD3; frozen page 2fbbb717b0; departures D1, D2; sabotage {SAB or 'none'}; mode {MODE}")
    ok, floor, f1floor = run_mocks()
    if MODE == "mocks":
        open(os.path.join(HERE, f"mpd3_mocks_SABOTAGE_{SAB or 'none'}.out"), "w").write("\n".join(LOG) + "\n")
    elif MODE == "data":
        if SAB or not ok:
            say("mocks failed or a sabotage is set: the data are not read"); sys.exit(1)
        R = run_data(sys.argv[2], floor, f1floor); R["mock_floor_frac"] = floor
        say(f"run time {time.time() - T0:.0f} s")
        json.dump(R, open(os.path.join(HERE, "mpd3_results.json"), "w"), indent=1, default=float)
        open(os.path.join(HERE, "mpd3.out"), "w").write("\n".join(LOG) + "\n")
