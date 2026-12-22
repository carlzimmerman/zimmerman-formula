#!/usr/bin/env python3
"""SGT1: does the Sagittarius stream turn back where form B's flat curve says? Rules: FROZEN_CRITERIA.md (committed alone first).
  python3 -B sgt1.py known              KA1, KA2 -> sgt1_known.json / .out
  python3 -B sgt1.py data               the two turning points from PS1 RR Lyrae -> sgt1_data.json / .out
  python3 -B sgt1.py fit MODEL [k=v..]  lowest chi^2 of one field -> runs/fit_TAG.json   (MODEL: B_canonical B_alt H N NFW2 TF; k: cloud, data, dscale, strip, dfree, disc, rend, e, mb, seed, gen)
  python3 -B sgt1.py collect            words, scans, variants -> sgt1.json / .out
The stream itself is made by sgt1_stream.c (compiled on first use into a temporary folder).
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import os
for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[_k] = "1"
import sys, json, math, time, ctypes, subprocess, tempfile, hashlib, glob
import numpy as np, warnings
warnings.filterwarnings('ignore', message='.*encountered in matmul')   # known false alarms of the macOS linear algebra library
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); sys.dont_write_bytecode = True
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_22", "FHS1_far_halo_star_speeds")); sys.path.insert(0, os.path.join(REPO, "closure_2026_11_12", "RAW1_halo_stars_direct"))
import fhs1 as F
import raw1_model as MOD
G, TU, KPC = 4.30091e-6, 0.97779222, 3.0857e19   # kpc (km/s)^2 / Msun; Gyr per kpc/(km/s); m
A0 = {k: v * KPC / 1e6 for k, v in MOD.A0.items()}   # (km/s)^2 / kpc
DR, RMAX = 0.1, 1500.0; RG = np.arange(int(RMAX / DR) + 1) * DR; RG[0] = 1e-3
SGR = dict(ra=283.7636, dec=-30.4783, d=26.5, v=142.0, pmra=-2.692, pmdec=-1.359); LMC = dict(ra=78.76, dec=-69.19, d=49.6, v=262.2, pmra=1.91, pmdec=0.229)

# ---------------------------------------------------------------- the stream program
def lib():
    src = os.path.join(HERE, "sgt1_stream.c"); h = hashlib.sha256(open(src, "rb").read()).hexdigest()[:16]; so = os.path.join(tempfile.gettempdir(), f"sgt1_{h}.so")
    if not os.path.exists(so): t = so + f".{os.getpid()}"; subprocess.check_call(["cc", "-O3", "-shared", "-fPIC", "-o", t, src, "-lm"]); os.replace(t, so)
    return ctypes.CDLL(so)
D_ = ctypes.POINTER(ctypes.c_double)
class Gal(ctypes.Structure): _fields_ = [("mode", ctypes.c_int), ("n", ctypes.c_int), ("dr", ctypes.c_double), ("T", D_), ("P", D_), ("disc", D_), ("nd", ctypes.c_int), ("mb", ctypes.c_double), ("ab", ctypes.c_double), ("a0", ctypes.c_double)]
L = lib(); L.stream.argtypes = [ctypes.POINTER(Gal), D_, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_double, ctypes.c_int, ctypes.POINTER(ctypes.c_int), D_, D_, D_, D_, ctypes.c_double]
cp = lambda a: a.ctypes.data_as(D_)
class Field:
    """a spherical field from V^2(r) on RG; disc = (list of M, a, b; bulge mass, scale; a0) switches to flat discs with the law at every point"""
    def __init__(s, V2, disc=None):
        s.V2 = V2; s.T = np.ascontiguousarray(V2 / RG ** 2); s.T[:3] = s.T[3]; s.P = np.ascontiguousarray(np.gradient(V2 / RG, RG)); s.d = np.zeros(3) if disc is None else np.array(disc[0], float).ravel()
        s.g = Gal(0 if disc is None else 1, len(RG), DR, cp(s.T), cp(s.P), cp(s.d), len(s.d) // 3, 0.0 if disc is None else disc[1], 1.0 if disc is None else disc[2], 1.0 if disc is None else disc[3])
    def vc(s, r): return math.sqrt(np.interp(r, RG, s.V2))
    def mass(s, r): return s.vc(r) ** 2 * r / G
FRT = 1.0
def stream(fl, now, Ml, al, m, a, sig, tback, dt=0.002, nrel=700, seed=1, strip=None, orbit=False, frt=None):
    """tback, dt in Gyr. strip: None = steady; else width (Gyr) of the bursts at the dwarf's closest passages"""
    K = max(10, int(round(tback / dt))); h = tback / K / TU; rng = np.random.default_rng(seed); gs = np.ascontiguousarray(rng.standard_normal((nrel * 2, 3))); nz = np.cross(now[:3], now[3:6]); nz = np.ascontiguousarray(nz / np.linalg.norm(nz))
    rel = (np.arange(nrel) * (K / nrel)).astype(np.int32); out = np.zeros((2 * nrel, 9)); orb = np.zeros((K + 1, 4)); now = np.ascontiguousarray(np.asarray(now, float)); I_ = ctypes.POINTER(ctypes.c_int)
    if strip is not None:
        L.stream(ctypes.byref(fl.g), cp(now), Ml, al, m, a, sig, K, h, 1, rel[:1].ctypes.data_as(I_), cp(gs), cp(nz), cp(out), cp(orb), FRT if frt is None else frt); r = orb[:, 0]; p = [i for i in range(1, K) if r[i] <= r[i - 1] and r[i] < r[i + 1]]
        if p: t = np.sort(np.clip(np.concatenate([i + rng.standard_normal(nrel // len(p) + 1) * strip / (tback / K) for i in p])[:nrel], 0, K - 1)); rel = np.ascontiguousarray(t.astype(np.int32))
    n = L.stream(ctypes.byref(fl.g), cp(now), Ml, al, m, a, sig, K, h, nrel, rel.ctypes.data_as(I_), cp(gs), cp(nz), cp(out), cp(orb), FRT if frt is None else frt); assert n == 2 * nrel; return (out, orb, tback / K) if orbit else out

# ---------------------------------------------------------------- where things are
_INV = np.linalg.inv(F._SGR @ F._ICRS2GAL)
def sky(L_, B_):
    """unit vector (Galactic axes) of stream longitude and latitude as in Belokurov et al. 2014"""
    l, b = np.radians(360.0 - np.asarray(L_, float)), np.radians(-np.asarray(B_, float)); s = np.stack([np.cos(b) * np.cos(l), np.cos(b) * np.sin(l), np.sin(b)], -1); return s @ (F.RM @ _INV).T
_M = F._SGR @ F._ICRS2GAL @ np.linalg.inv(F.RM)
def lonlat(pos):
    """stream longitude, latitude and distance from the Sun of Galactocentric positions"""
    q = pos - F.P0; d = np.sqrt((q ** 2).sum(1)); s = (q / d[:, None]) @ _M.T; return (360.0 - np.degrees(np.arctan2(s[:, 1], s[:, 0]))) % 360.0, -np.degrees(np.arcsin(np.clip(s[:, 2], -1, 1))), d
_l, _b = math.radians(275.0), math.radians(-14.0); NP = np.array([math.cos(_b) * math.cos(_l), math.cos(_b) * math.sin(_l), math.sin(_b)]); _u = np.cross(NP, [0, 0, 1.0]); _u /= np.linalg.norm(_u); _w = np.cross(NP, _u)
def plane(pos): return np.sqrt((pos ** 2).sum(-1)), np.degrees(np.arctan2(pos @ _w, pos @ _u))
def body(o, vsun=F.VSUN, **k):
    o = dict(o, **k); n, e, m = (x[0] @ F.RM.T for x in F.icrs_basis(np.array([o["ra"]]), np.array([o["dec"]]))); return np.concatenate([F.P0 + o["d"] * n, vsun + o["v"] * n + F.K474 * o["d"] * (o["pmra"] * e + o["pmdec"] * m)])

# ---------------------------------------------------------------- turning points: the same steps for the sky and for computed streams
WL, WT = (30.0, 110.0), (130.0, 200.0)
def top(r, ph, e=None, half=25.0, it=4):
    """top of a weighted parabola through r(phi), phi unwrapped in degrees, e the errors of r (AMENDMENT_A3): start at the largest three-bin average, centre again on the parabola's own top"""
    ok = np.isfinite(r); e = np.ones(len(r)) if e is None else e
    if ok.sum() < 5: return np.nan, np.nan
    r, ph, e = r[ok], ph[ok], e[ok]; w = 1 / e ** 2; N_ = np.abs(ph[:, None] - ph) <= 7.5; c = ph[int(np.argmax((N_ * w * r).sum(1) / (N_ * w).sum(1)))]; R = np.nan
    for _ in range(it):
        k = np.abs(ph - c) <= half
        if k.sum() < 4: return np.nan, np.nan
        q = np.polyfit(ph[k] - c, r[k], 2, w=1 / e[k])
        if q[0] >= 0: return np.nan, np.nan
        x = float(np.clip(-q[1] / (2 * q[0]), -15, 15)); R = float(np.polyval(q, x)); c = c + x
    return R, float(c)
def err_med(v): return max(0.5, 0.625 * float(np.subtract(*np.percentile(v, [84, 16])))) / math.sqrt(len(v)) + 0.3
MINN = 8   # fewest stars in a bin, for the sky and for computed streams alike
def bins(pos, win, minn=MINN, bmax=20.0):
    lo, la, d = lonlat(pos); e = np.arange(win[0], win[1] + 1e-9, 5.0); r, p, er = np.full(len(e) - 1, np.nan), np.zeros(len(e) - 1), np.ones(len(e) - 1); k0 = np.abs(la) <= bmax
    for i in range(len(e) - 1):
        c = 0.5 * (e[i] + e[i + 1]); k = k0 & (lo >= e[i]) & (lo < e[i + 1]); good = k.sum() >= minn; D = np.median(d[k]) if good else 60.0; x, y = plane((F.P0 + D * sky(c, 0.0)).reshape(1, 3)); p[i] = y[0]
        if good: r[i] = x[0]; er[i] = err_med(d[k])
    return r, np.degrees(np.unwrap(np.radians(p))), er
ARC = (50.0, 230.0)   # degrees from the dwarf, seen from the Galactic centre: the first turn only (AMENDMENT_A3)
def measure(out, wl=(5.0, 170.0), wt=(95.0, 330.0)):
    """r_L, r_T, psi of a computed stream as seen from the Sun"""
    a = np.degrees(out[:, 6]); A = out[(a > ARC[0]) & (a < ARC[1])]; T = out[(a < -ARC[0]) & (a > -ARC[1])]
    if len(A) < 30 or len(T) < 30: return np.full(3, np.nan)
    rl, pl = top(*bins(A[:, :3], wl)); rt, pt = top(*bins(T[:, :3], wt)); return np.array([rl, rt, abs((pt - pl + 180.0) % 360.0 - 180.0)])
def measure_centre(out):
    """the same for a watcher at the Galactic centre (known answers): 5 degree bins of the angle along the stream itself"""
    a = np.degrees(out[:, 6]); r = np.sqrt((out[:, :3] ** 2).sum(1)); q = []
    for s in (1, -1):
        e = np.arange(ARC[0], ARC[1], 5.0); m, er = np.full(len(e), np.nan), np.ones(len(e))
        for i, x in enumerate(e):
            k = (s * a >= x) & (s * a < x + 5)
            if k.sum() >= MINN: m[i] = np.median(r[k]); er[i] = err_med(r[k])
        q.append(top(m, e + 2.5, er))
    return np.array([q[0][0], q[1][0], abs(360.0 - q[0][1] - q[1][1])])

# ---------------------------------------------------------------- fields
def v2_model(m, **k):
    """V^2(r) in (km/s)^2 on RG"""
    nu = MOD.nu_fw
    if m == "TF": v0, rs, al = k["tf"]; return v0 ** 2 * rs ** al / (rs ** 2 + RG ** 2) ** (al / 2)
    r = np.clip(RG, 0.5, None); gN = MOD.g_model(r, "N") * KPC / 1e6 * k.get("mb", 1.0)   # (km/s)^2/kpc
    if m == "N": V2 = gN * r
    elif m == "H": V2 = MOD.g_model(r, "H") * KPC / 1e6 * r
    elif m == "NFW2":
        M, c = 10 ** k["nfw"][0], k["nfw"][1]; H0 = 0.06777; rc = 3 * H0 ** 2 / (8 * math.pi * G); r2 = (3 * M / (800 * math.pi * rc)) ** (1 / 3); f = lambda x: np.log1p(x) - x / (1 + x); V2 = gN * r + G * M * f(r * c / r2) / f(c) / r
    else:
        ft = m[2:]; a = A0[ft]; e = k.get("e", 0.0)
        if e > 0:   # one-dimensional outside pull of size e a0 (Famaey & McGaugh 2012, eq. 60)
            lo, hi = 1e-12, e
            for _ in range(200): y = math.sqrt(lo * hi); lo, hi = (y, hi) if float(nu(y)) * y < e else (lo, y)
            ne = y * a; g = gN * nu((gN + ne) / a) + ne * (nu((gN + ne) / a) - nu(ne / a))
        else:
            g = nu(gN / a) * gN
            if k.get("mb", 1.0) == 1.0 and not k.get("rend"): F.field(); q = np.array(F.FIELD["r_kpc"]); w = r >= 10.0; g[w] = np.exp(np.interp(np.log(r[w]), np.log(q), np.log(F.FIELD["g"][m]))) * KPC / 1e6
        V2 = g * r
        if k.get("rend"): w = r > k["rend"]; V2[w] = np.interp(k["rend"], r, V2) * k["rend"] / r[w]
    V2 = V2.copy(); w = RG < 0.5; V2[w] = V2[~w][0] * (RG[w] / 0.5) ** 2; return V2
def discs():
    """Miyamoto-Nagai discs that reproduce the census baryons' field from 8 to 120 kpc, in the plane and on the axis (fitted once, cached)"""
    fn = os.path.join(HERE, "sgt1_discs.json")
    if os.path.exists(fn): q = json.load(open(fn)); return q["disc"], q["mb"], q["ab"]
    from scipy.optimize import least_squares
    from scipy.special import ellipk, ellipe
    Rr = np.linspace(0.05, 80, 3200); S = sum(MOD.sigma_of_R(c, Rr * MOD.KPC) for c in MOD.MC.values()) * MOD.KPC ** 2 / MOD.MSUN; w = 2 * np.pi * Rr * S * (Rr[1] - Rr[0])
    def ring(R, z):   # field of thin rings: g_R, g_z
        a = Rr; q = (R + a) ** 2 + z * z; m = np.clip(4 * R * a / q, 0, 1 - 1e-9); K, E = ellipk(m), ellipe(m); p = (R - a) ** 2 + z * z + 1e-4
        gz = -G * w * z * 2 / np.pi * E / (p * np.sqrt(q)); gr = -G * w / (np.pi * max(R, 1e-6) * np.sqrt(q)) * (K - E * (a * a - R * R + z * z) / p) if R > 0 else np.zeros_like(a); return gr.sum(), gz.sum()
    pts = [(R, 0.0) for R in np.geomspace(8, 120, 14)] + [(0.0, z) for z in np.geomspace(8, 120, 14)] + [(s * 0.7071, s * 0.7071) for s in np.geomspace(8, 120, 14)]; tgt = np.array([math.hypot(*ring(R + (0.013 if R else 0), z)) for R, z in pts]); Mt = w.sum()
    def mod(p):
        D = np.array([[p[0] * 1e10, p[1], 0.3], [p[2] * 1e10, p[3], 0.3], [Mt - (p[0] + p[2]) * 1e10, p[4], 0.3]]); o = []
        for R, z in pts: gr = gz = 0.0; zb = np.hypot(z, D[:, 2]); s = D[:, 1] + zb; d = (R * R + s * s) ** 1.5; o.append(math.hypot(np.sum(G * D[:, 0] * R / d), np.sum(G * D[:, 0] * z * s / zb / d)))
        return np.array(o), D
    f = least_squares(lambda p: mod(p)[0] / tgt - 1, [4.0, 3.0, 1.5, 8.0, 5.0]); o, D = mod(f.x); q = dict(disc=D.tolist(), mb=MOD.MBULGE / MOD.MSUN, ab=MOD.ABULGE / MOD.KPC, worst=float(np.abs(o / tgt - 1).max()), disc_mass=float(Mt)); json.dump(q, open(fn, "w"), indent=1); print("disc fit: worst", q["worst"], "disc mass", Mt); return q["disc"], q["mb"], q["ab"]
def field(m, disc=False, **k): return Field(v2_model(m, **k), (lambda q: (q[0], q[1], q[2], A0[m[2:]]))(discs()) if disc else None)
class Out:
    def __init__(s): s.L = []
    def __call__(s, t=""): print(t, flush=True); s.L.append(str(t))
def save(R, say, name): json.dump(R, open(os.path.join(HERE, name + ".json"), "w"), indent=1, default=float); open(os.path.join(HERE, name + ".out"), "w").write("\n".join(say.L) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")

# ---------------------------------------------------------------- known answers
def turn_formula(V2fun, rp, ra):
    """angle swept from one far turning point to the next, degrees, by the standard integral (Binney & Tremaine 3.18b); V2fun(r) = V^2"""
    from scipy.integrate import quad
    phi = lambda r: quad(lambda s: V2fun(s) / s, rp, r, limit=200)[0]; pa = phi(ra); L2 = 2 * pa / (1 / rp ** 2 - 1 / ra ** 2); E = L2 / (2 * rp ** 2); L_ = math.sqrt(L2)
    def f(t):   # r = (ra+rp)/2 - (ra-rp)/2 cos t
        r = 0.5 * (ra + rp) - 0.5 * (ra - rp) * math.cos(t); w = 2 * (E - phi(r)) - L2 / r ** 2; return L_ / r ** 2 * 0.5 * (ra - rp) * math.sin(t) / math.sqrt(max(w, 1e-12))
    return 2 * math.degrees(quad(f, 1e-4, math.pi - 1e-4, limit=200)[0])
def vperi(fl, rp, ra):
    """speed at the nearest point rp of the orbit whose far point is ra"""
    x = np.linspace(rp, ra, 20001); dP = np.trapz(np.interp(x, RG, fl.V2) / x, x); return math.sqrt(2 * dP / (1 - (rp / ra) ** 2))
def cmd_known():
    say, R = Out(), {}; t0 = time.time(); say("SGT1 known answers")
    say("KA2: plain orbits, angle between successive far points (360 minus the angle swept)")
    kep = Field(np.where(RG > 1, G * 3e11 / np.maximum(RG, 1), G * 3e11)); flat = Field(np.where(RG > 1, 200.0 ** 2, 200.0 ** 2 * RG ** 2)); R["KA2"] = {}
    for nme, fl, ref in (("point mass", kep, 360.0), ("flat curve", flat, turn_formula(lambda r: 200.0 ** 2, 17.0, 75.0))):
        v = vperi(fl, 17.0, 75.0); now = np.array([17.0, 0, 0, 0, v, 0, 500, 0, 0, 0, 0, 0]); _, orb, h = stream(fl, now, 0.0, 1.0, 1.0, 1.0, 0.0, 9.0, nrel=1, orbit=True); r = orb[:, 0]; ph = np.unwrap(np.arctan2(orb[:, 2], orb[:, 1])); a = []
        for i in range(1, len(r) - 1):
            if r[i] > r[i - 1] and r[i] >= r[i + 1]: x = 0.5 * (r[i - 1] - r[i + 1]) / (r[i - 1] - 2 * r[i] + r[i + 1]); a.append(ph[i] + x * 0.5 * (ph[i + 1] - ph[i - 1]))
        sw = float(np.degrees(np.diff(a)).mean()); R["KA2"][nme] = dict(swept=sw, formula=ref, angle=360 - sw); say(f"  {nme}: swept {sw:.3f}, formula {ref:.3f} deg; far point {r.max():.2f} (75 set)")
    ok2 = all(abs(q["swept"] - q["formula"]) <= 0.5 for q in R["KA2"].values()); R["KA2_ok"] = ok2; say(f"  KA2 {'PASS' if ok2 else 'FAIL'}")
    say("KA1: Gibbons et al. 2014, their own N-body stream: 54.6 +- 1.0, 90.5 +- 1.2 kpc, 85.8 +- 1.3 deg (TF 210 km/s, 12 kpc, 0.45; dwarf 6.4e8 Msun, 0.85 kpc; 17 to 75 kpc; 2.5 periods)")
    fl = Field(v2_model("TF", tf=(210.0, 12.0, 0.45))); v = vperi(fl, 17.0, 75.0); R["KA1"] = []
    for tb, tag in ((2.5, "ends at the near point, begun at the far point"),):
        now = np.array([17.0, 0, 0, 0, v, 0, 500, 0, 0, 0, 0, 0]); _, orb, h = stream(fl, now, 0.0, 1.0, 1.0, 1.0, 0.0, 6.0, nrel=1, orbit=True); r = orb[:, 0]; p = [i for i in range(1, len(r) - 1) if r[i] < r[i - 1] and r[i] <= r[i + 1]]; P_ = (p[-1] - p[0]) * h / (len(p) - 1); say(f"  {tag}; radial period {P_:.3f} Gyr, 2.5 periods = {2.5 * P_:.2f} Gyr")
        for sig in (0.5, 5.0, 10.0, 15.0, 20.0):
            q = np.array([measure_centre(stream(fl, now, 0.0, 1.0, 6.4e8, 0.85, sig, tb * P_, seed=s, nrel=1500)) for s in (1, 2, 3)]); m = np.nanmean(q, 0); R["KA1"].append(dict(sigma=sig, r_L=m[0], r_T=m[1], psi=m[2], scatter=np.nanstd(q, 0).tolist())); say(f"    sigma {sig:4.1f} km/s: r_L {m[0]:6.2f}  r_T {m[1]:6.2f}  psi {m[2]:6.2f}   (seed scatter {np.nanstd(q, 0).round(2)})")
    ref = np.array([54.6, 90.5, 85.8]); c = [q for q in R["KA1"] if q["sigma"] == 10.0][0]; d = np.array([c["r_L"], c["r_T"], c["psi"]]) - ref; ok1 = bool(np.all(np.abs(d) <= [3, 5, 5])); R["KA1_ok"] = ok1; R["KA1_diff"] = d.tolist(); R["accuracy"] = np.maximum(np.abs(d), [1.5, 3.0, 3.0]).tolist(); say(f"  at sigma 10 km/s mine minus theirs: {d.round(2)}; KA1 {'PASS' if ok1 else 'FAIL'}; accuracy used: {np.round(R['accuracy'], 2)}")
    a = measure_centre(stream(fl, now, 0.0, 1.0, 6.4e8, 0.85, 10.0, 2.5 * P_, seed=1, nrel=1500)); b = measure_centre(stream(fl, now, 0.0, 1.0, 6.4e8, 0.85, 10.0, 2.5 * P_, seed=1, nrel=1500, dt=0.001)); say(f"  time step halved: {a.round(2)} -> {b.round(2)}"); R["step"] = [a.tolist(), b.tolist()]
    say(f"[{time.time() - t0:.0f} s]"); save(R, say, "sgt1_known")

# ---------------------------------------------------------------- KA1b: a dwarf that holds itself together (AMENDMENT_A1.md)
def nlib():
    src = os.path.join(HERE, "sgt1_nbody.c"); h = hashlib.sha256(open(src, "rb").read()).hexdigest()[:16]; so = os.path.join(tempfile.gettempdir(), f"sgt1_nb_{h}.so")
    if not os.path.exists(so): t = so + f".{os.getpid()}"; subprocess.check_call(["cc", "-O3", "-ffast-math", "-shared", "-fPIC", "-o", t, src, "-lm"]); os.replace(t, so)
    q = ctypes.CDLL(so); q.nbody.argtypes = [D_, ctypes.c_int, ctypes.c_double, ctypes.c_int, D_, ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_double, D_, D_, D_]; return q
def nfw_v2(M, c, H0=0.07, D=200.0): rc = 3 * H0 ** 2 / (8 * math.pi * G); rv = (3 * M / (4 * math.pi * D * rc)) ** (1 / 3); f = lambda x: np.log1p(x) - x / (1 + x); r = np.maximum(RG, 0.2); return G * M * f(r * c / rv) / f(c) / r
def three_part(): r = np.maximum(RG, 0.2); return Field(nfw_v2(1.2e12, 16.0) + G * 3e10 * r / (r + 0.5) ** 2 + G * 3.3e10 * r ** 2 / (r ** 2 + 4.4 ** 2) ** 1.5)
def tf_test(): return Field(v2_model("TF", tf=(210.0, 12.0, 0.45)))
def flat(v): return Field(np.where(RG > 1, v ** 2, v ** 2 * RG ** 2))
NB = dict(a=(tf_test, 6.4e8, 0.85), b=(three_part, 6.4e8, 0.85), c=(lambda: flat(180.0), 6.4e8, 0.85), d=(tf_test, 2e9, 1.3))
def period(fl, rp, ra):
    v = vperi(fl, rp, ra); now = np.array([rp, 0, 0, 0, v, 0, 500, 0, 0, 0, 0, 0]); _, orb, h = stream(fl, now, 0.0, 1.0, 1.0, 1.0, 0.0, 7.0, nrel=1, orbit=True); r = orb[:, 0]; p = [i for i in range(1, len(r) - 1) if r[i] < r[i - 1] and r[i] <= r[i + 1]]; return (p[-1] - p[0]) * h / (len(p) - 1)
def plummer(n, M, a, rng):
    m = rng.uniform(0, 0.97, n); r = a / np.sqrt(m ** (-2 / 3) - 1); u = lambda: (lambda z, p: np.stack([np.sqrt(1 - z * z) * np.cos(p), np.sqrt(1 - z * z) * np.sin(p), z], 1))(rng.uniform(-1, 1, n), rng.uniform(0, 2 * np.pi, n))
    q = np.empty(0)
    while len(q) < n: x, y = rng.uniform(0, 1, 4 * n), rng.uniform(0, 0.1, 4 * n); q = np.append(q, x[y < x * x * (1 - x * x) ** 3.5])
    v = q[:n] * np.sqrt(2 * G * M) * (r * r + a * a) ** -0.25; return np.hstack([r[:, None] * u(), v[:, None] * u()])
def cmd_nbody(case, seed=1, n=6000, periods=2.5, rp=17.0, ra=75.0, dt=0.0015):
    t0 = time.time(); mk, M, a = NB[case]; fl = mk(); P_ = period(fl, rp, ra); K = int(round(periods * P_ / dt)); h = periods * P_ / K / TU; rng = np.random.default_rng(100 + seed); s = plummer(n, M, a, rng); va = vperi(fl, rp, ra) * rp / ra
    cen = np.array([ra, 0, 0, 0, va, 0.0]); s = np.ascontiguousarray(s - s.mean(0) + cen); ang = np.zeros(n); nz = np.array([0, 0, 1.0]); L2 = nlib(); track = []; bound = []; tot = 0.0; ang_all = np.zeros(n); cen_ang = 0.0; done = 0
    for part in range(25):   # in 25 pieces, to log the bound mass
        k = K * (part + 1) // 25 - K * part // 25; c0 = cen.copy(); L2.nbody(cp(fl.T), len(RG), DR, n, cp(s), M / n, 0.1, k, h, cp(nz), cp(ang), cp(cen)); ang_all += ang; done += k
        d = s - cen; r = np.sqrt((d[:, :3] ** 2).sum(1)); w = np.ones(n, bool)
        for _ in range(8): Mb = w.sum() / n * M; rh = np.median(r[w]); w = 0.5 * (d[:, 3:] ** 2).sum(1) < G * Mb / np.sqrt(r * r + (0.77 * rh) ** 2)
        bound.append(float(w.sum() / n)); track.append([done * h * TU, *cen[:3].tolist()])
    th = np.arctan2(cen[1], cen[0]); core = np.median(ang_all[np.sqrt(((s - cen)[:, :3] ** 2).sum(1)) < 0.5]); o = np.zeros((n, 9)); o[:, :6] = s; o[:, 6] = ang_all - core
    nb = measure_centre(o); mb = bound[12] * M; now = np.concatenate([cen, [500, 0, 0, 0, 0, 0]]); rec = {}
    for sig in (5.0, 10.0, 20.0): rec[str(sig)] = np.nanmean([measure_centre(stream(fl, now, 0.0, 1.0, mb, a, sig, periods * P_, nrel=2000, seed=q)) for q in (1, 2, 3)], 0).tolist()
    boot = np.nanstd([measure_centre(o[np.random.default_rng(q).integers(0, n, n)]) for q in range(60)], 0); R = dict(case=case, seed=seed, n=n, period=P_, gyr=periods * P_, bound=bound, end=cen.tolist(), end_r=float(np.linalg.norm(cen[:3])), nbody=nb.tolist(), nbody_err=boot.tolist(), recipe=rec, diff10=(np.array(rec["10.0"]) - nb).tolist(), mass_used=mb, seconds=time.time() - t0)
    os.makedirs(os.path.join(HERE, "runs"), exist_ok=True); json.dump(R, open(os.path.join(HERE, "runs", f"nbody_{case}_{seed}.json"), "w"), indent=1); np.save(os.path.join(tempfile.gettempdir(), f"sgt1_nbody_{case}_{seed}.npy"), o)
    print(f"case {case} seed {seed}: {periods * P_:.2f} Gyr, bound at the end {bound[-1]:.2f}, dwarf ends at r = {R['end_r']:.1f} kpc; simulation {np.round(nb, 1)} +- {np.round(boot, 1)}; recipe at 5 / 10 / 20 km/s {[np.round(v, 1).tolist() for v in rec.values()]}  [{R['seconds']:.0f} s]", flush=True)
def cmd_ka1b():
    """recipe against the self-gravitating runs, from their saved ends"""
    say, R = Out(), {"cases": []}; t0 = time.time(); say("SGT1 KA1b: the recipe against a dwarf that holds itself together (AMENDMENT_A1.md). Recipe: 6000 stars a side, 3 draws, at least 8 stars a bin")
    pub = dict(b="published 57.2 +- 0.6, 100.3 +- 0.3, 110.6 +- 0.7", a="published 54.6 +- 1.0, 90.5 +- 1.2, 85.8 +- 1.3")
    for fn in sorted(glob.glob(os.path.join(HERE, "runs", "nbody_*.json"))):
        q = json.load(open(fn)); mk, M, a = NB[q["case"]]; fl = mk(); now = np.concatenate([q["end"], [500, 0, 0, 0, 0, 0]]); o = np.load(os.path.join(tempfile.gettempdir(), f"sgt1_nbody_{q['case']}_{q['seed']}.npy")); n = len(o); nb = measure_centre(o); bo = np.nanstd([measure_centre(o[np.random.default_rng(j).integers(0, n, n)]) for j in range(60)], 0); rec = {}
        for sig in (5.0, 10.0, 20.0): rec[sig] = np.nanmean([measure_centre(stream(fl, now, 0.0, 1.0, q["mass_used"], a, sig, q["gyr"], nrel=6000, seed=j)) for j in (1, 2, 3)], 0)
        d = rec[10.0] - nb; R["cases"].append(dict(case=q["case"], seed=q["seed"], nbody=nb.tolist(), nbody_err=bo.tolist(), recipe={str(k): v.tolist() for k, v in rec.items()}, diff=d.tolist(), ok=bool(np.all(np.abs(d) <= [3, 5, 5])), bound_end=q["bound"][-1], mass_used=q["mass_used"]))
        say(f"  case {q['case']} (draw {q['seed']}, {q['gyr']:.2f} Gyr, bound at the end {q['bound'][-1]:.2f}): simulation {nb.round(1)} +- {bo.round(1)}; recipe {rec[10.0].round(1)}, difference {d.round(1)} {'within' if R['cases'][-1]['ok'] else 'OUTSIDE'} the lines (5 km/s: {rec[5.0].round(1)}; 20 km/s: {rec[20.0].round(1)})" + (f"; {pub[q['case']]}" if q["case"] in pub else ""))
    R["ok"] = all(c["ok"] for c in R["cases"] if c["case"] in "abc"); R["accuracy"] = np.maximum(np.max([np.abs(c["diff"]) for c in R["cases"]], 0), [1.5, 3.0, 3.0]).tolist(); say(f"  KA1b {'PASS' if R['ok'] else 'FAIL'}; accuracy of the recipe used in the fits: {np.round(R['accuracy'], 2)}   [{time.time() - t0:.0f} s]"); save(R, say, "sgt1_ka1b")

# ---------------------------------------------------------------- the dwarf with living gravity (AMENDMENT_A2.md)
L.live.argtypes = [ctypes.POINTER(Gal), D_, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_double, ctypes.c_int, D_, D_, D_, D_, D_]; _UNIT = {}
def live(fl, now, Ml, al, m, a, tback, dt=0.003, n=6000, seed=1, orbit=False):
    K = max(20, int(round(tback / dt))); h = tback / K / TU
    if (n, seed) not in _UNIT: _UNIT[n, seed] = plummer(n, 1.0 / G, 1.0, np.random.default_rng(1000 + seed)); _UNIT[n, seed] -= _UNIT[n, seed].mean(0)
    s0 = _UNIT[n, seed].copy(); s0[:, :3] *= a; s0[:, 3:] *= math.sqrt(G * m / a); s0 = np.ascontiguousarray(s0); now = np.ascontiguousarray(np.asarray(now, float)); nz = np.cross(now[:3], now[3:6]); nz = np.ascontiguousarray(nz / np.linalg.norm(nz)); out, orb, mb = np.zeros((n, 9)), np.zeros((K + 1, 4)), np.zeros(K // 10 + 1)
    q = L.live(ctypes.byref(fl.g), cp(now), Ml, al, m / n, 0.1, K, h, n, cp(s0), cp(nz), cp(out), cp(orb), cp(mb)); assert q == n; return (out, orb, mb / m, tback / K) if orbit else out
def cmd_ka1c():
    """living gravity against the full simulation, run by run, each from that simulation's own end point (AMENDMENT_A4.md)"""
    say, R = Out(), {"cases": []}; t0 = time.time(); say("SGT1 KA1c: the dwarf with living gravity against the full simulation, run by run (AMENDMENT_A2.md to A4.md)"); pub = dict(b="; published (Gibbons et al.) 57.2 +- 0.6, 100.3 +- 0.3, 110.6 +- 0.7", a="; published 54.6 +- 1.0, 90.5 +- 1.2, 85.8 +- 1.3")
    for c in "abcd":
        fs = sorted(glob.glob(os.path.join(HERE, "runs", f"nbody_{c}_*.json"))); mk, M, a = NB[c]; fl = mk(); sm, lv = [], []
        for fn in fs:
            q = json.load(open(fn)); o = np.load(os.path.join(tempfile.gettempdir(), f"sgt1_nbody_{c}_{q['seed']}.npy")); sm.append(measure_centre(o)); now = np.concatenate([q["end"], [500, 0, 0, 0, 0, 0]]); lv.append(np.nanmean([measure_centre(live(fl, now, 0.0, 1.0, M, a, q["gyr"], n=12000, seed=j)) for j in (1, 2, 3)], 0))
        sm, lv = np.array(sm), np.array(lv); D = lv - sm; ok_ = np.isfinite(D).all(1); d = D[ok_].mean(0); e = D[ok_].std(0, ddof=1) / math.sqrt(ok_.sum()); ok = bool(np.all(np.abs(d) <= [3, 5, 5])); R["cases"].append(dict(case=c, simulation=sm.tolist(), live=lv.tolist(), used=ok_.tolist(), diff=d.tolist(), diff_err=e.tolist(), ok=ok)); say(f"  case {c}:"); 
        for x, y in zip(sm, lv): say(f"     simulation {x.round(1)}   living gravity {y.round(1)}   difference {(y - x).round(1)}")
        say(f"     average difference {d.round(1)} +- {e.round(1)} over {ok_.sum()} of {len(fs)}: {'within' if ok else 'OUTSIDE'} the lines; simulations average {sm[ok_].mean(0).round(1)}{pub.get(c, '')}")
    R["ok"] = all(c["ok"] for c in R["cases"] if c["case"] in "abc") and all(sum(c["used"]) >= 3 for c in R["cases"]); R["accuracy"] = np.maximum(np.max([np.abs(c["diff"]) for c in R["cases"]], 0), [1.5, 3.0, 3.0]).tolist(); say(f"  KA1c {'PASS' if R['ok'] else 'FAIL'}; accuracy used in the fits: {np.round(R['accuracy'], 2)}   [{time.time() - t0:.0f} s]"); save(R, say, "sgt1_ka1c")

# ---------------------------------------------------------------- the sky: PS1 RR Lyrae
PS1 = os.path.join(REPO, "_external_data", "ps1_rrlyrae_sesar2017_J_AJ_153_204", "table5_subset.tsv"); CELL = 0.5; DE = np.arange(15.0, 135.01, CELL); DC = 0.5 * (DE[1:] + DE[:-1]); NS = np.arange(2.0, 6.01, 0.5)
def ps1():
    o = []
    for l in open(PS1):
        if l[0] in "#\n-dR": continue
        q = l.split("\t")
        try: o.append((float(q[0]), float(q[1]), float(q[2]), float(q[4])))
        except ValueError: pass
    a = np.array(o); a = a[a[:, 2] > 0.9]; d = 10 ** (a[:, 3] / 5 - 2); n = F.icrs_basis(a[:, 0], a[:, 1])[0] @ F.RM.T; return a, d, F.P0 + d[:, None] * n
def back(c, n):
    r = np.sqrt(((F.P0 + DC[:, None] * sky(c, 0.0)) ** 2).sum(1)); p = DC ** 2 * np.maximum(r, 5.0) ** -n; return p / p.sum()
def em(H, B, mu, s, f, it=400, lo=0.0, hi=1e9, smax=12.0):
    """rows of H: histograms. Gaussian (mu, s, share f) on the fixed background B. Returns mu, s, f, log-likelihood"""
    mu, s, f = (np.full(len(H), float(v)) if np.isscalar(v) else v.copy() for v in (mu, s, f)); N = H.sum(1)
    for _ in range(it):
        g = np.exp(-0.5 * ((DC - mu[:, None]) / s[:, None]) ** 2) / (s[:, None] * math.sqrt(2 * math.pi)) * CELL; p = f[:, None] * g; w = p / (p + (1 - f[:, None]) * B + 1e-300) * H; W = w.sum(1) + 1e-9
        mu = np.clip((w * DC).sum(1) / W, lo, hi); s = np.clip(np.sqrt((w * (DC - mu[:, None]) ** 2).sum(1) / W), 0.03 * mu, smax); f = np.clip(W / N, 1e-4, 0.999)
    g = np.exp(-0.5 * ((DC - mu[:, None]) / s[:, None]) ** 2) / (s[:, None] * math.sqrt(2 * math.pi)) * CELL; return mu, s, f, (H * np.log(f[:, None] * g + (1 - f[:, None]) * B + 1e-300)).sum(1)
ARMS = dict(L=((30.0, 110.0), (30.0, 70.0)), T=((130.0, 200.0), (60.0, 130.0)))
def cmd_data(nboot=1000):
    say, R, t0 = Out(), {}, time.time(); a, d, pos = ps1(); lo, la, dd = lonlat(pos); say(f"SGT1 data: {len(a)} PS1 RR Lyrae with S3ab > 0.9; distances agree to {np.abs(dd / d - 1).max():.1e}"); rng = np.random.default_rng(12); boot = {}
    for arm, (wl, wd) in ARMS.items():
        e = np.arange(wl[0], wl[1] + 1e-9, 5.0); rows = []; rb = np.full((nboot, len(e) - 1), np.nan); r0 = np.full(len(e) - 1, np.nan); ph = np.zeros(len(e) - 1)
        for i in range(len(e) - 1):
            c = 0.5 * (e[i] + e[i + 1]); k = (np.abs(la) < 9.0) & (lo >= e[i]) & (lo < e[i + 1]); H = np.histogram(d[k], DE)[0].astype(float)[None]; ph[i] = plane((F.P0 + 60.0 * sky(c, 0.0)).reshape(1, 3))[1][0]
            if H.sum() < 20: rows.append(dict(lon=c, n=int(H.sum()))); continue
            best = None
            for n in NS:
                B = back(c, n)
                for m0 in np.arange(wd[0] + 3, wd[1], 6.0):
                    q = em(H, B, m0, 4.0, 0.2, 120, *wd)
                    if best is None or q[3][0] > best[0] + 1e-6: best = (q[3][0], n, q)
            n = best[1]; B = back(c, n); q = em(H, B, best[2][0], best[2][1], best[2][2], 600, *wd); L0 = max((H * np.log(back(c, m) + 1e-300)).sum() for m in NS); gain = float(q[3][0] - L0); D = float(q[0][0]); r0[i], ph[i] = (float(x[0]) for x in plane((F.P0 + D * sky(c, 0.0)).reshape(1, 3)))
            Hb = rng.poisson(np.repeat(H, nboot, 0)).astype(float); qb = em(Hb, B, np.full(nboot, D), np.full(nboot, float(q[1][0])), np.full(nboot, float(q[2][0])), 150, *wd); rb[:, i] = plane(F.P0 + qb[0][:, None] * sky(c, 0.0))[0]
            rows.append(dict(lon=c, n=int(H.sum()), bg=float(n), D=D, eD=float(qb[0].std()), width=float(q[1][0]), stars=float(q[2][0] * H.sum()), gain=gain, r=float(r0[i]), phi=float(ph[i]), er=float(rb[:, i].std())))
        ok = np.array([("D" in q) and q["gain"] >= 5.0 and q["stars"] >= MINN for q in rows]); r0[~ok] = np.nan; rb[:, ~ok] = np.nan; ph = np.degrees(np.unwrap(np.radians(ph))); er = np.array([q.get('er', 1.0) for q in rows]) + 0.3; t = top(r0, ph, er); boot[arm] = np.array([top(x, ph, er) for x in rb]); R[arm] = dict(rows=rows, r=t[0], phi=t[1], er=float(np.nanstd(boot[arm][:, 0])), ephi=float(np.nanstd(boot[arm][:, 1])), used=ok.tolist()); say(f"arm {arm}: longitudes {wl}, distances {wd}")
        for q, u in zip(rows, ok): say("   " + (f"{q['lon']:6.1f}  n {q['n']:4d}  D {q['D']:6.1f} +- {q['eD']:4.1f}  width {q['width']:4.1f}  stream stars {q['stars']:6.1f}  gain {q['gain']:6.1f}  r {q['r']:6.1f}  phi {q['phi']:7.1f} {'' if u else ' (not used)'}" if "D" in q else f"{q['lon']:6.1f}  n {q['n']} too few"))
        say(f"   top of the parabola: r = {t[0]:.2f} +- {R[arm]['er']:.2f} kpc at phi = {t[1]:.1f} +- {R[arm]['ephi']:.1f} deg")
    psi = abs((R["T"]["phi"] - R["L"]["phi"] + 180) % 360 - 180); b = np.abs((boot["T"][:, 1] - boot["L"][:, 1] + 180) % 360 - 180); R["obs"] = [R["L"]["r"], R["T"]["r"], psi]; R["err"] = [R["L"]["er"], R["T"]["er"], float(np.nanstd(b))]
    say(f"MY THREE NUMBERS: r_L {R['obs'][0]:.2f} +- {R['err'][0]:.2f}, r_T {R['obs'][1]:.2f} +- {R['err'][1]:.2f} kpc, psi {psi:.2f} +- {R['err'][2]:.2f} deg"); say("published: Belokurov 47.8 +- 0.5, 102.5 +- 2.5, 93.2 +- 3.5; Hernitschek (my conversion) 45.9, 98.4, 99.0")
    far = [all(abs(x - y) > z for x, y, z in ((R["obs"][j], B_[j], [5, 5, 6][j]), (R["obs"][j], H_[j], [5, 5, 6][j]))) for B_, H_ in (((47.8, 102.5, 93.2), (45.9, 98.4, 99.0)),) for j in range(3)]; R["ok"] = not any(far); say(f"differs from both published sets by more than 5 kpc or 6 deg: {far} -> {'usable' if R['ok'] else 'NO VERDICT until explained'}   [{time.time() - t0:.0f} s]"); save(R, say, "sgt1_data")

# ---------------------------------------------------------------- streams from the real dwarf's place, over the free numbers
BASE = [("d", 26.5, 1.0), ("v", 142.0, 2.0), ("pmra", -2.692, 0.03), ("pmdec", -1.359, 0.03), ("vs", 245.6, 3.0)]; FLAT = [("lm", 8.0, 9.69897), ("la", math.log10(0.2), math.log10(2.0)), ("tb", 1.5, 5.0), ("Ml", 0.0, 2.0)]
XTRA = dict(NFW2=[("lM", 11.3, 12.7), ("lc", math.log10(3.0), math.log10(40.0))], TF=[("v0", 140.0, 320.0), ("lrs", math.log10(2.0), 2.0), ("al", 0.0, 1.0)], rend=[("lrend", math.log10(25.0), math.log10(250.0))], e=[("e", 0.0, 0.06)], mb=[("mb", 0.5, 1.5)])
def spec(tag):
    """tag: MODEL or MODEL+knob or MODEL+disc. Returns model, knob, list of names, lower, upper (d and the measured numbers over wide ranges)"""
    m, _, kn = tag.partition("+"); L_ = [("d", 23.5, 29.5)] + [(n, c - 3 * s, c + 3 * s) for n, c, s in BASE[1:]] + FLAT + XTRA.get(m, []) + XTRA.get(kn, []); return m, kn, [x[0] for x in L_], np.array([x[1] for x in L_]), np.array([x[2] for x in L_])
def make_field(m, kn, q, disc_cache={}):
    if m == "NFW2": return field(m, nfw=(q["lM"], 10 ** q["lc"]))
    if m == "TF": return field(m, tf=(q["v0"], 10 ** q["lrs"], q["al"]))
    if kn == "rend": return field(m, rend=10 ** q["lrend"])
    if kn in ("e", "mb"): return field(m, **{kn: q[kn]})
    if (m, kn) not in disc_cache: disc_cache[m, kn] = field(m, disc=(kn == "disc"))
    return disc_cache[m, kn]
def run_one(fl, q, n=6000, dt=0.004, seed=1, raw=False):
    vs = np.array([F.VSUN[0], q["vs"], F.VSUN[2]]); now = np.concatenate([body(SGR, vsun=vs, d=q["d"], v=q["v"], pmra=q["pmra"], pmdec=q["pmdec"]), body(LMC, vsun=vs)]); M = max(q["Ml"], 0.0) * 1e11
    o = live(fl, now, M, 8.5 * max(M / 1e11, 1e-3) ** 0.6, 10 ** q["lm"], 10 ** q["la"], q["tb"], n=n, dt=dt, seed=seed); return o if raw else measure(o)
def cmd_train(tag, N=1400, seed=0, near=None, width=0.25):
    """N streams spread evenly over the free numbers (Sobol), or in a cloud round one point"""
    from scipy.stats import qmc
    m, kn, names, lo, hi = spec(tag); t0 = time.time(); u = qmc.Sobol(len(names), seed=77 + seed).random(int(2 ** math.ceil(math.log2(N))))[:N]; X = lo + u * (hi - lo)
    if near is not None: X = np.clip(near + (u - 0.5) * 2 * width * (hi - lo), lo, hi)
    if near is None and seed > 0:   # later sets: dwarfs that do make a stream, and fields with a believable curve only
        u = qmc.Sobol(len(names), seed=77 + seed).random(2 ** 15); X = lo + u * (hi - lo); j = [names.index(k) for k in ("lm", "la", "tb")]
        for a, l_, h_ in zip(j, (8.6, -0.3, 2.2), (9.69897, 0.30103, 5.0)): X[:, a] = l_ + u[:, a] * (h_ - l_)
        if m in ("NFW2", "TF"):
            keep = []
            for x in X:
                q = dict(zip(names, x)); V = np.sqrt(np.interp([12.0, 20.0, 50.0, 100.0], RG, v2_model(m, nfw=(q["lM"], 10 ** q["lc"])) if m == "NFW2" else v2_model("TF", tf=(q["v0"], 10 ** q["lrs"], q["al"]))))
                if 170 < V[0] < 260 and 160 < V[1] < 250 and 130 < V[2] < 240 and 90 < V[3] < 230: keep.append(x)
                if len(keep) >= N: break
            X = np.array(keep)
        X = X[:N]; N = len(X)
    Y = np.full((N, 3), np.nan)
    for i in range(N): q = dict(zip(names, X[i])); Y[i] = run_one(make_field(m, kn, q), q, seed=1 + i % 7)
    fn = os.path.join(HERE, "runs", f"train_{tag.replace('+', '_')}_{seed}.npz"); np.savez_compressed(fn, X=X, Y=Y, names=np.array(names), lo=lo, hi=hi); print(f"{tag} set {seed}: {N} streams, {np.isfinite(Y).all(1).mean():.2f} with both turns, medians {np.nanmedian(Y, 0).round(1)}  [{time.time() - t0:.0f} s]", flush=True)

# ---------------------------------------------------------------- the comparison: a smooth map of the three numbers over the free numbers, checked by direct runs
class Map:
    """Gaussian-process map of (r_L, r_T, psi) over the unit cube of the free numbers; hyperparameters from 500 streams, prediction from all"""
    def __init__(s, X, Y, lo, hi):
        from sklearn.gaussian_process import GaussianProcessRegressor as GPR
        from sklearn.gaussian_process.kernels import RBF, WhiteKernel, ConstantKernel as CK
        import warnings as W_
        ok = np.isfinite(Y).all(1) & (Y[:, 0] > 15) & (Y[:, 0] < 110) & (Y[:, 1] > 35) & (Y[:, 1] < 260); s.lo, s.hi = lo, hi; U = (X[ok] - lo) / (hi - lo); s.U = U; from sklearn.ensemble import GradientBoostingClassifier as GB; s.gb = GB(n_estimators=150, max_depth=3, subsample=0.7, random_state=2).fit((X - lo) / (hi - lo), ok) if 0 < ok.mean() < 1 else None; s.n = int(ok.sum()); s.k = []; s.cv = []; nd = U.shape[1]; rng = np.random.default_rng(5); sub = rng.permutation(len(U))[:500]
        for j in range(3):
            y = Y[ok, j]; t = np.log(y) if j < 2 else y / 100.0; mu, sd = t.mean(), t.std(); z = (t - mu) / sd
            with W_.catch_warnings():
                W_.simplefilter("ignore"); g = GPR(CK(4.0, (0.1, 100)) * RBF(np.full(nd, 2.0), (0.1, 60.0)) + WhiteKernel(0.05, (1e-4, 1.0)), normalize_y=False, n_restarts_optimizer=0, random_state=1).fit(U[sub], z[sub])
            th = g.kernel_; c = th.k1.k1.constant_value; l = np.atleast_1d(th.k1.k2.length_scale); w = th.k2.noise_level; A = U / l; K = c * np.exp(-0.5 * ((A[:, None] - A[None]) ** 2).sum(-1)) + w * np.eye(len(U)); iK = np.linalg.inv(K); al = iK @ z; loo = al / np.diag(iK); s.k.append((c, l, al, mu, sd)); s.cv.append(float(1.4826 * np.median(np.abs(loo)) * sd * (np.median(y) if j < 2 else 100.0)))
    def seen(s, X):
        """chance that both turns can be measured in a stream made here"""
        return np.ones(len(X)) if s.gb is None else s.gb.predict_proba((np.atleast_2d(X) - s.lo) / (s.hi - s.lo))[:, 1]
    def __call__(s, X):
        U = (np.atleast_2d(X) - s.lo) / (s.hi - s.lo); o = np.zeros((len(U), 3))
        for j, (c, l, al, mu, sd) in enumerate(s.k):
            A, B = U / l, s.U / l; d2 = (A ** 2).sum(1)[:, None] + (B ** 2).sum(1)[None] - 2 * A @ B.T; t = (c * np.exp(-0.5 * np.maximum(d2, 0))) @ al * sd + mu; o[:, j] = np.exp(t) if j < 2 else t * 100.0
        return o
def sets(tag):
    X, Y = [], []
    for fn in sorted(glob.glob(os.path.join(HERE, "runs", f"train_{tag.replace('+', '_')}_[0-9]*.npz"))): q = np.load(fn); X.append(q["X"]); Y.append(q["Y"])
    return np.vstack(X), np.vstack(Y)
def obs_table():
    """my three numbers when every stream distance is multiplied by s"""
    q = json.load(open(os.path.join(HERE, "sgt1_data.json"))); S_ = np.arange(0.84, 1.1601, 0.02); T = []
    for s in S_:
        w = []
        for arm in "LT":
            rows, use = q[arm]["rows"], q[arm]["used"]; P_ = [plane((F.P0 + s * x.get("D", 60.0) * sky(x["lon"], 0.0)).reshape(1, 3)) for x in rows]; r = np.array([float(a[0]) if u else np.nan for (a, b), u in zip(P_, use)]); ph = np.degrees(np.unwrap(np.radians([float(b[0]) for a, b in P_]))); w.append(top(r, ph, np.array([x.get("er", 1.0) for x in rows]) + 0.3))
        T.append([w[0][0], w[1][0], abs((w[1][1] - w[0][1] + 180) % 360 - 180)])
    return S_, np.array(T), np.array(q["err"])
VAR = dict(main={}, v1=dict(Ml=0.0), v2=dict(Ml=1.5), v3=dict(obs=((47.8, 102.5, 93.2), (0.5, 2.5, 3.5))), v4=dict(obs=((45.9, 98.4, 99.0), (0.5, 1.3, 1.3))), v5=dict(scale=0.95), v6b=dict(lmin=9.0), v8=dict(dfree=True))
class Chi:
    def __init__(s, names, lo, hi, var="main", acc=None):
        s.names, s.lo, s.hi, s.v = names, lo, hi, VAR[var]; s.S_, s.T, e = obs_table(); s.acc = np.array(json.load(open(os.path.join(HERE, "sgt1_ka1c.json")))["accuracy"] if acc is None else acc); s.ix = {n: i for i, n in enumerate(names)}
        if "obs" in s.v: r1 = s.T[np.argmin(np.abs(s.S_ - 1.0))]; s.T = s.T / r1 * np.array(s.v["obs"][0]); e = np.array(s.v["obs"][1])
        s.err = np.hypot(e, s.acc)
    def obs(s, sc): sc = np.atleast_1d(sc) * s.v.get("scale", 1.0); return np.stack([np.interp(sc, s.S_, s.T[:, j]) for j in range(3)], 1)
    def clean(s, X):
        X = np.clip(np.atleast_2d(X).copy(), np.append(s.lo, 0.90), np.append(s.hi, 1.10))
        if "Ml" in s.v: X[:, s.ix["Ml"]] = s.v["Ml"]
        if "lmin" in s.v: X[:, s.ix["lm"]] = np.maximum(X[:, s.ix["lm"]], s.v["lmin"])
        return X
    def prior(s, X):
        p = ((X[:, -1] - 1) / 0.03) ** 2
        for n, c, w in BASE:
            if n == "d":
                if not s.v.get("dfree"): p = p + ((X[:, s.ix[n]] - c * X[:, -1] * s.v.get("scale", 1.0)) / w) ** 2
                else: p = p + 1e3 * (np.maximum(24.0 - X[:, s.ix[n]], 0) + np.maximum(X[:, s.ix[n]] - 29.0, 0)) ** 2
            else: p = p + ((X[:, s.ix[n]] - c) / w) ** 2
        return p
    def __call__(s, X, Y): return (((Y - s.obs(X[:, -1])) / s.err) ** 2).sum(1) + s.prior(X)
def search(gp, ch, seeds=3, rounds=45, n=1500):
    """cross-entropy search on the map; returns the best point of each start (last column: distance scale)"""
    out = []
    for sd in range(seeds):
        rng = np.random.default_rng(300 + sd); lo, hi = np.append(ch.lo, 0.94), np.append(ch.hi, 1.06); X = lo + rng.random((8 * n, len(lo))) * (hi - lo)
        for nme, c, w in BASE: X[:, ch.ix[nme]] = rng.normal(c, w, len(X))
        X = ch.clean(X); best = (1e9, None)
        for r in range(rounds):
            f = ch(X, gp(X[:, :-1])) + 40.0 * np.maximum(0.6 - gp.seen(X[:, :-1]), 0); o = np.argsort(f)[: max(40, len(X) // 12)]
            if f[o[0]] < best[0]: best = (float(f[o[0]]), X[o[0]].copy())
            m, C = X[o].mean(0), np.cov(X[o].T) + np.diag((1e-4 * (hi - lo)) ** 2); X = ch.clean(np.vstack([rng.multivariate_normal(m, 1.6 * C, n), best[1][None]]))
        out.append(best)
    return sorted(out, key=lambda b: b[0])
def direct(tag, x, nseed=4, n=12000, skywin=False):
    """the three numbers of one point from direct runs, averaged over draws; also with the longitude windows the sky allows"""
    m, kn, names, lo, hi = spec(tag); q = dict(zip(names, x)); fl = make_field(m, kn, q); a, b = [], []
    for sd in range(nseed): o = run_one(fl, q, n=n, dt=0.003, seed=20 + sd, raw=True); a.append(measure(o)); b.append(measure(o, wl=(30.0, 110.0), wt=(130.0, 185.0)))
    a, b = np.array(a), np.array(b); return a, b
def cmd_fit(tag, variants="main,v1,v2,v3,v4,v5,v6b,v8", rounds=2):
    t0 = time.time(); m, kn, names, lo, hi = spec(tag); from scipy.stats import chi2
    res = {}; X, Y = sets(tag); gp = Map(X, Y, lo, hi); print(f"{tag}: {gp.n} of {len(X)} streams usable; left-out errors of the map {np.round(gp.cv, 2)}  [{time.time() - t0:.0f} s]", flush=True)
    for v in variants.split(","):
        ch = Chi(names, lo, hi, v); best = None; X2, Y2, g2 = X, Y, gp
        for rd in range(rounds):
            ok_ = np.where(np.isfinite(Y2).all(1))[0]; Z_ = ch.clean(np.hstack([X2[ok_], np.ones((len(ok_), 1))])); same = np.abs(Z_[:, :-1] - X2[ok_]).max(1) < 1e-9; cz = np.where(same, ch(Z_, Y2[ok_]), 1e9); near_ = [(float(cz[j]), Z_[j]) for j in np.argsort(cz)[:2] if cz[j] < 1e8]   # also the two best streams actually made
            for c0, x in search(g2, ch, seeds=2) + near_:
                a, b = direct(tag, x[:-1]); k = np.isfinite(a).all(1)
                if k.sum() < 3: continue
                y = a[k].mean(0); c = float(ch(x[None], y[None])[0]); d = float((((y - ch.obs(x[-1])[0]) / ch.err) ** 2).sum())
                if best is None or c < best["chi2"]: best = dict(chi2=c, chi2_data=d, chi2_prior=c - d, map=c0, x=x.tolist(), num=y.tolist(), num_err=(a[k].std(0) / math.sqrt(k.sum())).tolist(), num_skywin=np.nanmean(b, 0).tolist(), obs=ch.obs(x[-1])[0].tolist(), err=ch.err.tolist(), turns=int(k.sum()))
            if rd < rounds - 1:   # streams in a cloud round the best point, then a new map
                from scipy.stats import qmc
                x = np.array(best["x"][:-1]) if best else search(g2, ch, seeds=1)[0][1][:-1]; u = qmc.Sobol(len(names), seed=9).random(128); Xn = ch.clean(np.hstack([np.clip(x + (u - 0.5) * 0.5 * (hi - lo), lo, hi), np.ones((128, 1))]))[:, :-1]; Yn = np.array([run_one(make_field(m, kn, dict(zip(names, q))), dict(zip(names, q)), seed=1 + i % 7) for i, q in enumerate(Xn)]); X2, Y2 = np.vstack([X2, Xn]), np.vstack([Y2, Yn]); g2 = Map(X2, Y2, lo, hi)
        if best is None: res[v] = dict(chi2=None, word="NO TURN FOUND"); print(f"  {v}: no point with both turns", flush=True); continue
        best["p"] = float(chi2.sf(best["chi2"], 3)); best["word"] = "PASSES" if best["p"] >= 0.05 else "LEANS AGAINST" if best["p"] >= 0.0027 else "FAILS"; best["names"] = names + ["scale"]; res[v] = best; q = dict(zip(best["names"], best["x"]))
        print(f"  {v:5s} chi2 {best['chi2']:6.2f} (data {best['chi2_data']:.2f}, priors {best['chi2_prior']:.2f}) p {best['p']:.2g} {best['word']:13s} stream {np.round(best['num'], 1)} (sky windows {np.round(best['num_skywin'], 1)}) against {np.round(best['obs'], 1)} +- {np.round(best['err'], 1)} | " + ", ".join(f"{k} {w:.3g}" for k, w in q.items()) + f"  [{time.time() - t0:.0f} s]", flush=True)
        json.dump(dict(tag=tag, cv=gp.cv, usable=gp.n, results=res), open(os.path.join(HERE, "runs", f"fit_{tag.replace('+', '_')}.json"), "w"), indent=1)

# ---------------------------------------------------------------- what curve does the stream itself want? (free curve TF, and NFW2), without counting any star
RV_ = np.array([15.0, 20.0, 30.0, 40.0, 50.0, 60.0, 75.0, 90.0, 100.0])
def walkers(gp, ch, nw=300, steps=1500, seed=4, cloud=None):
    """differential-evolution chains on the map: chi^2 of the data and the priors, flat in every other free number inside its range"""
    rng = np.random.default_rng(seed); lo, hi = np.append(ch.lo, 0.90), np.append(ch.hi, 1.10); st = search(gp, ch, seeds=2, rounds=30); X = ch.clean(np.vstack([b[1] + rng.normal(0, 0.05, (nw // 2, len(lo))) * (hi - lo) for b in st])); nw = len(X)
    ex = (lambda X: 0.0) if cloud is None else (lambda X: ((X[:, ch.ix["Ml"]] - cloud[0]) / cloud[1]) ** 2); pen = lambda X: 40.0 * np.maximum(0.6 - gp.seen(X[:, :-1]), 0); f = ch(X, gp(X[:, :-1])) + ex(X) + pen(X); keep = []; acc = 0; g0 = 2.38 / math.sqrt(2 * len(lo))
    for t in range(steps):
        a, b = rng.integers(0, nw, nw), rng.integers(0, nw, nw); g = 1.0 if t % 10 == 0 else g0; Z = X + g * (X[a] - X[b]) + rng.normal(0, 1e-4, X.shape) * (hi - lo); inside = ((Z >= lo) & (Z <= hi)).all(1); Z = ch.clean(Z); fz = np.where(inside, ch(Z, gp(Z[:, :-1])) + ex(Z) + pen(Z), 1e9); u = np.log(rng.random(nw)) < 0.5 * (f - fz); X = np.where(u[:, None], Z, X); f = np.where(u, fz, f); acc += u.mean()
        if t >= steps // 3 and t % 10 == 0: keep.append(X.copy())
    return np.vstack(keep), acc / steps
def curves(m, names, C):
    V = []
    for x in C: q = dict(zip(names, x)); fl_ = v2_model(m, nfw=(q["lM"], 10 ** q["lc"])) if m == "NFW2" else v2_model("TF", tf=(q["v0"], 10 ** q["lrs"], q["al"])); V.append(np.sqrt(np.interp(RV_, RG, fl_)))
    return np.array(V)
def cmd_curve(tag):
    say, R, t0 = Out(), {}, time.time(); m, kn, names, lo, hi = spec(tag); X, Y = sets(tag); gp = Map(X, Y, lo, hi); say(f"SGT1 the curve the stream wants, field family {tag}: {gp.n} streams, left-out errors of the map {np.round(gp.cv, 2)}"); fb = {f: [field(f).vc(r) for r in RV_] for f in ("B_canonical", "B_alt", "H")}
    for nme, var, cl in (("no Cloud", "v1", None), ("Cloud 1.3 +- 0.3e11", "main", (1.3, 0.3)), ("Cloud free 0 to 2e11", "main", None)):
        ch = Chi(names, lo, hi, var); C, ac = walkers(gp, ch, cloud=cl); C = C[np.random.default_rng(1).permutation(len(C))[:3000]]; V = curves(m, names, C); q = np.percentile(V, [16, 50, 84], 0); M = V ** 2 * RV_ / G / 1e11; qm = np.percentile(M, [16, 50, 84], 0); cor = np.corrcoef(np.log(V).T)
        R[nme] = dict(r=RV_.tolist(), V=q.tolist(), M=qm.tolist(), cov_lnV=np.cov(np.log(V).T).tolist(), accept=ac, Ml=np.percentile(C[:, names.index("Ml")], [16, 50, 84]).tolist(), slope_30_90=np.percentile(np.log(V[:, 7] / V[:, 2]) / math.log(3.0), [2.5, 16, 50, 84, 97.5]).tolist(), above={f: [float(np.mean(V[:, j] > fb[f][j])) for j in range(len(RV_))] for f in fb})
        say(f" {nme} (moves accepted {ac:.2f}; Cloud {np.round(R[nme]['Ml'], 2)}):"); say("    r      " + " ".join(f"{r:7.0f}" for r in RV_)); say("    V      " + " ".join(f"{v:7.1f}" for v in q[1])); say("    -/+    " + " ".join(f"{a:3.0f}/{b:<3.0f}" for a, b in zip(q[1] - q[0], q[2] - q[1])))
        for f in fb: say(f"    {f:11s}" + " ".join(f"{v:7.1f}" for v in fb[f]) + "   share of the stream's curves above it: " + " ".join(f"{a:.2f}" for a in R[nme]["above"][f]))
        say(f"    mass inside 50 / 100 kpc {qm[1][4]:.2f} (-{qm[1][4] - qm[0][4]:.2f} +{qm[2][4] - qm[1][4]:.2f}) / {qm[1][8]:.2f} (-{qm[1][8] - qm[0][8]:.2f} +{qm[2][8] - qm[1][8]:.2f}) e11; slope of ln V from 30 to 90 kpc {R[nme]['slope_30_90'][2]:.3f} [{R[nme]['slope_30_90'][1]:.3f}, {R[nme]['slope_30_90'][3]:.3f}] (form B canonical {math.log(fb['B_canonical'][7] / fb['B_canonical'][2]) / math.log(3):.3f}, alt {math.log(fb['B_alt'][7] / fb['B_alt'][2]) / math.log(3):.3f})")
    if m == "TF":
        a, b = R["no Cloud"]["M"], R["Cloud 1.3 +- 0.3e11"]["M"]; z1 = (a[1][8] - 4.1) / math.hypot(0.7, 0.5 * (a[2][8] - a[0][8])); z2 = (b[1][8] - 5.6) / math.hypot(0.4, 0.5 * (b[2][8] - b[0][8])); R["KA3"] = dict(z=[z1, z2], ok=bool(abs(z1) <= 2 and abs(z2) <= 2)); say(f" KA3: mass inside 100 kpc without the Cloud against 4.1 +- 0.7 (Gibbons): {z1:+.1f}; with it against 5.6 +- 0.4 (Vasiliev): {z2:+.1f} -> {'met' if R['KA3']['ok'] else 'MISSED'}")
    say(f"[{time.time() - t0:.0f} s]"); save(R, say, f"sgt1_curve_{tag.replace('+', '_')}")

if __name__ == "__main__":
    c = sys.argv[1] if len(sys.argv) > 1 else "help"
    if c == "known": cmd_known()
    elif c == "nbody": cmd_nbody(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 1)
    elif c == "ka1b": cmd_ka1b()
    elif c == "ka1c": cmd_ka1c()
    elif c == "data": cmd_data()
    elif c == "curve": cmd_curve(sys.argv[2])
    elif c == "fit": cmd_fit(sys.argv[2], *sys.argv[3:4])
    elif c == "train": cmd_train(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 1400, int(sys.argv[4]) if len(sys.argv) > 4 else 0)
    else: print(__doc__)
