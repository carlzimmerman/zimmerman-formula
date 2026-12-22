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
import numpy as np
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
L = lib(); L.stream.argtypes = [ctypes.POINTER(Gal), D_, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_double, ctypes.c_int, ctypes.c_double, ctypes.c_int, ctypes.POINTER(ctypes.c_int), D_, D_, D_, D_]
cp = lambda a: a.ctypes.data_as(D_)
class Field:
    """a spherical field from V^2(r) on RG; disc = (list of M, a, b; bulge mass, scale; a0) switches to flat discs with the law at every point"""
    def __init__(s, V2, disc=None):
        s.V2 = V2; s.T = np.ascontiguousarray(V2 / RG ** 2); s.T[:3] = s.T[3]; s.P = np.ascontiguousarray(np.gradient(V2 / RG, RG)); s.d = np.zeros(3) if disc is None else np.array(disc[0], float).ravel()
        s.g = Gal(0 if disc is None else 1, len(RG), DR, cp(s.T), cp(s.P), cp(s.d), len(s.d) // 3, 0.0 if disc is None else disc[1], 1.0 if disc is None else disc[2], 1.0 if disc is None else disc[3])
    def vc(s, r): return math.sqrt(np.interp(r, RG, s.V2))
    def mass(s, r): return s.vc(r) ** 2 * r / G
def stream(fl, now, Ml, al, m, a, sig, tback, dt=0.002, nrel=700, seed=1, strip=None, orbit=False):
    """tback, dt in Gyr. strip: None = steady; else width (Gyr) of the bursts at the dwarf's closest passages"""
    K = max(10, int(round(tback / dt))); h = tback / K / TU; rng = np.random.default_rng(seed); gs = np.ascontiguousarray(rng.standard_normal((nrel * 2, 3))); nz = np.cross(now[:3], now[3:6]); nz = np.ascontiguousarray(nz / np.linalg.norm(nz))
    rel = (np.arange(nrel) * (K / nrel)).astype(np.int32); out = np.zeros((2 * nrel, 9)); orb = np.zeros((K + 1, 4)); now = np.ascontiguousarray(np.asarray(now, float)); I_ = ctypes.POINTER(ctypes.c_int)
    if strip is not None:
        L.stream(ctypes.byref(fl.g), cp(now), Ml, al, m, a, sig, K, h, 1, rel[:1].ctypes.data_as(I_), cp(gs), cp(nz), cp(out), cp(orb)); r = orb[:, 0]; p = [i for i in range(1, K) if r[i] <= r[i - 1] and r[i] < r[i + 1]]
        if p: t = np.sort(np.clip(np.concatenate([i + rng.standard_normal(nrel // len(p) + 1) * strip / (tback / K) for i in p])[:nrel], 0, K - 1)); rel = np.ascontiguousarray(t.astype(np.int32))
    n = L.stream(ctypes.byref(fl.g), cp(now), Ml, al, m, a, sig, K, h, nrel, rel.ctypes.data_as(I_), cp(gs), cp(nz), cp(out), cp(orb)); assert n == 2 * nrel; return (out, orb, tback / K) if orbit else out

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
def top(r, ph, half=25.0):
    """top of a parabola through r(phi) within half degrees of the largest r; phi unwrapped, degrees"""
    ok = np.isfinite(r)
    if ok.sum() < 5: return np.nan, np.nan
    r, ph = r[ok], ph[ok]; i = int(np.argmax(r)); k = np.abs(ph - ph[i]) <= half
    if k.sum() < 4: return np.nan, np.nan
    c = np.polyfit(ph[k] - ph[i], r[k], 2)
    if c[0] >= 0: return np.nan, np.nan
    x = -c[1] / (2 * c[0]); return (c[2] - c[1] ** 2 / (4 * c[0]), ph[i] + x) if abs(x) <= half + 10 else (np.nan, np.nan)
def bins(pos, win, minn=4, bmax=20.0, dscale=1.0):
    lo, la, d = lonlat(pos); e = np.arange(win[0], win[1] + 1e-9, 5.0); r, p = np.full(len(e) - 1, np.nan), np.zeros(len(e) - 1); k0 = np.abs(la) <= bmax
    for i in range(len(e) - 1):
        c = 0.5 * (e[i] + e[i + 1]); k = k0 & (lo >= e[i]) & (lo < e[i + 1]); D = np.median(d[k]) if k.sum() >= minn else np.nan; r[i], p[i] = plane((F.P0 + (D if np.isfinite(D) else 60.0) * sky(c, 0.0)).reshape(3))
    return r, np.degrees(np.unwrap(np.radians(p)))
def measure(out, wl=(5.0, 170.0), wt=(95.0, 330.0)):
    """r_L, r_T, psi of a computed stream; arms by the angle ahead of or behind the dwarf, first turn only"""
    a = np.degrees(out[:, 6]); A = out[(a > 15) & (a < 300)]; T = out[(a < -15) & (a > -320)]
    if len(A) < 30 or len(T) < 30: return np.full(3, np.nan)
    rl, pl = top(*bins(A[:, :3], wl)); rt, pt = top(*bins(T[:, :3], wt)); return np.array([rl, rt, abs((pt - pl + 180.0) % 360.0 - 180.0)])
def measure_centre(out):
    """the same for a watcher at the Galactic centre (KA1): 5 degree bins of the angle along the stream itself"""
    a = np.degrees(out[:, 6]); r = np.sqrt((out[:, :3] ** 2).sum(1)); q = []
    for s in (1, -1):
        e = np.arange(15.0, 300.1, 5.0); m = np.array([np.median(r[(s * a >= x) & (s * a < x + 5)]) if np.sum((s * a >= x) & (s * a < x + 5)) >= 4 else np.nan for x in e]); q.append(top(m, e + 2.5))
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
if __name__ == "__main__":
    c = sys.argv[1] if len(sys.argv) > 1 else "help"
    if c == "known": cmd_known()
    elif c == "nbody": cmd_nbody(sys.argv[2], int(sys.argv[3]) if len(sys.argv) > 3 else 1)
    else: print(__doc__)
