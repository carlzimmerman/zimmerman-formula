#!/usr/bin/env python3
"""DR4FM1 library: a companion forward model calibrated in the Newtonian window (0.3-2 kAU), then used to predict the
wide pairs (2-30 kAU) with no gravity parameter.  Criteria: FROZEN_CRITERIA.md (committed alone first).

Record code imported read-only: td1_lib (DR4TD1) and through it fa2_lib (DR4FA2), tr1_core (DR4TR1, populations and the
H4 detector model of DR4CS1), pz1_scan (DR4PZ1: sample loader, observe, cut_win), sx1_run, cs1_mocks, nz1_run.
This lane's own copies (with the nuisance switches of the criteria, section 4): the star response (blend RUWE term), the
mock (mass scale, parallax zero point, proper-motion error scale and noise floor, templates at amplitude A), the orbit pool
(eccentricity law e^alpha) and the conditioned sky.

No function here forms a DATA velocity except `data_vt`, which only fm1_data.py calls.  The configuration is built with
the data's relative proper motions set to zero (they do not enter the configuration).
POST HOC, information only.  kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import csv, math, os, signal, zlib
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(HERE, "work")
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_04", "DR4TD1_distance_trend_and_companion_model"))
import td1_lib as D  # noqa: E402  (read-only)
sys.path.pop(0)
L, T, PZ, CM, wbp, H4 = D.L, D.T, D.PZ, D.CM, D.wbp, D.H4
SX, nz = L.SX, L.nz
G, MSUN, KAU, VTCAP = L.G, L.MSUN, L.KAU, L.VTCAP
HDR = ("POST HOC (earlier lanes saw these velocities), information only. The registered Gaia DR4 wide-binary label stays "
       "UNDECIDED on both footings. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. "
       "Adopts nothing.")
TAGS = ("U", "V")

# ------------------------------------------------------------------ frozen constants (criteria sections 2-6)
SEED0 = 46_100_000_000
FAMID = {"DES": 1, "TPL": 2, "M0": 3, "MHI": 4, "MLO": 5, "MMS": 6, "MND": 7, "MP": 8, "REP": 9}
NPOOL = 2_000_000
SEED_POOL = 46_199_000_001
RUWE_EDGES = (1.0127, 1.0386, 1.15)
TH_EDGES = (2.5, 4.0)
SEP_CLOSE = (0.3, 0.5, 0.75, 1.0, 1.5, 2.0)
SEP_WIDE = (2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0)
DSL = ((0.0, 150.0), (150.0, 250.0), (250.0, 350.0), (350.0, 500.0))
NMAG = 3
BL_TH0 = 2.0      # arcsec, blend-term scale
BL_POW = 4.0

# nuisance vector theta (criteria section 4): name, design low, design high, prior ('flat', lo, hi) or ('gauss', mu, sd)
PAR = [
    ("f", 0.0, 2.5, ("flat", 0.0, 2.5)),          # companion fraction scale (DR4TR1 central 1, bracket 0.75-1.5)
    ("muP", 4.0, 6.0, ("flat", 4.0, 6.0)),        # mean log10 P/day (DR4TR1 central 5.03, bracket 4.6-5.4)
    ("gq", -1.0, 1.0, ("flat", -1.0, 1.0)),       # mass-ratio slope (DR4TR1 central 0, bracket +-0.5)
    ("bbl", 0.0, 0.4, ("flat", 0.0, 0.4)),        # blended-light RUWE term amplitude (departure D2)
    ("ms", 0.85, 1.20, ("gauss", 0.958, 0.040)),  # true / assumed mass (BMS1 r = 0.958 +- 0.010, widened)
    ("zp", -0.04, 0.12, ("gauss", 0.036, 0.020)),  # DR4 parallax too small by zp mas (DR4PZ1 Q1 +0.036, range -0.005..0.076)
    ("alpha", 0.5, 2.3, ("gauss", 1.39, 0.12)),    # eccentricity law p(e) ~ e^alpha (DR4EC1 1.39 +- 0.06, widened)
    ("es", 0.9, 1.5, ("flat", 0.9, 1.5)),          # proper-motion error scale (DR4NZ1 scanned 1.3)
    ("nd", 0.0, 0.08, ("flat", 0.0, 0.08)),        # proper-motion noise floor per star per axis, mas/yr
]
PNAMES = [p[0] for p in PAR]
NPAR = len(PAR)
LO = np.array([p[1] for p in PAR]); HI = np.array([p[2] for p in PAR])
CENTRE = dict(f=1.0, muP=5.03, gq=0.0, bbl=0.0, ms=0.958, zp=0.036, alpha=1.39, es=1.0, nd=0.0)
OFF = dict(f=0.0, bbl=0.0, es=1.0, nd=0.0)   # "component off" values for the flat-prior components (section 7)

TEMPLATES = {"TP6c": ("TP6", "canonical", 1.0725), "TP6a": ("TP6", "alt", 1.0900),
             "THATc": ("THAT", "canonical", 1.1375), "THATa": ("THAT", "alt", 1.1575),
             "BLc": ("BL", "canonical", None), "BLa": ("BL", "alt", None)}
FOOT_T = {"canonical": ("TP6c", "THATc", "BLc"), "alt": ("TP6a", "THATa", "BLa")}
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}


class Stop(Exception):
    pass


_STOP = {"flag": False}


def _term(signum, frame):
    _STOP["flag"] = True


def install_sigterm():
    signal.signal(signal.SIGTERM, _term)


def stopping():
    return _STOP["flag"]


def free_disk_gb():
    st = os.statvfs(ROOT)
    return st.f_bavail * st.f_frsize / 1e9


def atomic_save(path, **arrs):
    tmp = path + ".tmp.npz"
    np.savez(tmp, **arrs)
    os.replace(tmp, path)


def rss_gb():
    import resource
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1e9   # bytes on macOS


# ------------------------------------------------------------------ configuration (no velocity)
CAT = {"U": PZ.CAT_U, "V": PZ.CAT_V}
EXT = {"U": PZ.EXT_U, "V": PZ.EXT_V}


def build_config(t):
    """one sample's configuration (fa2_lib.load + transformed2 at a = 1, b = 0), with the data's relative proper motions
    replaced by zero so that no data velocity is formed; per-star ruwe and ipd_frac_multi_peak added.  Saved to work/."""
    sm = PZ.load_sample(t, CAT[t], EXT[t])
    if t == "V":
        assert sm["sha"].startswith("f1e214a6aaa8221a")
    rows = list(csv.DictReader(open(CAT[t])))
    ruwe_max = np.array([float(r["ruwe_max"]) for r in rows]); del rows
    S = np.load(os.path.join(EXT[t], "stage_A.npz"))
    sid = S["source_id"]; o = np.argsort(sid)
    ex = {}
    for k, ids in (("1", sm["sid1"]), ("2", sm["sid2"])):
        j = o[np.searchsorted(sid[o], ids)]
        assert np.all(sid[j] == ids)
        ex["ruwe" + k] = np.asarray(S["ruwe"][j], float)
        ex["ipd" + k] = np.asarray(S["ipd_frac_multi_peak"][j], float)
        ex["bp_rp" + k] = np.asarray(S["bp_rp"][j], float)
    del S, sid, o
    rw = sm["raw"]
    z = np.zeros_like(rw["p1"])
    ob = PZ.observe(rw["p1"], rw["p2"], z, z, rw["th"], rw["g1"], rw["g2"])
    c = dict(sm["c"])
    c.update(sep_kAU=ob["sk"], M1_msun=ob["M1"], M2_msun=ob["M2"], d_pc=ob["dist"])
    out = {}
    for k, v in c.items():
        out["c_" + k] = np.asarray(v, float)
    for k, v in sm["star"].items():
        out["s_" + k] = np.asarray(v, float)
    for k, v in ex.items():
        out["x_" + k] = v
    out.update(L1=sm["L1"], L2=sm["L2"], has_rv=sm["has_rv"], vr_meas=sm["vr_meas"], ruwe_max=ruwe_max, th=np.asarray(rw["th"], float),
               g1=np.asarray(rw["g1"], float), g2=np.asarray(rw["g2"], float), sid1=sm["sid1"], sid2=sm["sid2"])
    atomic_save(os.path.join(WORK, f"config_{t}.npz"), **out)
    return out


def load_config():
    """both samples, with the lane's derived per-pair quantities (no velocity)."""
    cf = {}
    for t in TAGS:
        Z = dict(np.load(os.path.join(WORK, f"config_{t}.npz")))
        c = {k[2:]: v for k, v in Z.items() if k.startswith("c_")}
        star = {k[2:]: v for k, v in Z.items() if k.startswith("s_")}
        x = {k[2:]: v for k, v in Z.items() if k.startswith("x_")}
        n = len(c["sep_kAU"])
        g = dict(c=c, star=star, x=x, L1=Z["L1"], L2=Z["L2"], has_rv=Z["has_rv"].astype(bool), vr_meas=Z["vr_meas"], n=n,
                 ruwe_max=Z["ruwe_max"], th=Z["th"], sid1=Z["sid1"].astype(np.int64), sid2=Z["sid2"].astype(np.int64))
        s, d = c["sep_kAU"], c["d_pc"]
        gfaint = np.maximum(Z["g1"], Z["g2"])
        g["Mabs"] = gfaint - 5 * np.log10(d / 10.0)
        g["close"] = (s >= 0.3) & (s < 2.0)
        g["wide"] = (s >= 2.0) & (s < 30.0)
        # frozen split (criteria section 3): parity of crc32 of the decimal source_id of star 1; 0 = TRAINING, 1 = HELD-OUT
        par = np.array([zlib.crc32(str(int(v)).encode()) & 1 for v in g["sid1"]])
        g["train"] = g["close"] & (par == 0)
        g["held"] = g["close"] & (par == 1)
        cf[t] = g
    allM = np.concatenate([cf[t]["Mabs"][cf[t]["close"]] for t in TAGS])
    me = np.quantile(allM, np.linspace(0, 1, NMAG + 1)); me[0], me[-1] = -np.inf, np.inf
    for t in TAGS:
        cf[t]["magbin"] = np.clip(np.searchsorted(me, cf[t]["Mabs"], "right") - 1, 0, NMAG - 1)
    cf["mag_edges"] = me
    return cf


# ------------------------------------------------------------------ orbit pool with eccentricity law p(e) ~ e^alpha
_POOLS = {}


def pool_of(alpha):
    """SX.orbit_pool_x with e = U^(1/(alpha+1)) (alpha = 1 is thermal); same random stream for every alpha."""
    key = round(float(alpha), 2)
    if key in _POOLS:
        return _POOLS[key]
    if len(_POOLS) >= 1:
        _POOLS.pop(next(iter(_POOLS)))
    rng = np.random.default_rng(SEED_POOL)
    n = NPOOL
    e = rng.uniform(0, 1, n) ** (1.0 / (key + 1.0))
    Ma = rng.uniform(0, 2 * np.pi, n); E = Ma.copy()
    for _ in range(60):
        E -= (E - e * np.sin(E) - Ma) / (1 - e * np.cos(E))
    b_ = np.sqrt(1 - e ** 2)
    xo, yo = np.cos(E) - e, b_ * np.sin(E)
    Ed = 1 / (1 - e * np.cos(E))
    vxo, vyo = -np.sin(E) * Ed, b_ * np.cos(E) * Ed
    Om, w = rng.uniform(0, 2 * np.pi, n), rng.uniform(0, 2 * np.pi, n)
    ci = rng.uniform(-1, 1, n); si = np.sqrt(1 - ci ** 2)
    cO, sO, cw, sw = np.cos(Om), np.sin(Om), np.cos(w), np.sin(w)
    P = np.stack([cO * cw - ci * sO * sw, sO * cw + ci * cO * sw, si * sw])
    Q = np.stack([-cO * sw - ci * sO * cw, -sO * sw + ci * cO * cw, si * cw])
    r3 = xo * P + yo * Q
    v3 = vxo * P + vyo * Q
    u = np.hypot(r3[0], r3[1])
    o = np.argsort(u)
    u = u[o]
    pool = dict(u=u, vx=v3[0][o] * np.sqrt(u), vy=v3[1][o] * np.sqrt(u), phi=np.arctan2(r3[1], r3[0])[o], zl=r3[2][o],
                W=np.concatenate([[0.0], np.cumsum(u ** 0.6)]))
    del P, Q, r3, v3, E, Ma, e
    _POOLS[key] = pool
    return pool


# ------------------------------------------------------------------ star response (td1_lib.star_response_x + blend term)
def star_response(Mv, Gv, dv, s_au, rng, pop, th, Gp, bbl):
    """td1_lib.star_response_x (veto, resolve, no dref) with the blended-light RUWE term
    exc += bbl * F / (1 + F) * (BL_TH0 / theta)^BL_POW, F = flux of the partner star / flux of this star."""
    mod = T.model()
    n = len(Mv)
    C = T.draw_companions(Mv, s_au, rng, pop)
    zr = rng.standard_normal(n)
    idx = np.flatnonzero(C["has"])
    var_u, pm4_u, pm3_u, proj = H4.relative_orbit_fit(C, idx, rng)
    dd, Gd = dv, Gv
    MGv = Gv - 5 * np.log10(dv / 10.0)
    Mc = C["Mc"][idx]
    MGc = H4.mg_of_mass_ext(Mc)
    lr = np.where(np.isfinite(MGc), 10 ** (-0.4 * (MGc - MGv[idx])), 0.0)
    beta = lr / (1 + lr)
    Bf = C["q"][idx] / (1 + C["q"][idx])
    G2 = np.where(np.isfinite(MGc), MGc + 5 * np.log10(dd[idx] / 10.0), np.inf)
    a_mas = C["a"][idx] * 1000.0 / dd[idx]
    rho = a_mas * proj / 1000.0
    resolved = rho >= H4.RHO_RES
    fac = np.where(resolved, -Bf, beta - Bf)
    dMG_c = np.where(resolved, 0.0, -2.5 * np.log10(1 + lr))
    ipd = (rho >= H4.RHO_IPD) & (rho < H4.RHO_RES) & (G2 - Gd[idx] < H4.DG_IPD)
    cut13 = resolved & (G2 < H4.G_TRIPLE)
    var = np.zeros(n); pm = np.zeros((n, 2)); dMG = np.zeros(n)
    var[idx] = var_u * (a_mas * fac) ** 2
    pm[idx] = pm4_u * (a_mas * fac)[:, None]
    dMG[idx] = dMG_c
    f8 = np.zeros(n, bool); f8[idx] = ipd
    f13 = np.zeros(n, bool); f13[idx] = cut13
    Gb = Gd + dMG
    exc = var / mod.sig_eff(Gb) ** 2
    if bbl > 0:
        F = 10 ** (-0.4 * (Gp - Gb))
        exc = exc + bbl * F / (1 + F) * (BL_TH0 / th) ** BL_POW
    ruwe = np.sqrt(mod.ruwe0(Gb, zr) ** 2 + exc)
    f7 = ruwe >= 1.4
    return dict(has=C["has"], pm=pm, Mc=np.where(C["has"], C["Mc"], 0.0), dMG=dMG, ruwe=ruwe, f7=f7, f8=f8, f13=f13)


def pair_state(g, idx, rng, pop, bbl):
    c, star = g["c"], g["star"]
    M1, M2 = c["M1_msun"][idx], c["M2_msun"][idx]
    G1, G2 = star["phot_g_mean_mag1"][idx], star["phot_g_mean_mag2"][idx]
    d, s_au, th = c["d_pc"][idx], c["sep_kAU"][idx] * 1e3, g["th"][idx]
    r1 = star_response(M1, G1, d, s_au, rng, pop, th, G2, bbl)
    r2 = star_response(M2, G2, d, s_au, rng, pop, th, G1, bbl)
    fail = r1["f7"] | r2["f7"] | r1["f8"] | r2["f8"] | r1["f13"] | r2["f13"]
    return dict(pm1=r1["pm"], pm2=r2["pm"], Mc=r1["Mc"] + r2["Mc"], dG1=r1["dMG"], dG2=r2["dMG"], fail=fail,
                ruwe_max=np.fmax(r1["ruwe"], r2["ruwe"]), has=(r1["has"] | r2["has"]))


# ------------------------------------------------------------------ templates
def template_factor(tname, c, pool, oi):
    name, foot, ginf = TEMPLATES[tname]
    a0 = A0[foot]
    r3 = CM.r3d_of(c, pool, oi)
    Mt = (c["M1_msun"] + c["M2_msun"]) * MSUN
    if name in ("TP6", "THAT"):
        return wbp.gamma_of_y(G * Mt / r3 ** 2 / a0, ginf, wbp.y_extN(a0))
    B = CM.a5()["B_M1"](foot, r3, Mt, None, avg=True)
    return np.sqrt(np.maximum(B, 0.0))


# ------------------------------------------------------------------ the mock (td1_lib.mock_cx with the nuisances)
def mock(c, star, L1, L2, oi, pool, z1, z2, zx, persp, st, th, nu, tmpl=None, amp=1.0, plant_nd_d=0.0):
    s, d = c["sep_kAU"], c["d_pc"]
    Mt_true = nu["ms"] * (c["M1_msun"] + c["M2_msun"])
    if st is not None:
        Mt_true = Mt_true + st["Mc"]
    vscale = np.sqrt(G * Mt_true * MSUN / (s * KAU)) / 1e3
    th_pa = np.radians(c["pa_deg"])
    rot = np.arctan2(np.cos(th_pa), np.sin(th_pa)) - pool["phi"][oi]
    vx, vy = pool["vx"][oi], pool["vy"][oi]
    bst = 1.0
    if tmpl is not None:
        bst = 1.0 + amp * (template_factor(tmpl, c, pool, oi) - 1.0)
    vE = (vx * np.cos(rot) - vy * np.sin(rot)) * vscale * bst
    vN = (vx * np.sin(rot) + vy * np.cos(rot)) * vscale * bst
    dmuE, dmuN = -vE / (4.74047 * d / 1000), -vN / (4.74047 * d / 1000)
    Dv = np.array([1.0, nu["es"], nu["es"]])
    n1 = np.einsum("nij,nj->ni", L1, z1) * Dv
    n2 = np.einsum("nij,nj->ni", L2, z2) * Dv
    zpc = pool["zl"][oi] * (s / pool["u"][oi]) * 1e3 / 206264.806
    d1t, d2t = d - zpc / 2, d + zpc / 2
    p1, p2 = 1000.0 / d1t + n1[:, 0] - nu["zp"], 1000.0 / d2t + n2[:, 0] - nu["zp"]
    mE, mN, rv = persp
    thr = (s * 1e3 / 206264.806) / d
    dmuE = dmuE + mE * (d / d1t - d / d2t) + rv * thr * np.sin(th_pa) / (4.74047 * d / 1000)
    dmuN = dmuN + mN * (d / d1t - d / d2t) + rv * thr * np.cos(th_pa) / (4.74047 * d / 1000)
    sfl = np.sqrt(nu["nd"] ** 2 + (plant_nd_d * d / 250.0) ** 2)
    dE = dmuE + n1[:, 1] - n2[:, 1] + sfl * (zx[:, 0] - zx[:, 2])
    dN = dmuN + n1[:, 2] - n2[:, 2] + sfl * (zx[:, 1] - zx[:, 3])
    g1, g2 = star["phot_g_mean_mag1"], star["phot_g_mean_mag2"]
    if st is not None:
        dE = dE + st["pm1"][:, 0] - st["pm2"][:, 0]
        dN = dN + st["pm1"][:, 1] - st["pm2"][:, 1]
        g1, g2 = g1 + st["dG1"], g2 + st["dG2"]
    return PZ.observe(p1, p2, dE, dN, th, g1, g2)


def _sub(dct, idx, n):
    return {k: (v[idx] if (np.ndim(v) > 0 and len(v) == n) else v) for k, v in dct.items()}


def pop_from(nu, shape=None):
    p = dict(T.CENTRAL)
    p.update(sf=float(nu["f"]), muP=float(nu["muP"]), gq=float(nu["gq"]))
    if shape is not None:
        p.update(shape)
    return p


def sky(g, t, seed, nu, pop=None, tmpl=None, amp=1.0, plant_nd_d=0.0):
    """one conditioned mock sky of sample t (td1_lib.sky_cx's conditioning, with this lane's nuisances).
    pop None -> built from nu (f, muP, gq); pop False -> no companions.  Returns vt (float32), ruwe_max (float32),
    companion flag, number unresolved."""
    c, star, L1, L2, n = g["c"], g["star"], g["L1"], g["L2"], g["n"]
    pool = pool_of(nu["alpha"])
    rng = np.random.default_rng(seed)
    s = c["sep_kAU"]
    oi = SX.draw_orbits_x(pool, s, rng)
    z1, z2, zv = rng.standard_normal((n, 3)), rng.standard_normal((n, 3)), rng.standard_normal((n, 3))
    zx = rng.standard_normal((n, 4))
    srng = np.random.default_rng([seed, 77, 0])
    crng = np.random.default_rng([seed, 500])
    if pop is None:
        pop = pop_from(nu)
    th = g["th"]
    st = pair_state(g, np.arange(n), crng, pop if pop is not False else T.pop_of("TW0"), nu["bbl"])
    lo, hi = PZ.WIN[t]
    has_rv, vr_meas = g["has_rv"], g["vr_meas"]

    def persp_of(idx, zv_):
        vr_mod = CM.systemic_draw(c["l_gal"][idx], c["b_gal"][idx], c["d_pc"][idx], zv_)[2]
        return (star["pmra1"][idx], star["pmdec1"][idx], np.where(has_rv[idx], vr_meas[idx], vr_mod))

    todo = np.arange(n)
    for it in range(SX.SEL_ITERS):
        cs, ss = _sub(c, todo, n), _sub(star, todo, n)
        o = mock(cs, ss, L1[todo], L2[todo], oi[todo], pool, z1[todo], z2[todo], zx[todo], persp_of(todo, zv[todo]),
                 _sub(st, todo, n), th[todo], nu, tmpl, amp, plant_nd_d)
        ok = PZ.cut_win(o, ss, lo, hi) & ~st["fail"][todo]
        todo = todo[~ok]
        if len(todo) == 0:
            break
        oi[todo] = SX.draw_orbits_x(pool, s[todo], srng)
        z1[todo] = srng.standard_normal((len(todo), 3)); z2[todo] = srng.standard_normal((len(todo), 3))
        zv[todo] = srng.standard_normal((len(todo), 3)); zx[todo] = srng.standard_normal((len(todo), 4))
        new = pair_state(g, todo, crng, pop if pop is not False else T.pop_of("TW0"), nu["bbl"])
        for k, v in new.items():
            st[k][todo] = v
    allx = np.arange(n)
    o = mock(c, star, L1, L2, oi, pool, z1, z2, zx, persp_of(allx, zv), st, th, nu, tmpl, amp, plant_nd_d)
    return (np.asarray(o["vt"], np.float32), np.asarray(st["ruwe_max"], np.float32), st["has"].copy(), int(len(todo)))


def sky_seed(fam, t, k):
    return SEED0 + FAMID[fam] * 10_000_000 + TAGS.index(t) * 1_000_000 + k


# ------------------------------------------------------------------ statistics (criteria section 5)
def _bin_stats(x):
    if len(x) < 10:
        return np.nan, np.nan
    return float(np.median(x)), float(np.quantile(x, 0.90))


def close_names():
    nm = []
    for lab in [f"ruwe{b}" for b in range(4)] + [f"dist{j}" for j in range(4)] + [f"mag{m}" for m in range(NMAG)] + \
               [f"sep{j}" for j in range(5)]:
        nm += [lab + "_med", lab + "_q90"]
    for a in range(3):
        for b in (1, 2, 3):
            nm.append(f"share_th{a}_ruwe{b}")
    return nm


def wide_names():
    return [f"{t}_w{j}_med" for t in TAGS for j in range(len(SEP_WIDE) - 1)]


NCLOSE = len(close_names())
NWIDE = len(wide_names())


def ruwe_bin(r):
    return np.searchsorted(np.asarray(RUWE_EDGES), r, "right")


def close_stats(cf, vt, rw, which):
    """the frozen close-window statistics on subset `which` ('train' or 'held'), pooled over U and V.
    vt, rw: dicts by sample (mock or data vtilde and ruwe_max).  x = ln vtilde for vtilde < 6."""
    X, RB, DB, MB, SB, TB, ALLRB, ALLTB = [], [], [], [], [], [], [], []
    for t in TAGS:
        g = cf[t]
        m = g[which]
        v = vt[t][m]; r = rw[t][m]
        d = g["c"]["d_pc"][m]; s = g["c"]["sep_kAU"][m]; th = g["th"][m]
        rb = ruwe_bin(r)
        tb = np.searchsorted(np.asarray(TH_EDGES), th, "right")
        ALLRB.append(rb); ALLTB.append(tb)
        ok = np.isfinite(v) & (v < VTCAP) & (v > 0)
        X.append(np.log(v[ok])); RB.append(rb[ok])
        db = np.full(ok.sum(), -1)
        for j, (a, b) in enumerate(DSL):
            db[(d[ok] >= a) & (d[ok] < b)] = j
        DB.append(db); MB.append(g["magbin"][m][ok])
        SB.append(np.clip(np.searchsorted(np.asarray(SEP_CLOSE), s[ok], "right") - 1, 0, 4)); TB.append(tb[ok])
    X, RB, DB, MB, SB = (np.concatenate(a) for a in (X, RB, DB, MB, SB))
    ALLRB, ALLTB = np.concatenate(ALLRB), np.concatenate(ALLTB)
    out = []
    for lab, arr, nb in (("ruwe", RB, 4), ("dist", DB, 4), ("mag", MB, NMAG), ("sep", SB, 5)):
        for b in range(nb):
            out += list(_bin_stats(X[arr == b]))
    for a in range(3):
        sel = ALLTB == a
        nn = max(int(sel.sum()), 1)
        for b in (1, 2, 3):
            out.append(float(np.sum(ALLRB[sel] == b) / nn))
    return np.array(out)


def wide_stats(cf, vt):
    out = []
    for t in TAGS:
        g = cf[t]
        m = g["wide"]
        v = vt[t][m]; s = g["c"]["sep_kAU"][m]
        ok = np.isfinite(v) & (v < VTCAP) & (v > 0)
        x = np.log(v[ok]); sb = np.searchsorted(np.asarray(SEP_WIDE), s[ok], "right") - 1
        for j in range(len(SEP_WIDE) - 1):
            xx = x[sb == j]
            out.append(float(np.median(xx)) if len(xx) >= 10 else np.nan)
    return np.array(out)


def all_stats(cf, vt, rw):
    return np.concatenate([close_stats(cf, vt, rw, "train"), close_stats(cf, vt, rw, "held"), wide_stats(cf, vt)])


def split_stats(S):
    S = np.asarray(S)
    return S[..., :NCLOSE], S[..., NCLOSE:2 * NCLOSE], S[..., 2 * NCLOSE:]


# ------------------------------------------------------------------ design (criteria section 6)
def design_points(n, seed=46_199_000_002):
    """Latin hypercube in the design box; alpha rounded to 0.05."""
    rng = np.random.default_rng(seed)
    U = np.empty((n, NPAR))
    for j in range(NPAR):
        U[:, j] = (rng.permutation(n) + rng.random(n)) / n
    th = LO + U * (HI - LO)
    th[:, PNAMES.index("alpha")] = np.round(th[:, PNAMES.index("alpha")] / 0.05) * 0.05
    return th


def nu_of(theta):
    return {k: float(v) for k, v in zip(PNAMES, theta)}


def theta_of(nu):
    return np.array([nu[k] for k in PNAMES], float)


def to_unit(theta):
    return 2 * (np.asarray(theta) - LO) / (HI - LO) - 1


def from_unit(u):
    return LO + (np.asarray(u) + 1) * (HI - LO) / 2


# ------------------------------------------------------------------ THE DATA (only fm1_data.py calls this)
def data_vt(t):
    """the data's vtilde for sample t (pz1_scan.transformed at a = 1, b = 0) and the catalogue ruwe_max."""
    sm = PZ.load_sample(t, CAT[t], EXT[t])
    rw = sm["raw"]
    o = PZ.observe(rw["p1"], rw["p2"], rw["dE"], rw["dN"], rw["th"], rw["g1"], rw["g2"])
    rows = list(csv.DictReader(open(CAT[t])))
    ruwe_max = np.array([float(r["ruwe_max"]) for r in rows])
    return np.asarray(o["vt"], float), ruwe_max
