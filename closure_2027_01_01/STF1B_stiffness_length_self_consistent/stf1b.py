#!/usr/bin/env python3
"""STF1B: the stiffness length of calm charge solved self-consistently (FROZEN_CRITERIA.md, acd6bfc77d; DEPARTURES.md).

    lap Phi = 4 pi G (rho_b + rho_c),   rho_c - div(l^2 grad rho_c) = rho_ph[Phi] = div[(1 - mu) grad Phi]/(4 pi G)

Candidate M: l = l_MW sqrt(M_b/M_MW), l_MW = 1.0 kpc.  Candidate L: l = eps_M |g|^2/(4 pi G a0 rho_c), cap 10 kpc.

    python3 -I -B stf1b.py all                          -> stf1b.out, stf1b_results.json
    STF1B_SAB=S1..S5 python3 -I -B stf1b.py checks      -> stf1b_checks_SABOTAGE_*.out

Units kpc, km/s, Msun. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED;
footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, importlib.util
sys.dont_write_bytecode = True
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
from scipy.linalg import solve_banded
from scipy.interpolate import PchipInterpolator
from scipy.optimize import newton_krylov

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SAB = os.environ.get("STF1B_SAB", "")
os.environ.pop("THK1B_SAB", None); os.environ.pop("MPD2_SAB", None); os.environ.pop("ODF1_SABOTAGE", None)
MODE = sys.argv[1] if len(sys.argv) > 1 else "all"
FEET = tuple(f for f in os.environ.get("STF1B_FEET", "canonical,alt").split(",") if f)   # footings run by this process (D2)
SUF = "" if FEET == ("canonical", "alt") else "_" + "_".join(FEET)
ONLY = os.environ.get("STF1B_ONLY", "")            # development: limit the 2D counts (never used for the graded run)
LOG = []; T0 = time.time()


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); sys.modules[name] = m
    s.loader.exec_module(m); return m


T = load("thk1b_ro", os.path.join(ROOT, "closure_2027_01_01", "THK1B_cold_layer_thickness_from_the_action", "thk1b.py"))
S, M2, GR = T.S, T.M2, T.GR
G = S.G; R0 = S.R0; FOOT = ("canonical", "alt"); ACC = S.ACC
A0F = {f: S.A0[f] * (2.0 if SAB == "S3" else 1.0) for f in FOOT}
ZTOP = 0.04 if SAB == "S2" else 0.4
PLINE = (301.8 - 12.0, 301.8 + 12.0); KLINE = (44.2 - 2 * 2.9, 44.2 + 2 * 2.3)
LMW = 1.0; MMW = 4 * math.pi * GR.cell_mass(M2.RHO["mcm"]).sum()
EPSM = {f: LMW / math.sqrt(G * MMW / A0F[f]) for f in FOOT}
LCAP = 10.0
mu = S.mu_record
TWO_PI_G_PC2 = T.TWO_PI_G_PC2


def lfac():                                       # S5: a0^2 in place of a0 in candidate L
    return (lambda a0: a0 * a0) if SAB == "S5" else (lambda a0: a0)


# =============================================================== 2D near the Sun
A1 = T.A1; LU_N = T.LU_N; VOL = GR.V
HLU = {}


def helm_const(l):
    if l not in HLU:
        HLU[l] = splu((sparse.diags(VOL.ravel()) - l * l * A1).tocsc())
    return HLU[l]


def mph_2d(P, a0):
    mr, mro, ml = GR.face_mag(P)
    A = GR.matrix(1 - mu(mr / a0), 1 - mu(mro / a0), 1 - mu(ml / a0))
    return (A @ P.ravel()).reshape(GR.nr, GR.nl) / (4 * math.pi * G)


def l2_local_2d(P, rho, a0):
    cr, cl = GR.cell_grads(P); g2 = cr * cr + cl * cl
    with np.errstate(divide="ignore", invalid="ignore"):
        l = np.where(rho > 0, EPSM_CUR[0] * g2 / (4 * math.pi * G * lfac()(a0) * rho), LCAP)
    l = np.minimum(np.nan_to_num(l, nan=LCAP, posinf=LCAP), LCAP)
    return l * l


EPSM_CUR = [0.0]


def smooth_2d(Mph, l2c):
    """(V - A_{l^2}) rho_s = Mph; l2c: scalar (constant l^2) or cell array (faces by averaging)."""
    if np.isscalar(l2c):
        if l2c <= 0:
            Ms = Mph.copy()
        else:
            Ms = helm_const(math.sqrt(l2c)).solve(Mph.ravel()).reshape(GR.nr, GR.nl) * VOL
    else:
        kr = 0.5 * (l2c[1:] + l2c[:-1]); kro = l2c[-1]; kl = 0.5 * (l2c[:, 1:] + l2c[:, :-1])
        H = (sparse.diags(VOL.ravel()) - GR.matrix(kr, kro, kl)).tocsc()
        Ms = splu(H).solve(Mph.ravel()).reshape(GR.nr, GR.nl) * VOL
    return 2 * Ms if SAB == "S1" else Ms


def newton(M):
    return LU_N.solve(4 * math.pi * G * M.ravel()).reshape(GR.nr, GR.nl)


def phi400(P, n=801):
    F = S.Field(GR, P); zs = np.linspace(0.0, ZTOP, n)
    return float(np.trapz(-np.asarray(F(np.full_like(zs, R0), zs)[1]), zs))


def kz(P, Z=0.35):
    F = S.Field(GR, P); return abs(float(np.asarray(F(np.array([R0]), np.array([Z]))[1])[0])) / TWO_PI_G_PC2


def vcirc(P, R):
    F = S.Field(GR, P); return math.sqrt(R * abs(float(np.asarray(F(np.array([R]), np.array([0.0]))[0])[0])))


def sc_2d(Mb, P0, a0, l=None, local=False, omega=1.0, maxit=400, first_only=False):
    """self-consistent stiffened rest solve from the AQUAL field P0. Returns dict."""
    P = P0.copy(); prev = (phi400(P), kz(P)); gprev = np.hypot(*GR.cell_grads(P)); sel = GR.rc < 40.0
    rho = None; l2 = None; conv = False
    for it in range(1, maxit + 1):
        Mph = mph_2d(P, a0)
        if local:
            if rho is None:
                rho = Mph / VOL
            l2n = l2_local_2d(P, rho, a0)
            l2 = l2n if l2 is None else np.exp(0.5 * (np.log(np.maximum(l2, 1e-30)) + np.log(np.maximum(l2n, 1e-30))))
            Ms = smooth_2d(Mph, l2)
            rho = Ms / VOL
        else:
            Ms = smooth_2d(Mph, l * l)
        Pn = newton(Mb + Ms)
        P = Pn if first_only else (1 - omega) * P + omega * Pn
        if first_only:
            return dict(P=P, it=1, conv=True)
        now = (phi400(P), kz(P)); gnow = np.hypot(*GR.cell_grads(P))
        dg = float(np.max(np.abs(gnow - gprev)[sel] / np.maximum(gnow[sel], 1e-300)))
        d = max(abs(now[0] / prev[0] - 1), abs(now[1] / prev[1] - 1))
        prev, gprev = now, gnow
        if d < 1e-5 and dg < 1e-4 and it >= 3:
            conv = True; break
    out = dict(P=P, it=it, conv=conv, dg=dg)
    if local:
        rr, ll = np.meshgrid(GR.rc, GR.lc, indexing="ij"); R = rr * np.cos(ll); z = rr * np.sin(ll)
        near = (np.abs(R - R0) < 1.0) & (z < 1.5)
        lc = np.sqrt(l2)
        out["l_near"] = (float(lc[near].min()), float(np.median(lc[near])), float(lc[near].max()))
        out["l_plane_sun"] = float(lc[np.argmin(np.abs(GR.rc - R0)), 0])
        i05 = np.argmin(np.abs(GR.rc - math.hypot(R0, 0.5))); j05 = np.argmin(np.abs(GR.lc - math.atan2(0.5, R0)))
        out["l_z05_sun"] = float(lc[i05, j05])
        out["cap_share_near"] = float(np.mean(lc[near] >= LCAP * 0.999))
    return out


# =============================================================== 1D spherical
class Sph1D:
    def __init__(self, re):
        self.re = np.asarray(re, float); self.N = len(re) - 1
        self.V = 4 * math.pi / 3 * np.diff(self.re ** 3)
        self.rc = 0.5 * (self.re[1:] + self.re[:-1])
        self.cf = 4 * math.pi * self.re[1:-1] ** 2 / np.diff(self.rc) * (4.0 if SAB == "S4" else 1.0)

    def smooth(self, m, l2f):
        """cell masses m -> smoothed cell masses; l2f: l^2 at the interior faces (array N-1) or scalar. Zero flux at both ends."""
        c = self.cf * (l2f if np.ndim(l2f) else np.full(self.N - 1, float(l2f)))
        diag = self.V.copy(); diag[:-1] += c; diag[1:] += c
        ab = np.zeros((3, self.N)); ab[0, 1:] = -c; ab[1] = diag; ab[2, :-1] = -c
        return solve_banded((1, 1), ab, m) * self.V


def gc_law(g, a0):
    return g * (1 - mu(g / a0))


def gc_floor(g, a0, D0=0.0740741, eps=0.003):
    x = g / a0; return a0 * np.maximum(D0, x / (1 + x)) + eps * g


def law_total(gN, a0, floor=False):
    if floor:
        return REST(gN, a0)
    return T.law_g(gN, a0)


def sc_1d(re, Mb, a0, l=None, local=False, floor=False, host=None, first_only=False, G_=G):
    """self-consistent Y(r) at the edges: Y = Mb + Smooth[r^2 gc(G Y/r^2)/G]; returns Y, info."""
    sp = Sph1D(re); r = sp.re; gc = (lambda g: gc_floor(g, a0)) if floor else (lambda g: gc_law(g, a0))
    g0 = law_total(G_ * Mb / r ** 2, a0, floor); Y0 = g0 * r ** 2 / G_
    if (l is not None and l <= 0 and not local):
        return Y0, dict(conv=True, it=0)
    sc = max(Y0[-1], 1.0)
    hg2, hrho = (0.0, 0.0) if host is None else host
    af = lfac()

    def l2f(Y):
        if not local:
            return l * l
        g = G_ * Y / r ** 2; gf = g[1:-1]
        rho = np.diff(Y - Mb) / sp.V; rf = 0.5 * (rho[1:] + rho[:-1]) + hrho
        with np.errstate(divide="ignore", invalid="ignore"):
            ll = np.where(rf > 0, EPSM_CUR[0] * (gf * gf + hg2) / (4 * math.pi * G_ * af(a0) * rf), LCAP)
        ll = np.minimum(np.nan_to_num(ll, nan=LCAP, posinf=LCAP), LCAP)
        return ll * ll

    def Fmap(Y):
        g = G_ * Y / r ** 2; Mr = r ** 2 * gc(g) / G_
        ms = sp.smooth(np.diff(Mr), l2f(Y))
        return Mb + Mr[0] + np.concatenate([[0.0], np.cumsum(ms)])

    if first_only:
        return Fmap(Y0), dict(conv=True, it=1)
    try:
        u = newton_krylov(lambda u: (u * sc - Fmap(u * sc)) / sc, Y0 / sc, f_tol=1e-10, maxiter=200, method="lgmres")
        Y = u * sc; conv = True
    except Exception as e:                           # no convergence: damped fixed point as a fallback, flagged
        Y = Y0.copy(); conv = False
        for it in range(3000):
            Yn = Fmap(Y); d = np.max(np.abs(Yn - Y)) / sc; Y = 0.5 * Y + 0.5 * Yn
            if d < 1e-10:
                conv = True; break
    info = dict(conv=conv)
    if local:
        info["l"] = np.sqrt(l2f(Y))
    return Y, info


# ---------------------------------------------------------------- SPARC
def mb_profile(r, gN):
    Mb = gN * r ** 2 / G; lr = np.log(r); pc = PchipInterpolator(lr, np.log(Mb))
    s0 = float(pc.derivative()(lr[0])); s0 = s0 if s0 > 0 else 3.0

    def f(x):
        x = np.asarray(x, float); y = np.empty_like(x)
        a = x < r[0]; b = (x >= r[0]) & (x <= r[-1]); c = x > r[-1]
        y[a] = Mb[0] * (x[a] / r[0]) ** s0; y[b] = np.exp(pc(np.log(x[b]))); y[c] = Mb[-1]
        return y
    return f, Mb[-1]


def sparc_grid(r, lmax):
    rmax = max(30 * r[-1], r[-1] + 30 * max(lmax, 0.1))
    return np.unique(np.concatenate([np.geomspace(1e-2 * r[0], rmax, 2000), r]))


def sparc_run(gals, a0, mode):
    """mode: ('M', lmw) | ('L',) | ('const', l) | ('first', l) | ('zero',). Returns per-point g_model and info."""
    gm = []; gl = []; go = []; nconv = 0; lcap = []
    for gal in gals:
        r, gN, gobs = gal["r"], gal["gN"], gal["gobs"]; f, Mbt = mb_profile(r, gN)
        if mode[0] == "M":
            l = max(mode[1] * math.sqrt(max(Mbt, 1e5) / MMW), 1e-4); kw = dict(l=l)
        elif mode[0] in ("const", "first"):
            l = mode[1]; kw = dict(l=l, first_only=(mode[0] == "first"))
        elif mode[0] == "zero":
            l = 0.0; kw = dict(l=0.0)
        else:
            l = LCAP; kw = dict(local=True)
        re = sparc_grid(r, l); Y, info = sc_1d(re, f(re), a0, **kw)
        nconv += (not info["conv"])
        if "l" in info:
            lcap.append(float(np.mean(info["l"] >= LCAP * 0.999)))
        idx = np.searchsorted(re, r); gm.append(G * Y[idx] / r ** 2); gl.append(T.law_g(gN, a0)); go.append(gobs)
    gm = np.concatenate(gm); gl = np.concatenate(gl); go = np.concatenate(go)
    dev = np.abs(np.log10(gm / gl)); rl = np.log10(go / gl); rs = np.log10(go / np.maximum(gm, 1e-30))
    return dict(n=len(dev), frac=float(np.mean(dev > 0.1)), maxdev=float(dev.max()), rms_law=float(np.sqrt(np.mean(rl ** 2))),
                rms=float(np.sqrt(np.mean(rs ** 2))), mean_law=float(rl.mean()), mean=float(rs.mean()), nonconv=nconv,
                cap_share=(float(np.mean(lcap)) if lcap else None), gm=gm)


# ---------------------------------------------------------------- isolated small galaxies (THK1B's seven)
def dwarf_run(a0, mode):
    out = {}
    for name, M, Re in T.DWARFS:
        re = np.geomspace(1e-3 * Re, 200 * Re, 2000); Mb = M * re ** 3 / (re ** 2 + Re ** 2) ** 1.5
        if mode[0] == "M":
            kw = dict(l=mode[1] * math.sqrt(M / MMW))
        else:
            kw = dict(local=True)
        Y, info = sc_1d(re, Mb, a0, **kw); Y0, _ = sc_1d(re, Mb, a0, l=0.0)
        rw = 4 / 3 * Re
        out[name] = float(np.interp(math.log(rw), np.log(re), Y) / np.interp(math.log(rw), np.log(re), Y0)) if info["conv"] else float("nan")
    return out


# =============================================================== satellites (FLS1's 31, rule B with floor)
FLS = {}


def fls1_lib():
    if not FLS:
        path = os.path.join(ROOT, "closure_2027_01_01", "FLS1_where_the_satellites_floor_ends", "fls1.py")
        src = open(path).read().split("# ---------- the run")[0]
        L = {"__file__": path, "__name__": "fls1_lib"}; av = sys.argv; sys.argv = ["fls1.py"]
        exec(compile(src, "fls1.py", "exec"), L); sys.argv = av; FLS.update(L)
    return FLS


def REST(gb, a0):
    return fls1_lib()["fw"].rest(gb, a0, 0.0740741, 0.003)


def host_terms(d, a0, Gs, Mh=6.6e10):
    dd = np.geomspace(d * 0.98, d * 1.02, 5); gN = Gs * Mh / dd ** 2; g = REST(gN, a0); gc = g - gN
    rho = np.gradient(dd ** 2 * gc, dd) / (4 * math.pi * Gs * dd ** 2)
    return float(g[2] ** 2), float(rho[2])


def sat_run(foot, reading):
    L = fls1_lib(); Gs = L["G"]; a0 = L["FOOT"][foot] * (2.0 if SAB == "S3" else 1.0)
    Z = L["vary"](L["table"]()); sp = []; nconv = 0
    for z in Z:
        nu, mst = L["lay"](z); Rh = z["Rh"]
        re = np.geomspace(1e-4 * Rh, 3e4 * Rh, 3000); Mb = mst(re)
        if reading == "zero":
            kw = dict(l=0.0)
        elif reading == "own":
            kw = dict(l=LMW * math.sqrt(z["Ms"] / MMW))
        elif reading == "host":
            kw = dict(l=LMW)
        else:
            kw = dict(local=True, host=host_terms(z["dgc"], a0, Gs))
        Y, info = sc_1d(re, Mb, a0, floor=True, G_=Gs, **kw); nconv += (not info["conv"])
        lre, lY = np.log(re), np.log(np.maximum(Y, 1e-300))

        def pull(q, lre=lre, lY=lY, re=re, Y=Y):
            q = np.asarray(q, float); y = np.exp(np.interp(np.log(q), lre, lY))
            y = np.where(q < re[0], Y[0] * (q / re[0]) ** 3, y)
            return Gs * y / q ** 2
        sp.append(L["LS"].spread(nu, pull, Rh))
    res = {}
    groups = (("31", lambda z: True), ("28", lambda z: (not z["new"]) or z["name"] in ("crater_2", "antlia_2")), ("26", lambda z: not z["new"]))
    for gname, sel in groups:
        ii = [i for i, z in enumerate(Z) if sel(z)]
        g, n, off, lg = L["fw"].grade([Z[i] for i in ii], [sp[i] for i in ii])
        res[gname] = (g, n, len(ii))
    res["nonconv"] = nconv
    res["bodies"] = {z["name"]: float(z["sig"] / s) for z, s in zip(Z, sp)}
    return res


# =============================================================== known answers
def checks():
    ok = True

    def chk(good, msg):
        nonlocal ok
        ok &= bool(good); say(("PASS " if good else "FAIL ") + msg)
    mods = T.models()
    EPSM_CUR[0] = EPSM["canonical"]
    # K1
    for foot in FOOT:
        a0 = A0F[foot]
        for key, (rc, ra) in {("mcm", "C-own", "-"): (460.0, 482.9), ("R_APO_L_Val", "C-McKee", "glob"): (376.1, 397.7)}.items():
            Mb = GR.cell_mass(mods[key]); sol = S.solve(GR, Mb, a0); o = sc_2d(Mb, sol["P"], a0, l=0.0, maxit=5)
            p = phi400(o["P"]); r = rc if foot == "canonical" else ra
            chk(abs(p / r - 1) <= 2e-3, f"K1 {foot} {M2.LABEL[key[0]]} {key[1]} {key[2]} l = 0 Phi400 {p:.2f} vs {r} ({p / r - 1:+.4f}, 2e-3)")
        key = ("R_Lian_F_Val", "C-McKee", "glob"); Mb = GR.cell_mass(mods[key]); sol = S.solve(GR, Mb, a0)
        o = sc_2d(Mb, sol["P"], a0, l=0.0, maxit=5); k = kz(o["P"]); r = 51.9 if foot == "canonical" else 55.0
        chk(abs(k / r - 1) <= 5e-3, f"K1 {foot} middle1 McKee glob l = 0 KZ0.35 {k:.2f} vs {r} ({k / r - 1:+.4f}, 5e-3)")
    # K3
    re = np.geomspace(1e-4, 1e3, 3001); sp = Sph1D(re)
    M = 1e10 * re ** 3 / (re ** 2 + 0.01 ** 2) ** 1.5; ms = sp.smooth(np.diff(M), 1.0); Ms = M[0] + np.concatenate([[0], np.cumsum(ms)])
    good = abs(Ms[-1] / M[-1] - 1) <= 1e-3; msg = [f"total {Ms[-1] / M[-1]:.6f}"]
    for rr in (1.0, 2.0, 5.0):
        num = np.interp(rr, re, Ms) / 1e10; ana = 1 - (1 + rr) * math.exp(-rr); good &= abs(num / ana - 1) <= 0.01
        msg.append(f"r {rr}: {num:.5f} vs {ana:.5f}")
    chk(good, "K3 1D smoother, point-like Plummer at l = 1: " + "; ".join(msg))
    # K4
    gals = T.sparc_galaxies()
    for foot in FOOT:
        a0 = A0F[foot]; z = sparc_run(gals, a0, ("zero",))
        chk(z["maxdev"] <= 1e-4, f"K4 {foot} 1D self-consistent solver at l = 0: max |dev| from the law {z['maxdev']:.2e} dex (1e-4)")
        f1 = sparc_run(gals, a0, ("first", 1.0)); th = []
        for gal in gals:
            fpro = T.cold_profile(gal["r"], gal["gN"], a0)
            th.append(T.smoothed_pull(gal["r"], fpro, gal["gN"], 1.0, max(30 * gal["r"][-1], gal["r"][-1] + 30)))
        th = np.concatenate(th); d = float(np.max(np.abs(np.log10(f1["gm"] / th))))
        chk(d <= 0.01, f"K4 {foot} first iterate at l = 1 vs THK1B's shell smoother: max {d:.4f} dex (0.01)")
    # K5
    for foot, (gref, nref) in (("alt", (0.0835, 5)), ("canonical", (0.1212, 6))):
        s = sat_run(foot, "zero"); g, n, N = s["31"]
        chk(abs(g - gref) <= 3e-3 and n == nref, f"K5 {foot} satellites l = 0: G {g:+.4f}, {n} of {N} off (FLS1 rule B {gref:+.4f}, {nref})")
    # K6
    for foot in FOOT:
        a0 = A0F[foot]; EPSM_CUR[0] = EPSM[foot]; M = 1e9; rM = math.sqrt(G * M / a0)
        re = np.geomspace(1e-3 * rM, 400 * rM, 6001); Mb = np.full_like(re, M)
        g = T.law_g(G * M / re ** 2, a0); Mc = re ** 2 * g / G - M
        rho = np.gradient(Mc, re) / (4 * math.pi * re ** 2)
        l = EPSM[foot] * g ** 2 / (4 * math.pi * G * lfac()(a0) * rho)
        good = True; msg = []
        for k in (20, 50, 200):
            v = float(np.interp(k * rM, re, l)) / (EPSM[foot] * rM); good &= abs(v - 1) <= 1.5 / k + 0.01; msg.append(f"{k} r_M: {v:.4f}")
        chk(good, f"K6 {foot} local l round a point of 1e9 Msun, l/(eps_M r_M): " + ", ".join(msg) + " (line 1.5 r_M/r + 0.01, D1)")
    say(f"checks (sabotage {SAB or 'none'}): {'ALL PASS' if ok else 'SOME FAIL'}")
    return ok


# =============================================================== main
def main():
    say(f"STF1B full run; frozen page acd6bfc77d; sabotage {SAB or 'none'}; grid {GR.desc()}")
    say(f"M_MW {MMW:.4e} Msun; l_MW {LMW} kpc; r_M(M_MW) canonical {math.sqrt(G * MMW / A0F['canonical']):.3f} kpc, alt {math.sqrt(G * MMW / A0F['alt']):.3f} kpc; "
        f"eps_M canonical {EPSM['canonical']:.4f}, alt {EPSM['alt']:.4f}")
    R = dict(eps_M=EPSM, M_MW=MMW, K={}, sun={}, sparc={}, dwarfs={}, sats={}, words={})
    say("\nKnown answers:"); R["K"]["all"] = checks()
    mods = T.models(); keys = list(mods)
    if ONLY:
        keys = keys[:int(ONLY)]
    THK = json.load(open(os.path.join(ROOT, "closure_2027_01_01", "THK1B_cold_layer_thickness_from_the_action", "thk1b_results.json")))
    gals = T.sparc_galaxies()
    for foot in FEET:
        a0 = A0F[foot]; EPSM_CUR[0] = EPSM[foot]
        say(f"\n==================== {foot} (a0 = {a0 * ACC:.4e} m/s^2, eps_M {EPSM[foot]:.4f})")
        thk = {e["case"]: e for e in THK["scan"][foot]["1.0"]}
        rows = []; k2a = []; k2b = []
        say("   count | N | l_M | M: Phi400 KZ0.35 (it) | THK1B l=1 after the fact | l=1 first iterate | l=1 self-consistent | L: Phi400 KZ0.35 (it) l: plane, z=0.5, near min/med/max, cap share")
        for key in keys:
            t = time.time(); rho = mods[key]; Mb = GR.cell_mass(rho); sol = S.solve(GR, Mb, a0); P0 = sol["P"]
            Mbt = 4 * math.pi * Mb.sum(); lM = LMW * math.sqrt(Mbt / MMW); case = "|".join(key)
            N = T.phi400(T.newton_field(Mb)[0])
            oM = sc_2d(Mb, P0, a0, l=lM)
            of = sc_2d(Mb, P0, a0, l=1.0, first_only=True)
            o1 = sc_2d(Mb, P0, a0, l=1.0)
            oL = sc_2d(Mb, P0, a0, local=True, omega=0.5)
            e = dict(case=case, N=N, Mb=Mbt, lM=lM, M=(phi400(oM["P"]), kz(oM["P"]), oM["it"], oM["conv"]),
                     first=(phi400(of["P"]), kz(of["P"])), sc1=(phi400(o1["P"]), kz(o1["P"]), o1["it"], o1["conv"]),
                     L=(phi400(oL["P"]), kz(oL["P"]), oL["it"], oL["conv"]), Linfo={k: oL[k] for k in ("l_near", "l_plane_sun", "l_z05_sun", "cap_share_near")})
            if key == ("mcm", "C-own", "-"):
                e["vc"] = {nm: [vcirc(o["P"], RR) for RR in (4.0, 8.0, 12.0, 16.0)] for nm, o in (("aqual", dict(P=P0)), ("M", oM), ("L", oL))}
            th = thk[case]; e["thk"] = (th["Phi400"], th["KZ035"])
            k2a.append(max(abs(e["first"][0] / th["Phi400"] - 1), abs(e["first"][1] / th["KZ035"] - 1)))
            k2b.append(max(abs(e["sc1"][0] / th["Phi400"] - 1), abs(e["sc1"][1] / th["KZ035"] - 1)))
            rows.append(e)
            say(f"   {case:26s} {N:6.1f} {lM:5.3f} | {e['M'][0]:6.1f} {e['M'][1]:5.1f} ({e['M'][2]}{'' if e['M'][3] else ' NC'}) | {th['Phi400']:6.1f} {th['KZ035']:5.1f} | "
                f"{e['first'][0]:6.1f} {e['first'][1]:5.1f} | {e['sc1'][0]:6.1f} {e['sc1'][1]:5.1f} ({e['sc1'][2]}) | {e['L'][0]:6.1f} {e['L'][1]:5.1f} ({e['L'][2]}{'' if e['L'][3] else ' NC'}) "
                f"l {oL['l_plane_sun']:.2f}, {oL['l_z05_sun']:.2f}, {oL['l_near'][0]:.2f}/{oL['l_near'][1]:.2f}/{oL['l_near'][2]:.2f}, cap {oL['cap_share_near']:.2f}  [{time.time() - t:.0f} s]")
        k2a_ok = max(k2a) <= 2e-3; k2b_ok = max(k2b) <= 0.06
        say(f"   K2a first iterate vs THK1B (0.2 %): max {max(k2a):.5f} -> {'PASS' if k2a_ok else 'FAIL'}")
        say(f"   K2b self-consistent l = 1 vs THK1B (6 %): max {max(k2b):.4f} -> {'PASS' if k2b_ok else 'FAIL'}")
        R["K"][foot] = dict(K2a=max(k2a), K2b=max(k2b), ok=k2a_ok and k2b_ok)

        def target(idx):
            pas = [e for e in rows if e[idx][3] and PLINE[0] <= e[idx][0] <= PLINE[1] and KLINE[0] <= e[idx][1] <= KLINE[1]]
            nP = sum(PLINE[0] <= e[idx][0] <= PLINE[1] for e in rows); nK = sum(KLINE[0] <= e[idx][1] <= KLINE[1] for e in rows)
            rws = sorted(set(e["case"].split("|")[0] for e in pas))
            return dict(n_both=len(pas), nP=nP, nK=nK, rows=rws, met=len(pas) >= 11 and len(rws) >= 3, passing=[e["case"] for e in pas])
        tM, t1, tL = target("M"), target("sc1"), target("L")
        for nm, t_ in (("M (per-count l)", tM), ("fixed l = 1 self-consistent (information)", t1), ("L (local)", tL)):
            say(f"   near-Sun {nm}: both lines {t_['n_both']}/25 (P {t_['nP']}, K {t_['nK']}), rows {len(t_['rows'])} {t_['rows']}: T {'MET' if t_['met'] else 'NOT MET'}")
        if "vc" in rows[0]:
            say("   Milky Way v_c at 4, 8, 12, 16 kpc (McMillan own): " + "; ".join(f"{k} " + " ".join(f"{v:.1f}" for v in vv) for k, vv in rows[0]["vc"].items()))
        R["sun"][foot] = dict(rows=rows, M=tM, L=tL, fixed1=t1)
        # SPARC
        law = sparc_run(gals, a0, ("zero",)); sM = sparc_run(gals, a0, ("M", LMW)); sL = sparc_run(gals, a0, ("L",))
        for nm, s in (("M", sM), ("L", sL)):
            s["line"] = s["frac"] <= 0.10 and (s["rms"] - s["rms_law"]) <= 0.01
            say(f"   SPARC {nm}: frac > 0.1 dex {s['frac']:.3f} of {s['n']}; rms {s['rms_law']:.4f} -> {s['rms']:.4f} ({s['rms'] - s['rms_law']:+.4f}); "
                f"mean {s['mean_law']:+.3f} -> {s['mean']:+.3f}; not converged {s['nonconv']}; cap share {s['cap_share']}: line {'HOLDS' if s['line'] else 'FAILS'}")
            s.pop("gm")
        law.pop("gm"); R["sparc"][foot] = dict(M=sM, L=sL)
        # small galaxies
        dM, dL = dwarf_run(a0, ("M", LMW)), dwarf_run(a0, ("L",))
        for nm, d in (("M", dM), ("L", dL)):
            okd = all(v >= 0.95 for v in d.values())
            say(f"   small galaxies {nm} (pull at 4/3 R_e over the law's): " + "; ".join(f"{k} {v:.3f}" for k, v in d.items()) + f": line {'HOLDS' if okd else 'FAILS'}")
            d["line"] = okd
        R["dwarfs"][foot] = dict(M=dM, L=dL)
        # satellites
        s0 = sat_run(foot, "zero"); R["sats"][foot] = {"zero": s0}
        say(f"   satellites l = 0 (record, rule B): 31 G {s0['31'][0]:+.3f} {s0['31'][1]} off; 28 G {s0['28'][0]:+.3f} {s0['28'][1]} off; 26 G {s0['26'][0]:+.3f} {s0['26'][1]} off")
        for rd in ("own", "host", "local"):
            s = sat_run(foot, rd); s["line"] = abs(s["31"][0] - s0["31"][0]) <= 0.02 and s["31"][1] <= s0["31"][1]
            R["sats"][foot][rd] = s
            say(f"   satellites {rd}: 31 G {s['31'][0]:+.3f} {s['31'][1]} off; 28 G {s['28'][0]:+.3f} {s['28'][1]} off; 26 G {s['26'][0]:+.3f} {s['26'][1]} off; "
                f"Crater 2 {s['bodies'].get('crater_2', float('nan')):.2f}, Antlia 2 {s['bodies'].get('antlia_2', float('nan')):.2f}, Draco {s['bodies'].get('draco_1', float('nan')):.2f} (measured/predicted); "
                f"not converged {s['nonconv']}: line {'HOLDS' if s['line'] else 'FAILS'}")
    say("\nWords (page section 4):")
    for foot in FEET:
        for cand, tkey, skey, dkey, sat in (("M-own", "M", "M", "M", "own"), ("M-host", "M", "M", "M", "host"), ("L", "L", "L", "L", "local")):
            if not (R["K"]["all"] and R["K"][foot]["ok"]):
                w = "NOT EVALUABLE"
            elif not R["sun"][foot][tkey]["met"]:
                w = "DOES NOT WORK"
            else:
                bad = [nm for nm, good in (("SPARC", R["sparc"][foot][skey]["line"]), ("SMALL GALAXIES", R["dwarfs"][foot][dkey]["line"]),
                                           ("SATELLITES", R["sats"][foot][sat]["line"])) if not good]
                w = "WORKS" if not bad else "WORKS EXCEPT " + " / ".join(bad)
            R["words"][f"{foot}:{cand}"] = w
            say(f"   {foot} {cand}: {w}")
    say(f"\nrun time {time.time() - T0:.0f} s")
    json.dump(R, open(os.path.join(HERE, f"stf1b_results{SUF}.json"), "w"), indent=1, default=lambda x: float(x) if isinstance(x, (np.floating, np.integer)) else str(x))
    open(os.path.join(HERE, f"stf1b{SUF}.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    if MODE == "checks":
        checks()
        open(os.path.join(HERE, f"stf1b_checks_SABOTAGE_{SAB or 'none'}.out"), "w").write("\n".join(LOG) + "\n")
    else:
        main()
