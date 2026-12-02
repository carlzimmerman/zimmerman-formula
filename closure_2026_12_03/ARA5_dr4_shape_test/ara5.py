#!/usr/bin/env python3
"""ARA5: which separation-dependence do the Gaia DR4 wide binaries allow? POST HOC, information only.
Criteria FROZEN_CRITERIA.md (commit 8e9cb98433), committed alone before this file.
  OMP_NUM_THREADS=1 nice -n 10 python3 -I -B ara5.py            (ARA5_MUTATE=1: nu -> 1 for M1, M2, M3, M4; must make them Newton)
Reuses: CW1's Solver / interp2 / orbits3 / Qs (cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.py, copied verbatim apart from
the kernel being a parameter), CW1's pipeline-injection route, DP8's sepbins code (imported read-only), and the frozen pipeline
(imported read-only). Statistical errors only; no registered weight; the registered systematic error does not exist yet.
kappa = 1/2 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing. Nothing here says the data confirm or support
a theory; contamination by unseen companions can only raise the velocity ratio."""
import contextlib, hashlib, importlib.util, io, json, math, os, socket, sys, time
sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import brentq
from scipy.interpolate import CubicSpline
from scipy.stats import chi2 as CHI2


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (ARA5)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net
T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
SCR = os.path.join(REPO, "real_research/data/widebinaries/dr4_extract_bulk/ara5"); os.makedirs(SCR, exist_ok=True)
MUT = os.environ.get("ARA5_MUTATE") == "1"
OUT, RES = [], {}


def P(s=""):
    print(s, flush=True); OUT.append(s)


def rel(p): return os.path.relpath(p, REPO)
def sha(p): return hashlib.sha256(open(p, "rb").read()).hexdigest()


PIPE = os.path.join(REPO, "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py")
sys.path.insert(0, os.path.dirname(PIPE)); import wide_binary_pipeline as wbp; sys.path.pop(0)   # noqa: E402 read-only
spec = importlib.util.spec_from_file_location("dp8_ro", os.path.join(REPO, "dr4_push_2026_11_05/DP8_release_path_wiring/dp8_sepbins.py"))
dp8 = importlib.util.module_from_spec(spec); spec.loader.exec_module(dp8)
CAT4 = os.path.join(REPO, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv")
CAT3 = os.path.join(REPO, "real_research/data/widebinaries/dr3_extract/wide_binaries_dr3.csv")
EDGES = [2.0, 3.0, 5.0, 7.0, 10.0, 15.0, 20.0, 30.0]
RB_MEAS = np.array([0.0310, 0.0291, 0.0810, 0.0627, 0.0726, 0.0494, 0.1035])
RB_SIG = np.array([0.0164, 0.0155, 0.0254, 0.0280, 0.0401, 0.0643, 0.0839])
GHAT = {"canonical": (1.1375, 0.0475), "alt": (1.1575, 0.0487)}
A0 = {"canonical": wbp.A0_CAN, "alt": wbp.A0_ALT}
GEXT = wbp.GEXT_PHYS
RS_GRID = [0.3, 0.5, 1.0, 2.0, 3.0, 5.0, 8.0]
FOOT = ("canonical", "alt")
P(f"ARA5{'  [MUTATE: nu = 1]' if MUT else ''}: POST HOC, information only; statistical errors only; no registered weight. "
  "kappa = 1/2 FITTED; footings never pooled.")
P(f"  pipeline sha256 {sha(PIPE)[:16]} (read-only); catalogue {rel(CAT4)} sha256 {sha(CAT4)[:16]}")

# ---------------------------------------------------------------- kernels
def nu_exp(y):
    y = np.asarray(y, float)
    if MUT: return np.ones_like(y)
    s = np.sqrt(np.maximum(y, 1e-300)); return 1.0 / (-np.expm1(-s))


def nu_cw1(y):
    y = np.asarray(y, float); return 0.5 + np.sqrt(0.25 + 1 / np.maximum(y, 1e-300))


_YT = np.logspace(-12, 12, 48001); _XT = _YT / (-np.expm1(-np.sqrt(_YT)))
def y_of_x(x): return np.exp(np.interp(np.log(np.asarray(x, float)), np.log(_XT), np.log(_YT)))
def mu_exp(x):
    x = np.asarray(x, float)
    return np.ones_like(x) if MUT else y_of_x(x) / x
def eta_newton(gobs, a0, nu):
    eo = gobs / a0; return brentq(lambda y: float(y * nu(y)) - eo, 1e-9, eo + 1e-9)


# ---------------------------------------------------------------- CW1's solver (verbatim, form PQ; nu a parameter)
def legendre(L, mu):
    Pl = np.zeros((L + 1, mu.size)); dP = np.zeros((L + 1, mu.size)); Pl[0] = 1; dP[0] = 0
    if L >= 1: Pl[1] = mu; dP[1] = 1
    for l in range(1, L):
        Pl[l + 1] = ((2 * l + 1) * mu * Pl[l] - l * Pl[l - 1]) / (l + 1); dP[l + 1] = dP[l - 1] + (2 * l + 1) * Pl[l]
    return Pl, dP


class Solver:
    def __init__(s, eta, nu, L=64, nmu=96, per_dec=200, xmin=1e-7, xmax=1e5):
        s.eta, s.L = eta, L
        s.u = np.linspace(math.log(xmin), math.log(xmax), int(round(per_dec * math.log10(xmax / xmin))) + 1); s.du = s.u[1] - s.u[0]; s.x = np.exp(s.u)
        s.mu, s.w = np.polynomial.legendre.leggauss(nmu); s.st = np.sqrt(1 - s.mu ** 2); s.Pl, s.dP = legendre(L, s.mu)
        X, M = s.x[:, None], s.mu[None, :]; ST = s.st[None, :]
        f = np.ones_like(X * M)
        gfr = -X ** -2.0 * f + eta * M; gft = -eta * ST * np.ones_like(X); gm = np.sqrt(gfr ** 2 + gft ** 2); nue = float(nu(eta)); nf = nu(gm)
        Fr = (nf - 1) * gfr - (nue - 1) * eta * M; Ft = -(nf - nue) * eta * ST * np.ones_like(X)
        l = np.arange(L + 1)[None, :]
        with np.errstate(all="ignore"):
            s.a = (Fr * s.w[None, :]) @ s.Pl.T * (2 * l + 1) / 2
            bb = (Ft * s.w[None, :] * (-ST)) @ s.dP.T
        s.b = np.zeros_like(s.a); s.b[:, 1:] = bb[:, 1:] * (2 * l[:, 1:] + 1) / (2 * l[:, 1:] * (l[:, 1:] + 1))
        assert np.all(np.isfinite(s.a)) and np.all(np.isfinite(s.b)), "non-finite multipole coefficients"
        c = s.a + (l + 1) * s.b; d = s.a - l * s.b; n = s.x.size; lv = np.arange(L + 1)
        A = np.zeros_like(c); B = np.zeros_like(d); q = math.exp(-s.du); qa = q ** (lv + 2); qb = q ** (lv - 1.0)
        A[0] = c[0] / (lv + 2)
        for i in range(n - 1): A[i + 1] = qa * A[i] + 0.5 * s.du * (qa * c[i] + c[i + 1])
        B[-1] = d[-1] / (lv + 1)
        for i in range(n - 2, -1, -1): B[i] = qb * B[i + 1] + 0.5 * s.du * (d[i] + qb * d[i + 1])
        s.gr = s.a - (lv * (lv + 1) / (2 * lv + 1))[None, :] * (A + B)
        s.gself = float(s.gr[0, 1]) if L >= 1 else 0.0
        s.spl = CubicSpline(s.u, s.gr * s.x[:, None] ** 2, axis=0); s.spl0 = CubicSpline(s.u, s.a[:, 0] * s.x ** 2)

    def gamma(s, x, mu):
        x = np.atleast_1d(np.asarray(x, float)); mu = np.atleast_1d(np.asarray(mu, float)); uu = np.log(np.clip(x, s.x[0], s.x[-1]))
        y2 = s.spl(uu); Pm, _ = legendre(s.L, mu)
        pair = x.size == mu.size
        with np.errstate(all="ignore"): g2 = np.sum(y2 * Pm.T, 1) if pair else y2 @ Pm
        xx = x if pair else x[:, None]; mm = mu if pair else mu[None, :]
        return 1 - g2 + xx ** 2 * s.gself * mm

    def gamma_avg(s, x):
        x = np.asarray(x, float); return 1 - s.spl0(np.log(np.clip(x, s.x[0], s.x[-1])))

    def table(s, xlo=1e-4, xhi=1e4, nx=1601, nm=201):
        tx = np.geomspace(xlo, xhi, nx); tm = np.linspace(-1, 1, nm); return tx, tm, s.gamma(tx, tm)


def interp2(tx, tm, T, x, mu):
    lx = np.log(np.clip(x, tx[0], tx[-1])); fx = (lx - math.log(tx[0])) / (math.log(tx[-1] / tx[0])) * (tx.size - 1); i = np.clip(fx.astype(int), 0, tx.size - 2); a = fx - i
    fm = (np.clip(mu, -1, 1) + 1) / 2 * (tm.size - 1); j = np.clip(fm.astype(int), 0, tm.size - 2); b = fm - j
    return (1 - a) * (1 - b) * T[i, j] + a * (1 - b) * T[i + 1, j] + (1 - a) * b * T[i, j + 1] + a * b * T[i + 1, j + 1]


def orbits3(rng, alpha, m):
    """CW1 / KT21 orbits() verbatim plus the 3D unit vector of the relative position in the orbit-sky frame."""
    e = rng.uniform(0, 1, m) ** (1 / (alpha + 1)); Mn = rng.uniform(0, 2 * math.pi, m); E = Mn.copy()
    for _ in range(60): E = E - (E - e * np.sin(E) - Mn) / (1 - e * np.cos(E))
    r = 1 - e * np.cos(E); x = np.cos(E) - e; y = np.sqrt(1 - e * e) * np.sin(E); vx = -np.sin(E) / r; vy = np.sqrt(1 - e * e) * np.cos(E) / r
    ci = rng.uniform(-1, 1, m); w = rng.uniform(0, 2 * math.pi, m)
    X = x * np.cos(w) - y * np.sin(w); Y = x * np.sin(w) + y * np.cos(w); VX = vx * np.cos(w) - vy * np.sin(w); VY = vx * np.sin(w) + vy * np.cos(w)
    rs = np.hypot(X, Y * ci); vs = np.hypot(VX, VY * ci); si = np.sqrt(1 - ci * ci)
    return rs, vs * np.sqrt(rs), r / rs, X / r, Y * ci / r, Y * si / r


def Qs(v, y): return math.log(np.median(v[(y >= 2) & (y < 10)])) - math.log(np.median(v[y >= 10]))


# ---------------------------------------------------------------- catalogue-pair geometry (CW1's DR3 Q route)
KORB = 40
def cat_geometry(path, G_, MS_, AU_):
    d = np.genfromtxt(path, delimiter=",", names=True)
    s = d["sep_kAU"] * 1e3 * AU_; M1 = d["M1_msun"]; M2 = d["M2_msun"]; Mt = (M1 + M2) * MS_; n = len(s)
    lg, bg = np.radians(d["l_gal"]), np.radians(d["b_gal"]); GL, GB, GN = -np.sin(lg), -np.sin(bg) * np.cos(lg), np.cos(bg) * np.cos(lg)
    rng = np.random.default_rng(2026110302); idx = np.repeat(np.arange(n), KORB); _, vN, ratio, ux, uy, uz = orbits3(rng, 1.2, n * KORB)
    om = np.random.default_rng(2026110402).uniform(0, 2 * math.pi, n * KORB)
    mu = (np.cos(om) * ux - np.sin(om) * uy) * GL[idx] + (np.sin(om) * ux + np.cos(om) * uy) * GB[idx] + uz * GN[idx]
    vt_obs = d["v_perp_kms"] * 1e3 / np.sqrt(G_ * Mt / s)
    return dict(n=n, idx=idx, s=s, s_kAU=d["sep_kAU"], sk_rep=d["sep_kAU"][idx], vN=vN, r3=s[idx] * ratio, mu=mu, Mt=Mt[idx],
                M1=M1[idx] * MS_, M2=M2[idx] * MS_, Mt_pair=Mt, vt_obs=vt_obs)


# ---------------------------------------------------------------- the models: velocity boost given (r [m], Mt, M1, M2 [kg], mu)
G4, MS4 = wbp.G, wbp.MSUN
SOLV = {}
def solver_m1(foot):
    if foot not in SOLV:
        a0 = A0[foot]; eta = eta_newton(GEXT, a0, nu_exp) if not MUT else GEXT / a0
        sv = Solver(eta, nu_exp); tx, tm, T = sv.table(); SOLV[foot] = (sv, tx, tm, T, eta)
    return SOLV[foot]


def yE_N(foot):
    a0 = A0[foot]; return GEXT / a0 if MUT else float(y_of_x(GEXT / a0))


def S_switch(r, rs_kAU): return 1.0 / (1.0 + (rs_kAU * wbp.KAU / r) ** 3)


def B_M1(foot, r, Mt, mu, avg=False):
    sv, tx, tm, T, _ = solver_m1(foot); x = r / np.sqrt(G4 * Mt / A0[foot])
    return sv.gamma_avg(x) if avg else interp2(tx, tm, T, x, mu)


def B_M2(foot, r, Mt):
    y = G4 * Mt / (r * r * A0[foot]); return nu_exp(np.sqrt(y * y + yE_N(foot) ** 2))


def solve_mi(n_, e_):
    """alpha mu(sqrt(alpha^2 + e^2)) = n, bisection in log alpha on [n, n nu(n)]."""
    lo = np.log(n_); hi = np.log(n_ * nu_exp(n_) * (1 + 1e-12))
    for _ in range(60):
        md = 0.5 * (lo + hi); a = np.exp(md); f = a * mu_exp(np.sqrt(a * a + e_ * e_)) - n_
        lo = np.where(f < 0, md, lo); hi = np.where(f < 0, hi, md)
    return np.exp(0.5 * (lo + hi))


def B_M4(foot, r, M1, M2, gal):
    a0 = A0[foot]; n1 = G4 * M2 / (r * r * a0); n2 = G4 * M1 / (r * r * a0)
    if not gal: a1, a2 = n1 * nu_exp(n1), n2 * nu_exp(n2)
    else: e = GEXT / a0; a1, a2 = solve_mi(n1, e), solve_mi(n2, e)
    return (a1 + a2) / (n1 + n2)


BENCH = {"M5_MOND_1.33": 1.33, "M5_MG_1.137": 1.137, "M5_MI_1.09": 1.09}
def model_list():
    L = ["M0_Newton", "M1_ArmA", "M2_iso", "M4a_MI_noEF", "M4b_MI_EFquad"]
    L += [f"M3a_rs{v:g}" for v in RS_GRID] + [f"M3b_rs{v:g}" for v in RS_GRID] + list(BENCH)
    return L


def vboost(name, foot, r, Mt, M1, M2, mu, avg=False):
    """velocity boost (sqrt of the force boost; M5 is the pipeline's declared velocity shape)"""
    sq = lambda B: np.sqrt(np.maximum(B, 0.0))
    if name == "M0_Newton": return np.ones_like(r)
    if name == "M1_ArmA": return sq(B_M1(foot, r, Mt, mu, avg))
    if name == "M2_iso": return sq(B_M2(foot, r, Mt))
    if name == "M4a_MI_noEF": return sq(B_M4(foot, r, M1, M2, False))
    if name == "M4b_MI_EFquad": return sq(B_M4(foot, r, M1, M2, True))
    if name.startswith("M3"):
        rs = float(name.split("rs")[1]); B = B_M1(foot, r, Mt, mu, avg) if name.startswith("M3a") else B_M2(foot, r, Mt)
        return sq(1 + (B - 1) * S_switch(r, rs))
    if name in BENCH:
        return wbp.gamma_of_y(G4 * Mt / (r * r) / A0[foot], BENCH[name], wbp.y_extN(A0[foot]))
    raise ValueError(name)


# ---------------------------------------------------------------- r_b on catalogue pairs
def rb_pred(geo, vb, nboot=20):
    v0 = geo["vN"]; v1 = v0 * vb; sk = geo["sk_rep"]; out, sig = [], []
    masks = [(sk >= lo) & (sk < hi) for lo, hi in zip(EDGES[:-1], EDGES[1:])]
    for m in masks:
        out.append(np.median(v1[m & (v1 < wbp.VTCAP)]) / np.median(v0[m & (v0 < wbp.VTCAP)]) - 1)
    rr = np.random.default_rng(7); n = geo["n"]; bs = []
    for _ in range(nboot):
        pk = rr.integers(0, n, n); ii = (pk[:, None] * KORB + np.arange(KORB)[None, :]).ravel()
        a0_, a1_, sb = v0[ii], v1[ii], sk[ii]; row = []
        for lo, hi in zip(EDGES[:-1], EDGES[1:]):
            m = (sb >= lo) & (sb < hi); row.append(np.median(a1_[m & (a1_ < wbp.VTCAP)]) / np.median(a0_[m & (a0_ < wbp.VTCAP)]) - 1)
        bs.append(row)
    return np.array(out), np.array(bs).std(0, ddof=1)


def chi2s(rp, sp, meas=RB_MEAS):
    s2 = RB_SIG ** 2 + sp ** 2; c0 = float(np.sum((meas - rp) ** 2 / s2))
    ym, yp = 1 + meas, 1 + rp; c = float(np.sum(ym * yp / s2) / np.sum(yp * yp / s2)); c = max(c, 1.0)
    cc = float(np.sum((ym - c * yp) ** 2 / s2))
    return dict(chi2_0=c0, p_0=float(CHI2.sf(c0, 7)), c=c, chi2_c=cc, p_c=float(CHI2.sf(cc, 6)))


def word(p, dg):
    if p < 0.003 or abs(dg) > 3: return "DISFAVOURED"
    if p > 0.05 and abs(dg) < 2: return "ALLOWED"
    return "MARGINAL"


# ---------------------------------------------------------------- pipeline mirror (make_population + per-star masses + r3d)
def make_population_x(N, rng, dr4=True, dmax_pc=250., smin_kAU=2., smax_kAU=30., Gcut=17., ecc='thermal'):
    """wbp.make_population mirrored line for line (frozen file not edited), returning M1, M2, Mt, r3d as well."""
    G, MSUN, KAU = wbp.G, wbp.MSUN, wbp.KAU
    M1 = rng.uniform(0.45, 1.25, N)
    q = rng.uniform(0.30, 1.00, N)
    M2 = np.clip(q * M1, 0.15, None)
    Mt = M1 + M2
    d = (rng.uniform(25.**3, dmax_pc**3, N))**(1 / 3.)
    p = -0.6
    lo, hi = (smin_kAU * 0.5)**p, (smax_kAU * 2.0)**p
    a_sma = (rng.uniform(hi, lo, N))**(1 / p) * KAU
    if ecc == 'thermal': e = np.sqrt(rng.uniform(0, 1, N))
    else: e = rng.uniform(0, 1, N)
    Ma = rng.uniform(0, 2 * np.pi, N); E = Ma.copy()
    for _ in range(60):
        E -= (E - e * np.sin(E) - Ma) / (1 - e * np.cos(E))
    n = np.sqrt(G * Mt * MSUN / a_sma**3)
    b_ = a_sma * np.sqrt(1 - e**2)
    xo, yo = a_sma * (np.cos(E) - e), b_ * np.sin(E)
    Ed = n / (1 - e * np.cos(E))
    vxo, vyo = -a_sma * np.sin(E) * Ed, b_ * np.cos(E) * Ed
    Om, w = rng.uniform(0, 2 * np.pi, N), rng.uniform(0, 2 * np.pi, N)
    ci = rng.uniform(-1, 1, N); si = np.sqrt(1 - ci**2)
    cO, sO, cw, sw = np.cos(Om), np.sin(Om), np.cos(w), np.sin(w)
    Pv = np.stack([cO * cw - ci * sO * sw, sO * cw + ci * cO * sw, si * sw])
    Qv = np.stack([-cO * sw - ci * sO * cw, -sO * sw + ci * cO * cw, si * cw])
    r3 = xo * Pv + yo * Qv
    v3 = vxo * Pv + vyo * Qv
    r3d = np.linalg.norm(r3, axis=0)
    s_proj = np.hypot(r3[0], r3[1])
    g_true = G * Mt * MSUN / r3d**2
    G1 = wbp.MG_of_mass(M1) + 5 * np.log10(d / 10.)
    G2 = wbp.MG_of_mass(M2) + 5 * np.log10(d / 10.)
    spm = np.sqrt(wbp.sigma_pm(G1, dr4)**2 + wbp.sigma_pm(G2, dr4)**2)
    splx = 1 / np.sqrt(wbp.sigma_plx(G1, dr4)**-2 + wbp.sigma_plx(G2, dr4)**-2)
    plx = 1000. / d
    d_obs = 1000. / (plx + splx * rng.standard_normal(N))
    dkpc = d / 1000.
    pmx, pmy = v3[0] / (4.74e3 * dkpc), v3[1] / (4.74e3 * dkpc)
    npmx, npmy = spm * rng.standard_normal(N), spm * rng.standard_normal(N)
    s_obs = s_proj * (d_obs / d)
    M_obs = Mt * (1 + 0.05 * rng.standard_normal(N))
    sel = ((s_obs > smin_kAU * KAU) & (s_obs < smax_kAU * KAU) & (d < dmax_pc)
           & (np.maximum(G1, G2) < Gcut) & (d_obs > 0) & (M_obs > 0.2))
    return dict(pmx=pmx[sel], pmy=pmy[sel], npmx=npmx[sel], npmy=npmy[sel], d_obs=d_obs[sel], s_obs=s_obs[sel], M_obs=M_obs[sel],
                g_true=g_true[sel], g_proj=G * M_obs[sel] * MSUN / s_obs[sel]**2, vc_obs=np.sqrt(G * M_obs[sel] * MSUN / s_obs[sel]),
                M1x=M1[sel] * MSUN, M2x=M2[sel] * MSUN, Mtx=Mt[sel] * MSUN, r3d=r3d[sel])


def vt_custom(pop, gv):
    vX = (gv * pop['pmx'] + pop['npmx']) * 4.74e3 * (pop['d_obs'] / 1000.); vY = (gv * pop['pmy'] + pop['npmy']) * 4.74e3 * (pop['d_obs'] / 1000.)
    return np.hypot(vX, vY) / pop['vc_obs']


def pop_vboost(name, foot, pop):
    if name == "M5_none": return None
    return vboost(name, foot, pop["r3d"], pop["Mtx"], pop["M1x"], pop["M2x"], np.zeros_like(pop["r3d"]), avg=True)


# ================================================================ K0
P("\n== K0: pipeline mirror vs wbp.make_population (seed 4711, N 200,000)")
a = wbp.make_population(200_000, np.random.default_rng(4711), dr4=True); b = make_population_x(200_000, np.random.default_rng(4711), dr4=True)
k0 = all(np.array_equal(a[k], b[k]) for k in a)
P(f"K0 {'PASS' if k0 else 'FAIL'}: keys {sorted(a)} bit-identical: {k0}")
RES["K0"] = k0; del a, b

# ================================================================ K3 (DP8 on the real DR4 catalogue)
P("\n== K3: DP8's registered r_b on the DR4 catalogue")
s4, vt4 = dp8.read_catalogue(CAT4)
popd, skd, vt1d = dp8.model_population()
rows = dp8.sepbins_data(s4, vt4, skd, vt1d)
k3 = all(round(r["ratio"], 4) == m and round(r["sig_med"], 4) == e for r, m, e in zip(rows, RB_MEAS, RB_SIG))
for r in rows: P(f"  {r['lo']:4.0f}-{r['hi']:4.0f} kAU n {r['n']:5d} r_b {r['ratio']:+.4f} +- {r['sig_med']:.4f}")
P(f"K3 {'PASS' if k3 else 'FAIL'}: seven printed r_b values and errors reproduced to 4 decimals: {k3}")
RES["K3"] = dict(ok=k3, rows=rows)

# ================================================================ T2a: constant 1.05 boost into a Newtonian mock (7,416 pairs)
rr = np.random.default_rng(31); pick = rr.choice(len(skd), 7416, replace=False)
gv = 1.05; vtm = np.hypot(gv * popd["pmx"][pick] + popd["npmx"][pick], gv * popd["pmy"][pick] + popd["npmy"][pick]) * 4.74e3 * (popd["d_obs"][pick] / 1000.) / popd["vc_obs"][pick]
rowsT = dp8.sepbins_data(skd[pick], vtm, skd, vt1d)
rt = np.array([r["ratio"] for r in rowsT]); st = np.array([r["sig_med"] for r in rowsT]); wm = np.sum(rt / st ** 2) / np.sum(1 / st ** 2); ws = 1 / math.sqrt(np.sum(1 / st ** 2))
t2a = abs(wm - 0.05) <= 2 * ws
P(f"\nT2a {'PASS' if t2a else 'FAIL'}: injected velocity boost 1.05 into a 7,416-pair Newtonian mock; registered estimator weighted mean r_b {wm:+.4f} +- {ws:.4f} (target +0.0500); bins " + " ".join(f"{v:+.3f}" for v in rt))
RES["T2a"] = dict(ok=t2a, mean=wm, sig=ws, rows=rt.tolist())

# pipeline-population cross-check population (DP8's model population, mirrored with masses / r3d)
popx = make_population_x(dp8.NPOP, np.random.default_rng(dp8.POPSEED), dr4=True)
assert np.array_equal(popx["s_obs"], popd["s_obs"]) and np.array_equal(popx["pmx"], popd["pmx"])
del popd
skx = popx["s_obs"] / wbp.KAU; vt0x = vt_custom(popx, 1.0)
def rb_poppipe(vb):
    v1 = vt_custom(popx, vb); out = []
    for lo, hi in zip(EDGES[:-1], EDGES[1:]):
        m = (skx >= lo) & (skx < hi); out.append(np.median(v1[m & (v1 < wbp.VTCAP)]) / np.median(vt0x[m & (vt0x < wbp.VTCAP)]) - 1)
    return np.array(out)

# ================================================================ catalogue-pair route on DR4
P("\n== (i) predicted r_b on the DR4 catalogue's own pairs (CW1 orbit route, K = 40 orbits per pair)")
geo4 = cat_geometry(CAT4, G4, MS4, wbp.AU)
P(f"  {geo4['n']} pairs, {geo4['n'] * KORB:,} pair-orbits; Newton pair-orbit counts per bin " +
  " ".join(str(int(np.sum((geo4['sk_rep'] >= lo) & (geo4['sk_rep'] < hi)))) for lo, hi in zip(EDGES[:-1], EDGES[1:])))
for foot in FOOT:
    sv, _, _, _, eta = solver_m1(foot)
    P(f"  [{foot}] a0 {A0[foot]:.3g}; M1 external field 1.778e-10 observed -> Newtonian eta {eta:.5f} a0 (Amendment 10's y_extN 1.289 / 0.992)")
RB = {}
for foot in FOOT:
    RB[foot] = {}
    for name in model_list():
        vb = vboost(name, foot, geo4["r3"], geo4["Mt"], geo4["M1"], geo4["M2"], geo4["mu"])
        rp, sp = rb_pred(geo4, vb)
        rpp = rb_poppipe(pop_vboost(name, foot, popx))
        RB[foot][name] = dict(rb=rp.tolist(), sig_mc=sp.tolist(), rb_pipe_pop=rpp.tolist(), **chi2s(rp, sp))
    P(f"  [{foot}] done ({time.time() - T0:.0f} s)")
RES["rb"] = RB
k1a = all(abs(v) <= 1e-12 for v in RB["canonical"]["M0_Newton"]["rb"]) and all(abs(v) <= 1e-12 for v in RB["canonical"]["M0_Newton"]["rb_pipe_pop"])
P(f"K1a {'PASS' if k1a else 'FAIL'}: Newton through the r_b chain gives r_b = 0 in every bin (catalogue route and pipeline-population route)")

# T1: swap bins 1 and 7 of the measured values
sw = RB_MEAS.copy(); sw[[0, 6]] = sw[[6, 0]]
c_sw = chi2s(np.array(RB["canonical"]["M1_ArmA"]["rb"]), np.array(RB["canonical"]["M1_ArmA"]["sig_mc"]), meas=sw)["chi2_0"]
t1 = abs(c_sw - RB["canonical"]["M1_ArmA"]["chi2_0"]) > 1e-6
P(f"T1 {'PASS' if t1 else 'FAIL'}: M1 canonical chi2_0 {RB['canonical']['M1_ArmA']['chi2_0']:.3f} -> {c_sw:.3f} with bins 1 and 7 swapped")
RES["T1"] = dict(ok=t1, chi2=RB["canonical"]["M1_ArmA"]["chi2_0"], chi2_swapped=c_sw)

# ================================================================ (ii) through the frozen pipeline (CW1's route)
P("\n== (ii) gamma_inf the frozen pipeline would report (CW1's route: master 1,000,000, N_data 30,000, 4 shared realisations)")
rng = np.random.default_rng(20261216); pop_m = wbp.make_population(1_000_000, rng, dr4=True)
with contextlib.redirect_stdout(io.StringIO()):
    MOD = {f: wbp.model_medians(pop_m, A0[f], wbp.GRID, rng) for f in FOOT}
del pop_m
ND, NREAL = 30000, 4
DRAWS = []
for _ in range(NREAL):
    pp = make_population_x(int(ND * 2.7), rng, dr4=True); keep = rng.permutation(len(pp['s_obs']))[:ND]; DRAWS.append({k: v[keep] for k, v in pp.items()})


def fit(foot, vt, pop, seed):
    with contextlib.redirect_stdout(io.StringIO()):
        g, sg, med, sgm, cnt = wbp.run_fit(np.log10(pop['g_proj'] / A0[foot]), vt, MOD[foot], np.random.default_rng(seed), "ara5")
    return g, sg


def pipe_gamma(foot, vfun):
    gs = []
    for k, pop in enumerate(DRAWS):
        gs.append(fit(foot, vt_custom(pop, vfun(pop)), pop, 900 + k)[0])
    return float(np.mean(gs)), float(np.std(gs)), gs


# T2b / CW1 K6: declared-shape injection recovered
t2b = []
for gi in (1.00, 1.1614):
    g, s_, _ = pipe_gamma("canonical", lambda pop: wbp.gamma_of_y(pop['g_true'] / A0["canonical"], gi, wbp.y_extN(A0["canonical"])))
    tol = 0.02; t2b.append(abs(g - gi) <= tol); P(f"  T2b inject declared shape {gi:.4f} -> {g:.4f} (spread {s_:.4f}, tol {tol})")
P(f"T2b {'PASS' if all(t2b) else 'FAIL'}: pipeline recovers its declared shape at 1.00 and 1.1614")
RES["T2b"] = all(t2b)
PG = {}
for foot in FOOT:
    PG[foot] = {}
    for name in model_list():
        if name in BENCH: PG[foot][name] = dict(gamma_inf=BENCH[name], spread=0.0, each=[], plain_number=True); continue
        g, s_, each = pipe_gamma(foot, lambda pop, nm=name: pop_vboost(nm, foot, pop)); PG[foot][name] = dict(gamma_inf=g, spread=s_, each=each)
    P(f"  [{foot}] done ({time.time() - T0:.0f} s)")
RES["pipeline"] = PG
k1b = all(abs(PG[f]["M0_Newton"]["gamma_inf"] - 1) < 0.03 for f in FOOT)
P(f"K1b {'PASS' if k1b else 'FAIL'}: Newton through the pipeline gamma_inf {PG['canonical']['M0_Newton']['gamma_inf']:.4f} / {PG['alt']['M0_Newton']['gamma_inf']:.4f} (line |g - 1| < 0.03; record 0.9919 / 0.9794 FN6, 1.002 / 1.010 CW1)")

# ================================================================ K2: CW1's PQ configuration through this chain
P("\n== K2: CW1's own PQ configuration (CW1 nu, observed field 1.9e-10, CW1 constants) through this chain")
G1c, MS1c, AU1c = 6.6743e-11, 1.98892e30, 1.495978707e11; A0c = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
geo3 = cat_geometry(CAT3, G1c, MS1c, AU1c)
d3 = np.genfromtxt(CAT3, delimiter=",", names=True); s3 = d3["sep_kAU"] * 1e3 * AU1c; Mt3 = (d3["M1_msun"] + d3["M2_msun"]) * MS1c
CW1Q = {"canonical": 0.0514, "alt": 0.0542}; CW1G = {"canonical": (1.149, 0.027), "alt": (1.208, 0.007)}; K2 = {}
for foot in FOOT:
    a0 = A0c[foot]; eta = eta_newton(1.9e-10, a0, nu_cw1); sv = Solver(eta, nu_cw1); tx, tm, T = sv.table()
    y = G1c * Mt3 / (a0 * s3 * s3); yi = y[geo3["idx"]]; x3 = geo3["r3"] / np.sqrt(G1c * geo3["Mt"] / a0)
    q = Qs(geo3["vN"] * np.sqrt(np.maximum(interp2(tx, tm, T, x3, geo3["mu"]), 0)), yi); qN = Qs(geo3["vN"], yi)
    g, s_, each = pipe_gamma(foot, lambda pop: np.sqrt(np.maximum(sv.gamma_avg((pop['g_true'] / a0) ** -0.5), 0)))
    okq = abs(q - CW1Q[foot]) <= 1e-3; okg = abs(g - CW1G[foot][0]) <= max(2 * CW1G[foot][1], 0.02)
    K2[foot] = dict(Q_pred_PQ=q, Q_pred_N=qN, cw1_Q=CW1Q[foot], gamma_inf=g, spread=s_, cw1_gamma=CW1G[foot], ok_Q=okq, ok_gamma=okg)
    P(f"  [{foot}] DR3 Q_pred PQ {q:+.4f} (CW1 {CW1Q[foot]:+.4f}) {'ok' if okq else 'DIFFERENT'}; N {qN:+.4f}; pipeline gamma_inf {g:.4f} (spread {s_:.4f}) vs CW1 {CW1G[foot][0]} +- {CW1G[foot][1]} {'ok' if okg else 'DIFFERENT'}")
k2 = all(v["ok_Q"] and v["ok_gamma"] for v in K2.values())
P(f"K2 {'PASS' if k2 else 'FAIL'}: CW1's PQ reproduced through this chain")
RES["K2"] = K2

# ================================================================ tables
P("\n" + "=" * 118)
P("RESULT TABLES (POST HOC, information only; statistical errors only; no registered weight; the registered systematic error does not exist yet)")
P("=" * 118)
TAB = {}
for foot in FOOT:
    gh, sf = GHAT[foot]; TAB[foot] = {}
    P(f"\n[{foot}] a0 {A0[foot]:.3g}; measured gamma-hat {gh} +- {sf} (sigma_fit); measured r_b " + " ".join(f"{v:+.4f}" for v in RB_MEAS))
    P(f"  {'model':16s} {'gamma_inf':>15s} {'d_gam':>6s} {'chi2_0':>7s} {'p_0':>8s} {'c':>6s} {'chi2_c':>7s} {'p_c':>8s}  {'word (no offset)':16s} {'word (contam.)':16s} predicted r_b (7 bins)")
    for name in model_list():
        r = RB[foot][name]; pg = PG[foot][name]; dg = (gh - pg["gamma_inf"]) / sf
        w0, wc = word(r["p_0"], dg), word(r["p_c"], dg)
        TAB[foot][name] = dict(gamma_inf=pg["gamma_inf"], spread=pg["spread"], d_gamma=dg, word_0=w0, word_c=wc, **{k: r[k] for k in ("chi2_0", "p_0", "c", "chi2_c", "p_c", "rb", "sig_mc")})
        gs = f"{pg['gamma_inf']:.4f}" + (f"({pg['spread']:.4f})" if pg["spread"] else " (number)")
        P(f"  {name:16s} {gs:>15s} {dg:+6.2f} {r['chi2_0']:7.2f} {r['p_0']:8.2e} {r['c']:6.3f} {r['chi2_c']:7.2f} {r['p_c']:8.2e}  {w0:16s} {wc:16s} " + " ".join(f"{v:+.3f}" for v in r["rb"]))
    for fam in ("M3a", "M3b"):
        names = [f"{fam}_rs{v:g}" for v in RS_GRID]; c = np.array([RB[foot][n]["chi2_0"] for n in names]); i = int(np.argmin(c))
        inr = [RS_GRID[j] for j in range(len(RS_GRID)) if c[j] - c[i] <= 1.0]
        edge = " (touches a grid end)" if (inr[0] == RS_GRID[0] or inr[-1] == RS_GRID[-1]) else ""
        cc = np.array([RB[foot][n]["chi2_c"] for n in names]); ic = int(np.argmin(cc))
        TAB[foot][fam + "_best"] = dict(rs_best=RS_GRID[i], chi2=float(c[i]), range=[inr[0], inr[-1]], range_points=inr, rs_best_contam=RS_GRID[ic], chi2_c=float(cc[ic]))
        P(f"  {fam} scan: best r_s {RS_GRID[i]:g} kAU (chi2_0 {c[i]:.2f}); Delta chi2 <= 1 grid points {inr}{edge}; with contamination factor: best r_s {RS_GRID[ic]:g} kAU (chi2_c {cc[ic]:.2f})")
    P("  r_b cross-check on the pipeline's own population (mu-averaged M1), information: " +
      "; ".join(f"{n} " + " ".join(f"{v:+.3f}" for v in RB[foot][n]["rb_pipe_pop"]) for n in ("M1_ArmA", "M2_iso", "M4b_MI_EFquad", "M5_MG_1.137")))
RES["tables"] = TAB

# ================================================================ finish
fails = [k for k, v in (("K0", k0), ("K1a", k1a), ("K1b", k1b), ("K2", k2), ("K3", k3), ("T1", t1), ("T2a", t2a), ("T2b", all(t2b))) if not v]
P(f"\nchecks failed: {fails}; wall {time.time() - T0:.0f} s")
P("POST HOC, information only. Statistical errors only; no registered weight; the registered systematic error does not exist yet. "
  "No line here says the data confirm or support a theory. Contamination by unseen companions can only raise the velocity ratio. "
  "kappa = 1/2 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing.")
RES["failed"] = fails; RES["wall_s"] = time.time() - T0; RES["mutate"] = MUT
sfx = "_MUTATE" if MUT else ""
open(os.path.join(HERE, f"ara5{sfx}.out"), "w").write("\n".join(OUT) + "\n")
json.dump(RES, open(os.path.join(HERE, f"ara5{sfx}.json"), "w"), indent=1, default=float)
