#!/usr/bin/env python3
"""OCR1: the Milky Way curve past 27.5 kpc from Gaia Cepheids, RR Lyrae and DESI halo stars (FROZEN_CRITERIA.md, 07ab0ac795).

  python3 -B ocr1.py --twins                         KA-J, TW-DC, TW-H, MU-DC, MU-H (no data)
  python3 -B ocr1.py --run dr3 CEP.csv RRL.csv BHB.fits            NON-SCORING rehearsal (BHB with the file's DR3 PMs)
  python3 -B ocr1.py --run dr4 CEP.csv RRL.csv BHB.fits XM.csv     DR4 (XM = DR3 id -> DR4 proper motions)
CSV inputs use the lane's internal column names (see load_cep / load_rrl / load_xm); query scripts write them.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Every label is INFORMATION. Adopts nothing.
"""
import ast, hashlib, importlib.util, json, math, os, sys, time
import numpy as np
from scipy.optimize import minimize, minimize_scalar
from scipy.stats import chi2 as chi2dist

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
RAW1 = os.path.join(ROOT, "closure_2026_11_12", "RAW1_halo_stars_direct")
RRL3R = os.path.join(ROOT, "closure_2026_11_14", "RRL3R_blind_halo_stars_measured_anisotropy")
K474 = 4.740470463
R0, ZSUN, VSUN = 8.122, 20.8, np.array([12.9, 245.6, 7.78])
LOG = []


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def sha(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


# ------------------------------------------------------------------ RAW1's functions, read-only (AST, as RRL3R did)
def raw1_functions(fits_path):
    tree = ast.parse(open(os.path.join(RAW1, "raw1.py")).read())
    keep = ("K474", "BINS", "NOMINAL", "FOOT", "SG", "NGRID", "_GCACHE")
    body = [n for n in tree.body if isinstance(n, (ast.Import, ast.ImportFrom, ast.FunctionDef))
            or (isinstance(n, ast.Assign) and len(n.targets) == 1 and isinstance(n.targets[0], ast.Name) and n.targets[0].id in keep)]
    sys.path.insert(0, RAW1)
    R1 = {"FITS": fits_path, "HERE": RAW1, "__name__": "raw1_functions"}
    exec(compile(ast.Module(body=body, type_ignores=[]), "raw1.py", "exec"), R1)
    return R1


R1 = raw1_functions(None)
P0, RM = R1["frame_affine"](R0, ZSUN)          # Galactocentric origin of the Sun's position and rotation (RAW1)
NOM = dict(R1["NOMINAL"])

# ------------------------------------------------------------------ frozen inputs
RR = json.load(open(os.path.join(RRL3R, "rrl3r_results.json")))
PROF = dict(ain=RR["fit"]["broken"]["ain"], aout=RR["fit"]["broken"]["aout"], rb=RR["fit"]["broken"]["rb"])
PCOV = np.array(RR["fit"]["broken"]["cov"])
HBINS = [(20.0, 30.0), (30.0, 40.0), (40.0, 55.0), (55.0, 80.0)]
PTS = (30.0, 40.0, 50.0, 60.0)
DC_EDGES = [4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16.5, 18, 19.5, 21, 22.5, 25, 27.5, 35]
SGRID = np.linspace(-0.45, 0.25, 71)


# ------------------------------------------------------------------ geometry
def basis(ra_deg, dec_deg):
    ra, dec = np.radians(ra_deg), np.radians(dec_deg)
    n = np.vstack([np.cos(dec) * np.cos(ra), np.cos(dec) * np.sin(ra), np.sin(dec)]).T
    ea = np.vstack([-np.sin(ra), np.cos(ra), np.zeros_like(ra)]).T
    no = np.vstack([-np.sin(dec) * np.cos(ra), -np.sin(dec) * np.sin(ra), np.cos(dec)]).T
    return n @ RM.T, ea @ RM.T, no @ RM.T


def circ(ra, dec, ra0, dec0):
    a, b, c, d = map(np.radians, (ra, dec, ra0, dec0))
    return np.degrees(np.arccos(np.clip(np.sin(b) * np.sin(d) + np.cos(b) * np.cos(d) * np.cos(a - c), -1, 1)))


# ------------------------------------------------------------------ distances (criteria section 2)
def cep_distance(df, feh_mode="gradient", zp=0.0):
    P1 = df["p1o"]; PF = np.where(df["mode"] == "FIRST_OVERTONE", P1 / (0.716 - 0.027 * np.log10(np.where(P1 > 0, P1, 1.0))), df["pf"])
    W = df["g"] - 1.90 * (df["bp"] - df["rp"])
    n, _, _ = basis(df["ra"], df["dec"])
    feh = np.zeros(len(W)) if feh_mode == "zero" else (np.nan_to_num(df["feh_gaia"]) if feh_mode == "gaia" else np.full(len(W), 0.0))
    for _ in range(4 if feh_mode == "gradient" else 1):
        Wabs = -5.988 - 3.176 * (np.log10(PF) - 1.0) - 0.520 * feh + zp
        d = 10 ** ((W - Wabs - 10.0) / 5.0)        # kpc
        pos = P0 + d[:, None] * n; R = np.hypot(pos[:, 0], pos[:, 1])
        if feh_mode == "gradient":
            feh = 0.57 - 0.060 * R
    return d, PF


def rrl_distance(df, dM=0.0):
    AG = np.where(np.isfinite(df["g_abs"]), df["g_abs"], np.where(np.abs(df["b"]) > 30, 0.0, np.nan))
    MG = 0.32 * (-1.5) + 1.11 + dM
    return 10 ** ((df["g"] - AG - MG - 10.0) / 5.0)


def gate_D1(par, epar, ruwe, d, name):
    m = (par / epar > 10) & (ruwe < 1.4) & np.isfinite(d)
    if m.sum() < 20:
        say(f"  D1 {name}: {int(m.sum())} stars with parallax/error > 10: NOT EVALUABLE"); return "NOT EVALUABLE", None
    med = float(np.median(par[m] * d[m])); med2 = float(np.median((par[m] + 0.02) * d[m]))
    ok = 0.93 <= med <= 1.07
    say(f"  D1 {name}: N {int(m.sum())}, median parallax x d = {med:.4f} (with +0.02 mas: {med2:.4f}) -> {'PASS' if ok else 'FAIL'}")
    return ("PASS" if ok else "FAIL"), med


# ------------------------------------------------------------------ disc fit (criteria section 4)
def phihat(pos):
    R = np.hypot(pos[:, 0], pos[:, 1])
    return np.vstack([pos[:, 1] / R, -pos[:, 0] / R, np.zeros(len(R))]).T, np.vstack([pos[:, 0] / R, pos[:, 1] / R, np.zeros(len(R))]).T


def disc_obs(n, ea, no, d, pmra, pmdec, epa, epd, corr, rv, erv, dfrac=0.06):
    """-> per star: P (k x 3), o (k), E (k x k) as lists, k = 3 with a line-of-sight velocity, else 2."""
    out = []
    for i in range(len(d)):
        vta, vtd = K474 * d[i] * pmra[i], K474 * d[i] * pmdec[i]
        sa, sd = K474 * d[i] * epa[i], K474 * d[i] * epd[i]
        Et = np.array([[sa * sa + (dfrac * vta) ** 2, corr[i] * sa * sd], [corr[i] * sa * sd, sd * sd + (dfrac * vtd) ** 2]])
        ot = np.array([vta + ea[i] @ VSUN, vtd + no[i] @ VSUN])
        if np.isfinite(rv[i]):
            P = np.vstack([n[i], ea[i], no[i]]); o = np.concatenate([[rv[i] + n[i] @ VSUN], ot])
            E = np.zeros((3, 3)); E[0, 0] = erv[i] ** 2; E[1:, 1:] = Et
        else:
            P = np.vstack([ea[i], no[i]]); o = ot; E = Et
        out.append((P, o, E))
    return out


def pack(obs, idx):
    """group a bin's stars by observation length (2 or 3) into stacked arrays."""
    G = {}
    for i in idx:
        P, o, E = obs[i]; G.setdefault(len(o), []).append(i)
    return {k: (np.array(v), np.stack([obs[i][0] for i in v]), np.stack([obs[i][1] for i in v]), np.stack([obs[i][2] for i in v]))
            for k, v in G.items()}


def disc_bin_fit(obs, ph, rh, idx):
    """ML over (vR, V, vz, s): means by GLS at fixed s, s profiled (vectorised)."""
    zh = np.array([0.0, 0.0, 1.0]); G = pack(obs, idx)
    A = {k: np.stack([np.einsum("nij,nj->ni", P, rh[ii]), np.einsum("nij,nj->ni", P, ph[ii]), P @ zh], axis=2)
         for k, (ii, P, o, E) in G.items()}

    def solve(s, full=False):
        F = np.zeros((3, 3)); b = np.zeros(3); ld = 0.0; Ci = {}
        for k, (ii, P, o, E) in G.items():
            C = E + s * s * np.eye(k)[None]; Ic = np.linalg.inv(C); Ci[k] = Ic
            a = A[k]; F += np.einsum("nki,nkl,nlj->ij", a, Ic, a); b += np.einsum("nki,nkl,nl->i", a, Ic, o)
            ld += np.sum(np.linalg.slogdet(C)[1])
        th = np.linalg.solve(F, b); q = 0.0; chi = {}
        for k, (ii, P, o, E) in G.items():
            res = o - np.einsum("nki,i->nk", A[k], th); c = np.einsum("nk,nkl,nl->n", res, Ci[k], res); chi[k] = c; q += c.sum()
        return 0.5 * (q + ld), th, chi
    r = minimize_scalar(lambda s: solve(s)[0], bounds=(1.0, 80.0), method="bounded", options=dict(xatol=1e-3))
    nll, th, chi = solve(r.x)
    ids = np.concatenate([G[k][0] for k in G]); ch = np.concatenate([chi[k] for k in G]); dof = np.concatenate([np.full(len(G[k][0]), k) for k in G])
    o = np.argsort(ids, kind="stable")
    return dict(vR=th[0], V=th[1], vz=th[2], s=r.x, ids=ids[o], chi=ch[o], dof=dof[o])


A3_NEAR = True


def dc_ok(rows):
    """AMENDMENT_A3 item 2: bins with the dispersion at its bound are NOT MEASURED and left out of the scored file."""
    return [x for x in rows if x["s"] < 79.9]


def disc_curve(pos, obs, seed=61202, nboot=200):
    R = np.hypot(pos[:, 0], pos[:, 1])
    ph, rh = phihat(pos)
    edges = list(DC_EDGES)
    while True:
        cnt = [int(np.sum((R >= edges[j]) & (R < edges[j + 1]))) for j in range(len(edges) - 1)]
        small = [j for j, c in enumerate(cnt) if c < 8]
        if not small or len(edges) == 2:
            break
        j = small[0]; edges.pop(j if j > 0 else 1)
    rng = np.random.default_rng(seed); rows = []
    for j in range(len(edges) - 1):
        idx = np.where((R >= edges[j]) & (R < edges[j + 1]))[0]
        f = disc_bin_fit(obs, ph, rh, idx)
        cut = f["chi"] > chi2dist.isf(6.334e-5, f["dof"])
        nclip = int(cut.sum())
        if nclip:
            idx = f["ids"][~cut]; f = disc_bin_fit(obs, ph, rh, idx)
        idx = f["ids"]; bs = []
        for _ in range(nboot):
            ii = rng.choice(idx, len(idx))
            bs.append(disc_bin_fit(obs, ph, rh, ii)["V"])
        lo, hi = np.percentile(bs, [16, 84])
        rows.append(dict(lo=edges[j], hi=edges[j + 1], R=float(np.median(R[idx])), N=int(len(idx)), clipped=nclip, V=float(f["V"]),
                         sig=float(0.5 * (hi - lo)), s=float(f["s"]), vR=float(f["vR"]), vz=float(f["vz"]),
                         nrv=int(sum(len(obs[i][1]) == 3 for i in idx))))
    return rows


# ------------------------------------------------------------------ halo Jeans (criteria section 5)
GRID = np.unique(np.concatenate([np.geomspace(1.0, 2.0e4, 4000), [20.0, 30.0, 40.0, 55.0, 80.0]]))


def nprof(r, p):
    return np.where(r < p["rb"], (r / p["rb"]) ** (-p["ain"]), (r / p["rb"]) ** (-p["aout"]))


def beta_of(r, b):
    return np.select([r < 30, r < 40, r < 55], [b[0], b[1], b[2]], default=b[3])


def lnI(r, b):
    """ln I(r) = Integral_1^r 2 beta / s ds for piecewise-constant beta (beta(r < 20) = b[0])."""
    e = [1.0, 30.0, 40.0, 55.0, np.inf]; out = np.zeros_like(r)
    for k in range(4):
        lo, hi = e[k], e[k + 1]
        out += 2 * b[k] * np.log(np.clip(r, lo, hi) / lo)
    return out


def ftable(p, b, grid=GRID):
    """F_s(r) = sigma_r^2 / V40^2 on GRID for every s in SGRID (exact log-linear rule per segment)."""
    r = np.unique(np.concatenate([grid, [p["rb"]]]))
    lnn = np.log(nprof(r, p)); li = lnI(r, b)
    T = np.empty((len(SGRID), len(r)))
    for k, s in enumerate(SGRID):
        lw = lnn + li + 2 * s * np.log(r / 40.0) - np.log(r)           # n I g / V40^2
        w = np.exp(lw); x = np.log(r)
        pexp = np.diff(lw) / np.diff(x)
        seg = np.where(np.abs(pexp + 1) > 1e-9, (w[1:] * r[1:] - w[:-1] * r[:-1]) / (1 + pexp), w[:-1] * r[:-1] * np.diff(x))
        cum = np.concatenate([np.cumsum(seg[::-1])[::-1], [0.0]])
        T[k] = cum / np.exp(lnn + li)
    return r, np.log(np.maximum(T, 1e-300))


class Jeans:
    def __init__(self, p, b):
        self.r, self.lT = ftable(p, b)

    def F(self, rs, s):
        k = np.clip((s - SGRID[0]) / (SGRID[1] - SGRID[0]), 0, len(SGRID) - 1.000001); k0 = int(k); t = k - k0
        lt = (1 - t) * self.lT[k0] + t * self.lT[k0 + 1]
        return np.exp(np.interp(np.log(rs), np.log(self.r), lt))


def hb_nll(q, J, H, b):
    lV, s = q
    if not (SGRID[0] <= s <= SGRID[-1]):
        return 1e30
    var = np.exp(2 * lV) * J.F(H["r"], s) * (1 - beta_of(H["r"], b) * H["sin2"]) + H["e"] ** 2
    mu = np.sum(H["v"] / var) / np.sum(1 / var)
    return 0.5 * np.sum((H["v"] - mu) ** 2 / var + np.log(var))


def hr_nll(q, J, T, b):
    lV, s = q
    if not (SGRID[0] <= s <= SGRID[-1]):
        return 1e30
    sr2 = np.exp(2 * lV) * J.F(T["r"], s); bb = beta_of(T["r"], b)
    C = T["E"] + (sr2 * (1 - bb))[:, None, None] * np.eye(2)[None] + (sr2 * bb)[:, None, None] * T["q"][:, :, None] * T["q"][:, None, :]
    det = C[:, 0, 0] * C[:, 1, 1] - C[:, 0, 1] ** 2
    Ci = np.stack([np.stack([C[:, 1, 1], -C[:, 0, 1]], -1), np.stack([-C[:, 0, 1], C[:, 0, 0]], -1)], 1) / det[:, None, None]
    Cw = np.einsum("nij,nj->ni", Ci, T["w"]); Cq = np.einsum("nij,nj->ni", Ci, T["qp"])
    vphi = np.sum(T["qp"] * Cw) / np.sum(T["qp"] * Cq)
    x = T["w"] - vphi * T["qp"]
    return 0.5 * np.sum(np.einsum("ni,nij,nj->n", x, Ci, x) + np.log(det))


def fit_halo(nll, J, D, b):
    best = None
    for s0 in (-0.2, 0.0):
        r = minimize(lambda q: nll(q, J, D, b), [math.log(180.0), s0], method="Nelder-Mead",
                     options=dict(xatol=1e-5, fatol=1e-6, maxiter=2000))
        if best is None or r.fun < best.fun:
            best = r
    return best.x


def vpts(q):
    V40, s = math.exp(q[0]), q[1]
    v = [V40 * (r / 40.0) ** s for r in PTS]
    return v + [float(np.mean(v))]


def halo_estimate(nll, D, b, sb, p=PROF, pcov=PCOV, ndraw=300, seed=61203):
    J = Jeans(p, b); q = fit_halo(nll, J, D, b); nom = vpts(q)
    rng = np.random.default_rng(seed); N = len(D["r"]); dr = []
    for _ in range(ndraw):
        ii = rng.integers(0, N, N); Db = {k: v[ii] for k, v in D.items()}
        pv = rng.multivariate_normal([p["ain"], p["aout"], p["rb"]], pcov) if pcov is not None else [p["ain"], p["aout"], p["rb"]]
        pd = dict(ain=max(pv[0], 0), aout=max(pv[1], 0), rb=float(np.clip(pv[2], 25, 75)))
        bd = list(np.array(b[:3]) + rng.standard_normal(3) * np.array(sb[:3]))
        bd.append(bd[2] if sb[3] is None else b[3] + rng.standard_normal() * sb[3])
        bd = [min(x, 0.95) for x in bd]
        qd = fit_halo(nll, Jeans(pd, bd), Db, bd); dr.append(vpts(qd) + [float(qd[1])])
    dr = np.array(dr); lo, hi = np.percentile(dr, [16, 84], axis=0); sig = list(map(float, 0.5 * (hi - lo)))
    return dict(q=[float(math.exp(q[0])), float(q[1])], V=nom, sig=sig[:5], sig_s=sig[5], s_draws=list(map(float, dr[:, 5])))


# ------------------------------------------------------------------ mocks (criteria section 8)
def iso_dirs(rng, N):
    v = rng.standard_normal((N, 3)); return v / np.linalg.norm(v, axis=1)[:, None]


def tangent_basis(n):
    a = np.where(np.abs(n[:, 2:3]) < 0.9, np.array([[0, 0, 1.0]]), np.array([[1.0, 0, 0]]))
    ea = np.cross(a, n); ea /= np.linalg.norm(ea, axis=1)[:, None]; no = np.cross(n, ea)
    return ea, no


def draw_r(rng, N, p, lo=20.0, hi=80.0):
    g = np.geomspace(lo, hi, 4000); w = nprof(g, p) * g ** 3; c = np.cumsum(w); c /= c[-1]
    return np.interp(rng.random(N), c, g)


def mock_halo(seed, Vtrue, s_true, b, nB=1500, nR=6000, p=None):
    p = PROF if p is None else p
    rng = np.random.default_rng(seed); J = Jeans(p, b); out = {}
    for kind, N in (("HB", nB), ("HR", nR)):
        r = draw_r(rng, N, p); rh = iso_dirs(rng, N); pos = rh * r[:, None]
        sr2 = Vtrue ** 2 * J.F(r, s_true); bb = beta_of(r, b)
        ea_, no_ = tangent_basis(rh)
        v = rh * (rng.standard_normal(N) * np.sqrt(sr2))[:, None] + (ea_ * rng.standard_normal(N)[:, None] + no_ * rng.standard_normal(N)[:, None]) * np.sqrt(sr2 * (1 - bb))[:, None]
        sun = P0; dvec = pos - sun; d = np.linalg.norm(dvec, axis=1); n = dvec / d[:, None]; ea, no = tangent_basis(n)
        if kind == "HB":
            dobs = d * (1 + 0.05 * rng.standard_normal(N)); robs = np.linalg.norm(sun + dobs[:, None] * n, axis=1)
            vg = np.sum(v * n, axis=1) + 8.0 * rng.standard_normal(N)
            keep = (robs >= 20) & (robs < 80)
            cos = np.sum(n * (sun + dobs[:, None] * n), axis=1) / robs
            out["HB"] = dict(r=robs[keep], sin2=(1 - cos ** 2)[keep], v=vg[keep], e=np.full(keep.sum(), 8.0))
        else:
            eps = 0.07 * rng.standard_normal(N); dobs = d * (1 + eps)
            G = 0.63 + 5 * np.log10(d * 100.0); epm = 0.05 * 10 ** (0.2 * (G - 19.0)); sv = K474 * dobs * epm
            refl = np.vstack([ea @ VSUN, no @ VSUN]).T
            wt = np.vstack([np.sum(v * ea, 1), np.sum(v * no, 1)]).T
            wobs = (1 + eps)[:, None] * (wt - refl) + refl + sv[:, None] * rng.standard_normal((N, 2))
            T = build_hr(n, ea, no, dobs, wobs, sv, 0.07)
            keep = (T["r"] >= 20) & (T["r"] < 80) & (np.hypot(*T["w"].T) <= 800)
            out["HR"] = {k: x[keep] for k, x in T.items()}
    return out


def build_hr(n, ea, no, d, w, sv, dfrac, corr=None, svd=None):
    pos = P0 + d[:, None] * n; r = np.linalg.norm(pos, axis=1); rh = pos / r[:, None]
    ph = np.vstack([-pos[:, 1], pos[:, 0], np.zeros(len(r))]).T / np.hypot(pos[:, 0], pos[:, 1])[:, None]
    refl = np.vstack([ea @ VSUN, no @ VSUN]).T; vt = w - refl
    svd = sv if svd is None else svd; corr = np.zeros(len(r)) if corr is None else corr
    E = np.zeros((len(r), 2, 2)); E[:, 0, 0] = sv ** 2 + (dfrac * vt[:, 0]) ** 2; E[:, 1, 1] = svd ** 2 + (dfrac * vt[:, 1]) ** 2
    E[:, 0, 1] = E[:, 1, 0] = corr * sv * svd
    return dict(r=r, w=w, E=E, q=np.vstack([np.sum(ea * rh, 1), np.sum(no * rh, 1)]).T, qp=np.vstack([np.sum(ea * ph, 1), np.sum(no * ph, 1)]).T)


def mock_disc(seed, slope=-0.12, N=2500):
    rng = np.random.default_rng(seed)
    nt = int(0.1 * N); Rd = 4 + rng.exponential(3.5, N - nt); Rd = Rd[Rd < 27.5]
    R = np.concatenate([Rd, rng.uniform(4, 27.5, N - len(Rd))])
    phi = np.radians(rng.uniform(-60, 60, len(R))); z = 0.3 * rng.standard_normal(len(R))
    pos = np.vstack([-R * np.cos(phi), R * np.sin(phi), z]).T
    ph, rh = phihat(pos)
    V = 230.0 * (R / R0) ** slope
    v = V[:, None] * ph + 12.0 * rng.standard_normal((len(R), 3))
    dvec = pos - P0; d = np.linalg.norm(dvec, axis=1); n = dvec / d[:, None]; ea, no = tangent_basis(n)
    eps = 0.06 * rng.standard_normal(len(R)); dobs = d * (1 + eps)
    obs = []; posobs = P0 + dobs[:, None] * n
    for i in range(len(R)):
        ut = np.array([ea[i] @ (v[i] - VSUN), no[i] @ (v[i] - VSUN)])
        sv = K474 * dobs[i] * 0.02
        ot = (1 + eps[i]) * ut + np.array([ea[i] @ VSUN, no[i] @ VSUN]) + sv * rng.standard_normal(2)
        vta, vtd = ot - np.array([ea[i] @ VSUN, no[i] @ VSUN])
        Et = np.diag([sv * sv + (0.06 * vta) ** 2, sv * sv + (0.06 * vtd) ** 2])
        if rng.random() < 0.4:
            P = np.vstack([n[i], ea[i], no[i]]); o = np.concatenate([[n[i] @ v[i] + 2.0 * rng.standard_normal()], ot])
            E = np.zeros((3, 3)); E[0, 0] = 4.0; E[1:, 1:] = Et
        else:
            P = np.vstack([ea[i], no[i]]); o = ot; E = Et
        obs.append((P, o, E))
    return posobs, obs


def slope_of(rows, lo, hi):
    R = np.array([x["R"] for x in rows]); V = np.array([x["V"] for x in rows]); E = np.array([x["sig"] for x in rows])
    m = (R >= lo) & (R <= hi)
    if m.sum() < 3:
        return None
    x, y, w = np.log(R[m]), np.log(V[m]), (V[m] / E[m]) ** 2
    A = np.vstack([np.ones_like(x), x]).T; C = np.linalg.inv(A.T @ (A * w[:, None])); bb = C @ (A.T @ (w * y))
    return float(bb[1]), float(math.sqrt(C[1, 1]))


def twins(quick=False):
    say("=" * 100); say("OCR1 known answers and twins (no data). kappa = 1/2 and 5.41 FITTED. Adopts nothing."); say("=" * 100)
    ok_all = {}
    # KA-J
    p1 = dict(ain=4.5, aout=4.5, rb=40.0); b1 = [0.5] * 4; J = Jeans(p1, b1)
    for s in (-0.2, 0.0, 0.1):
        r = np.array([25.0, 40.0, 70.0]); num = J.F(r, s); ana = (r / 40.0) ** (2 * s) / (4.5 - 1.0 - 2 * s)
        err = float(np.max(np.abs(num / ana - 1)))
        say(f"  KA-J s {s:+.1f}: max rel. difference {err:.2e} ({'PASS' if err < 1e-6 else 'FAIL'})")
        ok_all.setdefault("KA-J", True); ok_all["KA-J"] &= err < 1e-6
    btrue = [0.67, 0.69, 0.44, 0.44]; sbe = [0.021, 0.038, 0.087, None]
    nseed = 4 if quick else 20; ndraw = 40 if quick else 300
    # TW-H and MU-H
    for tag, mult in (("TW-H", 1.0), ("MU-H", 1.1)):
        pulls = {"HB": [], "HR": []}; v40 = {"HB": [], "HR": []}
        for k in range(nseed if tag == "TW-H" else max(4, nseed // 4)):
            t0 = time.time(); M = mock_halo(61220 + k + (500 if tag == "MU-H" else 0), 185.0 * mult, -0.08, btrue)
            truth = [185.0 * mult * (r / 40.0) ** -0.08 for r in PTS]
            for kind, nll in (("HB", hb_nll), ("HR", hr_nll)):
                est = halo_estimate(nll, M[kind], btrue, sbe, ndraw=ndraw if tag == "TW-H" else 20, seed=61203 + k)
                pulls[kind].append([(est["V"][j] - truth[j]) / est["sig"][j] for j in range(4)]); v40[kind].append(est["V"][1])
                say(f"  {tag} seed {k} {kind}: N {len(M[kind]['r'])}, V30-60 " + " ".join(f"{x:.1f}" for x in est["V"][:4])
                    + "  sig " + " ".join(f"{x:.1f}" for x in est["sig"][:4]) + f"  truth {truth[0]:.1f}..{truth[3]:.1f}  ({time.time() - t0:.0f}s)")
        for kind in ("HB", "HR"):
            if tag == "TW-H":
                P_ = np.array(pulls[kind]); m, sd = P_.mean(0), P_.std(0, ddof=1)
                ok = bool(np.all(np.abs(m) <= 0.5) and np.all((sd >= 0.6) & (sd <= 1.5)))
                say(f"  TW-H {kind}: pull mean " + " ".join(f"{x:+.2f}" for x in m) + "; pull sd " + " ".join(f"{x:.2f}" for x in sd)
                    + f" -> {'PASS' if ok else 'FAIL'}")
                ok_all[f"TW-H {kind}"] = ok; ok_all[f"_v40 {kind}"] = float(np.mean(v40[kind]))
            else:
                ratio = float(np.mean(v40[kind])) / ok_all[f"_v40 {kind}"]
                ok = ratio >= 1.07; ok_all[f"MU-H {kind}"] = ok
                say(f"  MU-H {kind}: mean V40 ratio to TW-H {ratio:.3f} (need >= 1.07) -> {'DETECTED' if ok else 'NOT DETECTED'}")
    # TW-DC and MU-DC
    for tag, sl in (("TW-DC", -0.12), ("MU-DC", -0.25)):
        pb = []; sin = 0; slopes = []
        for k in range(nseed if tag == "TW-DC" else max(4, nseed // 4)):
            pos, obs = mock_disc(61210 + k + (500 if tag == "MU-DC" else 0), sl)
            rows = disc_curve(pos, obs, seed=61202 + k, nboot=40 if quick else 200)
            for x in rows:
                pb.append((x["V"] - 230.0 * (x["R"] / R0) ** sl) / x["sig"])
            sv = slope_of(rows, 15.0, 27.5); slopes.append(sv[0])
            sin += abs(sv[0] - sl) <= 2 * sv[1]
            say(f"  {tag} seed {k}: {len(rows)} bins, slope 15-27.5 {sv[0]:+.3f} +- {sv[1]:.3f} (truth {sl})")
        if tag == "TW-DC":
            pb = np.array(pb); m, sd = pb.mean(), pb.std(ddof=1)
            ok = abs(m) <= 0.5 and 0.6 <= sd <= 1.5 and sin >= (17 if not quick else 3)
            say(f"  TW-DC: per-bin pull mean {m:+.2f}, sd {sd:.2f}; slope inside 2 sigma in {sin} -> {'PASS' if ok else 'FAIL'}")
            ok_all["TW-DC"] = ok
        else:
            ok = float(np.mean(slopes)) < -0.20; ok_all["MU-DC"] = ok
            say(f"  MU-DC: mean slope {np.mean(slopes):+.3f} (need < -0.20) -> {'DETECTED' if ok else 'NOT DETECTED'}")
    say("GATE: " + json.dumps({k: v for k, v in ok_all.items() if not k.startswith("_")}))
    return ok_all



# ================================================================== data path (criteria sections 2-7)
MASKS_CEP = [(80.89, -69.76, 12.0), (13.19, -72.83, 7.0)]
MASKS_RRL = [(80.89, -69.76, 15.0), (13.19, -72.83, 8.0), (40.00, -34.45, 3), (15.04, -33.71, 3), (260.06, 57.92, 3), (227.29, 67.22, 3),
             (153.26, -1.61, 3), (100.40, -50.97, 3), (152.12, 12.31, 3), (168.37, 22.15, 3), (210.03, 14.50, 3)]
SB = {}   # per-release record


def read_csv(path):
    import csv
    rows = list(csv.DictReader(open(path)))
    out = {}
    for k in rows[0]:
        col = [r[k] for r in rows]
        try:
            out[k] = np.array([float(x) if x not in ("", "null", "None", "nan", "--") else np.nan for x in col])
        except ValueError:
            out[k] = np.array([x.strip().upper() for x in col])
    return out


def read_xm(path):   # OCR1B departure D1: Gaia source ids are 19-digit integers; float64 rounds them
    import csv
    out = read_csv(path)
    rows = list(csv.DictReader(open(path)))
    for k in ("dr3_source_id", "source_id"):
        out[k] = np.array([int(r[k]) for r in rows], dtype=np.int64)
    return out


def masked(ra, dec, masks):
    m = np.zeros(len(ra), bool)
    for a, b, rad in masks:
        m |= circ(ra, dec, a, b) < rad
    return m


def cep_sample(C, feh_mode="gradient", zp=0.0, quiet=False):
    sel = (C["type"] == "DCEP") & np.isin(C["mode"], ["FUNDAMENTAL", "FIRST_OVERTONE"]) & np.isfinite(C["g"]) & np.isfinite(C["bp"]) & np.isfinite(C["rp"])
    sel &= np.where(C["mode"] == "FIRST_OVERTONE", np.isfinite(C["p1o"]), np.isfinite(C["pf"]))
    D = {k: v[sel] for k, v in C.items()}
    d, PF = cep_distance(D, feh_mode, zp)
    if feh_mode == "gaia":
        ok = np.isfinite(D["feh_gaia_err"]) & (D["feh_gaia_err"] < 0.3); D = {k: v[ok] for k, v in D.items()}; d, PF = d[ok], PF[ok]
    keep = (PF >= 1) & (PF <= 60)
    gate = gate_D1(D["parallax"][keep], D["parallax_error"][keep], D["ruwe"][keep], d[keep], "Cepheids") if not quiet else None
    n, ea, no = basis(D["ra"], D["dec"]); pos = P0 + d[:, None] * n; R = np.hypot(pos[:, 0], pos[:, 1])
    keep &= (D["ruwe"] < 1.4) & np.isfinite(D["pmra"]) & np.isfinite(D["pmdec"]) & np.isfinite(D["pmra_error"]) & np.isfinite(D["pmdec_error"])
    keep &= (d < 30) & ~masked(D["ra"], D["dec"], MASKS_CEP) & (np.abs(pos[:, 2]) < 3) & (R >= 4) & (R < 35)
    if A3_NEAR:   # AMENDMENT_A3 item 1: near side of the Galactic centre only
        keep &= d * np.cos(np.radians(D["l"])) * np.cos(np.radians(D["b"])) < R0
    k = np.where(keep)[0]
    rv = np.where(np.isfinite(D["avg_rv"][k]) & (D["avg_rv_err"][k] < 5), D["avg_rv"][k], np.nan)
    obs = disc_obs(n[k], ea[k], no[k], d[k], D["pmra"][k], D["pmdec"][k], D["pmra_error"][k], D["pmdec_error"][k],
                   np.nan_to_num(D["pmra_pmdec_corr"][k]), rv, D["avg_rv_err"][k])
    return pos[k], obs, gate, int(len(k)), int(np.isfinite(rv).sum())


def hb_sample(fits_path, xm=None):
    R1["FITS"] = fits_path
    Dd = R1["load"]()
    if xm is not None:   # DR4 proper motions: exactly one probable match per DR3 id
        pm = xm["probable_match"] if xm["probable_match"].dtype.kind == "f" else (xm["probable_match"] == "TRUE").astype(float)
        good = pm > 0.5
        ids, cnt = np.unique(xm["dr3_source_id"][good].astype(np.int64), return_counts=True)
        one = set(ids[cnt == 1].tolist())
        look = {int(s): j for j, s in enumerate(xm["dr3_source_id"].astype(np.int64)) if good[j] and int(s) in one}
        sid = Dd["sid"].astype(np.int64); j = np.array([look.get(int(s), -1) for s in sid]); has = j >= 0
        for a, b in (("pmra", "pmra"), ("pmdec", "pmdec"), ("epmra", "pmra_error"), ("epmdec", "pmdec_error"), ("rho", "pmra_pmdec_corr"), ("ruwe", "ruwe")):
            Dd[a] = np.where(has, xm[b][np.maximum(j, 0)], np.nan)
        say(f"  HB DR4 proper motions: {int(has.sum())} of {len(sid)} DESI BHB rows have exactly one probable DR4 match")
    S = R1["build"](Dd, NOM)
    return S


def hb_betas(S):
    out = []; b = []; sb = []
    for lo, hi in HBINS:
        m = (S["r"] >= lo) & (S["r"] < hi); dp = R1["fit_disp"](S["vgsr"][m], S["verr"][m]); sel = m & S["pmok"]
        if sel.sum() < 30:
            out.append(dict(N=int(sel.sum()), usable=False)); continue
        P = R1["pm_arrays"](S, sel, NOM["dfrac"]); med = float(np.median(P["terr"]))
        if med > dp["sigma"]:
            out.append(dict(N=int(sel.sum()), usable=False, med_terr=med, sigma_los=dp["sigma"])); continue
        fb = R1["fit_beta"](P); fb.update(usable=fb["sig"] <= 0.3, med_terr=med, sigma_los=dp["sigma"]); out.append(fb)
    for j, o in enumerate(out):
        if o.get("usable"):
            b.append(o["beta"]); sb.append(o["sig"])
        else:
            b.append(b[-1] if b else 0.5); sb.append(None)
    for j, o in enumerate(out):
        say(f"  beta {HBINS[j][0]:.0f}-{HBINS[j][1]:.0f}: " + (f"{o['beta']:.4f} +- {o['sig']:.4f} (N {o['N']}, median t-error {o['med_terr']:.0f}, sigma_los {o['sigma_los']:.1f})"
                                                           if o.get("usable") else f"NOT USABLE ({o}) -> held at {b[j]:.4f}"))
    return b, sb, out


def hr_sample(Rr, dM=0.0, quiet=False):
    sel = np.char.startswith(Rr["cls"].astype(str), "RRAB") & np.isfinite(Rr["g"])
    D = {k: v[sel] for k, v in Rr.items()}
    d = rrl_distance(D, dM)
    gate = gate_D1(D["parallax"], D["parallax_error"], D["ruwe"], d, "RR Lyrae") if not quiet else None
    lam, bet = R1["sgr_lat_lon"](D["l"], D["b"])
    ok = np.isfinite(d) & (D["ruwe"] < 1.4) & np.isfinite(D["pmra"]) & np.isfinite(D["pmdec"]) & np.isfinite(D["pmra_error"])
    ok &= (np.abs(D["b"]) > 20) & (np.abs(bet) >= 15) & ~masked(D["ra"], D["dec"], MASKS_RRL)
    k = np.where(ok)[0]; n, ea, no = basis(D["ra"][k], D["dec"][k]); dk = d[k]
    w = np.vstack([K474 * dk * D["pmra"][k] + ea @ VSUN, K474 * dk * D["pmdec"][k] + no @ VSUN]).T
    T = build_hr(n, ea, no, dk, w, K474 * dk * D["pmra_error"][k], 0.07, np.nan_to_num(D["pmra_pmdec_corr"][k]), K474 * dk * D["pmdec_error"][k])
    keep = (T["r"] >= 20) & (T["r"] < 80) & (np.hypot(*T["w"].T) <= 800)
    return {kk: x[keep] for kk, x in T.items()}, gate


def profile_variants():
    bd = RR["bd_fits"]
    return {"single 4.769": dict(ain=RR["fit"]["single"]["a"], aout=RR["fit"]["single"]["a"], rb=40.0),
            "score>0.9 (a_out 4.20)": {k: bd["0.9"]["broken"][k] for k in ("ain", "aout", "rb")},
            "score>0.6 (a_out 3.36)": {k: bd["0.6"]["broken"][k] for k in ("ain", "aout", "rb")} if "0.6" in bd else None,
            "BHB own single 5.289": dict(ain=5.289, aout=5.289, rb=40.0)}


def load_scorers():
    def imp(name, rel):
        sp = importlib.util.spec_from_file_location(name, os.path.join(ROOT, rel)); m = importlib.util.module_from_spec(sp); sp.loader.exec_module(m); return m
    MW = imp("mwb1_score", "closure_2026_11_24/MWB1_milky_way_dr4_scorer/mwb1_score.py")
    LF = imp("lfl1_score", "closure_2026_11_28/LFL1_like_for_like_milky_way/lfl1_score.py")
    S = MW.Sealed(MW.load_sealed()); H = LF.Halo(S)
    return MW, LF, S, H


def mfile(idv, rel, R, V, sig, norm=0.0, scal=None):
    A = {"id": idv, "R0_kpc": R0, "gaia_release": rel, "published": "2026-12-02", "ref": "OCR1 (self-built, INFORMATION)",
         "curve": {"R": list(map(float, R)), "V": list(map(float, V)), "sigma_stat": list(map(float, sig)), "norm_frac": norm, "R_stretch_frac": 0.0}}
    if scal:
        A["scalars"] = scal
    return A


def labels(SC, A):
    MW, LF, S, H = SC
    m = MW.score_analysis(S, A); l = LF.score(S, H, A)
    out = {}
    for foot in ("canonical", "alt"):
        out[foot] = {"MWB1": m[foot]["labels"], "LFL1": l[foot]["labels"], "MWB1_detail": m[foot]["detail"], "LFL1_detail": l[foot]["detail"]}
    return out


def show_labels(tag, A, L, SC):
    MW, LF, S, H = SC
    say(f"  --- {tag} ({A['id']}) ---")
    for foot in ("canonical", "alt"):
        mw, lf = L[foot]["MWB1"], L[foot]["LFL1"]; sc = L[foot]["MWB1_detail"].get("curve", {})
        for q in sorted(set(mw) | set(lf)):
            val = ""
            if q in sc and "value" in sc[q]:
                F = S.band("RMv", foot, q)[:2] if q in S.d["bands"][foot]["RMv"] else ("", "")
                val = f"data {sc[q]['value']:.4g} +- {sc[q]['sigma']:.3g}; form B {F[0]:.4g}..{F[1]:.4g}"
                if q in L[foot]["LFL1_detail"]["scalars"]:
                    Lb = L[foot]["LFL1_detail"]["scalars"][q]["L_band"]; val += f"; LCDM predicted {Lb[0]:.4g}..{Lb[1]:.4g}"
            elif q in L[foot]["MWB1_detail"]:
                dd = L[foot]["MWB1_detail"][q]; F = S.band("RMv", foot, q)[:2]
                val = f"data {dd['value']:.4g} +- {dd['sigma']:.3g}; form B {F[0]:.4g}..{F[1]:.4g}"
            say(f"    [{foot}] {q:<18} MWB1: {mw.get(q, '-'):<26} LFL1: {lf.get(q, '-'):<26} {val}")


HR_BIAS, HR_BIAS_E, HB_BIAS, HB_BIAS_E = 0.0109, 0.0025, -0.0181, 0.0096   # AMENDMENT_A2


def h_word(s, sig, B, L):
    dB = MWdist(s, sig, *B); dL = MWdist(s, sig, *L)
    if dB >= 3 and dL >= 3:
        return "BOTH EXCLUDED", dB, dL
    if dB <= 2 and dL >= 3:
        return "B PREFERRED", dB, dL
    if dL <= 2 and dB >= 3:
        return "LCDM PREFERRED", dB, dL
    return "LEVEL", dB, dL


def MWdist(m, sig, lo, hi):
    return 0.0 if lo <= m <= hi else min(abs(m - lo), abs(m - hi)) / sig


def headline(SC, est_hr, est_hb, s_br, gate, tagrel):
    MW, LF, S, H = SC
    ls = []
    for i in H.tab:
        for c in H.tab[i]:
            ls.append(math.log(np.interp(60.0, S.Rc, c) / np.interp(30.0, S.Rc, c)) / math.log(2))
    L = (min(ls), max(ls))
    say(f"\n[HEADLINE H1, AMENDMENT A1 + A2] halo slope s over 20-80 kpc; LCDM predicted band {L[0]:.4f}..{L[1]:.4f}. {tagrel}")
    s_raw, sg = est_hr["q"][1], est_hr["sig_s"]; s_c, sg_c = s_raw - HR_BIAS, math.hypot(sg, HR_BIAS_E)
    hb_raw, hbg = est_hb["q"][1], est_hb["sig_s"]; hb_c, hbg_c = hb_raw - HB_BIAS, math.hypot(hbg, HB_BIAS_E)
    res = {"L_band": L}
    for foot in ("canonical", "alt"):
        v30, v60 = np.array(S.band("RMv", foot, "P5_V30")[2]), np.array(S.band("RMv", foot, "P5_V60")[2])
        sb = np.log(v60 / v30) / math.log(2); B = (float(sb.min()), float(sb.max()))
        w, dB, dL = h_word(s_c, sg_c, B, L); wr = h_word(s_raw, sg, B, L)[0]
        alts = {k: h_word(v - HR_BIAS, sg_c, B, L)[0] for k, v in s_br.items()}
        frag = any(a != w for a in alts.values())
        word = w + (" (FRAGILE)" if frag else "")
        if gate == "FAIL":
            word = "NO VERDICT (DISTANCE SCALE); as computed: " + word
        hbw = h_word(hb_c, hbg_c, B, L)[0]
        say(f"  [{foot}] form B band {B[0]:.4f}..{B[1]:.4f}. HR s = {s_c:+.4f} +- {sg_c:.4f} (bias-corrected; raw {s_raw:+.4f} +- {sg:.4f} -> {wr}); "
            f"d_B {dB:.2f}, d_L {dL:.2f} -> **{word}**")
        say(f"      brackets: " + "; ".join(f"{k}: s {v - HR_BIAS:+.4f} {alts[k]}" for k, v in s_br.items()))
        say(f"      HB beside it (reported, not the headline): s = {hb_c:+.4f} +- {hbg_c:.4f} (raw {hb_raw:+.4f}) -> {hbw}")
        res[foot] = dict(B_band=B, s_corr=s_c, sig_corr=sg_c, s_raw=s_raw, sig_raw=sg, word=word, word_raw=wr, d_B=dB, d_L=dL,
                         brackets=alts, hb=dict(s_corr=hb_c, sig=hbg_c, s_raw=hb_raw, word=hbw))
    return res


def run(rel, cep_csv, rrl_csv, fits_path, xm_csv=None):
    tagrel = "DR3 REHEARSAL, NON-SCORING" if rel == "dr3" else "DR4 (INFORMATION; fills no registered row)"
    say("=" * 100); say(f"OCR1 run: {tagrel}. kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."); say("=" * 100)
    for p in (cep_csv, rrl_csv, fits_path) + ((xm_csv,) if xm_csv else ()):
        say(f"  input {os.path.basename(p)} sha256 {sha(p)}")
    SC = load_scorers(); REL = "DR4" if rel == "dr4" else "DR3"; out = {"release": rel, "files": {}, "labels": {}, "brackets": {}}
    # ---- Cepheid disc
    say("\n[DC] classical Cepheids")
    C = read_csv(cep_csv)
    pos, obs, gate, Nc, Nrv = cep_sample(C)
    say(f"  sample {Nc} Cepheids ({Nrv} with average_rv), gate D1 {gate[0]}")
    rows = disc_curve(pos, obs)
    for x in rows:
        say(f"    R {x['lo']:>5}-{x['hi']:<5} median {x['R']:6.2f}  N {x['N']:4d} (rv {x['nrv']:3d}, clipped {x['clipped']})  V {x['V']:7.2f} +- {x['sig']:5.2f}  s {x['s']:5.1f}  vR {x['vR']:+6.1f}  vz {x['vz']:+6.1f}  (drift s^2/V {x['s'] ** 2 / x['V']:.1f})")
    out["dc_rows"] = rows; out["dc_gate"] = gate
    good = dc_ok(rows); say(f"  A3: {len(rows) - len(good)} bin(s) at the dispersion bound -> NOT MEASURED, left out of the file")
    A_dc = mfile(f"OCR1 Cepheid disc curve ({REL})", REL, [x["R"] for x in good], [x["V"] for x in good], [x["sig"] for x in good], 0.03)
    # ---- halo BHB
    say("\n[HB] DESI DR1 BHB, line-of-sight velocities" + (" with DR4 proper motions for beta" if xm_csv else " with the file's DR3 proper motions for beta"))
    S = hb_sample(fits_path, read_xm(xm_csv) if xm_csv else None)
    say(f"  RAW1 nominal sample {len(S['r'])} stars, {int(S['pmok'].sum())} with usable PMs")
    b, sb, bout = hb_betas(S)
    Hd = dict(r=S["r"], sin2=S["sin2"], v=S["vgsr"], e=S["verr"])
    est_hb = halo_estimate(hb_nll, Hd, b, sb)
    say(f"  HB fit V40 {est_hb['q'][0]:.2f}, s {est_hb['q'][1]:+.4f}; V30/40/50/60/mean " + " / ".join(f"{v:.1f} +- {e:.1f}" for v, e in zip(est_hb["V"], est_hb["sig"])))
    out["beta"] = dict(b=b, sb=sb, detail=bout); out["hb"] = est_hb
    # ---- halo RR Lyrae
    say("\n[HR] RR Lyrae (RRab), tangential velocities, beta from HB")
    Rr = read_csv(rrl_csv)
    T, gate_r = hr_sample(Rr)
    say(f"  sample {len(T['r'])} RRab at 20-80 kpc, gate D1 {gate_r[0]}")
    est_hr = halo_estimate(hr_nll, T, b, sb)
    say(f"  HR fit V40 {est_hr['q'][0]:.2f}, s {est_hr['q'][1]:+.4f}; V30/40/50/60/mean " + " / ".join(f"{v:.1f} +- {e:.1f}" for v, e in zip(est_hr["V"], est_hr["sig"])))
    out["hr"] = est_hr; out["hr_gate"] = gate_r; out["hr_N"] = int(len(T["r"]))

    def hfile(name, est):
        return mfile(f"OCR1 halo {name} ({REL})", REL, PTS, est["V"][:4], est["sig"][:4], 0.0,
                     {"P5_mean_30_60": {"value": est["V"][4], "sigma_stat": est["sig"][4], "sigma_sys": 0.0}})
    files = {"dc": A_dc, "hb": hfile("BHB", est_hb), "hr": hfile("RR Lyrae", est_hr)}
    for k, A in files.items():
        p = os.path.join(HERE, f"ocr1_{k}_{rel}.json"); json.dump(A, open(p, "w"), indent=1); out["files"][k] = os.path.basename(p)
    say("\n[SCORES] registered scorers, unchanged (MWB1 sealed rule; LFL1 like-for-like: form B vs LCDM's own predicted halo). " + tagrel)
    say("  note: the halo files' four points share two parameters; their P2_vector label is printed and NOT used as a word.")
    for k, A in files.items():
        L = labels(SC, A); out["labels"][k] = {f: {"MWB1": L[f]["MWB1"], "LFL1": L[f]["LFL1"]} for f in L}; show_labels(k.upper(), A, L, SC)
    # ---- brackets (section 7): nominal values only, sigma kept
    say("\n[BRACKETS] (a changed label = FRAGILE)")
    br = {}
    for nm, kw in (("no metallicity term", dict(feh_mode="zero")), ("Gaia metallicity", dict(feh_mode="gaia")), ("PW zp +0.05", dict(zp=0.05)), ("PW zp -0.05", dict(zp=-0.05))):
        p_, o_, _, _, _ = cep_sample(C, quiet=True, **kw); rw = dc_ok(disc_curve(p_, o_, nboot=30))
        A = mfile("DC " + nm, REL, [x["R"] for x in rw], [x["V"] for x in rw], [x["sig"] for x in rw], 0.03)
        br[f"dc | {nm}"] = {f: {"MWB1": v["MWB1"], "LFL1": v["LFL1"]} for f, v in labels(SC, A).items()}
    J0 = None
    def nominal_only(nll, D, bb, p):
        J = Jeans(p, bb); q = fit_halo(nll, J, D, bb); return vpts(q)
    pv = {k: v for k, v in profile_variants().items() if v is not None}
    hb_var = [(f"density {k}", dict(p=v)) for k, v in pv.items()] + [("beta 55-80 = 0.2", dict(b4=0.2)), ("beta 55-80 = 0.8", dict(b4=0.8)), ("errors x 1.3086", dict(xs=1.3085676978624774))]
    if sb[3] is not None:
        hb_var[-3:-1] = [("beta 55-80 -2 sigma", dict(b4=b[3] - 2 * sb[3])), ("beta 55-80 +2 sigma", dict(b4=b[3] + 2 * sb[3]))]
    for nm, kw in hb_var:
        bb = list(b); bb[3] = kw.get("b4", bb[3]); p = kw.get("p", PROF)
        Dh = dict(Hd); Dh["e"] = Hd["e"] * kw.get("xs", 1.0)
        V = nominal_only(hb_nll, Dh, bb, p)
        A = mfile("HB " + nm, REL, PTS, V[:4], est_hb["sig"][:4], 0.0, {"P5_mean_30_60": {"value": V[4], "sigma_stat": est_hb["sig"][4], "sigma_sys": 0.0}})
        br[f"hb | {nm}"] = {f: {"MWB1": v["MWB1"], "LFL1": v["LFL1"]} for f, v in labels(SC, A).items()}
        say(f"  HB {nm}: V30-60 " + " ".join(f"{x:.1f}" for x in V[:4]) + f", mean {V[4]:.1f}")
    s_br = {}
    hr_var = [(f"density {k}", dict(p=v)) for k, v in pv.items()] + [("M_G +0.10", dict(dM=0.10)), ("M_G -0.10", dict(dM=-0.10))]
    for nm, kw in hr_var:
        Tt = T if "dM" not in kw else hr_sample(Rr, kw["dM"], quiet=True)[0]
        V = nominal_only(hr_nll, Tt, b, kw.get("p", PROF))
        A = mfile("HR " + nm, REL, PTS, V[:4], est_hr["sig"][:4], 0.0, {"P5_mean_30_60": {"value": V[4], "sigma_stat": est_hr["sig"][4], "sigma_sys": 0.0}})
        br[f"hr | {nm}"] = {f: {"MWB1": v["MWB1"], "LFL1": v["LFL1"]} for f, v in labels(SC, A).items()}
        s_br[nm] = math.log(V[3] / V[0]) / math.log(2)
        say(f"  HR {nm}: V30-60 " + " ".join(f"{x:.1f}" for x in V[:4]) + f", mean {V[4]:.1f}")
    out["brackets"] = br
    say("\n[WORDS] per file, footing and row: nominal MWB1 / LFL1 labels; FRAGILE if any bracket of that file changes it. " + tagrel)
    words = {}
    for k in ("dc", "hb", "hr"):
        gk = out["dc_gate"][0] if k == "dc" else (out["hr_gate"][0] if k == "hr" else "n/a")
        for foot in ("canonical", "alt"):
            for sc_ in ("MWB1", "LFL1"):
                for q, lab in out["labels"][k][foot][sc_].items():
                    if k != "dc" and q == "P2_vector":
                        continue
                    if k == "dc" and q.startswith("P5_"):
                        pass
                    alts = {br[bk][foot][sc_].get(q) for bk in br if bk.startswith(k + " |")}
                    frag = any(a != lab for a in alts)
                    w = lab + (" (FRAGILE)" if frag else "")
                    if gk == "FAIL":
                        w = "NO VERDICT (DISTANCE SCALE); as computed: " + w
                    words[f"{k} {foot} {sc_} {q}"] = w
                    say(f"  {k.upper()} [{foot}] {sc_:<5} {q:<18} {w}")
    out["words"] = words
    out["headline"] = headline(SC, est_hr, est_hb, s_br, out["hr_gate"][0], tagrel)
    say("\n[MW24 escape speed] not measured here. Form B (information): canonical 376 / 408 / 490 km/s to 300 / 460 / infinity kpc from 30 kpc; alt 394 / 427 / 507.")
    json.dump(out, open(os.path.join(HERE, f"ocr1_{rel}_results.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"ocr1_{rel}.out"), "w").write("\n".join(LOG) + "\n")
    return out

if __name__ == "__main__":
    if "--twins" in sys.argv:
        quick = "--quick" in sys.argv
        res = twins(quick)
        if not quick:
            open(os.path.join(HERE, "ocr1_twins.out"), "w").write("\n".join(LOG) + "\n")
            json.dump({k: v for k, v in res.items()}, open(os.path.join(HERE, "ocr1_twins.json"), "w"), indent=1)
    if "--run" in sys.argv:
        a = sys.argv[sys.argv.index("--run") + 1:]
        run(a[0], a[1], a[2], a[3], a[4] if len(a) > 4 else None)
