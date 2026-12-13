#!/usr/bin/env python3
"""QW6_D15_PROTOCOL common code: DR4-like matched mocks, DP2 hidden triples, 66-month epoch veto,
radial/tangential anisotropy, frozen DR4 estimator (E0) and the proposed joint estimator (E1).

Read-only imports of the registered code; nothing outside this folder is written.
Every catalogue built here is a MOCK. No network. Footings never pooled.
kappa = 1/2, 5.41 and L* FITTED.
"""
import sys
sys.dont_write_bytecode = True
import os, csv, json, hashlib, socket

def _no_net(*a, **k):
    raise RuntimeError("network access forbidden in QW6_D15_PROTOCOL")
socket.socket.connect = _no_net
socket.create_connection = _no_net

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
PREP = os.path.join(ROOT, "prep_2026", "gaia_dr4_prep")
if PREP not in sys.path:
    sys.path.insert(0, PREP)
import wide_binary_pipeline as W  # noqa: E402  frozen pipeline, read-only

G, MSUN, AU, KAU, PC = W.G, W.MSUN, W.AU, W.KAU, W.PC
A0S = {"canonical": W.A0_CAN, "alt": W.A0_ALT}
GAMMA_INF = {"canonical": W.GAMMA_TARGET, "alt": W.GAMMA_TARGET_ALT}   # 1.1614 / 1.1917
FOOTINGS = ("canonical", "alt")
TRUTHS = ("T_N", "T_M")
FTS = (0.00, 0.05, 0.18)
EDGES = W.EDGES
VTCAP = W.VTCAP
MINBIN = W.MINBIN
DAY = 86400.0
YR = 365.25
T_EPOCH = 66.0 / 12.0          # yr, the 66-month epoch baseline
THR_EPOCH = 0.10               # mas, DP2 A-D Dphys threshold at G < 17

STORED_CSV = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv"
MODEL_NPZ = "campaign_fresh_gravity/CFG943_dr4_readiness/cfg943_model_medians.npz"
PIPELINE = "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py"

FROZEN_FILES = [PIPELINE, MODEL_NPZ, STORED_CSV]


def sha256(rel):
    return hashlib.sha256(open(os.path.join(ROOT, rel), "rb").read()).hexdigest()


def frozen_hashes():
    return {f: sha256(f) for f in FROZEN_FILES}


# ------------------------------------------------------------------ population (frozen arithmetic + orbit fields)
def gen_population(N, rng, dr4=True, dmax_pc=250., smin_kAU=2., smax_kAU=30., Gcut=17., ecc='thermal'):
    """Arithmetic copy of wide_binary_pipeline.make_population (all draws in the same order), returning the
    10 frozen fields plus the 3-D orbit (r3, v3) and the per-star columns.  Control C2 checks byte identity."""
    M1 = rng.uniform(0.45, 1.25, N)
    q = rng.uniform(0.30, 1.00, N)
    M2 = np.clip(q * M1, 0.15, None)
    Mt = M1 + M2
    d = (rng.uniform(25. ** 3, dmax_pc ** 3, N)) ** (1 / 3.)
    p = -0.6
    lo, hi = (smin_kAU * 0.5) ** p, (smax_kAU * 2.0) ** p
    a_sma = (rng.uniform(hi, lo, N)) ** (1 / p) * KAU
    if ecc == 'thermal':
        e = np.sqrt(rng.uniform(0, 1, N))
    else:
        e = rng.uniform(0, 1, N)
    Ma = rng.uniform(0, 2 * np.pi, N); E = Ma.copy()
    for _ in range(60):
        E -= (E - e * np.sin(E) - Ma) / (1 - e * np.cos(E))
    n = np.sqrt(G * Mt * MSUN / a_sma ** 3)
    b_ = a_sma * np.sqrt(1 - e ** 2)
    xo, yo = a_sma * (np.cos(E) - e), b_ * np.sin(E)
    Ed = n / (1 - e * np.cos(E))
    vxo, vyo = -a_sma * np.sin(E) * Ed, b_ * np.cos(E) * Ed
    Om, w = rng.uniform(0, 2 * np.pi, N), rng.uniform(0, 2 * np.pi, N)
    ci = rng.uniform(-1, 1, N); si = np.sqrt(1 - ci ** 2)
    cO, sO, cw, sw = np.cos(Om), np.sin(Om), np.cos(w), np.sin(w)
    P = np.stack([cO * cw - ci * sO * sw, sO * cw + ci * cO * sw, si * sw])
    Q = np.stack([-cO * sw - ci * sO * cw, -sO * sw + ci * cO * cw, si * cw])
    r3 = xo * P + yo * Q
    v3 = vxo * P + vyo * Q
    r3d = np.linalg.norm(r3, axis=0)
    s_proj = np.hypot(r3[0], r3[1])
    g_true = G * Mt * MSUN / r3d ** 2
    G1 = W.MG_of_mass(M1) + 5 * np.log10(d / 10.)
    G2 = W.MG_of_mass(M2) + 5 * np.log10(d / 10.)
    spm = np.sqrt(W.sigma_pm(G1, dr4) ** 2 + W.sigma_pm(G2, dr4) ** 2)
    splx = 1 / np.sqrt(W.sigma_plx(G1, dr4) ** -2 + W.sigma_plx(G2, dr4) ** -2)
    plx = 1000. / d
    d_obs = 1000. / (plx + splx * rng.standard_normal(N))
    dkpc = d / 1000.
    pmx, pmy = v3[0] / (4.74e3 * dkpc), v3[1] / (4.74e3 * dkpc)
    npmx, npmy = spm * rng.standard_normal(N), spm * rng.standard_normal(N)
    s_obs = s_proj * (d_obs / d)
    M_obs = Mt * (1 + 0.05 * rng.standard_normal(N))
    sel = ((s_obs > smin_kAU * KAU) & (s_obs < smax_kAU * KAU) & (d < dmax_pc)
           & (np.maximum(G1, G2) < Gcut) & (d_obs > 0) & (M_obs > 0.2))
    return dict(pmx=pmx[sel], pmy=pmy[sel], npmx=npmx[sel], npmy=npmy[sel],
                d_obs=d_obs[sel], s_obs=s_obs[sel], M_obs=M_obs[sel], g_true=g_true[sel],
                g_proj=G * M_obs[sel] * MSUN / s_obs[sel] ** 2,
                vc_obs=np.sqrt(G * M_obs[sel] * MSUN / s_obs[sel]),
                r3=r3[:, sel], v3=v3[:, sel], M1=M1[sel], M2=M2[sel], Mt=Mt[sel], d=d[sel],
                G1=G1[sel], G2=G2[sel], spm=spm[sel], splx=splx[sel], plx=plx[sel])


def make_pool(n_selected, seed, chunk=100_000):
    """Large selected pool, chunked (memory). Returns the same fields as gen_population."""
    rng = np.random.default_rng(seed)
    acc, have = [], 0
    while have < n_selected:
        c = gen_population(chunk, rng)
        acc.append(c); have += len(c["pmx"])
    out = {}
    for k in acc[0]:
        out[k] = np.concatenate([a[k] for a in acc], axis=(1 if acc[0][k].ndim == 2 else 0))
    keep = np.random.default_rng(seed + 1).permutation(len(out["pmx"]))[:n_selected]
    return {k: (v[:, keep] if (v.ndim == 2 and v.shape[0] == 3) else v[keep]) for k, v in out.items()}


def load_stored():
    rows = list(csv.DictReader(open(os.path.join(ROOT, STORED_CSV))))
    s = np.array([float(r["sep_kAU"]) for r in rows]) * KAU
    Mt = np.array([float(r["M1_msun"]) + float(r["M2_msun"]) for r in rows])
    d = np.array([float(r["d_pc"]) for r in rows])
    return dict(s=s, Mt=Mt, d=d, N=len(rows))


def build_candidate_lists(pool, stored, w0=0.02, minc=1):
    """Per stored row: pool indices within +-2% s AND +-10% Mt,d.  Widen s to 5%/10% only if empty.
    Returns (flat int64 array, offsets, lens, widening counts)."""
    ps = pool["s_obs"]; pm = pool["M_obs"]; pd = pool["d_obs"]
    o = np.argsort(ps); ps_s = ps[o]
    flats, offs, lens, wid = [], [], [], {}
    start = 0
    for i in range(stored["N"]):
        got = np.array([], np.int64)
        for w in (w0, 0.05, 0.10):
            lo = np.searchsorted(ps_s, stored["s"][i] / (1 + w))
            hi = np.searchsorted(ps_s, stored["s"][i] * (1 + w))
            cand = o[lo:hi]
            if len(cand) == 0:
                continue
            m = (np.abs(pm[cand] / stored["Mt"][i] - 1) <= 0.10) & (np.abs(pd[cand] / stored["d"][i] - 1) <= 0.10)
            if m.sum() >= minc:
                got = cand[m]; wid[w] = wid.get(w, 0) + 1; break
        if len(got) == 0:      # final: any pair within +-15% s (recorded)
            lo = np.searchsorted(ps_s, stored["s"][i] / 1.15); hi = np.searchsorted(ps_s, stored["s"][i] * 1.15)
            got = o[lo:hi]; wid["15_fallback"] = wid.get("15_fallback", 0) + 1
        flats.append(got); lens.append(len(got)); offs.append(start); start += len(got)
    flat = np.concatenate(flats) if flats else np.array([], np.int64)
    return flat, np.array(offs, np.int64), np.array(lens, np.int64), wid


def draw_from_lists(flat, offs, lens, rows, rng):
    """One pool pair per target row (row index into the stored catalogue)."""
    rows = np.asarray(rows)
    out = np.empty(len(rows), np.int64)
    for L in np.unique(lens[rows]):
        ii = np.flatnonzero(lens[rows] == L)
        if L == 0:
            raise RuntimeError("empty candidate list")
        pick = rng.integers(0, L, len(ii))
        out[ii] = flat[offs[rows[ii]] + pick]
    return out


def subset(pool, idx):
    return {k: (v[:, idx] if (v.ndim == 2 and v.shape[0] == 3) else v[idx]) for k, v in pool.items()}


# ------------------------------------------------------------------ DP2 A-T hidden triples + A-D epoch model
def triple_params(c, rng):
    """DP2 section 2.1 verbatim, applied to every pair (the subset is chosen by the caller)."""
    n = len(c["vt"]) if "vt" in c else len(c["pmx"])
    host1 = rng.random(n) < 0.5
    Mh = np.where(host1, c["M1"], c["M2"])
    q = rng.uniform(0.1, 1.0, n)
    Pd = np.empty(n); todo = np.ones(n, bool)
    amax = np.linalg.norm(c["r3"], axis=0) / 3.0 if "r3" in c else c["r3d"] / 3.0
    while todo.any():
        k = np.flatnonzero(todo)
        lp = rng.normal(5.03, 2.28, len(k))
        Pk = 10 ** lp
        a = (G * Mh[k] * (1 + q[k]) * MSUN * (Pk * DAY) ** 2 / (4 * np.pi ** 2)) ** (1 / 3.)
        ok = (Pk >= 1.0) & (a <= amax[k])
        Pd[k[ok]] = Pk[ok]; todo[k[ok]] = False
    Ps = Pd * DAY
    a_in = (G * Mh * (1 + q) * MSUN * Ps ** 2 / (4 * np.pi ** 2)) ** (1 / 3.)
    vrel = 2 * np.pi * a_in / Ps
    beta = q / (1 + q) - q ** 4 / (1 + q ** 4)
    u = rng.standard_normal((3, n)); u /= np.linalg.norm(u, axis=0)
    return dict(q=q, m=q * Mh, P_yr=Pd / YR, a_au=a_in / AU, vph=beta * vrel, ux=u[0], uy=u[1], beta=beta,
                flat=rng.random(n))


def apply_triples(c, tp, is_t, T_yr=T_EPOCH, kick=True, mass=True):
    """DP2 apply_triples: returns true (pmx, pmy) with the hidden-triple effects for pairs in is_t."""
    dk = c["d"] / 1000.          # DP2 uses the TRUE distance for the PM kick
    x = np.pi * T_yr / tp["P_yr"]
    avg = np.abs(np.sin(x) / x)
    sc = np.where(is_t & mass, np.sqrt((c["Mt"] + tp["m"]) / c["Mt"]), 1.0)
    kx = np.where(is_t & kick, tp["vph"] * avg * tp["ux"] / (4.74e3 * dk), 0.0)
    ky = np.where(is_t & kick, tp["vph"] * avg * tp["uy"] / (4.74e3 * dk), 0.0)
    return sc * c["pmx"] + kx, sc * c["pmy"] + ky


def epoch_signal(c, tp, is_t):
    """DP2 A-D Dphys: S [mas] and the detection mask (no false positives)."""
    alpha = tp["beta"] * tp["a_au"] * c["plx"]
    x = np.pi * T_EPOCH / tp["P_yr"]
    S = np.where(tp["P_yr"] <= T_EPOCH, alpha, alpha * (1 - np.cos(np.minimum(x, np.pi))))
    return S, (is_t & (S >= THR_EPOCH))


# ------------------------------------------------------------------ observed kinematics + anisotropy
def observed(c, b, pmx=None, pmy=None):
    """Frozen vtilde_of arithmetic with a per-pair boost b; returns (vX, vY) in m/s (sky east/north)."""
    if pmx is None: pmx, pmy = c["pmx"], c["pmy"]
    dk = c["d_obs"] / 1000.
    vX = (b * pmx + c["npmx"]) * 4.74e3 * dk
    vY = (b * pmy + c["npmy"]) * 4.74e3 * dk
    return vX, vY


def uv_components(c, vX, vY):
    """u_par, u_perp relative to the projected separation direction; u magnitude."""
    x, y = c["r3"][0], c["r3"][1]
    s = np.hypot(x, y)
    ct, st = x / s, y / s
    vc = c["vc_obs"]
    up = (vX * ct + vY * st) / vc
    ut = (-vX * st + vY * ct) / vc
    return up, ut, np.hypot(vX, vY) / vc


def boost_of(c, foot, kind):
    """T_N: 1.  T_M: registered EFE-saturated shape at the footing's Arm A floor."""
    if kind == "T_N":
        return np.ones(len(c["pmx"]))
    a0 = A0S[foot]
    return W.gamma_of_y(c["g_true"] / a0, GAMMA_INF[foot], W.y_extN(a0))


def bin_stats(logy, u, up, ut, boot=0, rng=None):
    """Per-bin median level L, anisotropy A, paired bootstrap errors and correlation."""
    nb = len(EDGES) - 1
    L = np.full(nb, np.nan); A = np.full(nb, np.nan)
    sL = np.full(nb, np.nan); sA = np.full(nb, np.nan); rho = np.zeros(nb); cnt = np.zeros(nb, int)
    for b in range(nb):
        m = (logy >= EDGES[b]) & (logy < EDGES[b + 1]) & (u < VTCAP)
        cnt[b] = int(m.sum())
        if cnt[b] < MINBIN:
            continue
        uu, pp, tt = u[m], up[m], ut[m]
        L[b] = np.median(uu)
        S1, S2 = np.mean(pp ** 2), np.mean(tt ** 2)
        A[b] = (S1 - S2) / (S1 + S2) if (S1 + S2) > 0 else np.nan
        if boot:
            k = len(uu)
            bsL = np.empty(boot); bsA = np.empty(boot)
            for j in range(boot):
                ii = rng.integers(0, k, k)
                bsL[j] = np.median(uu[ii])
                q1, q2 = np.mean(pp[ii] ** 2), np.mean(tt[ii] ** 2)
                bsA[j] = (q1 - q2) / (q1 + q2) if (q1 + q2) > 0 else np.nan
            okb = np.isfinite(bsA)
            sL[b] = bsL.std(ddof=1)
            sA[b] = bsA[okb].std(ddof=1) if okb.sum() > 2 else np.nan
            if okb.sum() > 2 and sL[b] > 0 and sA[b] > 0:
                rho[b] = np.corrcoef(bsL[okb], bsA[okb])[0, 1]
            if not np.isfinite(sA[b]) or sA[b] <= 0:
                sA[b] = np.nan
    return dict(L=L, A=A, sL=sL, sA=sA, rho=rho, cnt=cnt)


# ------------------------------------------------------------------ frozen DR4 estimator E0
_MODEL = None
def frozen_model():
    global _MODEL
    if _MODEL is None:
        z = np.load(os.path.join(ROOT, MODEL_NPZ))
        assert np.array_equal(z["grid"], W.GRID)
        _MODEL = {"canonical": (z["can_med"], z["can_sig"]), "alt": (z["alt_med"], z["alt_sig"])}
    return _MODEL


def e0_fit(c, u, foot, rng):
    a0 = A0S[foot]
    ly = np.log10(c["g_proj"] / a0)
    med, sig, cnt = W.bin_medians(ly, u, boot=200, rng=rng)
    g, sg, chi2, nb, kap = W.fit_gamma(med, sig, frozen_model()[foot], W.GRID)
    return dict(gamma=float(g), sigma_fit=float(sg), kappa=float(kap), nb=int(nb),
                chi2=float(chi2), med=med.tolist(), cnt=cnt.tolist())


# ------------------------------------------------------------------ model grids for E1 (built by qw6_model.py)
FMODEL = (0.00, 0.02, 0.05, 0.08, 0.12, 0.18, 0.25, 0.30)
GAMMA_NODES = np.arange(0.90, 1.5001, 0.01)
GAMMA_FIT = W.GRID


def model_path():
    return os.path.join(HERE, "qw6_model_grid.npz")


def pool_cache_path(n):
    d = os.path.join(HERE, "_scratch")
    os.makedirs(d, exist_ok=True)
    return os.path.join(d, f"qw6_pool_cache_{n}.npz")


def load_or_build_pool(n, stored):
    """Pool + per-row candidate lists, cached in _scratch (untracked).  Guarded by the frozen hashes."""
    path = pool_cache_path(n)
    h = frozen_hashes()
    if os.path.exists(path):
        z = np.load(path)
        g = str(np.asarray(z["guard"]).item())
        if (g == json.dumps(h) or g == str(h)) and int(z["n"]) == n:
            pool = {k: z[k] for k in z.files if k not in ("flat", "offs", "lens", "guard", "n", "wid")}
            return pool, (z["flat"], z["offs"], z["lens"], json.loads(str(np.asarray(z["wid"]).item()))), True
    pool = make_pool(n, seed=7200)
    flat, offs, lens, wid = build_candidate_lists(pool, stored)
    np.savez(path, **pool, flat=flat, offs=offs, lens=lens, wid=json.dumps(wid), guard=str(h), n=n)
    return pool, (flat, offs, lens, wid), False


def load_model_grid():
    z = np.load(model_path())
    return {k: z[k] for k in z.files}


def interp_model_grid(z, foot_i, gamma_fit=GAMMA_FIT):
    """Linear interpolation of the model L/A vectors from the 0.01 gamma nodes to the 0.0025 fit grid."""
    Lm = z["L"][:, :, foot_i, :]      # (nf, ng, nb)
    Am = z["A"][:, :, foot_i, :]
    LEm = z["LE"][:, :, foot_i, :]
    AEm = z["AE"][:, :, foot_i, :]
    nf, _, nb = Lm.shape
    Lf = np.empty((nf, len(gamma_fit), nb))
    Af = np.empty_like(Lf); LEf = np.empty_like(Lf); AEf = np.empty_like(Lf)
    for f in range(nf):
        for b in range(nb):
            Lf[f, :, b] = np.interp(gamma_fit, z["Gnodes"], Lm[f, :, b])
            Af[f, :, b] = np.interp(gamma_fit, z["Gnodes"], Am[f, :, b])
            LEf[f, :, b] = np.interp(gamma_fit, z["Gnodes"], LEm[f, :, b])
            AEf[f, :, b] = np.interp(gamma_fit, z["Gnodes"], AEm[f, :, b])
    return Lf, Af, LEf, AEf


def joint_fit(stat, Lf, Af, LEf, AEf, use_A=True, f_values=None):
    """chi2 over (f_model, gamma) with the 2x2 per-bin covariance; profile Delta-chi2=1 error on gamma.
    f_ext (optional) extends the f nodes and L/A vectors for the unbounded-prior twin."""
    if f_values is None:
        f_values = FMODEL
    L, A = stat["L"], stat["A"]
    sL, sA, rho, cnt = stat["sL"], stat["sA"], stat["rho"], stat["cnt"]
    nb = len(L)
    ok = np.isfinite(L) & np.isfinite(sL) & (cnt >= MINBIN)
    if use_A:
        ok &= np.isfinite(A) & np.isfinite(sA)
    idx = np.flatnonzero(ok)
    if len(idx) < 3:
        return dict(gamma=np.nan, f=np.nan, sigma=np.nan, chi2=np.nan, nbin=int(len(idx)),
                    edge_g=True, edge_f=True, ok=False)
    Ld, Ad = L[idx], A[idx]
    Cll = sL[idx] ** 2 + LEf[:, :, idx] ** 2
    Caa = sA[idx] ** 2 + AEf[:, :, idx] ** 2
    if use_A:
        Cal = np.zeros_like(Cll)
        for j, b in enumerate(idx):
            Cal[:, :, j] = rho[b] * sL[b] * sA[b]
    else:
        Cal = np.zeros_like(Cll)
        Caa = np.ones_like(Cll); Caa[:] = np.inf
    dL = Ld[None, None, :] - Lf[:, :, idx]
    if use_A:
        dA = Ad[None, None, :] - Af[:, :, idx]
        det = Cll * Caa - Cal ** 2
        chi2 = np.sum((dL ** 2 * Caa - 2 * dL * dA * Cal + dA ** 2 * Cll) / det, axis=2)  # (nf, nfit)
    else:
        chi2 = np.sum(dL ** 2 / Cll, axis=2)
    prof = chi2.min(axis=0)
    i0 = int(np.argmin(prof))
    f0 = int(np.argmin(chi2[:, i0]))
    c = prof - prof[i0]
    lo = GAMMA_FIT[c <= 1.0].min() if np.any(c <= 1.0) else GAMMA_FIT[i0]
    hi = GAMMA_FIT[c <= 1.0].max() if np.any(c <= 1.0) else GAMMA_FIT[i0]
    sig = max(0.5 * (hi - lo), 0.5 * (GAMMA_FIT[1] - GAMMA_FIT[0]))
    return dict(gamma=float(GAMMA_FIT[i0]), f=float(f_values[f0]), f_index=int(f0), sigma=float(sig),
                chi2=float(prof[i0]), nbin=int(len(idx)), edge_g=bool(i0 in (0, len(GAMMA_FIT) - 1)),
                edge_f=bool(f0 in (0, chi2.shape[0] - 1)), ok=True, chi2_grid=chi2.tolist())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
