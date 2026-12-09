#!/usr/bin/env python3
"""RAW13b fit: RAW13's fit (RAW13 FROZEN_CRITERIA.md sections 2-6) with the RAW13b changes (RAW13b FROZEN_CRITERIA.md
sections 1-2): the frozen King PSF forward-convolved into every model, own-detection masks, the two-truth K1.
RAW13 docstring follows.
: the gas factor d_t and outer slope s_t per catalogue tercile from the
raw eRASS1 profiles (tmp/prof), X-COP's d_X (symmetry row), the sweep, and the X-ray controls K1 / K2 / MUTATE.
    python3 -I raw13b_fit.py           # everything; writes raw13b_fit.json and raw13b_fit.out
Footing-independent (pure X-ray); the grade per footing is raw13_grade.py. kappa = 1/2, 5.41 FITTED; adopts nothing."""
import glob, json, math, os, sys, tarfile, io
import numpy as np
from scipy.special import k0e
from astropy.io import fits
from astropy.cosmology import FlatLambdaCDM
HERE = os.path.dirname(os.path.abspath(__file__)); R13 = os.path.join(os.path.dirname(HERE), "RAW13_g13a_raw_cluster_shear"); REPO = os.path.dirname(os.path.dirname(HERE))
PROF = os.path.join(HERE, "tmp", "prof"); PROFC = os.path.join(HERE, "tmp", "prof_cen")
COS = FlatLambdaCDM(H0=70.0, Om0=0.30)
MP, MSUN, MPC_CM, KEV_K = 1.67262192e-24, 1.98847e33, 3.0856775814913673e24, 1.160452e7
EDGES = (0.25, 0.40, 0.60, 0.85, 1.15, 1.42, 2.06, 3.0, 4.0)
TE = (7.37e12, 1.73e13); SREF = 2.7774425603108597
SG = np.round(np.arange(1.0, 4.5 + 1e-9, 0.025), 4); LG = np.round(np.arange(-0.6, 0.6 + 1e-9, 0.002), 4)
OUT = []
def P(s): print(s, flush=True); OUT.append(s)
# ------------------------------------------------------------------ ARF shape (one DR1 source-products file)
def arf_shape():
    d = os.path.join(R13, "raw", "erass1_dr1_sourceproducts"); tf = sorted(glob.glob(os.path.join(d, "*.tar.xz")))[0]
    with tarfile.open(tf) as t:
        m = [m for m in t.getmembers() if m.isfile() and "_020_ARF_" in m.name][0]  # TM0: all cameras combined
        with fits.open(io.BytesIO(t.extractfile(m).read())) as h:
            a = h["SPECRESP"].data; e = 0.5 * (a["ENERG_LO"] + a["ENERG_HI"]); A = np.array(a["SPECRESP"], float)
    return os.path.basename(m.name), e, A
ARFN, ARFE, ARFA = arf_shape()
EO = np.linspace(0.6, 2.3, 341)
def arf_on(norm=1.0):
    A = np.interp(EO, ARFE, ARFA); w = EO ** -1.7; return A * (1237.0 * norm / (np.trapz(A * w, EO) / np.trapz(w, EO)))
# ------------------------------------------------------------------ emissivity (section 2 step 4)
def gaunt(u): return math.sqrt(3) / math.pi * k0e(u / 2)  # e^(u/2) K0(u/2) = k0e(u/2)
# ------------------------------------------------------------------ RAW13b D7: AtomDB 3.1.3 APEC emissivity (RAW13B_EMIS=apec)
EMIS = os.environ.get("RAW13B_EMIS", "born"); SFX = "_apec" if EMIS == "apec" else ""
ADB = os.path.join(HERE, "raw", "atomdb", "atomdb_v3.1.3"); EG = np.round(np.arange(0.5, 3.6 + 1e-9, 0.001), 4)
_AT = {}
def _apec_T():
    if "kT" not in _AT:
        with fits.open(os.path.join(ADB, "apec_v3.1.3_line.fits")) as h: _AT["kT"] = np.array(h[1].data["kT"], float)
    return _AT["kT"]
def _apec_spec(i, ab):
    """table temperature index i, metal abundance ab (rel. AG89): continuum + pseudo density on EG, and the line arrays"""
    k = (i, round(ab, 4))
    if k in _AT: return _AT[k]
    w = lambda Z: np.where(np.asarray(Z) <= 2, 1.0, ab)
    with fits.open(os.path.join(ADB, "apec_v3.1.3_coco.fits")) as h:
        d = h[i + 2].data; c = np.zeros_like(EG)
        for r in d:
            a = float(w(r["Z"])); nc, npd = int(r["N_Cont"]), int(r["N_Pseudo"])
            c += a * np.interp(EG, np.asarray(r["E_Cont"][:nc], float), np.asarray(r["Continuum"][:nc], float), left=0, right=0)
            if npd > 1: c += a * np.interp(EG, np.asarray(r["E_Pseudo"][:npd], float), np.asarray(r["Pseudo"][:npd], float), left=0, right=0)
    with fits.open(os.path.join(ADB, "apec_v3.1.3_line.fits")) as h:
        d = h[i + 2].data; El = 12.398420 / np.asarray(d["Lambda"], float); kk = (El >= 0.5) & (El <= 3.6)
        El, ep = El[kk], np.asarray(d["Epsilon"], float)[kk] * w(np.asarray(d["Element"])[kk])
    _AT[k] = (c, El, ep); return _AT[k]
def _fold_apec(i, z, NH, arfn, ab):
    c, El, ep = _apec_spec(i, ab); A = arf_on(arfn)
    cont = np.trapz(A * np.exp(-NH * 2.0e-22 * EO ** (-8 / 3)) * np.interp(EO * (1 + z), EG, c), EO)
    Eo = El / (1 + z); k = (Eo >= EO[0]) & (Eo <= EO[-1])
    lines = np.sum(ep[k] * np.interp(Eo[k], EO, A) * np.exp(-NH * 2.0e-22 * Eo[k] ** (-8 / 3))) / (1 + z)
    return float(cont + lines)
_LC = {}
def lam_apec(kT, z, NH=3e20, arfn=1.0, ab=0.3):
    key = (round(kT, 6), round(z, 6), NH, arfn, round(ab, 4))
    if key in _LC: return _LC[key]
    T = _apec_T(); j = int(np.clip(np.searchsorted(T, kT) - 1, 0, len(T) - 2)); t = (math.log(kT) - math.log(T[j])) / (math.log(T[j + 1]) - math.log(T[j]))
    a, b = _fold_apec(j, z, NH, arfn, ab), _fold_apec(j + 1, z, NH, arfn, ab)
    _LC[key] = float(math.exp((1 - t) * math.log(a) + t * math.log(b))); return _LC[key]
def lam_c(kT, z, NH=3e20, fnf=0.20, arfn=1.0, mut=False, ab=0.3):
    """counts s^-1 per unit n_e n_H per cm^3 ... times (1+z)^-2/(4 pi) applied by the caller via zfac()"""
    if EMIS == "apec": return lam_apec(kT, z, NH, arfn, ab)
    Er = EO * (1 + z); u = Er / kT; TK = kT * KEV_K
    lam = 6.8e-38 * 1.34 * TK ** -0.5 * np.exp(-u) * gaunt(u) / (6.62607015e-27 * Er)  # photons cm^3 s^-1 keV^-1 (rest)
    return float(np.trapz(arf_on(arfn) * np.exp(-NH * 2.0e-22 * EO ** (-8 / 3)) * lam * (1 + fnf), EO))
def zfac(z, mut=False): return (1 + z) ** (-4 if mut else -2) / (4 * math.pi)
# ------------------------------------------------------------------ projected shape (grader's gas shape)
XP = np.r_[np.linspace(0.0, 0.5, 51)[:-1], np.geomspace(0.5, 20.0, 260)]
def nu(x, s, C=1.0):
    rc = 0.15; v = np.where(x <= 1, 1.0 / (1 + (x / rc) ** 2), (1.0 / (1 + (1 / rc) ** 2)) * np.maximum(x, 1e-9) ** -s)
    return v, np.where(x > 1, C, 1.0)
LQ = np.r_[0.0, np.geomspace(1e-4, 40.0, 500)]
def proj(s, xmax, C=1.0):
    """P(X) = int nu^2 dl (both sides) in units of R500, rho truncated at xmax; C multiplies the emission beyond R500"""
    X = XP[:, None]; l = LQ[None, :]; r = np.sqrt(X ** 2 + l ** 2); v, c = nu(r, s, C); e = np.where(r <= xmax, v ** 2 * c, 0.0)
    return 2 * np.trapz(e, LQ, axis=1)
I1 = float(np.trapz(nu(np.linspace(0, 1, 20001), 1.0)[0] * np.linspace(0, 1, 20001) ** 2, np.linspace(0, 1, 20001)))
_PT = {}
def ptab(xmax, C):
    k = (round(xmax, 1), C)
    if k not in _PT: _PT[k] = np.array([proj(s, k[0], C) for s in SG])
    return _PT[k]
# ------------------------------------------------------------------ data
def load(d):
    R = {}
    for f in sorted(glob.glob(os.path.join(d, "*.npz"))):
        z = dict(np.load(f, allow_pickle=False)); R[str(z["name"])] = z
    return R
RC = 0.5 * (np.arange(0, 375) + 0.5) * 0.04  # fine-bin centres (0.02 Mpc bins)
RC = (np.arange(375) + 0.5) * 0.02
# ------------------------------------------------------------------ RAW13b: frozen analytic King PSF (criteria 1.4)
EDGE = np.arange(0.0, 7.5 + 1e-9, 0.02); AREA = EDGE[1:] ** 2 - EDGE[:-1] ** 2
PSF_RC, PSF_RT, PSF_N = 8.66 / 60.0, 5.0, 4000  # arcmin; P(r) ~ (1 + (r/rc)^2)^-1.5, truncated at 5 arcmin
_PM = {}
def psf_matrix(a):
    """ring-to-ring matrix M[j, k]: fraction of the flux of fine bin j (0.02 Mpc) landing in bin k; a = arcmin per Mpc.
    Monte Carlo, 4000 draws per bin, seed 5; positions uniform in area within the ring; flux leaving 7.5 Mpc is lost."""
    k = round(float(a), 6)
    if k in _PM: return _PM[k]
    rng = np.random.default_rng(5); nb = len(RC)
    r0 = np.sqrt(rng.uniform(EDGE[:-1, None] ** 2, EDGE[1:, None] ** 2, (nb, PSF_N)))  # Mpc
    nrm = 1 - (1 + (PSF_RT / PSF_RC) ** 2) ** -0.5; u = rng.uniform(0, 1, (nb, PSF_N))
    rd = PSF_RC * np.sqrt((1 - u * nrm) ** -2 - 1) / a; ph = rng.uniform(0, 2 * math.pi, (nb, PSF_N))  # Mpc
    r1 = np.sqrt(r0 ** 2 + rd ** 2 + 2 * r0 * rd * np.cos(ph)); jj = np.floor(r1 / 0.02).astype(int)
    M = np.zeros((nb, nb), np.float32); ii = np.repeat(np.arange(nb), PSF_N).reshape(nb, PSF_N); ok = jj < nb
    np.add.at(M, (ii[ok], jj[ok]), 1.0 / PSF_N); _PM[k] = M; return M
def psf_apply(emis, a):
    with np.errstate(all="ignore"): return ((emis * AREA) @ psf_matrix(a).astype(np.float64)) / AREA  # (Accelerate matmul warns spuriously; checked against an explicit sum)
def model_K(p, kT, s_list=None, C=1.0, mut=False, NH=3e20, fnf=0.20, arfn=1.0, gas=None, psf=True, ab=0.3):
    """counts per fine bin for f = 1: X [s arcmin^2] x S(R) for the catalogue (or X-COP) gas; shape (nS, 375)"""
    z = float(p["z"]); R5 = float(p["R500"]); DA = COS.angular_diameter_distance(z).value
    lc = lam_c(kT, z, NH, fnf, arfn, ab=ab) * zfac(z, mut); sr = (math.pi / 180 / 60) ** 2
    if gas is None:
        rho0 = float(p["Mgas500"]) * MSUN / (4 * math.pi * (R5 * MPC_CM) ** 3 * I1)
        T = ptab(min(6.0 / R5, 20.0), C); Pk = np.array([np.interp(RC / R5, XP, t) for t in T])
        emis = rho0 ** 2 * R5 * MPC_CM * Pk
    else:
        emis = gas(RC)[None, :]
    if psf: emis = psf_apply(emis, float(p["amin_per_mpc"]))
    return np.asarray(p["X_m1.0" if "X_sel" not in p else "X_sel"])[None, :] * sr * emis * 1.172 / (1.345 * MP) ** 2 * lc
def annuli(p, edges=EDGES, bkg=(4.0, 6.0), rin=None):
    """fine-bin -> annulus index map (fit annuli and the background annulus, criteria section 2 step 2)"""
    a = float(p["amin_per_mpc"]); e = list(edges) if rin is None else [rin] + [x for x in edges if x > rin]
    b0, b1 = bkg
    if b1 * a > 40.0: b0, b1 = 30.0 / a, 40.0 / a
    e = [x for x in e if x <= b0 + 1e-9] or [e[0]]
    if e[-1] < b0 - 1e-9: e = e + [b0]
    idx = np.full(375, -1);
    for j in range(len(e) - 1): idx[(RC >= e[j]) & (RC < e[j + 1])] = j
    idx[(RC >= b0) & (RC < b1)] = len(e) - 1; return idx, len(e)
def bins(v, idx, n): return np.array([v[..., idx == j].sum(-1) for j in range(n)]).T if v.ndim > 1 else np.array([v[idx == j].sum() for j in range(n)])
# ------------------------------------------------------------------ Poisson profile likelihood, B_i profiled
def ll_table(C, X, K):
    """C, X: (nb,), K: (nS, nb). returns L(nS, nLG) with B >= 0 profiled (Newton), a = f^2 = 10^(2 lg f)"""
    a = 10 ** (2 * LG)[None, :, None]; Kx = K[:, None, :] * a  # (nS, nA, nb)
    Bk = max(C[-1], 0.5) / max(X[-1], 1e-30); B = np.full(Kx.shape[:2], Bk)
    for _ in range(30):
        mu = Kx + B[..., None] * X; g = (C * X / mu - X).sum(-1); h = -(C * X ** 2 / mu ** 2).sum(-1)
        B = np.maximum(B - g / np.minimum(h, -1e-300), 1e-12 * Bk)
    mu = Kx + B[..., None] * X
    return (C * np.log(np.maximum(mu, 1e-300)) - mu).sum(-1), B
def fit_set(items, nboot=1000, seed=13):
    L = np.array([it["L"] for it in items]); tot = L.sum(0); i, j = np.unravel_index(np.argmax(tot), tot.shape)
    rng = np.random.default_rng(seed); n = len(items); W = np.stack([np.bincount(rng.integers(0, n, n), minlength=n) for _ in range(nboot)]).astype(float)
    Lf = L.reshape(n, -1); best = np.argmax(W @ Lf, axis=1); bi, bj = np.unravel_index(best, tot.shape)
    sb, db = SG[bi], LG[bj]
    # profile 1-sigma on lg f (s profiled), from the curvature-free likelihood ratio
    prof_d = tot.max(0); okd = LG[prof_d >= tot.max() - 0.5]
    return dict(d=float(LG[j]), s=float(SG[i]), d_sig=float(np.std(db)), s_sig=float(np.std(sb)), d_p16=float(np.percentile(db, 16)), d_p84=float(np.percentile(db, 84)),
                s_p16=float(np.percentile(sb, 16)), s_p84=float(np.percentile(sb, 84)), d_lr=[float(okd.min()), float(okd.max())], n=n, at_edge=bool(i in (0, len(SG) - 1) or j in (0, len(LG) - 1)))
def fixed_s(items, s=SREF):
    i = int(np.argmin(abs(SG - s))); tot = np.array([it["L"][i] for it in items]).sum(0); return float(LG[np.argmax(tot)])
def prep_items(PR, names, kT=4.0, mask=1.0, edges=EDGES, bkg=(4.0, 6.0), rin=None, C=1.0, mut=False, NH=3e20, fnf=0.20, arfn=1.0, plant=None, rng=None, s_true=SREF, psf=True, ab=0.3):
    out = []
    for n in names:
        p = dict(PR[n]); p["X_sel"] = p[f"X_m{mask}"]; Cf = np.array(p[f"C_m{mask}"], float)
        K = model_K(p, kT, C=C, mut=mut, NH=NH, fnf=fnf, arfn=arfn, psf=psf, ab=ab)
        if plant is not None:  # generator: frozen central forward model with the PSF, s = s_true (never the mutant)
            Kg = model_K(p, 4.0)[int(np.argmin(abs(SG - s_true)))] * plant; Cf = Cf + rng.poisson(Kg)
        idx, nb = annuli(p, edges, bkg, rin if rin is not None else edges[0]); Cb = bins(Cf, idx, nb); Xb = bins(np.asarray(p["X_sel"]), idx, nb); Kb = bins(K, idx, nb)
        if Xb[-1] <= 0 or Cb.sum() <= 0: continue
        g_ = Xb > 0; g_[-1] = True; Cb, Xb, Kb = Cb[g_], Xb[g_], Kb[..., g_]  # D1: annuli with no exposure (tile edge) dropped
        L, _ = ll_table(Cb, Xb, Kb); out.append(dict(name=n, L=L.astype(np.float64), Cb=Cb, Xb=Xb, Kb=Kb, p=p))
    return out
def d_cyl(items):
    i = int(np.argmin(abs(SG - SREF))); num = den = 0.0
    for it in items:
        p = it["p"]; R5 = float(p["R500"]); X = np.asarray(p["X_sel"]); idx, nb = annuli(p); Cf = np.array(p["C_m1.0"], float)
        Bk = it["Cb"][-1] / it["Xb"][-1]; k = RC < R5
        num += Cf[k].sum() - Bk * X[k].sum(); den += model_K(p, 4.0)[i][k].sum()
    return 0.5 * math.log10(num / den) if num > 0 else float("nan")
# ------------------------------------------------------------------ X-COP (symmetry, section 5)
def xcop_gas(c, R5):
    with fits.open(os.path.join(REPO, "real_research", "data", "xcop", c, f"{c}_fgas_profile.fits")) as h: g = h[1].data.copy()
    r = np.asarray(g["RADIUS"], float) * R5; M = np.asarray(g["MGAS"], float) * MSUN; k = np.isfinite(M) & (r > 0); r, M = r[k], M[k]
    lr, lM = np.log(r), np.log(M); dl = np.gradient(lM, lr); rho = np.maximum(dl, 0) * M / (4 * math.pi * (r * MPC_CM) ** 3)
    rl, pl = r[-1], rho[-1]
    def rho_f(rr): return np.where(rr <= rl, np.exp(np.interp(np.log(np.maximum(rr, r[0])), lr, np.log(np.maximum(rho, 1e-40)))), pl * (rr / rl) ** -SREF) * (rr <= 6.0)
    def emis(R):  # int rho^2 dl through the cluster, cm units (rho in g cm^-3), truncated at 6 Mpc
        l = np.r_[0.0, np.geomspace(1e-4, 6.0, 600)]; rr = np.sqrt(R[:, None] ** 2 + l[None, :] ** 2)
        return 2 * np.trapz(rho_f(rr) ** 2, l * MPC_CM, axis=1)
    return emis
def xcop_T(c, z, R5):
    with fits.open(os.path.join(REPO, "_external_data", "xcop_thermo_2026_11_02", c, f"spectral_results_{c}.fits")) as h: s = h[1].data
    a = 1.0 / COS.angular_diameter_distance(z).value * 180 / math.pi * 60 * R5  # R500 in arcmin
    k = (s["RADIUS"] >= 0.2 * a) & (s["RADIUS"] <= a); return float(np.mean(s["KT"][k])) if k.any() else float(np.mean(s["KT"]))
def xcop_d(PR, mask=1.0, bkg=(4.0, 6.0), NH=3e20, fnf=0.20, arfn=1.0, hostile=False, kTover=None, mut=False, psf=True, ab=0.3):
    res = {}
    for n in [k for k in PR if k.startswith("XCOP_")]:
        p = dict(PR[n]); c = n[5:]; R5 = float(p["R500"]); z = float(p["z"]); kT = xcop_T(c, z, R5) if kTover is None else kTover
        f = (0.10 + 0.30 * min(max((6.0 - kT) / 4.0, 0), 1)) if hostile else fnf
        p["X_sel"] = p[f"X_m{mask}"]; Cf = np.array(p[f"C_m{mask}"], float)
        K = model_K(p, kT, NH=NH, fnf=f, arfn=arfn, mut=mut, gas=xcop_gas(c, R5), psf=psf, ab=ab)[0]
        idx, nb = annuli(p, edges=(0.2 * R5, 0.4 * R5, 0.6 * R5, 0.8 * R5, 1.0 * R5), bkg=bkg)
        Cb, Xb, Kb = bins(Cf, idx, nb), bins(np.asarray(p["X_sel"]), idx, nb), bins(K, idx, nb)
        if Xb[-1] <= 0: continue
        g_ = Xb > 0; Cb, Xb, Kb = Cb[g_], Xb[g_], Kb[g_]
        L, _ = ll_table(Cb, Xb, Kb[None, :]); res[c] = dict(d=float(LG[np.argmax(L[0])]), kT=kT, counts=float(Cb[:-1].sum()))
    return res, (float(np.median([v["d"] for v in res.values()])) if res else float("nan"))
# ------------------------------------------------------------------ main
def terc(m): return 1 if m < TE[0] else (2 if m < TE[1] else 3)
def run_all():
    PR = load(PROF); E = [n for n in PR if not n.startswith(("XCOP_", "RAND_"))]; RN = [n for n in PR if n.startswith("RAND_")]
    T = {t: [n for n in E if terc(float(PR[n]["Mgas500"])) == t] for t in (1, 2, 3)}
    P(f"RAW13b fit [{EMIS} emissivity] (King PSF r_c 8.66 arcsec, own-detection masks, 3 R500 neighbour masks): {len(E)} eRASS1 lensing clusters with a profile (terciles {[len(T[t]) for t in (1, 2, 3)]}), {len(RN)} random positions, X-COP {[n for n in PR if n.startswith('XCOP_')]}; ARF shape {ARFN}")
    J = dict(arf=ARFN, n=len(E), terc_n={t: len(T[t]) for t in T})
    def one(lab, hostileT=None, **kw):
        r = {}
        for t in (1, 2, 3):
            kw2 = dict(kw)
            if hostileT is not None: kw2["fnf"] = 0.10 + 0.30 * min(max((6.0 - kw.get("kT", 4.0)) / 4.0, 0), 1)
            it = prep_items(PR, T[t], **kw2); r[t] = fit_set(it); r[t]["d_s2777"] = fixed_s(it)
            if lab == "central": r[t]["d_cyl"] = d_cyl(it)
        P(f"  {lab:24s} " + " | ".join(f"M{t} d {r[t]['d']:+.3f} +- {r[t]['d_sig']:.3f} s {r[t]['s']:.3f} +- {r[t]['s_sig']:.3f} (d at s 2.777 {r[t]['d_s2777']:+.3f}){' EDGE' if r[t]['at_edge'] else ''}" for t in (1, 2, 3)))
        return r
    S = {}
    S["central"] = one("central")
    P(f"  d_cyl (model-light, s 2.777): " + ", ".join(f"M{t} {S['central'][t]['d_cyl']:+.3f}" for t in (1, 2, 3)))
    FN = [("f_nf 0.05", dict(fnf=0.05)), ("f_nf 0.45", dict(fnf=0.45))] if EMIS != "apec" else [("abund 0.2", dict(ab=0.2)), ("abund 0.5", dict(ab=0.5))]
    if EMIS == "apec":
        for kT_ in (2.0, 4.0, 8.0):
            for z_ in (0.1, 0.3):
                EMIS_ = lam_apec(kT_, z_); globals()["EMIS"] = "born"; b_ = lam_c(kT_, z_, fnf=0.0); globals()["EMIS"] = "apec"
                P(f"  DIAG effective f_nf (APEC 0.3 solar / RAW13 Born bremsstrahlung) at kT {kT_:.0f} keV, z {z_}: {EMIS_ / b_ - 1:+.3f}")
    for lab, kw in [("T 2 keV", dict(kT=2.0)), ("T 8 keV", dict(kT=8.0))] + FN + [
                    ("ARF x0.9", dict(arfn=0.9)), ("ARF x1.1", dict(arfn=1.1)), ("N_H 1e20", dict(NH=1e20)), ("N_H 8e20", dict(NH=8e20)),
                    ("mask 0", dict(mask=0.0)), ("mask 0.5", dict(mask=0.5)), ("mask 1.5", dict(mask=1.5)), ("mask DR1", dict(mask="dr1")),
                    ("bkg 3.5-5", dict(bkg=(3.5, 5.0))), ("bkg 5-7", dict(bkg=(5.0, 7.0))), ("rin 0.10", dict(rin=0.10)), ("rin 0.40", dict(rin=0.40)),
                    ("clump 1.2", dict(C=1.2)), ("clump 1.5", dict(C=1.5))]:
        S[lab] = one(lab, **kw)
    for lab, kT in ((("hostile f_nf(T) T 4", 4.0), ("hostile f_nf(T) T 2", 2.0)) if EMIS != "apec" else ()):
        S[lab] = one(lab, hostileT=True, kT=kT)
    if os.path.isdir(PROFC) and glob.glob(os.path.join(PROFC, "*.npz")):
        PC = load(PROFC); TC = {t: [n for n in T[t] if n in PC] for t in T}; r = {}
        for t in (1, 2, 3): it = prep_items(PC, TC[t]); r[t] = fit_set(it); r[t]["d_s2777"] = fixed_s(it)
        S["own centroid"] = r; P(f"  {'own centroid':24s} " + " | ".join(f"M{t} d {r[t]['d']:+.3f} +- {r[t]['d_sig']:.3f} s {r[t]['s']:.3f}" for t in (1, 2, 3)))
        off = np.array([float(PC[n]["off_kpc"]) for n in PC if not n.startswith("XCOP_")]); M3o = np.array([float(PC[n]["off_kpc"]) for n in TC[3]])
        J["centroid_offsets_kpc"] = dict(all_median=float(np.median(off)), all_p84=float(np.percentile(off, 84)), M3_median=float(np.median(M3o)), M3_p84=float(np.percentile(M3o, 84)))
        P(f"  own-centroid offsets: all median {np.median(off):.0f} kpc (84 % {np.percentile(off, 84):.0f}); M3 median {np.median(M3o):.0f} kpc (84 % {np.percentile(M3o, 84):.0f})")
    J["sweep"] = S
    if EMIS != "apec": D = one("DIAG no PSF (not graded)", psf=False); J["diag_no_psf"] = D
    # X-COP symmetry row, same sweep where it applies
    X = {}
    for lab, kw in [("central", {})] + FN + [("ARF x0.9", dict(arfn=0.9)), ("ARF x1.1", dict(arfn=1.1)),
                    ("N_H 1e20", dict(NH=1e20)), ("N_H 8e20", dict(NH=8e20)), ("mask 0", dict(mask=0.0)), ("mask 0.5", dict(mask=0.5)), ("mask 1.5", dict(mask=1.5)), ("mask DR1", dict(mask="dr1")),
                    ("bkg 3.5-5", dict(bkg=(3.5, 5.0))), ("bkg 5-7", dict(bkg=(5.0, 7.0)))] + ([("hostile f_nf(T)", dict(hostile=True))] if EMIS != "apec" else []) + [("T 4 keV (all)", dict(kTover=4.0))]:
        per, med = xcop_d(PR, **kw); X[lab] = dict(per=per, d_X=med)
        P(f"  X-COP {lab:18s} d_X {med:+.3f}  " + ", ".join(f"{c} {v['d']:+.3f} (kT {v['kT']:.1f}, {v['counts']:.0f} cts)" for c, v in per.items()))
    J["xcop"] = X
    # ---------------------------------------------------------- controls (RAW13b criteria section 2)
    k2 = prep_items(PR, RN); a2 = fit_set(k2, nboot=300)
    tot = np.array([it["L"] for it in k2]).sum(0); i = int(np.argmin(abs(SG - SREF))); lgrid = tot[i]
    zn = math.sqrt(max(0.0, 2 * (lgrid.max() - lgrid[0]))) if LG[np.argmax(lgrid)] > LG[0] else 0.0
    J["K2"] = dict(d=a2["d"], s=a2["s"], lg_best_at_s2777=float(LG[np.argmax(lgrid)]), Z_amp=zn, PASS=bool(zn < 3), n=len(k2))
    P(f"K2 null ({len(k2)} random positions): best lg f {LG[np.argmax(lgrid)]:+.3f} at s 2.777 (grid floor {LG[0]}), amplitude Z {zn:.2f}: {'PASS' if zn < 3 else 'FAIL'}")
    K1 = {}
    for st in (SREF, 2.0):
        R = []
        for sd in (7, 8, 9, 10, 11):
            it = prep_items(PR, RN, plant=1.0, rng=np.random.default_rng(sd), s_true=st); r = fit_set(it, nboot=300); R.append(r)
            P(f"  K1 slope plant s {st:.3f} seed {sd}: d {r['d']:+.3f} +- {r['d_sig']:.3f}, s {r['s']:.3f} +- {r['s_sig']:.3f}")
        ms, mss = float(np.median([r["s"] for r in R])), float(np.median([r["s_sig"] for r in R]))
        md, mds = float(np.median([r["d"] for r in R])), float(np.median([r["d_sig"] for r in R]))
        ok = abs(ms - st) <= mss and abs(md) <= max(0.03, 2 * mds)
        K1[f"slope s {st:.3f}"] = dict(s_true=st, s_med=ms, s_sig_med=mss, d_med=md, d_sig_med=mds, runs=[dict(d=r["d"], d_sig=r["d_sig"], s=r["s"], s_sig=r["s_sig"]) for r in R], PASS=bool(ok))
        P(f"K1 slope plant s {st:.3f}: median s {ms:.3f} (median sigma {mss:.3f}), median d {md:+.3f} (median sigma {mds:.3f}): {'PASS' if ok else 'FAIL'}")
    for lab, mut in (("level plant f 10^0.10", False), ("MUTATE level plant f 10^0.10", True)):
        it = prep_items(PR, RN, plant=10 ** 0.2, rng=np.random.default_rng(7), mut=mut); r = fit_set(it, nboot=300)
        ok = abs(r["d"] - 0.1) <= max(0.03, 2 * r["d_sig"])
        K1[lab] = dict(d=r["d"], d_sig=r["d_sig"], s=r["s"], s_sig=r["s_sig"], d_true=0.1, PASS=bool(ok))
        P(f"K1 {lab}: d {r['d']:+.3f} +- {r['d_sig']:.3f} (true +0.100), s {r['s']:.3f} +- {r['s_sig']:.3f}: {'PASS' if ok else 'FAIL'}")
    J["K1"] = K1; J["K1_PASS"] = bool(all(K1[k]["PASS"] for k in K1 if not k.startswith("MUTATE")))
    J["MUTATE_bites"] = bool(not K1["MUTATE level plant f 10^0.10"]["PASS"]); P(f"K1 overall: {'PASS' if J['K1_PASS'] else 'FAIL'}; MUTATE: {'BITES' if J['MUTATE_bites'] else 'DOES NOT BITE'}")
    json.dump(J, open(os.path.join(HERE, f"raw13b{SFX}_fit.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"raw13b{SFX}_fit.out"), "w").write("\n".join(OUT) + "\n")
if __name__ == "__main__":
    run_all()
