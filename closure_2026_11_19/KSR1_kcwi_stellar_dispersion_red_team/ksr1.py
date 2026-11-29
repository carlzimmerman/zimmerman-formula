#!/usr/bin/env python3
"""KSR1 (criteria FROZEN_CRITERIA.md + amendment K1, written before this script): red team of the KCWI stellar dispersions
behind DFJ1's exclusions of form B for DF2 and DF4. Imports DFJ1's code unchanged; replaces only the stellar terms.

    OMP_NUM_THREADS=1 python3 -I ksr1.py            -> ksr1.out, ksr1.json
    OMP_NUM_THREADS=1 python3 -I ksr1.py --ksmut    -> ksr1_MUTATE.out/.json (stellar map made model-independent; KS only)

kappa = 1/2 FITTED; not theory closed. Cold dark energy is a gravitating field component, never a particle."""
import importlib.util, json, math, os, sys, time
import numpy as np
from scipy.special import logsumexp

HERE = os.path.dirname(os.path.abspath(__file__))
DFJ = os.path.join(HERE, "..", "DFJ1_df2_df4_joint_tracer_likelihood", "dfj1.py")
spec = importlib.util.spec_from_file_location("dfj1", DFJ); d = importlib.util.module_from_spec(spec); spec.loader.exec_module(d)
KSMUT = "--ksmut" in sys.argv
TAG = "ksr1_MUTATE" if KSMUT else "ksr1"
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
T0 = time.time()
C_KMS = 299792.458

# ============================================================================ published inputs (FROZEN_CRITERIA.md section 0)
HARRIS = {"M3": (5.5, 0.3), "M13": (7.1, 0.4)}
BAUMGARDT = {"M3": 8.2, "M13": 8.9}                 # combined_table.txt column sig0 (km/s)
DF2_MEAS = {"M3": (5.8, 3.1, 4.1), "M13": (5.5, 2.5, 3.6)}   # sigma_meas relative to the template (Table 1)
DF2_LSF = 12.5                                     # km/s, mid-range of 14 (4800 A) and 11 (5300 A)
DF4_GAL = (9.67, 1.4, 0.9)                         # sigma_gal (line width incl. intrinsic stellar broadening)
DF4_B = (5.4, 2.0)                                 # assumed intrinsic broadening
DF4_LSF = 0.107 / 4265.0 * C_KMS                   # 7.52 km/s (sky-solar)
MUSE_C = (10.8, 3.2, 4.0); MUSE_INFL = (10.8, (21.0 - 10.8) / 1.96, 4.0)
# KOA science pointings of DF2 (RA, Dec of each 1200 s frame), _external_data/ksr1/koa_kcwi_df2_df4.csv
DF2_PTS = [(40.44454, -8.40333), (40.44458, -8.40361), (40.44458, -8.40361), (40.44463, -8.40300), (40.44537, -8.40319),
           (40.44567, -8.40428), (40.44575, -8.40242), (40.44625, -8.40372), (40.44633, -8.40339)]

# ============================================================================ forward model of the line-width likelihood (2b-FM)
def fm_curve(lo, hi, pix, Wt, x0, eplus, xg, nfor=20, seed=777):
    """median signed-root U(x) over nfor random line forests; data = Asimov at x0, model profiled over (const, amplitude).
    total Gaussian width of each line in km/s: sqrt(Wt^2 + x^2)."""
    lam = np.arange(lo, hi, pix); rng = np.random.default_rng(seed); Us = []
    for f in range(nfor):
        nl = rng.poisson(0.5 * (hi - lo)); lc = rng.uniform(lo, hi, nl); dep = rng.exponential(0.08, nl)
        def prof(x):
            W = math.sqrt(Wt * Wt + x * x); s = lc * W / C_KMS
            A = np.zeros_like(lam)
            for k in range(nl):
                j0, j1 = np.searchsorted(lam, [lc[k] - 6 * s[k], lc[k] + 6 * s[k]])
                A[j0:j1] += dep[k] * 0.25 / (math.sqrt(2 * math.pi) * s[k]) * np.exp(-0.5 * ((lam[j0:j1] - lc[k]) / s[k]) ** 2)
            return A
        y = 1.0 - prof(x0)
        def ss(x):
            A = prof(x); M = np.vstack([np.ones_like(A), -A]).T
            c, *_ = np.linalg.lstsq(M, y, rcond=None); r = y - M @ c
            return float(r @ r)
        S = np.array([ss(x) for x in xg]); scale = ss(x0 + eplus)
        D = S / scale; U = np.sign(xg - x0) * np.sqrt(np.maximum(D, 0)); Us.append(U)
    Us = np.array(Us)
    return np.median(Us, 0), Us

# ============================================================================ stellar terms as U maps
class Term:
    """ln L = -U^2/2 (gauss) or t3 form, with U = Umap(x_model) - U_obs; x_model = xfun(sigma_model, b); b nodes optional."""
    def __init__(s, name, xfun, Umap, noise="gauss", bnodes=None):
        s.name, s.xfun, s.Umap, s.noise = name, xfun, Umap, noise
        s.bnodes = bnodes if bnodes is not None else (np.array([0.0]), np.array([1.0]))
    def U(s, sm):                                      # (..., Nb)
        sm = np.asarray(sm, float)[..., None]; b = s.bnodes[0]
        if KSMUT and s.name.startswith("KCWI"): return np.zeros(sm.shape[:-1] + b.shape)
        return s.Umap(s.xfun(sm, b))
    def ll(s, sm, uobs=0.0):
        du = s.U(sm) - np.asarray(uobs)[..., None]
        l = -0.5 * du ** 2 if s.noise == "gauss" else -2.0 * np.log1p(du ** 2 / 3.0)
        return logsumexp(l + np.log(s.bnodes[1]), axis=-1)
    def sample(s, sm, rng, n):
        k = rng.choice(len(s.bnodes[0]), size=n, p=s.bnodes[1])
        z = rng.standard_normal(n) if s.noise == "gauss" else rng.standard_t(3, n)
        return s.U(np.full(n, sm))[np.arange(n), k] + z

def split_map(x0, ep, em):
    return lambda x: np.where(x > x0, (x - x0) / ep, (x - x0) / em)
def grid_map(xg, Ug):
    sl_hi = (Ug[-1] - Ug[-2]) / (xg[-1] - xg[-2])
    return lambda x: np.where(x > xg[-1], Ug[-1] + sl_hi * (x - xg[-1]), np.interp(x, xg, Ug))
def bnodes_trunc(mu, sd, n=21):
    z = np.linspace(-4, 4, n); b = mu + sd * z; w = np.exp(-0.5 * z * z) * (b >= 0); return b, w / w.sum()

# ============================================================================ model sigmas with arbitrary apertures
def aperture_fp(g, nu_r, beta, boxes):
    """luminosity-weighted sigma summed over a list of boxes (cx, cy, wx, wy) in kpc (each frame equal weight)."""
    Re_any = max(abs(b[0]) + b[2] for b in boxes)
    Rt = np.geomspace(1e-3, 3 * Re_any + 5, 120); I, S = d.jeans(g, nu_r, beta, Rt); num = den = 0.0
    for cx, cy, wx, wy in boxes:
        xs = np.linspace(cx - wx / 2, cx + wx / 2, 61); ys = np.linspace(cy - wy / 2, cy + wy / 2, 61)
        X, Y = np.meshgrid(xs, ys); R = np.maximum(np.hypot(X, Y).ravel(), Rt[0])
        num += np.sum(np.interp(np.log(R), np.log(Rt), I)); den += np.sum(np.interp(np.log(R), np.log(Rt), S))
    return math.sqrt(num / den)

def model_sigmas(gal, tracers, stars, model, a0_si, D, ups, beta, fgc):
    """stars: list of (Term, aperture) with aperture ('box', wx", wy"), ('circR',), ('fp', orientation)."""
    sig2, _ = d.model_sigmas(gal, tracers, [], model, a0_si, D, ups, beta, fgc)
    Re, Ms, dh = d.gal_struct(gal, D, ups); prof = d.PROF[gal]; g = d.field(model, prof, Re, Ms, a0_si, dh)
    kpc_as = D * 1000 * d.ARCSEC; nu_s = d.interp_loglog(d.RG / Re, d.XU, prof["nu"]); sap = []
    for term, ap in stars:
        if ap[0] == "box": s_ = d.aperture_sig(g, nu_s, beta, ("box", ap[1] * kpc_as, ap[2] * kpc_as), Re)
        elif ap[0] == "circR": s_ = d.aperture_sig(g, nu_s, beta, ("circ", Re), Re)
        else:
            cen = d.GAL[gal]["cen"]; wx, wy = (20.4, 16.5) if ap[1] == "A" else (16.5, 20.4); boxes = []
            for ra, de in DF2_PTS:
                dx = (ra - cen[0]) * math.cos(math.radians(cen[1])) * 3600; dy = (de - cen[1]) * 3600
                boxes.append((dx * kpc_as, dy * kpc_as, wx * kpc_as, wy * kpc_as))
            s_ = aperture_fp(g, nu_s, beta, boxes)
        sap.append((s_, term))
    return sig2, sap

def star_ll(sap, lam=1.0, obs=None):
    tot = 0.0
    for k, (sm, term) in enumerate(sap):
        tot = tot + term.ll(lam * sm, 0.0 if obs is None else obs[..., k])
    return tot

def marginal(gal, tracers, stars, pk, LWMT, model, a0_si, cfg, Dfix=None):
    D0, sD = d.GAL[gal]["D"]
    nodes = [(Dfix, 1.0)] if Dfix is not None else [(D0 + z * sD, w) for z, w in zip(d.GH_Z, d.GH_W)]
    th = np.array([t["th"] for t in tracers]); vcen = pk["vcen"]; lml = []
    for D, w in nodes:
        sig2, sap = model_sigmas(gal, tracers, stars, model, a0_si, D, cfg["ups"], cfg["beta"], cfg["fgc"])
        dl = d.disc_ll(pk, LWMT, th, sig2, cfg["fint"], cfg["intm"], d.VS, d.VROT, d.TH0, vcen) + star_ll(sap)
        lml.append(math.log(w) + logsumexp(dl) - math.log(dl.size))
    return float(logsumexp(lml))

def T_stat(LW, M, T2, sig2, sap, obs_star, fint, intm, vref, vcen):
    LAMS, VSP = d.LAMS, d.VSP; Nm = LW.shape[0]; tot = np.zeros((Nm, len(LAMS)))
    if LW.shape[1] > 0:
        var = (LAMS[:, None] ** 2) * sig2[None, :]; mu = vcen[:, None] + VSP[None, :]
        lm = logsumexp(LW[:, None, None] + d.lnN(M[:, None, None], mu[:, None, :, None, None], var[None, :, None, :, None] + T2[:, None, None]), axis=-1)
        if fint > 0:
            if intm == "group": li = logsumexp(LW + d.lnN(M, d.V_GRP - vref, d.S_GRP ** 2 + T2), axis=-1)
            else: li = logsumexp(LW, axis=-1) - math.log(600.0)
            lm = np.logaddexp(math.log(1 - fint) + lm, math.log(fint) + li[:, None, None, :])
        tot = tot + lm.sum(-1).max(-1)
    for k, (sm, term) in enumerate(sap):
        tot = tot + term.ll(LAMS[None, :] * sm, obs_star[:, k][:, None])
    return 2 * (tot.max(-1) - tot[:, -1])

def p_value(gal, tracers, stars, pk, model, a0_si, cfg, nmock, seed, chunk=40):
    D0 = cfg.get("Dfix") or d.GAL[gal]["D"][0]
    sig2, sap = model_sigmas(gal, tracers, stars, model, a0_si, D0, cfg["ups"], cfg["beta"], cfg["fgc"])
    LW, M, T2 = d.patterns(pk["X"], pk["E"], pk["DL"], pk["V"], pk["s"], pk["fb"], pk["sbad"])
    obs0 = np.zeros((1, len(sap))); vcen0 = np.array([pk["vcen"]])
    Tobs = float(T_stat(LW[None], M[None], T2[None], sig2, sap, obs0, cfg["fint"], cfg["intm"], pk["vref"], vcen0)[0])
    if len(tracers):
        lmv = logsumexp(LW[None] + d.lnN(M[None], (pk["vcen"] + d.VSP)[:, None, None], sig2[None, :, None] + T2[None]), axis=-1).sum(-1)
        vsys = pk["vcen"] + d.VSP[int(np.argmax(lmv))]
    else: vsys = pk["vcen"]
    rng = np.random.default_rng(seed); Ts = []
    for c0 in range(0, nmock, chunk):
        n = min(chunk, nmock - c0)
        Xm, _ = d.simulate(rng, n, tracers, pk, sig2, [], cfg["fint"], cfg["intm"], vsys)
        so = np.stack([term.sample(sm, rng, n) for sm, term in sap], -1) if sap else np.zeros((n, 0))
        if len(tracers):
            LWm, Mm, T2m = d.patterns(Xm, pk["E"], pk["DL"], pk["V"], pk["s"], pk["fb"], pk["sbad"])
            vc = np.round(np.nanmean(np.where(pk["V"][None], Xm - pk["DL"][None], np.nan), axis=(1, 2)))
        else:
            LWm = Mm = T2m = np.zeros((n, 0, 1)); vc = np.zeros(n)
        Ts.append(T_stat(LWm, Mm, np.asarray(T2m), sig2, sap, so, cfg["fint"], cfg["intm"], pk["vref"], vc))
    Ts = np.concatenate(Ts); k = int(np.sum(Ts >= Tobs - 1e-9))
    from scipy.stats import chi2
    return dict(T_obs=Tobs, p=k / nmock, n_exceed=k, nmock=nmock, p_asym=0.5 * float(chi2.sf(Tobs, 1)) if Tobs > 0 else 1.0,
                sigma_ap=[round(x[0], 2) for x in sap])

def evaluate(gal, setname, stars, cfg, INST, nmock, seed, footings=("canonical", "alt")):
    tr, _, pk, LWMT = d.make_pack(gal, setname, dict(cfg, set=setname), INST)
    lN = marginal(gal, tr, stars, pk, LWMT, "N", None, cfg, cfg["Dfix"]); out = dict(n_tracers=len(tr))
    for foot in footings:
        a0s = d.A0[foot]; lB = marginal(gal, tr, stars, pk, LWMT, "B", a0s, cfg, cfg["Dfix"])
        pv = p_value(gal, tr, stars, pk, "B", a0s, cfg, nmock, seed) if nmock else dict(p=float("nan"), n_exceed=0, nmock=0, p_asym=float("nan"), sigma_ap=[])
        lr = math.exp(lB - lN); pB = pv["p"] if pv["n_exceed"] > 0 else 0.999 / max(nmock, 1)
        out[foot] = dict(lnLR=lB - lN, LR=lr, p_B=pv["p"], n_exceed=pv["n_exceed"], nmock=nmock, p_asym=pv["p_asym"],
                         word=d.word(lr, pB) if nmock else "-", sigma_ap=pv["sigma_ap"])
    return out

# ============================================================================ build the variants
def build_terms():
    T = {}
    # ---- DF2 KCWI
    T["DF2", "P0"] = Term("KCWI-P0", lambda s, b: s, split_map(8.5, 2.3, 3.1))
    xg = np.linspace(0, 60, 241); FM = {}
    for t in ("M3", "M13"):
        m, ep, em = DF2_MEAS[t]; sh = HARRIS[t][0]; sb = BAUMGARDT[t]
        T["DF2", f"a_{t}"] = Term(f"KCWI-a-{t}", (lambda sh: lambda s, b: np.sqrt(np.maximum(s * s - sh * sh, 0)))(sh), split_map(m, ep, em))
        Um, Us = fm_curve(4830, 5235, 0.1, math.hypot(DF2_LSF, sb), m, ep, xg); FM["DF2", t] = (xg, Um, Us)
        for lab, dl2 in (("b", 0.0), ("c10", DF2_LSF ** 2 * (1 - 0.9 ** 2)), ("c20", DF2_LSF ** 2 * (1 - 0.8 ** 2)), ("e_LSF0", DF2_LSF ** 2)):
            xf = (lambda sb, dl2: lambda s, b: np.sqrt(np.maximum(s * s - sb * sb - dl2, 0)))(sb, dl2)
            T["DF2", f"{lab}_{t}"] = Term(f"KCWI-{lab}-{t}", xf, grid_map(xg, Um))
        T["DF2", f"e_t3_{t}"] = Term(f"KCWI-t3-{t}", (lambda sb: lambda s, b: np.sqrt(np.maximum(s * s - sb * sb, 0)))(sb), grid_map(xg, Um), noise="t3")
        T["DF2", f"swing_{t}"] = Term(f"KCWI-swing-{t}", (lambda sb: lambda s, b: np.sqrt(np.maximum(s * s - sb * sb - DF2_LSF ** 2 * 0.36, 0)))(sb), grid_map(xg, Um), noise="t3")
    T["DF2", "MUSE_c"] = Term("MUSE", lambda s, b: s, split_map(*MUSE_C)); T["DF2", "MUSE_i"] = Term("MUSE", lambda s, b: s, split_map(*MUSE_INFL))
    # ---- DF4 KCWI
    T["DF4", "P0"] = Term("KCWI-P0", lambda s, b: s, split_map(8.0, 2.3, 1.9))
    bn = bnodes_trunc(*DF4_B)
    T["DF4", "a"] = Term("KCWI-a", lambda s, b: np.sqrt(s * s + b * b), split_map(*DF4_GAL), bnodes=bn)
    Um, Us = fm_curve(4130, 4400, 0.05, DF4_LSF, DF4_GAL[0], DF4_GAL[1], xg); FM["DF4"] = (xg, Um, Us)
    for lab, f in (("b", 1.0), ("c10", 0.9), ("c20", 0.8), ("e_LSF30", 0.7)):
        dl2 = DF4_LSF ** 2 * (1 - f * f)
        T["DF4", lab] = Term(f"KCWI-{lab}", (lambda dl2: lambda s, b: np.sqrt(np.maximum(s * s - dl2, 0)))(dl2), grid_map(xg, Um))
    T["DF4", "e_t3"] = Term("KCWI-t3", lambda s, b: s, grid_map(xg, Um), noise="t3")
    T["DF4", "e_b54"] = Term("KCWI-b54", lambda s, b: np.sqrt(s * s + b * b), grid_map(xg, Um), bnodes=bn)
    T["DF4", "swing"] = Term("KCWI-swing", (lambda dl2: lambda s, b: np.sqrt(np.maximum(s * s - dl2, 0)))(DF4_LSF ** 2 * 0.36), grid_map(xg, Um), noise="t3")
    return T, FM

KS_WORD = {"FORM B EXCLUDED": "EXCLUSION STANDS", "FORM B DISFAVOURED": "WEAKENS TO DISFAVOURED", "NO VERDICT": "NO VERDICT"}
RANK = {"FORM B EXCLUDED": 0, "FORM B DISFAVOURED": 1, "NO VERDICT": 2}

def main():
    RES = dict(criteria="FROZEN_CRITERIA.md + K1", mode=TAG)
    P(f"KSR1 {TAG}: red team of the KCWI stellar dispersions (DF2, DF4). kappa = 1/2 FITTED; not theory closed.")
    d.RG = np.geomspace(1e-4, 3000.0, 1600); d.PROF["DF2"] = d.sersic_unit(0.6); d.PROF["DF4"] = d.sersic_unit(0.79)
    tr, _ = d.tracer_set("DF2", "S4"); pk = d.pack(tr, 1795.0, {}, 1.0, 0.05)
    dK, dF, s, s_raw = d.fit_instruments(pk["X"][None], pk["E"], pk["V"], pk["insts"], 0.05)
    INST = dict(dK=float(dK[0]), dF=float(dF[0]), s=max(1.0, float(s_raw[0]) / d.SBIAS))
    P(f"  instruments (DFJ1 procedure): dK {INST['dK']:+.1f} dF {INST['dF']:+.1f} s {INST['s']:.2f}")
    T, FM = build_terms(); P(f"  forward-model curves built ({time.time() - T0:.0f} s)")
    cfg = dict(d.CENTRAL); BOXK = {"DF2": ("box", 20.4, 16.5), "DF4": ("box", 12.25, 20.4)}
    ok = True
    # ---------------- section 1 ceiling and section 3 apertures / profiles
    P("\n================ ceiling (LSF -> 0) and form B apertures")
    for gal in ("DF2", "DF4"):
        D0 = d.GAL[gal]["D"][0]; Re, Ms, dh = d.gal_struct(gal, D0, 2.0); prof = d.PROF[gal]
        for foot in ("canonical", "alt"):
            g = d.field("B", prof, Re, Ms, d.A0[foot], dh); nu = d.interp_loglog(d.RG / Re, d.XU, prof["nu"])
            row = []
            for beta in (-0.5, 0.0, 0.5):
                kpc_as = D0 * 1000 * d.ARCSEC; ap = BOXK[gal]
                sa = d.aperture_sig(g, nu, beta, ("box", ap[1] * kpc_as, ap[2] * kpc_as), Re)
                I, S = d.jeans(g, nu, beta, np.array([0.1, 0.25, 0.5, 1.0]) * Re)
                row.append((beta, round(sa, 2), np.sqrt(I / S).round(1).tolist()))
            P(f"  {gal} {foot}: form B KCWI-box sigma by beta (sigma at 0.1/0.25/0.5/1 R_e): " + "; ".join(f"beta {b:+.1f}: {a} {pr}" for b, a, pr in row))
            RES.setdefault("apertures", {})[f"{gal}_{foot}"] = row
            if gal == "DF2":
                for o in ("A", "B"):
                    _, sap = model_sigmas(gal, [], [(None, ("fp", o))], "B", d.A0[foot], D0, 2.0, 0.0, 1.5)
                    P(f"    DF2 {foot} footprint of the 9 KOA science frames, orientation {o}: {sap[0][0]:.2f}")
    for t in ("M3", "M13"):
        m, ep, em = DF2_MEAS[t]; sb = BAUMGARDT[t]
        P(f"  DF2 ceiling {t}: sigma_meas upper 1s {m + ep:.1f}, 2s {m + 2 * ep:.1f}; LSF_gal->0: sigma_stars <= "
          f"{math.sqrt((m + ep) ** 2 + sb ** 2 + DF2_LSF ** 2):.1f} (1s) / {math.sqrt((m + 2 * ep) ** 2 + sb ** 2 + DF2_LSF ** 2):.1f} (2s)")
    W = math.hypot(DF4_LSF, DF4_GAL[0]); Wu = math.hypot(DF4_LSF, DF4_GAL[0] + DF4_GAL[1]); Wu2 = math.hypot(DF4_LSF, DF4_GAL[0] + 2 * DF4_GAL[1])
    P(f"  DF4 ceiling: observed total width W {W:.2f} km/s (upper 1s {Wu:.2f}, 2s {Wu2:.2f}); LSF->0 and b=0 gives sigma_stars <= W")
    for key, (xg, Um, Us) in FM.items():
        lab = key if isinstance(key, str) else "_".join(key)
        x0 = DF2_MEAS[key[1]][0] if key != "DF4" else DF4_GAL[0]; em = DF2_MEAS[key[1]][2] if key != "DF4" else DF4_GAL[2]
        lo1 = np.interp(-1.0, Um, xg) if Um[0] < -1 else 0.0
        P(f"  FM {lab}: U at x0+e+ {np.interp(x0 + (DF2_MEAS[key[1]][1] if key != 'DF4' else DF4_GAL[1]), xg, Um):.2f}; "
          f"FM lower 1s end {lo1:.2f} (published {x0 - em:.2f}); U at x=15/20/25: {np.interp(15, xg, Um):.1f}/{np.interp(20, xg, Um):.1f}/{np.interp(25, xg, Um):.1f}"
          f" (forest spread at 20: {np.percentile(np.interp(20, xg, Us.T.T[0]) if False else [np.interp(20, xg, u) for u in Us], [16, 84]).round(1).tolist()}); monotone {bool(np.all(np.diff(Um) > -1e-9))}")
        ok &= bool(np.all(np.diff(Um) > -1e-9)); RES.setdefault("FM", {})[lab] = dict(x=xg.tolist(), U=Um.tolist())
    # ---------------- KS tests
    P("\n================ known-answer tests")
    for gal, stars in (("DF2", [(T["DF2", "P0"], BOXK["DF2"]), (T["DF2", "MUSE_c"], ("circR",))]), ("DF4", [(T["DF4", "P0"], BOXK["DF4"])])):
        o = evaluate(gal, "S0", stars, cfg, INST, 0, 0)
        ref = {"DF2": (-26.06, -29.83), "DF4": (-15.21, -17.05)}[gal]
        dd = max(abs(o["canonical"]["lnLR"] - ref[0]), abs(o["alt"]["lnLR"] - ref[1])); k1 = dd < 0.02
        if not KSMUT: ok &= k1
        P(f"  [{'PASS' if k1 else 'FAIL'}] KS1 {gal}: P0 ln LR {o['canonical']['lnLR']:+.3f} / {o['alt']['lnLR']:+.3f} vs DFJ1 {ref} (max |d| {dd:.3f}, line 0.02)")
        RES.setdefault("KS", {})[f"KS1_{gal}"] = dict(lnLR=[o["canonical"]["lnLR"], o["alt"]["lnLR"]], ok=k1)
    k2 = True; msg = []
    for t, (med, up) in (("M3", (7.9, 10.4)), ("M13", (9.0, 11.0))):
        m, ep, em = DF2_MEAS[t]; sh = HARRIS[t][0]
        a_med, a_up = math.hypot(m, sh), math.hypot(m + ep, sh); k2 &= abs(a_med - med) <= 0.3 and abs(a_up - up) <= 0.4
        msg.append(f"{t} median {a_med:.2f} (paper {med}), upper {a_up:.2f} (paper {up})")
    d4 = math.sqrt(DF4_GAL[0] ** 2 - DF4_B[0] ** 2); k2 &= abs(d4 - 8.0) <= 0.1; msg.append(f"DF4 {d4:.2f} (paper 8.0)")
    ok &= k2; P(f"  [{'PASS' if k2 else 'FAIL'}] KS2: " + "; ".join(msg))
    if KSMUT:
        o6 = evaluate("DF2", "S6", [(T["DF2", "b_M3"], BOXK["DF2"])], cfg, INST, 0, 0); o2 = evaluate("DF4", "S2", [(T["DF4", "b"], BOXK["DF4"])], cfg, INST, 0, 0)
        bite_ok = abs(o6["canonical"]["lnLR"]) < 1e-9 and abs(o2["canonical"]["lnLR"]) < 1e-9
        P(f"  MUTATION: stars-only ln LR DF2 {o6['canonical']['lnLR']:.2e}, DF4 {o2['canonical']['lnLR']:.2e} (must be 0); "
          f"KS1 central moved (bites) -> {bite_ok and not all(v['ok'] for v in RES['KS'].values() if 'ok' in v)}")
        RES["mutation_ok"] = bool(bite_ok); dump(RES); return
    P(f"  KS all pass: {ok}")
    if not ok:
        P("STOPPED AT KS"); dump(RES); return
    # ---------------- variants
    P("\n================ REAL DATA: S0 with replaced stellar terms (DFJ1 discrete tracers and central nuisances)")
    W_ = {}
    for gal in ("DF2", "DF4"):
        P(f"\n---------------- {gal}")
        V = {}
        def run(lab, stars, nm, c=None, primary=False, reported=False):
            o = evaluate(gal, "S0", stars, c or cfg, INST, nm, 4242 + len(V)); o["primary"] = primary; o["reported"] = reported; V[lab] = o
            P(f"  {'(reported) ' if reported else ''}{lab:16s} " + " | ".join(f"{f}: LR {o[f]['LR']:.2e} p_B {o[f]['p_B']:.4f}{'(<1/N)' if o[f]['n_exceed'] == 0 else ''} "
                                                      f"{o[f]['word']} ap {o[f]['sigma_ap']}" for f in ("canonical", "alt")))
        if gal == "DF2":
            mc, mi = (T["DF2", "MUSE_c"], ("circR",)), (T["DF2", "MUSE_i"], ("circR",))
            run("P0", [(T["DF2", "P0"], BOXK["DF2"]), mc], 0)
            for t in ("M3", "M13"):
                run(f"a_{t}", [(T["DF2", f"a_{t}"], BOXK["DF2"]), mc], 2000, primary=True)
                for lab in ("b", "c10", "c20"): run(f"{lab}_{t}", [(T["DF2", f"{lab}_{t}"], BOXK["DF2"]), mi], 2000, primary=True)
                run(f"e_t3_{t}", [(T["DF2", f"e_t3_{t}"], BOXK["DF2"]), mi], 1000)
                run(f"e_LSF0_{t}", [(T["DF2", f"e_LSF0_{t}"], BOXK["DF2"]), mi], 1000)
                run(f"e_noMUSE_{t}", [(T["DF2", f"b_{t}"], BOXK["DF2"])], 1000)
                for o_ in ("A", "B"): run(f"e_fp{o_}_{t}", [(T["DF2", f"b_{t}"], ("fp", o_)), mi], 1000)
                run(f"swing_{t}", [(T["DF2", f"swing_{t}"], BOXK["DF2"])], 1000, c=dict(cfg, ups=1.2, beta=-0.5), reported=True)
        else:
            k = BOXK["DF4"]
            run("P0", [(T["DF4", "P0"], k)], 0)
            for lab in ("a", "b", "c10", "c20"): run(lab, [(T["DF4", lab], k)], 2000, primary=True)
            for lab in ("e_t3", "e_LSF30", "e_b54"): run(lab, [(T["DF4", lab], k)], 1000)
            run("swing", [(T["DF4", "swing"], k)], 1000, c=dict(cfg, ups=1.2, beta=-0.5), reported=True)
        G = dict(variants=V)
        for foot in ("canonical", "alt"):
            # primary families: DF2 per template, take the more form-B-favourable of M3 / M13 per variant
            fams = ["a", "b", "c10", "c20"]; worst = []
            for f_ in fams:
                cands = [V[k_] for k_ in V if V[k_]["primary"] and (k_ == f_ or k_.startswith(f_ + "_"))]
                best = max(cands, key=lambda o: (RANK[o[foot]["word"]], o[foot]["lnLR"])); worst.append((f_, best[foot]["word"], best[foot]["LR"]))
            pw = max(RANK[w] for _, w, _ in worst)
            w0 = KS_WORD[[k_ for k_, v in RANK.items() if v == pw][0]]
            sec = [k_ for k_, o in V.items() if k_.startswith("e_") and KS_WORD[o[foot]["word"]] != w0]
            word = w0 + (", FRAGILE" if sec else "")
            G[f"word_{foot}"] = word; G[f"primary_{foot}"] = worst; G[f"fragile_edges_{foot}"] = sec
            P(f"  WORD [{foot}]: {word}  primary (most favourable per family): " + "; ".join(f"{f_} {w} LR {lr:.1e}" for f_, w, lr in worst)
              + (f"; changes at {', '.join(sec)}" if sec else ""))
        W_[gal] = G; P(f"  ({time.time() - T0:.0f} s)")
    RES["real"] = W_; dump(RES)

def dump(RES):
    def cv(x):
        if isinstance(x, (np.floating, np.integer)): return x.item()
        if isinstance(x, np.ndarray): return x.tolist()
        return str(x)
    json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=cv)
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")

if __name__ == "__main__":
    main()
