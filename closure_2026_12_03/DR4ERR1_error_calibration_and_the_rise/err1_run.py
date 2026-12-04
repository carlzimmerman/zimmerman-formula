#!/usr/bin/env python3
"""DR4ERR1: are the DR4 astrometric errors understated, and does that carry the far sample's rise?
(criteria FROZEN_CRITERIA.md, committed alone first as 334f54b2b3)

POST HOC, not blind, information only, no weight for any registered label.  Samples U and V read through ASX1's load_sample
(imported unchanged, via DR4ZX1's zx1_run); Q strata, pools and R0 by DR4ZX1's functions (imported unchanged); Newton skies by
DR4SX1's machinery with one lane copy of mock_x / conditioned_sky that scales each star's noise vector per star.
No network.  kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.  No line here says data confirm, support or
rule out a theory.
  caffeinate -i nice -n 17 python3 -I -B err1_run.py
"""
import sys
sys.dont_write_bytecode = True
import csv, json, math, os, time, warnings
import numpy as np
warnings.filterwarnings("ignore", category=RuntimeWarning)
from scipy.optimize import minimize_scalar, minimize  # noqa: E402
from scipy.special import erf  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03", "DR4ZX1_rise_versus_contamination_level"))
import zx1_run as Z  # noqa: E402  (imports asx1_run -> sx1_run -> cs1_mocks: socket guard and pipeline hash checks)
sys.path.pop(0)
from astropy.table import Table  # noqa: E402
A = Z.A; SX = A.SX; nz = SX.nz; wbp = A.wbp

INP = os.path.join(ROOT, "_external_data", "dr4zx1_inputs")
TAGS = ["U", "V"]
R_SKY, NB, NQ = 64, Z.NB, Z.NQ
SEED_SKY = A.SEED_SKY
SEED_BOOTF, SEED_TE = 20261260000, 20261250000
NTW = 10
F_SCAN = [1.0, 1.25, 1.5, 1.75, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0]
HDR = "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing. POST HOC, information only."
REL = lambda p: os.path.relpath(p, ROOT)
lines = []


def P(s=""):
    print(s, flush=True); lines.append(s)


# ---------------------------------------------------------------- Q1 estimators
def T_of(p1, p2, e1, e2, th):
    sig = np.hypot(e1, e2)
    sd = np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2)
    Zc = np.where(th < 4, 6.0, 3.0)
    Td = np.minimum(4 * sd, 8.0) * p1 * p2 / 1000.0 / sig
    return np.minimum(Zc, Td)


def nll_s(s, z, T):
    """truncated-Gaussian negative log-likelihood with per-pair width s (array or scalar)."""
    return float(np.sum(np.log(s) + z ** 2 / (2 * s ** 2) + np.log(erf(T / (s * math.sqrt(2))))))


def fit_M1(z, T):
    r = minimize_scalar(lambda f: nll_s(f, z, T), bounds=(0.3, 10.0), method="bounded", options=dict(xatol=1e-7))
    f = float(r.x); h = 1e-3 * f
    d2 = (nll_s(f + h, z, T) - 2 * nll_s(f, z, T) + nll_s(f - h, z, T)) / h ** 2
    return f, float(1 / math.sqrt(d2)) if d2 > 0 else float("nan")


def fit_M1_boot(z, T, seed, nb=200):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(nb):
        i = rng.integers(0, len(z), len(z))
        out.append(minimize_scalar(lambda f: nll_s(f, z[i], T[i]), bounds=(0.3, 10.0), method="bounded", options=dict(xatol=1e-6)).x)
    return float(np.std(out, ddof=1))


def fit_M2(z, T):
    def nll(par):
        fc, r, eps = par
        ft = fc * r
        a = (1 - eps) * np.exp(-z ** 2 / (2 * fc ** 2)) / (fc * erf(T / (fc * math.sqrt(2))))
        b = eps * np.exp(-z ** 2 / (2 * ft ** 2)) / (ft * erf(T / (ft * math.sqrt(2))))
        return float(-np.sum(np.log(a + b)))
    best = None
    for x0 in ([1.0, 2.0, 0.05], [1.0, 4.0, 0.02], [0.9, 1.5, 0.2], [1.05, 8.0, 0.01]):
        r = minimize(nll, x0, method="L-BFGS-B", bounds=[(0.3, 5.0), (1.0, 20.0), (0.0, 0.5)])
        if best is None or r.fun < best.fun:
            best = r
    fc, rr, eps = best.x
    ft = fc * rr
    return dict(f_core=float(fc), eps=float(eps), f_tail=float(ft), f_eff=float(math.sqrt((1 - eps) * fc ** 2 + eps * ft ** 2)),
                dlnL_vs_M1=float(nll_s(fit_M1(z, T)[0], z, T) - best.fun))


def fit_M3(z, T, e1, e2, k1, k2, nk=5):
    w1, w2 = e1 ** 2 / (e1 ** 2 + e2 ** 2), e2 ** 2 / (e1 ** 2 + e2 ** 2)

    def nll(f):
        s = np.sqrt(f[k1] ** 2 * w1 + f[k2] ** 2 * w2)
        return nll_s(s, z, T)
    r = minimize(nll, np.ones(nk), method="L-BFGS-B", bounds=[(0.3, 10.0)] * nk)
    f = r.x
    h = 1e-3
    H = np.zeros((nk, nk))
    for a in range(nk):
        for b in range(a, nk):
            def ev(da, db):
                g = f.copy(); g[a] += da; g[b] += db
                return nll(g)
            H[a, b] = H[b, a] = (ev(h, h) - ev(h, -h) - ev(-h, h) + ev(-h, -h)) / (4 * h * h)
    cov = np.linalg.inv(H)
    return f, np.sqrt(np.diag(cov)), cov


def robust(z):
    return float(1.4826 * np.median(np.abs(z - np.median(z)))), float(np.mean(np.abs(z) < 1))


# ---------------------------------------------------------------- the lane's mock (DR4SX1 mock_x with per-star noise scale)
def mock_xf(c, star, L1, L2, oi, pool, z1, z2, persp=None):
    G, MSUN, KAU = SX.G, SX.MSUN, SX.KAU
    s, d = c["sep_kAU"], c["d_pc"]
    Mt_true = c["M1_msun"] * 1 + c["M2_msun"] * 1
    vscale = np.sqrt(G * Mt_true * MSUN / (s * KAU)) / 1e3
    th_pa = np.radians(c["pa_deg"])
    rot = np.arctan2(np.cos(th_pa), np.sin(th_pa)) - pool["phi"][oi]
    vx, vy = pool["vx"][oi], pool["vy"][oi]
    bst = 1.0
    vE = (vx * np.cos(rot) - vy * np.sin(rot)) * vscale * bst
    vN = (vx * np.sin(rot) + vy * np.cos(rot)) * vscale * bst
    dmuE, dmuN = -vE / (4.74047 * d / 1000), -vN / (4.74047 * d / 1000)
    D1 = np.stack([star["fplx1"], star["fpm1"], star["fpm1"]], 1)
    D2 = np.stack([star["fplx2"], star["fpm2"], star["fpm2"]], 1)
    n1 = np.einsum("nij,nj->ni", L1, z1) * D1
    n2 = np.einsum("nij,nj->ni", L2, z2) * D2
    p = 1000.0 / d
    p1, p2 = p + n1[:, 0], p + n2[:, 0]
    if persp is not None:
        zpc = pool["zl"][oi] * (s / pool["u"][oi]) * 1e3 / 206264.806
        d1t, d2t = d - zpc / 2, d + zpc / 2
        p1, p2 = 1000.0 / d1t + n1[:, 0], 1000.0 / d2t + n2[:, 0]
        mE, mN, rv = persp
        thr = (s * 1e3 / 206264.806) / d
        dmuE = dmuE + mE * (d / d1t - d / d2t) + rv * thr * np.sin(th_pa) / (4.74047 * d / 1000)
        dmuN = dmuN + mN * (d / d1t - d / d2t) + rv * thr * np.cos(th_pa) / (4.74047 * d / 1000)
    dE = dmuE + n1[:, 1] - n2[:, 1]
    dN = dmuN + n1[:, 2] - n2[:, 2]
    dist = 0.5 * (1000 / p1 + 1000 / p2)
    th = s * 1e3 / d
    sep_au = 1000 / p1 * th
    M1 = wbp.mass_of_MG(star["phot_g_mean_mag1"] - 5 * np.log10(dist / 10))
    M2 = wbp.mass_of_MG(star["phot_g_mean_mag2"] - 5 * np.log10(dist / 10))
    vperp = 4.74047 * np.hypot(dE, dN) * dist / 1000
    sk = sep_au / 1e3
    Mt = M1 + M2
    vt = vperp * 1e3 / np.sqrt(G * Mt * MSUN / (sk * KAU))
    gN = G * Mt * MSUN / (sk * KAU) ** 2
    return dict(sk=sk, vt=vt, gN=gN, p1=p1, p2=p2, dE=dE, dN=dN, dist=dist, sep_au=sep_au, Mt=Mt, th=th)


def cond_sky_f(base, srng):
    """DR4SX1 conditioned_sky for H0 (thermal, perspective on, no boost), line for line, with mock_xf; returns the final mock."""
    GL = SX.GL
    c, star, L1, L2, n = GL["c"], GL["star"], GL["L1"], GL["L2"], GL["n"]
    pool = GL["pool_thermal"]
    oi = base["oi_thermal"].copy()
    z1, z2, zv, cu, cx = (base[k].copy() for k in ("z1", "z2", "zv", "cu", "cx"))
    has_rv, vr_meas = GL["has_rv"], GL["vr_meas"]

    def persp_of(idx, zv_):
        vr_mod = SX.CM.systemic_draw(c["l_gal"][idx], c["b_gal"][idx], c["d_pc"][idx], zv_)[2]
        return (star["pmra1"][idx], star["pmdec1"][idx], np.where(has_rv[idx], vr_meas[idx], vr_mod))
    todo = np.arange(n)
    for it in range(SX.SEL_ITERS):
        cs, ss = SX.sub(c, todo, n), SX.sub(star, todo, n)
        o = mock_xf(cs, ss, L1[todo], L2[todo], oi[todo], pool, z1[todo], z2[todo], persp=persp_of(todo, zv[todo]))
        ok = SX.cut_ok(o, ss)
        todo = todo[~ok]
        if len(todo) == 0:
            break
        oi[todo] = SX.draw_orbits_x(pool, c["sep_kAU"][todo], srng)
        z1[todo] = srng.standard_normal((len(todo), 3)); z2[todo] = srng.standard_normal((len(todo), 3))
        zv[todo] = srng.standard_normal((len(todo), 3)); cu[todo] = srng.random(len(todo)); cx[todo] = srng.standard_normal((len(todo), 2))
    allx = np.arange(n)
    o = mock_xf(c, star, L1, L2, oi, pool, z1, z2, persp=persp_of(allx, zv))
    o["unresolved"] = todo
    return o


# ---------------------------------------------------------------- main
def main():
    t0 = time.time()
    RES = {"criteria_commit": "334f54b2b3"}
    P("DR4ERR1: error calibration from the pairs and the far sample's rise. " + HDR)
    exp = {}
    for ln in open(os.path.join(ROOT, "closure_2026_12_03/DR4ZX1_rise_versus_contamination_level/INPUTS_SHA256.txt")):
        if ln.startswith("#") or not ln.strip():
            continue
        h, p = ln.split()[:2]; exp[os.path.basename(p)] = h
    for f in ("asx1_sample_V_copy.csv", "asx1_t2b_asa.fits", "asx1_skies_U.npz", "asx1_skies_V.npz"):
        assert A.sha256(os.path.join(INP, f)) == exp[f], f
    P("  input copies: sha256 equal to DR4ZX1's INPUTS_SHA256.txt")
    cpops = Z.companion_c(); cdict = dict(zip(TAGS, cpops["C"]))
    smp = {"U": A.load_sample("U", A.CAT_U, A.EXT_U), "V": A.load_sample("V", os.path.join(INP, "asx1_sample_V_copy.csv"), A.EXT_V)}
    cats = {"U": A.CAT_U, "V": os.path.join(INP, "asx1_sample_V_copy.csv")}
    asa = Table.read(os.path.join(INP, "asx1_t2b_asa.fits"))
    sid = np.asarray(asa["source_id"], np.int64); oo = np.argsort(sid)
    col = {k: np.ma.filled(np.ma.asarray(asa[k]).astype(float), np.nan) for k in ("astrometric_excess_noise", "ipd_gof_harmonic_amplitude")}

    def look(x, k):
        j = oo[np.clip(np.searchsorted(sid[oo], x), 0, len(sid) - 1)]
        return np.where(sid[j] == x, col[k][j], np.nan)
    labQ, vperp = {}, {}
    for t in TAGS:
        rows = list(csv.DictReader(open(cats[t])))
        i1 = np.array([int(r["source_id1"]) for r in rows]); i2 = np.array([int(r["source_id2"]) for r in rows])
        sm = smp[t]
        sm["ruwe_max"] = np.array([float(r["ruwe_max"]) for r in rows])
        vperp[t] = np.array([float(r["v_perp_kms"]) for r in rows])
        sm["M"] = np.array([float(r["M1_msun"]) + float(r["M2_msun"]) for r in rows])
        for k in col:
            sm[k] = np.maximum(look(i1, k), look(i2, k))
        sm["Q"], _ = Z.Q_score([sm["astrometric_excess_noise"], sm["ipd_gof_harmonic_amplitude"], sm["ruwe_max"]], sm["s"])
        labQ[t] = Z.quintile_labels(sm["Q"], sm["s"])
        P(f"  sample {t}: {sm['n']:,d} pairs; Q labels at 0.3-30 kAU {int(np.sum(labQ[t] >= 0)):,d}")
    del asa, col
    skX, vtX, _ = SX.SM.extended_model("thermal")
    modmed = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < wbp.VTCAP)]) for lo, hi in zip(Z.EDGES[:-1], Z.EDGES[1:])])
    del skX, vtX
    pools_orb = dict(pool_thermal=nz.orbit_pool(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1)),
                     pool_flat=SX.orbit_pool_x(nz.NPOOL, np.random.default_rng(nz.SEED0 - 1), ecc="flat"))

    # ================================================================ Q1
    P(""); P("Q1: z = (p1 - p2)/hypot(e1, e2); truncation |z| < T_i (stage C 3 / 6 sigma; |d1 - d2| < min(4 sd, 8 pc))")
    Q1 = {}; zz = {}; TT = {}; Gb = {}
    for ti, t in enumerate(TAGS):
        sm = smp[t]; st = sm["GL"]["star"]
        p1, p2, e1, e2 = st["parallax1"], st["parallax2"], st["parallax_error1"], st["parallax_error2"]
        z = (p1 - p2) / np.hypot(e1, e2)
        T = T_of(p1, p2, e1, e2, sm["theta"])
        viol = ~(np.abs(z) < T)
        P(f"  K0 {t}: pairs violating |z| < T_i: {int(viol.sum())}; T_i < 3 for {100 * np.mean(T < 3):.1f} % of pairs, T_i < 2 for "
          f"{100 * np.mean(T < 2):.1f} %, median T {np.median(T):.2f}; 8 pc limit binding for {100 * np.mean(T < np.where(sm['theta'] < 4, 6.0, 3.0)):.1f} %")
        RES.setdefault("K0", {})[t] = dict(violations=int(viol.sum()), frac_T_lt3=float(np.mean(T < 3)), frac_T_lt2=float(np.mean(T < 2)), median_T=float(np.median(T)))
        keep = ~viol
        zz[t], TT[t] = z, T
        Gf = np.maximum(st["phot_g_mean_mag1"], st["phot_g_mean_mag2"])
        ratio = np.sqrt(0.5 * (st["pmra_error1"] ** 2 + st["pmdec_error1"] ** 2 + st["pmra_error2"] ** 2 + st["pmdec_error2"] ** 2)) / np.hypot(e1, e2)
        s = sm["s"]

        def qlab(x, nq):
            ed = np.quantile(x, np.linspace(0, 1, nq + 1)[1:-1])
            return np.searchsorted(ed, x, "right"), ed
        splits = {"all": np.ones(sm["n"], bool)}
        lg, edg = qlab(Gf, 5); lth, edt = qlab(sm["theta"], 5); lr, edr = qlab(ratio, 3)
        for k in range(5):
            splits[f"Gfaint_q{k + 1}"] = lg == k
        for k in range(5):
            splits[f"theta_q{k + 1}"] = lth == k
        for k in range(5):
            splits[f"Q_q{k + 1}"] = labQ[t] == k
        splits["pool_close_0.3-2"] = (s >= 0.3) & (s < 2)
        splits["pool_wide_2-30"] = (s >= 2) & (s < 30)
        splits["outside_0.3-30"] = (s < 0.3) | (s >= 30)
        for k in range(3):
            splits[f"pm_plx_ratio_t{k + 1}"] = lr == k
        out = {}
        for nm, m in splits.items():
            m = m & keep
            if m.sum() < 20:
                continue
            f, sf = fit_M1(z[m], T[m])
            w, f1 = robust(z[m])
            out[nm] = dict(n=int(m.sum()), f=f, sf=sf, robust_width=w, frac_lt1=f1)
        out["all"]["sf_boot"] = fit_M1_boot(z[keep], T[keep], SEED_BOOTF + ti)
        out["all"]["sf_used"] = max(out["all"]["sf"], out["all"]["sf_boot"])
        out["all"]["M2"] = fit_M2(z[keep], T[keep])
        out["Q_q1"]["M2"] = fit_M2(z[keep & (labQ[t] == 0)], T[keep & (labQ[t] == 0)])
        out["edges"] = dict(Gfaint=edg.tolist(), theta=edt.tolist(), pm_plx_ratio=edr.tolist())
        # M3 per-star f(G)
        Gs = np.concatenate([st["phot_g_mean_mag1"], st["phot_g_mean_mag2"]])
        edG = np.quantile(Gs, [0.2, 0.4, 0.6, 0.8])
        k1 = np.searchsorted(edG, st["phot_g_mean_mag1"], "right"); k2 = np.searchsorted(edG, st["phot_g_mean_mag2"], "right")
        fk, sk_, cov = fit_M3(z[keep], T[keep], e1[keep], e2[keep], k1[keep], k2[keep])
        out["M3"] = dict(G_edges=edG.tolist(), f=fk.tolist(), sf=sk_.tolist(), cov=cov.tolist())
        Gb[t] = (edG, k1, k2)
        Q1[t] = out
        a = out["all"]
        P(f"  {t} all pairs (n {a['n']}): f = {a['f']:.4f} +- {a['sf_used']:.4f} (Hessian {a['sf']:.4f}, bootstrap {a['sf_boot']:.4f}); "
          f"uncorrected robust width {a['robust_width']:.3f}, |z|<1 {100 * a['frac_lt1']:.1f} %")
        m2 = a["M2"]
        P(f"    core + tail: f_core {m2['f_core']:.4f}, tail fraction {m2['eps']:.4f}, f_tail {m2['f_tail']:.3f}, f_eff {m2['f_eff']:.4f} "
          f"(lnL gain over M1 {m2['dlnL_vs_M1']:.1f})")
        for nm in splits:
            if nm == "all" or nm not in out:
                continue
            x = out[nm]
            P(f"    {nm:22s} n {x['n']:5d}: f {x['f']:.4f} +- {x['sf']:.4f} | robust width {x['robust_width']:.3f}, |z|<1 {100 * x['frac_lt1']:.1f} %")
        m2q = out["Q_q1"]["M2"]
        P(f"    cleanest Q quintile core + tail: f_core {m2q['f_core']:.4f}, eps {m2q['eps']:.4f}, f_tail {m2q['f_tail']:.3f}, f_eff {m2q['f_eff']:.4f}")
        P(f"    per-star f(G) (M3), star-G quintile edges {', '.join(f'{x:.2f}' for x in edG)}: " +
          ", ".join(f"{x:.4f} +- {y:.4f}" for x, y in zip(fk, sk_)))
    # U + V information
    zuv = np.concatenate([zz[t][np.abs(zz[t]) < TT[t]] for t in TAGS]); Tuv = np.concatenate([TT[t][np.abs(zz[t]) < TT[t]] for t in TAGS])
    fuv, sfuv = fit_M1(zuv, Tuv)
    Q1["U+V_all"] = dict(f=fuv, sf=sfuv, n=int(len(zuv)))
    P(f"  U + V all pairs (information): f = {fuv:.4f} +- {sfuv:.4f} (n {len(zuv)})")
    RES["Q1"] = Q1

    # check A1 feasibility and A2 (printed above as pm_plx_ratio terciles)
    A1 = {}
    for t in TAGS:
        sm = smp[t]; st = sm["GL"]["star"]
        m = (sm["s"] >= 0.3) & (sm["s"] < 2)
        vc = np.sqrt(SX.G * sm["M"] * SX.MSUN / (sm["s"] * SX.KAU)) / 1e3
        mu_orb = vc / (4.74047 * sm["d"] / 1000)
        sdmu = np.sqrt(0.5 * (st["pmra_error1"] ** 2 + st["pmdec_error1"] ** 2 + st["pmra_error2"] ** 2 + st["pmdec_error2"] ** 2))
        A1[t] = float(np.median(mu_orb[m] / sdmu[m]))
    feas = all(v <= 10 for v in A1.values())
    RES["A1"] = dict(median_orbit_over_error_close=A1, feasible=feas)
    P(f"  A1 direct PM check: median circular orbital PM scale / stated sigma(Delta mu) per component in the close pool: U {A1['U']:.0f}, "
      f"V {A1['V']:.0f} -> {'feasible' if feas else 'NOT FEASIBLE (ratio > 10); no f_pm quoted'}")

    # ================================================================ Q2
    P(""); P("Q2: noise fraction F_b = sum sigma_vt^2 / sum vt^2 (vt < 6), stated PM errors; median sigma_vt | median vt; F_b at f(G)")
    Q2 = {}
    for t in TAGS:
        sm = smp[t]; st = sm["GL"]["star"]
        vt = sm["vt"]; vc = vperp[t] / vt
        sv2 = (4.74047 * sm["d"] / 1000) ** 2 * (st["pmra_error1"] ** 2 + st["pmdec_error1"] ** 2 + st["pmra_error2"] ** 2 + st["pmdec_error2"] ** 2) / vc ** 2
        edG, k1, k2 = Gb[t]; fk = np.array(Q1[t]["M3"]["f"])
        sv2f = (4.74047 * sm["d"] / 1000) ** 2 * (fk[k1] ** 2 * (st["pmra_error1"] ** 2 + st["pmdec_error1"] ** 2) +
                                                   fk[k2] ** 2 * (st["pmra_error2"] ** 2 + st["pmdec_error2"] ** 2)) / vc ** 2
        jb = Z.bin_of(sm["s"]); rows = []
        for j in range(NB):
            m = (jb == j) & (vt < wbp.VTCAP)
            rows.append(dict(n=int(m.sum()), F=float(sv2[m].sum() / (vt[m] ** 2).sum()), F_fG=float(sv2f[m].sum() / (vt[m] ** 2).sum()),
                             med_sig=float(np.median(np.sqrt(sv2[m]))), med_vt=float(np.median(vt[m]))))
        Q2[t] = rows
        P(f"  {t}: " + "; ".join(f"{Z.EDGES[j]}-{Z.EDGES[j + 1]}: {100 * r['F']:.2f} % ({100 * r['F_fG']:.2f} %) | {r['med_sig']:.3f} / {r['med_vt']:.2f}" for j, r in enumerate(rows)))
    RES["Q2"] = Q2
    P("  mocks (code): each star's stated 3x3 covariance (parallax, pmra, pmdec with the three correlations; DR4NZ1 chol) drawn per pair,"
      " added to a conditioned thermal Kepler orbit plus perspective terms; selection cuts re-applied with the stated errors (DR4SX1 mock_x / conditioned_sky)")

    # ================================================================ sky machinery
    def set_f(t, fpm1, fpm2, fplx1=None, fplx2=None):
        A.install(smp[t], pools_orb)
        st = SX.GL["star"]; n = smp[t]["n"]
        st["fpm1"] = np.broadcast_to(np.asarray(fpm1, float), (n,)).copy(); st["fpm2"] = np.broadcast_to(np.asarray(fpm2, float), (n,)).copy()
        st["fplx1"] = np.ones(n) if fplx1 is None else np.broadcast_to(np.asarray(fplx1, float), (n,)).copy()
        st["fplx2"] = np.ones(n) if fplx2 is None else np.broadcast_to(np.asarray(fplx2, float), (n,)).copy()

    def build(t, vi=0, seeds=None):
        seeds = [SEED_SKY[t] + k for k in range(R_SKY)] if seeds is None else seeds
        S_ = np.empty((len(seeds), smp[t]["n"]), np.float32); V_ = np.empty_like(S_)
        for i, sd in enumerate(seeds):
            o = cond_sky_f(SX.base_draws(sd), np.random.default_rng([sd, 77, vi]))
            S_[i] = o["sk"]; V_[i] = o["vt"]
        return S_, V_

    lab0 = {t: np.where((smp[t]["s"] >= 0.3) & (smp[t]["s"] < 30), 0, -1) for t in TAGS}
    ecache = {}

    def nstack(t, S_, V_):
        out = {}
        for nm, lab, nl in (("all", lab0[t], 1), ("Q", labQ[t], NQ)):
            A_ = np.array([Z.rb_cells(S_[k].astype(float), V_[k].astype(float), lab, nl, modmed) for k in range(len(S_))])
            out[nm] = (np.nanmean(A_, 0), np.nanstd(A_, 0, ddof=1))
        return out

    def measure(t, ns, s=None, vt=None, tag_extra=()):
        sm = smp[t]
        s_ = sm["s"] if s is None else s; v_ = sm["vt"] if vt is None else vt
        res = {}
        for nm, lab, nl, tag in (("all", lab0[t], 1, ("all", 0, TAGS.index(t))), ("Q", labQ[t], NQ, ("Q", 1, TAGS.index(t)))):
            r = Z.rb_cells(s_, v_, lab, nl, modmed)
            key = (t, nm) + tuple(tag_extra)
            if s is None and key in ecache:
                e = ecache[key]
            else:
                e, _ = Z.boot_cells(s_, v_, lab, nl, modmed, tag + tuple(tag_extra))
                if s is None:
                    ecache[key] = e
            mN, sdN = ns[nm]
            D = r - mN; S = np.sqrt(e ** 2 + sdN ** 2 / R_SKY)
            res[nm] = [Z.pools(D[k], S[k]) for k in range(nl)]
            res[nm + "_DS"] = (D, S)
        return res

    def summarise(meas):
        out = {}
        for t in meas:
            a = meas[t]["all"][0]
            r0s = Z.r0_of([(t, meas[t]["Q"][k]) for k in range(NQ)], cdict, None, cpops)
            y, sy = Z.y_of(a, cdict[t])
            out[t] = dict(L=a["L"], sL=a["sL"], R=a["R"], sR=a["sR"], C=a["C"], W=a["W"], RcL=y, sRcL=sy,
                          R0=r0s["R0"], R0_stat=r0s["stat"], R0_tot=r0s["tot"])
        if len(meas) == 2:
            uv = Z.r0_of([(t, meas[t]["Q"][k]) for t in TAGS for k in range(NQ)], cdict, None, cpops)
            out["U+V"] = dict(R0=uv["R0"], R0_stat=uv["stat"], R0_tot=uv["tot"])
        return out

    # ================================================================ K2 / K3 identity and V1
    P(""); P("Q3: Newton + noise reference rebuilt with PM errors x f (64 skies per sample and variant, paired seeds)")
    NS = {}; MEAS = {}
    for t in TAGS:
        z = np.load(os.path.join(INP, f"asx1_skies_{t}.npz"))
        set_f(t, 1.0, 1.0)
        S1, V1 = build(t)
        k2 = bool(np.array_equal(S1, z["H0_s"]) and np.array_equal(V1, z["H0_v"]))
        set_f(t, 1.3, 1.3)
        S3, V3 = build(t, vi=2)
        k3 = bool(np.array_equal(S3, z["H0_f1.3_s"]) and np.array_equal(V3, z["H0_f1.3_v"]))
        del z, S3, V3
        P(f"  K2 {t}: lane f = 1 skies equal stored H0 arrays: {'PASS' if k2 else 'FAIL'}; K3 {t}: uniform PM 1.3 equals stored H0_f1.3: {'PASS' if k3 else 'FAIL'}")
        RES.setdefault("K2", {})[t] = k2; RES.setdefault("K3", {})[t] = k3
        if not (k2 and k3):
            raise SystemExit("K2/K3 failed")
        NS[("V1", t)] = nstack(t, S1, V1)
        del S1, V1
    meas = {t: measure(t, NS[("V1", t)]) for t in TAGS}
    sV1 = summarise(meas); MEAS["V1"] = sV1
    k1 = (abs(sV1["U"]["R0"] - 0.0016) < 1e-4 and abs(sV1["V"]["R0"] - 0.0422) < 1e-4 and abs(sV1["U+V"]["R0"] - 0.0231) < 1e-4 and
          abs(sV1["U"]["L"] - 0.0425) < 1e-4 and abs(sV1["U"]["R"] - 0.0144) < 1e-4 and abs(sV1["V"]["L"] - 0.0844) < 1e-4 and abs(sV1["V"]["R"] - 0.0501) < 1e-4)
    zx = json.load(open(os.path.join(ROOT, "closure_2026_12_03/DR4ZX1_rise_versus_contamination_level/zx1_results.json")))
    k1x = abs(sV1["U"]["R0"] - zx["per_sample"]["U"]["R0"]) < 1e-9 and abs(sV1["V"]["R0"] - zx["per_sample"]["V"]["R0"]) < 1e-9 and abs(sV1["U+V"]["R0"] - zx["primary"]["R0"]) < 1e-9
    P(f"  K1 V1 reproduces DR4ZX1: U R0 {sV1['U']['R0']:+.4f}, V R0 {sV1['V']['R0']:+.4f}, U+V {sV1['U+V']['R0']:+.4f}; U L {sV1['U']['L']:+.4f} R {sV1['U']['R']:+.4f}; "
      f"V L {sV1['V']['L']:+.4f} R {sV1['V']['R']:+.4f}: {'PASS' if k1 else 'FAIL'} (equal to zx1_results.json to 1e-9: {k1x})")
    RES["K1"] = dict(passed=bool(k1), exact=bool(k1x))
    if not k1:
        raise SystemExit("K1 failed")

    def fG_arrays(t, shift=0.0, scale_plx=False, fk=None):
        edG, k1_, k2_ = Gb[t]
        if fk is None:
            fk = np.array(Q1[t]["M3"]["f"]) + shift * np.array(Q1[t]["M3"]["sf"])
        a1, a2 = fk[k1_], fk[k2_]
        return (a1, a2, a1 if scale_plx else None, a2 if scale_plx else None)

    variants = {"V2": lambda t: fG_arrays(t), "V3": lambda t: fG_arrays(t, 1.0), "V4": lambda t: (1.2, 1.2, None, None),
                "V5": lambda t: (1.5, 1.5, None, None), "V6": lambda t: (2.0, 2.0, None, None), "V2p": lambda t: fG_arrays(t, scale_plx=True)}
    for vn, fn in variants.items():
        ms = {}
        for t in TAGS:
            set_f(t, *fn(t))
            S_, V_ = build(t)
            NS[(vn, t)] = nstack(t, S_, V_)
            del S_, V_
            ms[t] = measure(t, NS[(vn, t)])
        MEAS[vn] = summarise(ms)
    names = {"V1": "f = 1", "V2": "f(G) measured", "V3": "f(G) + 1 sigma", "V4": "f = 1.2", "V5": "f = 1.5", "V6": "f = 2.0", "V2p": "f(G) on plx + PM (info)"}
    for vn in ["V1", "V2", "V3", "V4", "V5", "V6", "V2p"]:
        x = MEAS[vn]
        P(f"  {vn} {names[vn]:24s} U: L {x['U']['L']:+.4f} R {x['U']['R']:+.4f} R-cL {x['U']['RcL']:+.4f} R0 {x['U']['R0']:+.4f} +- {x['U']['R0_tot']:.4f} | "
          f"V: L {x['V']['L']:+.4f} R {x['V']['R']:+.4f} R-cL {x['V']['RcL']:+.4f} R0 {x['V']['R0']:+.4f} +- {x['V']['R0_tot']:.4f} | "
          f"U+V R0 {x['U+V']['R0']:+.4f} +- {x['U+V']['R0_tot']:.4f}")
    P(f"  errors (V1): U L +- {MEAS['V1']['U']['sL']:.4f}, R +- {MEAS['V1']['U']['sR']:.4f}; V L +- {MEAS['V1']['V']['sL']:.4f}, R +- {MEAS['V1']['V']['sR']:.4f}")
    RES["Q3"] = MEAS

    # ================================================================ Q4 scan (V)
    scan = []
    for f in F_SCAN:
        if f == 1.0:
            scan.append((f, MEAS["V1"]["V"])); continue
        set_f("V", f, f)
        S_, V_ = build("V")
        ns = nstack("V", S_, V_); del S_, V_
        scan.append((f, summarise({"V": measure("V", ns)})["V"]))
    RES["Q4_scan"] = [dict(f=f, **x) for f, x in scan]

    def cross(target):
        fs = np.array([f for f, _ in scan]); r = np.array([x["R0"] for _, x in scan]) - target
        for i in range(len(fs) - 1):
            if r[i] > 0 >= r[i + 1]:
                return float(fs[i] + (fs[i + 1] - fs[i]) * r[i] / (r[i] - r[i + 1]))
        return float("nan")
    tgt = MEAS["V2"]["U"]["R0"]
    f_need = cross(tgt); f_zero = cross(0.0); f_need_u1 = cross(MEAS["V1"]["U"]["R0"])
    fV = Q1["V"]["all"]["f"]; sfV = Q1["V"]["all"]["sf_used"]
    allowed = bool(np.isfinite(f_need) and f_need <= fV + 2 * sfV)
    fk_max = max(a + 2 * b for a, b in zip(Q1["V"]["M3"]["f"], Q1["V"]["M3"]["sf"]))
    dirt = Q1["V"]["Q_q5"]
    RES["Q4"] = dict(target_U_R0=tgt, f_need=f_need, f_zero=f_zero, f_need_vs_U_f1=f_need_u1, allowed=allowed, fV_all=fV, sfV_all=sfV,
                     max_fk_plus_2s=fk_max, M2_f_eff=Q1["V"]["all"]["M2"]["f_eff"], dirtiest_Q=dirt["f"], dirtiest_Q_sf=dirt["sf"])
    P(""); P("Q4: V's R0 against uniform PM f: " + "; ".join(f"{f}: {x['R0']:+.4f}" for f, x in scan))
    P(f"  f V needs for R0_V = R0_U(f(G)) = {tgt:+.4f}: {f_need:.2f}; for R0_V = 0: {f_zero:.2f}; for R0_V = R0_U(f = 1): {f_need_u1:.2f}")
    P(f"  Q1 allows f_V <= {fV + 2 * sfV:.3f} (all pairs + 2 sigma) -> {'ALLOWED' if allowed else 'NOT ALLOWED'}; largest f_k + 2 sigma {fk_max:.3f}; "
      f"core+tail f_eff {Q1['V']['all']['M2']['f_eff']:.3f}; dirtiest Q quintile f {dirt['f']:.3f} +- {dirt['sf']:.3f}")

    # ================================================================ twins (V)
    P(""); P("Twins (V; 10 mock-data skies each; pass = 8 of 10)")
    t = "V"; sm = smp[t]; st0 = sm["GL"]["star"]
    e1, e2 = st0["parallax_error1"], st0["parallax_error2"]
    edG, k1_, k2_ = Gb[t]

    def mock_data(f_true, j, i):
        set_f(t, f_true, f_true, f_true, f_true)
        sd = SEED_TE + 1000 * j + i
        o = cond_sky_f(SX.base_draws(sd), np.random.default_rng([sd, 77, 0]))
        z = (o["p1"] - o["p2"]) / np.hypot(e1, e2)
        T = T_of(o["p1"], o["p2"], e1, e2, o["th"])
        ok = np.abs(z) < T
        return o, z, T, ok

    def r0V(meas_):
        return Z.r0_of([(t, meas_["Q"][k]) for k in range(NQ)], cdict, None, cpops)
    # expected planted value E (mean of 64 f = 1.3 all-component skies as data against the f = 1 reference)
    set_f(t, 1.3, 1.3, 1.3, 1.3)
    S_, V_ = build(t)
    ns13 = nstack(t, S_, V_); del S_, V_
    mr = measure(t, NS[("V1", t)])
    D13, S13 = ns13["Q"][0] - NS[("V1", t)]["Q"][0], mr["Q_DS"][1]
    E = Z.r0_of([(t, Z.pools(D13[k], S13[k])) for k in range(NQ)], cdict, None, cpops)["R0"]
    # deflated reference for TEc
    set_f(t, 1 / 1.3, 1 / 1.3)
    S_, V_ = build(t)
    nsdef = nstack(t, S_, V_); del S_, V_
    tw = {"TEa": [], "TEb": [], "TEc": []}
    for i in range(NTW):
        # TEa
        o, z, T, ok = mock_data(1.3, 0, i)
        f, sf = fit_M1(z[ok], T[ok])
        fk, sfk, _ = fit_M3(z[ok], T[ok], e1[ok], e2[ok], k1_[ok], k2_[ok])
        ma1 = measure(t, NS[("V1", t)], s=o["sk"], vt=o["vt"], tag_extra=(50, i))
        r_ref1 = r0V(ma1)
        set_f(t, fk[k1_], fk[k2_])
        S_, V_ = build(t)
        nsr = nstack(t, S_, V_); del S_, V_
        mar = measure(t, nsr, s=o["sk"], vt=o["vt"], tag_extra=(50, i))
        r_reb = r0V(mar)
        pa = bool(abs(f - 1.3) < 2 * sf and abs(r_reb["R0"]) < 2 * r_reb["stat"])
        tw["TEa"].append(dict(f=f, sf=sf, fk=fk.tolist(), R0_ref1=r_ref1["R0"], R0_rebuilt=r_reb["R0"], stat=r_reb["stat"], unresolved=int((~ok).sum()), passed=pa))
        # TEb
        o, z, T, ok = mock_data(1.0, 1, i)
        f, sf = fit_M1(z[ok], T[ok])
        mb = measure(t, NS[("V1", t)], s=o["sk"], vt=o["vt"], tag_extra=(51, i))
        rb = r0V(mb)
        pb = bool(abs(f - 1.0) < 2 * sf and abs(rb["R0"]) < 2 * rb["stat"])
        tw["TEb"].append(dict(f=f, sf=sf, R0=rb["R0"], stat=rb["stat"], passed=pb))
        # TEc
        o, z, T, ok = mock_data(1.0, 2, i)
        mc1 = measure(t, NS[("V1", t)], s=o["sk"], vt=o["vt"], tag_extra=(52, i))
        mcd = measure(t, nsdef, s=o["sk"], vt=o["vt"], tag_extra=(52, i))
        r1, rd = r0V(mc1)["R0"], r0V(mcd)["R0"]
        tw["TEc"].append(dict(R0_f1=r1, R0_deflated=rd, passed=bool(rd > r1)))
        P(f"  seed {i}: TEa f {tw['TEa'][-1]['f']:.3f} +- {tw['TEa'][-1]['sf']:.3f}, R0 vs f=1 {r_ref1['R0']:+.4f}, vs rebuilt {r_reb['R0']:+.4f} (+- {r_reb['stat']:.4f}) "
          f"{'pass' if pa else 'MISS'} | TEb f {f:.3f}, R0 {rb['R0']:+.4f} {'pass' if pb else 'MISS'} | TEc {r1:+.4f} -> {rd:+.4f} {'pass' if rd > r1 else 'MISS'}")
    mrefs = np.array([x["R0_ref1"] for x in tw["TEa"]])
    agg = bool(E > 0 and abs(mrefs.mean() - E) < 2 * mrefs.std(ddof=1) / math.sqrt(NTW))
    npa = sum(x["passed"] for x in tw["TEa"]); npb = sum(x["passed"] for x in tw["TEb"]); npc = sum(x["passed"] for x in tw["TEc"])
    tpass = dict(TEa=bool(npa >= 8 and agg), TEb=bool(npb >= 8), TEc=bool(npc >= 8))
    real_def = summarise({"V": measure(t, nsdef)})["V"]["R0"]
    RES["twins"] = dict(reads=tw, E=E, mean_R0_ref1=float(mrefs.mean()), se=float(mrefs.std(ddof=1) / math.sqrt(NTW)), TEa_aggregate=agg,
                        n_pass=dict(TEa=npa, TEb=npb, TEc=npc), passed=tpass, real_data_deflated_R0=real_def)
    P(f"  TEa {npa}/10, aggregate: mean R0 vs f=1 ref {mrefs.mean():+.4f} (SE {mrefs.std(ddof=1) / math.sqrt(NTW):.4f}) vs planted E {E:+.4f} -> "
      f"{'ok' if agg else 'MISS'} => {'PASS' if tpass['TEa'] else 'FAIL'}; TEb {npb}/10 => {'PASS' if tpass['TEb'] else 'FAIL'}; TEc {npc}/10 => "
      f"{'PASS' if tpass['TEc'] else 'FAIL'}; real data V R0 with deflated reference {real_def:+.4f} (f = 1: {MEAS['V1']['V']['R0']:+.4f})")

    # ================================================================ words
    def vword(M):
        V1v, V2, V3 = M["V1"]["V"], M["V2"]["V"], M["V3"]["V"]
        U2 = M["V2"]["U"]
        hd = math.hypot(V2["R0_tot"], U2["R0_tot"])
        if abs(V2["R0"] - U2["R0"]) < hd and abs(V2["R0"]) < V2["R0_tot"]:
            return "ERROR CALIBRATION CARRIES THE FAR SAMPLE'S RISE"
        if V2["R0"] <= (2 / 3) * V1v["R0"] and abs(V2["R0"] - U2["R0"]) >= hd:
            return "ERROR CALIBRATION CARRIES PART OF IT"
        if V2["R0"] > (2 / 3) * V1v["R0"] and V3["R0"] > (2 / 3) * V1v["R0"]:
            return "ERROR CALIBRATION DOES NOT CARRY IT"
        return "UNDECIDED (between the words)"

    def uvword(M):
        a1, a2, a3 = M["V1"]["U+V"], M["V2"]["U+V"], M["V3"]["U+V"]
        V2, U2 = M["V2"]["V"], M["V2"]["U"]
        if abs(a2["R0"]) < a2["R0_tot"] and abs(V2["R0"] - U2["R0"]) < math.hypot(V2["R0_tot"], U2["R0_tot"]):
            return "ERROR CALIBRATION CARRIES THE FAR SAMPLE'S RISE"
        if a2["R0"] <= (2 / 3) * a1["R0"] and abs(a2["R0"]) >= a2["R0_tot"]:
            return "ERROR CALIBRATION CARRIES PART OF IT"
        if a2["R0"] > (2 / 3) * a1["R0"] and a3["R0"] > (2 / 3) * a1["R0"]:
            return "ERROR CALIBRATION DOES NOT CARRY IT"
        return "UNDECIDED (between the words)"
    allp = all(tpass.values())
    wv, wuv = vword(MEAS), uvword(MEAS)
    fail = ", ".join(f"{k} {'pass' if v else 'FAIL'}" for k, v in tpass.items())
    words = {"V": wv if allp else f"NO WORD (twins: {fail}); the rule alone gives {wv}",
             "U+V": wuv if allp else f"NO WORD (twins: {fail}); the rule alone gives {wuv}"}
    RES["words"] = words
    P(""); P(f"WORD V (both footings): {words['V']}"); P(f"WORD U + V (both footings): {words['U+V']}")
    x1, x2, x3 = MEAS["V1"], MEAS["V2"], MEAS["V3"]
    P(f"  V R0: f = 1 {x1['V']['R0']:+.4f} +- {x1['V']['R0_tot']:.4f}; f(G) {x2['V']['R0']:+.4f} +- {x2['V']['R0_tot']:.4f} "
      f"(fall {100 * (1 - x2['V']['R0'] / x1['V']['R0']):.1f} %); f(G) + 1 sigma {x3['V']['R0']:+.4f} (fall {100 * (1 - x3['V']['R0'] / x1['V']['R0']):.1f} %); "
      f"U at f(G) {x2['U']['R0']:+.4f} +- {x2['U']['R0_tot']:.4f}")
    RES["wall_s"] = time.time() - t0
    P(f"wall {RES['wall_s']:.0f} s. " + HDR)

    def dflt(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, np.bool_):
            return bool(o)
        if isinstance(o, np.integer):
            return int(o)
        return float(o)
    json.dump(RES, open(os.path.join(HERE, "err1_results.json"), "w"), indent=1, default=dflt)
    open(os.path.join(HERE, "err1_results.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
