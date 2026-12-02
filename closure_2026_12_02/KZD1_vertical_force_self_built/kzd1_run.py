#!/usr/bin/env python3
"""KZD1 measurement and scoring (criteria FROZEN_CRITERIA.md sections 3-6, departures in DEPARTURES.md).

  nice -n 10 python3 -B kzd1_run.py --release dr3 --data DIR     (REHEARSAL, NON-SCORING, NOT A RESULT)
  nice -n 10 python3 -B kzd1_run.py --release dr4 --data DIR

Writes kzd1_<release>.json and kzd1_<release>.out in this folder. Labels are KZD1 lane labels, self-built, not
registered labels of MW11-MW13. kappa = 1/2 and 5.41 FITTED; footings never pooled. Adopts nothing.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "2"
import sys, glob, json, math, argparse, hashlib, time
import numpy as np
import pandas as pd
from scipy.stats import chi2 as chi2d

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
import kzd1_core as K

PRED_SHA = open(os.path.join(HERE, "PREDICTIONS_HASH.txt")).read().split()[0]
PJ = os.path.join(HERE, "kzd1_predictions.json")
assert hashlib.sha256(open(PJ, "rb").read()).hexdigest() == PRED_SHA, "kzd1_predictions.json is not the frozen file"
PRED = json.load(open(PJ))
SB1 = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json")
S_LIST = PRED["s_list"]; S_LAB = PRED["s_labels"]; VARS = [f"B1_{l}" for l in S_LAB]
SG = np.linspace(S_LIST[0], S_LIST[-1], 101)
FOOTS = ("canonical", "alt")
EXCL, CONS, GAP = 0.0027, 0.0455, 9.0
GRID = [(R, z) for R in K.P1_R for z in K.P1_Z]
# departure D6: grid cells whose K_z both twins (T1 no tilt, T2 tilted; DR4-like errors, 1.5e6 stars) recover within the
# 5 % model floor (kzd1_twin_T1_T2.out); fixed before any DR3 or DR4 row of this lane was read.
VALID_CELLS = {(6.0, 1.1), (7.0, 1.1), (7.0, 2.0), (8.0, 1.1), (8.0, 2.0), (9.0, 1.1), (9.0, 2.0), (10.0, 1.1), (10.0, 2.0)}
SCAL = ("Kz11_R0", "Sigma11_true", "Sigma11_dark", "rho_dark_slab_Msun_pc3")
LOG = []


def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


# ------------------------------------------------------------------ data
def load(release, data):
    fs = sorted(glob.glob(os.path.join(data, f"kzd1_{release}_chunk*.csv")))
    D = pd.concat([pd.read_csv(f, low_memory=False) for f in fs], ignore_index=True)
    up = os.path.join(data, f"kzd1_{release}_rvs.csv")                 # D8: variability columns fetched by upload
    if "rv_chisq_pvalue" not in D.columns and os.path.exists(up):
        U = pd.read_csv(up)
        D = D.merge(U, on="source_id", how="left")
        fs = fs + [up]
    if "rv_chisq_pvalue" not in D.columns:
        P("WARNING: no rv_chisq_pvalue column: the RV-variability veto is not applied")
    T = {}
    for c in D.columns:
        if c == "radial_velocity_origin":
            T[c] = D[c].fillna("").astype(str).str.strip().to_numpy()
        elif c != "source_id":
            T[c] = pd.to_numeric(D[c], errors="coerce").to_numpy(float)
    if release == "dr3":
        T["tentative_parallax_bias"] = np.full(len(D), -0.017)          # DR3 rehearsal: global QSO offset (criteria 1)
    return T, fs, len(D), int(D["source_id"].duplicated().sum())


def baseline_beta():
    d = json.load(open(SB1))["curve"]
    R, V, s = np.array(d["R"]), np.array(d["V"]), np.array(d["sigma_stat"])
    k = (R >= 6) & (R <= 11)
    x, y, w = np.log(R[k]), np.log(V[k]), (V[k] / s[k]) ** 2
    A = np.vstack([np.ones(k.sum()), x - math.log(8.178)]).T
    C = np.linalg.inv(A.T @ (A * w[:, None])); c = C @ (A.T @ (w * y))
    return float(c[1]), float(math.sqrt(C[1, 1])), float(math.exp(c[0])), int(k.sum())


# ------------------------------------------------------------------ one measurement -> quantity vector
def model_baryon(var):
    m = PRED["predictions"]["footing_independent"]["NFW"][var]
    return m["Sigma11_baryon"], m["Sigma20_baryon"]


def qvec(cells, beta, Vc):
    """Grid K_z (36, NaN if not measured) + R0 quantities (Sigma_dark and rho_slab per s value)."""
    g = np.array([cells[c]["Kz"] if cells[c] is not None else np.nan for c in GRID])
    out = {"grid": g}
    k11, k20 = cells[(K.R0_MODEL, 1.1)], cells[(K.R0_MODEL, 2.0)]
    corr = lambda z: z * 2 * beta * Vc ** 2 / 8.178 ** 2 / K.TWO_PI_G
    out["Kz11_R0"] = k11["Kz"] if k11 else np.nan
    out["Kz20_R0"] = k20["Kz"] if k20 else np.nan
    out["Sigma11_true"] = out["Kz11_R0"] + corr(1.1)
    out["Sigma20_true"] = out["Kz20_R0"] + corr(2.0)
    out["H_Kz20_over_Kz11"] = out["Kz20_R0"] / out["Kz11_R0"]            # addendum A1 headline
    for v in VARS:
        b11, b20 = model_baryon(v)
        out[f"H2_Sdark20_over_Sdark11|{v}"] = (out["Sigma20_true"] - b20) / (out["Sigma11_true"] - b11)
        out[f"Sigma11_dark|{v}"] = out["Sigma11_true"] - b11
        out[f"rho_dark_slab_Msun_pc3|{v}"] = (out["Sigma20_true"] - out["Sigma11_true"] - (b20 - b11)) / 1800.0
    return out


def flat(q):
    keys = sorted(k for k in q if k != "grid")
    return np.concatenate([q["grid"], [q[k] for k in keys]]), keys


# ------------------------------------------------------------------ models
def model_grid(kind, foot, var):
    if kind.startswith("LCDM"):
        m = PRED["predictions"]["footing_independent"]["LCDM_predicted"][kind.split(":")[1]][var]
    elif kind == "NFW":
        m = PRED["predictions"]["footing_independent"]["NFW"][var]
    else:
        m = PRED["predictions"][foot][kind][var]
    return m


def interp_s(vals, s):
    return np.array([np.interp(s, S_LIST, [v[j] for v in vals]) for j in range(len(vals[0]))])


def chi2_vec(meas, cov_meas, kind, foot, idx):
    """min over s of chi^2 for the grid subset idx; covariance + 5 % floor of the model."""
    tabs = [np.array(model_grid(kind, foot, v)["Kz_grid"]).ravel()[idx] for v in VARS]
    best = (np.inf, None)
    for s in SG:
        mv = interp_s(tabs, s)
        C = cov_meas + np.diag((0.05 * mv) ** 2)
        r = meas - mv
        c = float(r @ np.linalg.solve(C, r))
        if c < best[0]:
            best = (c, float(s))
    return best


def scalar_value(kind, foot, q, var):
    m = model_grid(kind, foot, var)
    return m[q]


def dist_scalar(qname, meas, sig, kind, foot):
    """d for a model: band over s (for Sigma_dark / rho_slab the measured value depends on s: min over s of |m(s) - X(s)|)."""
    if qname in ("Kz11_R0", "Sigma11_true"):
        v = [scalar_value(kind, foot, qname, var) for var in VARS]
        lo, hi = min(v), max(v)
        m = meas[qname]
        return 0.0 if lo <= m <= hi else min(abs(m - lo), abs(m - hi)) / sig[qname]
    vals = [(meas[f"{qname}|{var}"], scalar_value(kind, foot, qname, var)) for var in VARS]
    # linear in s between the tabulated values
    best = np.inf
    for s in SG:
        mm = np.interp(s, S_LIST, [a for a, _ in vals]); xx = np.interp(s, S_LIST, [b for _, b in vals])
        best = min(best, abs(mm - xx) / sig[f"{qname}|B1_s1"])
    return float(best)


def four_label(pF, pR):
    if pF < EXCL and pR < EXCL: return "BOTH EXCLUDED"
    if pF >= CONS and pR < EXCL: return "FRAMEWORK-SUPPORTED"
    if pF < EXCL and pR >= CONS: return "FRAMEWORK-EXCLUDED"
    return "NOT DIAGNOSTIC"


def four_label_d(dF, dR):
    if dF >= 3 and dR >= 3: return "BOTH EXCLUDED"
    if dF <= 2 and dR >= 3: return "FRAMEWORK-SUPPORTED"
    if dF >= 3 and dR <= 2: return "FRAMEWORK-EXCLUDED"
    return "NOT DIAGNOSTIC"


def lfl_scalar(dF, dL):
    if dF >= 3 and dL >= 3: return "BOTH EXCLUDED"
    if dF <= 2 and dL >= 3: return "FORM B PREFERRED"
    if dL <= 2 and dF >= 3: return "PREDICTED HALO PREFERRED"
    return "LEVEL"


def lfl_vector(pF, pL, delta):
    if pF < EXCL and pL < EXCL: return "BOTH EXCLUDED"
    if delta >= GAP: return "FORM B PREFERRED"
    if delta <= -GAP: return "PREDICTED HALO PREFERRED"
    return "LEVEL"


def score(q, cov_grid, idx, sig):
    """All labels for one measurement (grid subset idx with covariance cov_grid; scalar sigmas sig)."""
    res = {}
    meas = q["grid"][idx]; N = len(idx)
    lcdm = [f"LCDM:M{i}" for i in range(4)]
    for foot in FOOTS:
        r = {"vector": {}, "scalars": {}}
        if N:
            c = {k: chi2_vec(meas, cov_grid, k, foot, idx) for k in ("RMv", "RMphi", "PD", "NFW")}
            cl = [chi2_vec(meas, cov_grid, k, foot, idx) for k in lcdm]
            kb = int(np.argmin([x[0] for x in cl]))
            p = {k: float(chi2d.sf(v[0], N)) for k, v in c.items()}
            pL = float(chi2d.sf(cl[kb][0], N))
            kF = min(("RMv", "RMphi", "PD"), key=lambda k: c[k][0])
            v = r["vector"]
            v["N"] = N; v["chi2"] = {k: c[k][0] for k in c}; v["s_best"] = {k: c[k][1] for k in c}; v["p"] = p
            v["chi2_LCDM"] = [x[0] for x in cl]; v["LCDM_best_mass_index"] = kb; v["p_LCDM"] = pL
            v["formB_kill"] = "EXCLUDED (vertical)" if all(p[k] < EXCL for k in ("RMv", "RMphi", "PD")) else "NO VERDICT for form B"
            v["lfl_bracket"] = lfl_vector(p[kF], pL, cl[kb][0] - c[kF][0]); v["lfl_bracket_delta"] = cl[kb][0] - c[kF][0]; v["lfl_bracket_F"] = kF
            v["lfl_RMv"] = lfl_vector(p["RMv"], pL, cl[kb][0] - c["RMv"][0]); v["lfl_RMv_delta"] = cl[kb][0] - c["RMv"][0]
            v["history"] = {k: four_label(p[k], p["NFW"]) for k in ("RMv", "RMphi", "PD")}
        for qn in SCAL:
            key = qn if qn in ("Kz11_R0", "Sigma11_true") else f"{qn}|B1_s1"
            if not np.isfinite(q.get(key, np.nan)):
                continue
            d = {k: dist_scalar(qn, q, sig, k, foot) for k in ("RMv", "RMphi", "PD", "NFW")}
            dL = min(dist_scalar(qn, q, sig, k, foot) for k in lcdm)
            dB = min(d["RMv"], d["RMphi"], d["PD"])
            r["scalars"][qn] = dict(value=q[key], sigma=sig[key], d=d, d_LCDM=dL, d_bracket=dB,
                                    formB_kill="EXCLUDED (vertical)" if dB >= 3 else "NO VERDICT for form B",
                                    lfl_bracket=lfl_scalar(dB, dL), lfl_RMv=lfl_scalar(d["RMv"], dL),
                                    history={k: four_label_d(d[k], d["NFW"]) for k in ("RMv", "RMphi", "PD")})
        res[foot] = r
    return res


# ------------------------------------------------------------------ addendum A1: the headline shape statistic
def h_model(kind, foot, var, which):
    m = model_grid(kind, foot, var)
    return m["Kz20_R0"] / m["Kz11_R0"] if which == "H" else m["Sigma20_dark"] / m["Sigma11_dark"]


def h_band(kind, foot, which):
    if kind == "LCDM":
        v = [h_model(f"LCDM:M{i}", foot, var, which) for i in range(4) for var in VARS]
    else:
        v = [h_model(kind, foot, var, which) for var in VARS]
    return min(v), max(v)


def h_dist(m, sig, band):
    lo, hi = band
    return 0.0 if lo <= m <= hi else min(abs(m - lo), abs(m - hi)) / sig


def headline_block(q, sig, rob):
    out = {}
    P("\n" + "=" * 100)
    P("HEADLINE (addendum A1, frozen before DR4): H = K_z(R0, 2.0) / K_z(R0, 1.1); secondary H2 = Sigma_dark(<2.0) / Sigma_dark(<1.1)")
    for which, key in (("H", "H_Kz20_over_Kz11"), ("H2", "H2_Sdark20_over_Sdark11|B1_s1")):
        m, sg = q.get(key, np.nan), sig.get(key, np.nan)
        if not np.isfinite(m):
            P(f"  {which}: NOT MEASURED"); continue
        for foot in FOOTS:
            b = {k: h_band(k, foot, which) for k in ("RMv", "RMphi", "PD", "LCDM")}
            d = {k: h_dist(m, sg, b[k]) for k in b}
            dB = min(d["RMv"], d["RMphi"], d["PD"])
            lab = lfl_scalar(dB, d["LCDM"]).replace("FORM B PREFERRED", "B PREFERRED").replace("PREDICTED HALO PREFERRED", "LCDM PREFERRED")
            disc = lfl_scalar(d["PD"], min(d["RMv"], d["RMphi"], d["LCDM"])).replace("FORM B PREFERRED", "DISC PREFERRED").replace("PREDICTED HALO PREFERRED", "ROUND PREFERRED")
            causes = []
            for rn, rr in rob.items():
                mm = rr["q"].get(key, np.nan)
                if np.isfinite(mm):
                    dd = {k: h_dist(mm, sg, b[k]) for k in b}
                    l2 = lfl_scalar(min(dd["RMv"], dd["RMphi"], dd["PD"]), dd["LCDM"]).replace("FORM B PREFERRED", "B PREFERRED").replace("PREDICTED HALO PREFERRED", "LCDM PREFERRED")
                    if l2 != lab: causes.append(rn)
            if causes:
                lab = "NOT DIAGNOSTIC (" + ", ".join(sorted({"tracer dependent" if c.startswith("tracer") else "R0 dependent" for c in causes})) + ")"
            out[f"{which}|{foot}"] = dict(value=m, sigma=sg, bands=b, d=d, label=lab, disc_vs_round=disc)
            P(f"  {which} [{foot}] {m:.4f} +- {sg:.4f}; bands RMv {b['RMv'][0]:.3f}-{b['RMv'][1]:.3f} RMphi {b['RMphi'][0]:.3f}-{b['RMphi'][1]:.3f} "
              f"PD {b['PD'][0]:.3f}-{b['PD'][1]:.3f} LCDM {b['LCDM'][0]:.3f}-{b['LCDM'][1]:.3f}; d RMv {d['RMv']:.2f} RMphi {d['RMphi']:.2f} PD {d['PD']:.2f} LCDM {d['LCDM']:.2f}")
            P(f"    form B (bracket) vs LCDM: {lab}    disc (PD, retired, history) vs round (RM-v, RM-phi, LCDM): {disc}")
    return out


# ------------------------------------------------------------------ main
def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--release", choices=("dr3", "dr4"), required=True)
    ap.add_argument("--data", required=True); ap.add_argument("--nboot", type=int, default=200)
    a = ap.parse_args()
    t0 = time.time()
    wm = "REHEARSAL, NON-SCORING, NOT A RESULT" if a.release == "dr3" else "KZD1 lane labels, self-built, not registered labels"
    P("=" * 100); P(f"KZD1 {a.release.upper()}   [{wm}]")
    P("kappa = 1/2 and 5.41 FITTED; footings never pooled; self-built only; not independent of the theory's author; adopts nothing")
    P("=" * 100)
    T, files, nrows, ndup = load(a.release, a.data)
    P(f"rows {nrows} from {len(files)} chunk files; duplicate source_id {ndup}")
    for f in files:
        P(f"  {os.path.basename(f)} sha256 {hashlib.sha256(open(f, 'rb').read()).hexdigest()}")
    nb = int(np.sum(~np.isfinite(T["tentative_parallax_bias"]))) if a.release == "dr4" else 0
    P(f"rows with null tentative_parallax_bias (kept uncorrected): {nb}")
    if "radial_velocity_origin" in T:
        u, c = np.unique(T["radial_velocity_origin"], return_counts=True); P("radial_velocity_origin:", dict(zip(u.tolist(), c.tolist())))
    beta, sbeta, Vc, nbins = baseline_beta()
    P(f"rotation term from the committed DR4 self-built curve ({nbins} bins, 6-11 kpc): beta {beta:+.4f} +- {sbeta:.4f}, V_c(8.178) {Vc:.2f} km/s")

    base = dict(K.BASE_CFG)
    cache = {}

    def run(cfg, w=None, S=None):
        key = (cfg["bias_mult"], cfg["dered"], cfg["d_max"], cfg["b_min"], cfg["M_lo"], cfg["M_hi"], cfg["R0"])
        if S is None:
            if key not in cache:
                cache[key] = K.prepare(T, cfg)
            S = cache[key]
        return K.measure(S, cfg, w), S

    cells0, S0 = run(base)
    q0 = qvec(cells0, beta, Vc); v0, keys = flat(q0)
    P(f"primary: {S0['N']} tracer stars (density sample), {int(S0['kin'].sum())} kinematic")
    # bootstrap
    rng = np.random.default_rng(2); B = []
    for i in range(a.nboot):
        w = rng.poisson(1.0, size=S0["N"]).astype(float)
        B.append(flat(qvec(K.measure(S0, base, w), beta, Vc))[0])
    B = np.array(B)
    # systematics (criteria section 4; (g) departure D1)
    def shift(cfgs, mode):
        outs = [flat(qvec(run(dict(base, **c))[0], beta, Vc))[0] for c in cfgs]
        if mode == "half":
            return 0.5 * (outs[1] - outs[0])
        d = np.array([o - v0 for o in outs])
        j = np.nanargmax(np.where(np.isfinite(d), np.abs(d), -1), axis=0)
        return d[j, np.arange(d.shape[1])]
    SYS = {
        "a_parallax_bias": shift([dict(bias_mult=0.0), dict(bias_mult=2.0)], "half"),
        "b_tilt": shift([dict(h_sigma=2.5), dict(h_sigma=5.0), dict(tilt=False)], "max"),
        "c_north_south": shift([dict(hemi="north"), dict(hemi="south")], "half"),
        "d_extinction_mix": shift([dict(dered=True, d_max=5.0)], "max"),
        "e_latitude": shift([dict(b_min=30.0)], "max"),
        "f_estimator_form_D2": shift([dict(estimator="local")], "max"),
        "g_gradient_scales_D1": shift([dict(hR_w=2.0), dict(hR_w=3.5)], "max"),
    }
    SYS_H_TILT = shift([dict(h_sigma=2.5), dict(h_sigma=5.0)], "max")      # addendum A1: headline tilt term
    vb = 2 * 2 * beta * Vc ** 2 / 8.178 ** 2 / K.TWO_PI_G * (sbeta / beta if beta else 0)    # beta error on Sigma terms
    sysb = np.zeros_like(v0)
    for i, k in enumerate(keys):
        if k.startswith("Sigma11"): sysb[36 + i] = 1.1 * vb / 2
        if k.startswith("Sigma20"): sysb[36 + i] = 2.0 * vb / 2
        if k.startswith("rho_dark_slab"): sysb[36 + i] = 0.9 * vb / 2 / 1800.0
    SYS["h_rotation_beta"] = sysb
    # measured set: finite in primary and in every bootstrap / systematic
    fin = np.isfinite(v0) & np.all(np.isfinite(B), axis=0)
    for k, d in SYS.items():
        d[~np.isfinite(d)] = 0.0
    Bf = np.where(np.isfinite(B), B, 0.0)
    cov = np.cov(Bf.T) + sum(np.outer(d, d) for d in SYS.values())
    SYS_H_TILT[~np.isfinite(SYS_H_TILT)] = 0.0
    covH = np.cov(Bf.T) + sum(np.outer(d, d) for k, d in SYS.items() if k != "b_tilt") + np.outer(SYS_H_TILT, SYS_H_TILT)
    sig = {}
    for i, k in enumerate(keys):
        sig[k] = float(math.sqrt(cov[36 + i, 36 + i])) if fin[36 + i] else float("nan")
    for i, k in enumerate(keys):
        if k.startswith("H"):
            sig[k] = float(math.sqrt(covH[36 + i, 36 + i])) if fin[36 + i] else float("nan")
    idx_all = [i for i in range(36) if fin[i]]
    idx = [i for i in idx_all if GRID[i] in VALID_CELLS]            # departure D6: twin-validated cells only
    P(f"grid cells MEASURED {len(idx_all)}; scored (twin-validated, D6) {len(idx)}: {[GRID[i] for i in idx]}")
    P(f"MEASURED grid cells: {len(idx)} of 36; R0 cells: K_z(R0,1.1) {'yes' if np.isfinite(q0['Kz11_R0']) else 'NO'}, K_z(R0,2.0) {'yes' if np.isfinite(q0['Kz20_R0']) else 'NO'}")
    P("\nK_z/(2 pi G) [Msun/pc^2], model frame; stat (bootstrap) and total errors; systematic shifts a..h:")
    for i, c in enumerate(GRID + [(K.R0_MODEL, 1.1), (K.R0_MODEL, 2.0)]):
        if i < 36:
            j = i; val = v0[i]
        else:
            j = 36 + keys.index("Kz11_R0" if c[1] == 1.1 else "Kz20_R0"); val = v0[j]
        if not fin[j]:
            P(f"  R {c[0]:6.3f} |z| {c[1]:.1f}: NOT MEASURED"); continue
        st = float(np.std(B[:, j])); tot = float(math.sqrt(cov[j, j]))
        sh = " ".join(f"{k[0]}{SYS[k][j]:+.1f}" for k in SYS)
        ce = cells0[c]
        P(f"  R {c[0]:6.3f} |z| {c[1]:.1f}: {val:7.2f} +- {st:5.2f} (stat) +- {tot:5.2f} (total)  [{sh}]  tilt {ce['T']:+.2f} slices {ce['nsl']}{' dlnR default' if ce['dlnR_default'] else ''}")
    P("\nR0 quantities:")
    for k in ("Kz11_R0", "Kz20_R0", "Sigma11_true", "Sigma20_true", "Sigma11_dark|B1_s1", "rho_dark_slab_Msun_pc3|B1_s1"):
        if np.isfinite(q0.get(k, np.nan)):
            ex = f" ({q0[k] * 37.96631263543429:.3f} +- {sig[k] * 37.96631263543429:.3f} GeV/cm^3)" if k.startswith("rho") else ""
            P(f"  {k:<30} {q0[k]:10.4f} +- {sig[k]:.4f}{ex}")
    cov_grid = cov[np.ix_(idx, idx)]
    primary = score(q0, cov_grid, idx, sig)

    # robustness: tracers and R0 (same covariance; criteria section 6)
    rob = {}
    for name, c in (("tracer_bright", dict(M_lo=-1.0, M_hi=0.0)), ("tracer_faint", dict(M_lo=0.0, M_hi=1.0)),
                    ("R0_8.122", dict(R0=8.122)), ("R0_8.275", dict(R0=8.275)), ("R0_8.34", dict(R0=8.34))):
        cc, _ = run(dict(base, **c)); qq = qvec(cc, beta, Vc)
        ii = [i for i in idx if np.isfinite(qq["grid"][i])]
        sub = [idx.index(i) for i in ii]
        rob[name] = dict(q=qq, res=score(qq, cov_grid[np.ix_(sub, sub)], ii, sig))

    def lab_path(r, foot, part, qn, field):
        x = r[foot][part] if part == "vector" else r[foot]["scalars"].get(qn, {})
        return x.get(field)

    headline = headline_block(q0, sig, rob)
    P("\n" + "=" * 100)
    P(f"LABELS [{wm}]")
    final = {}
    for foot in FOOTS:
        P(f"\n--- footing {foot} (a0 = {'9.36e-11' if foot == 'canonical' else '1.13e-10'})")
        final[foot] = {}
        items = [("vector", None)] + [("scalars", q) for q in SCAL]
        for part, qn in items:
            x = primary[foot]["vector"] if part == "vector" else primary[foot]["scalars"].get(qn)
            if not x:
                P(f"  {qn or 'MW12 vector'}: NOT MEASURED"); continue
            out = {}
            for field in ("formB_kill", "lfl_bracket", "lfl_RMv"):
                lab = x[field]; causes = []
                for rn, rr in rob.items():
                    other = lab_path(rr["res"], foot, part, qn, field)
                    if other is not None and other != lab:
                        causes.append(rn)
                tr = [c for c in causes if c.startswith("tracer")]; r0 = [c for c in causes if c.startswith("R0")]
                if tr or r0:
                    lab = "NOT DIAGNOSTIC (" + ", ".join(["tracer dependent"] * bool(tr) + ["R0 dependent"] * bool(r0)) + ")"
                out[field] = lab
            out["history"] = x["history"]
            final[foot][qn or "MW12_vector"] = out
            if part == "vector":
                P(f"  MW12 vector ({x['N']} cells): chi2 RMv {x['chi2']['RMv']:.1f} (s {x['s_best']['RMv']:.3f}), RMphi {x['chi2']['RMphi']:.1f}, PD {x['chi2']['PD']:.1f}, "
                  f"NFW(DR3 fit) {x['chi2']['NFW']:.1f}; predicted halo {' / '.join(f'{c:.1f}' for c in x['chi2_LCDM'])} (M200 0.85/1.01/1.17/1.38e12); "
                  f"p RMv {x['p']['RMv']:.3g} RMphi {x['p']['RMphi']:.3g} PD {x['p']['PD']:.3g} LCDM {x['p_LCDM']:.3g}")
                P(f"    form B kill-only: {out['formB_kill']}   like for like (bracket F = {x['lfl_bracket_F']}, Delta {x['lfl_bracket_delta']:+.1f}): {out['lfl_bracket']}   "
                  f"RM-v alone (Delta {x['lfl_RMv_delta']:+.1f}): {out['lfl_RMv']}")
            else:
                P(f"  {qn}: {x['value']:.4f} +- {x['sigma']:.4f}; d RMv {x['d']['RMv']:.2f} RMphi {x['d']['RMphi']:.2f} PD {x['d']['PD']:.2f} "
                  f"NFW {x['d']['NFW']:.2f} predicted halo {x['d_LCDM']:.2f}; bracket {x['d_bracket']:.2f}")
                P(f"    form B kill-only: {out['formB_kill']}   like for like (bracket): {out['lfl_bracket']}   RM-v alone: {out['lfl_RMv']}")
            P(f"    history (retired readings vs the NFW fitted to DR3, no weight): " + ", ".join(f"{k} {v}" for k, v in x["history"].items()))
    P("\nrobustness runs (labels compared above):")
    for rn, rr in rob.items():
        P(f"  {rn}: K_z(R0,1.1) {rr['q']['Kz11_R0']:.2f}; grid cells {int(np.sum(np.isfinite(rr['q']['grid'])))}; " +
          "; ".join(f"{f} vector {rr['res'][f]['vector'].get('formB_kill', '-')} / {rr['res'][f]['vector'].get('lfl_bracket', '-')}" for f in FOOTS))
    P(f"\nruntime {time.time() - t0:.0f} s")
    js = dict(lane="KZD1", release=a.release, watermark=wm, files={os.path.basename(f): hashlib.sha256(open(f, 'rb').read()).hexdigest() for f in files},
              rows=nrows, tracer_stars=int(S0["N"]), kinematic=int(S0["kin"].sum()), beta=[beta, sbeta, Vc],
              grid_cells=[list(c) for c in GRID], Kz_grid=[None if not fin[i] else float(v0[i]) for i in range(36)],
              Kz_grid_stat=[None if not fin[i] else float(np.std(B[:, i])) for i in range(36)],
              Kz_grid_total=[None if not fin[i] else float(math.sqrt(cov[i, i])) for i in range(36)],
              scalars={k: [float(q0[k]), sig[k]] for k in keys if np.isfinite(q0[k])},
              systematics={k: [None if not np.isfinite(x) else float(x) for x in d] for k, d in SYS.items()}, keys=keys,
              labels=final, headline=headline, primary_detail=primary, predictions_sha256=PRED_SHA)
    json.dump(js, open(os.path.join(HERE, f"kzd1_{a.release}.json"), "w"), indent=1, default=float)
    open(os.path.join(HERE, f"kzd1_{a.release}.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
