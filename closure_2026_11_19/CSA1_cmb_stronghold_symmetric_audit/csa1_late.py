#!/usr/bin/env python3
"""CSA1 (FROZEN_CRITERIA.md sha256 c4187a93...): out-of-sample BAO / H0 prediction of the CMB-only fit, and the late-time
dark-energy histories carried on the CMB fit's early physics, with the MUSE a0(z) cross-check.
Usage: csa1_late.py predict | late | mut3
kappa = 1/2 FITTED; X = 5.41 FITTED; not theory closed. Cold component = cold dark energy (no particle)."""
import os, sys, json, math, time, ast, re
sys.dont_write_bytecode = True
os.environ["OMP_NUM_THREADS"] = "4"
import numpy as np
from scipy.optimize import minimize, brentq
from scipy import stats
from scipy.special import ndtri_exp
import camb
camb.set_feedback_level(0)
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "../.."))
PARTS = os.path.join(HERE, "parts")
NOTE = "kappa = 1/2 FITTED; X = 5.41 FITTED; not theory closed"
CKM = 299792.458; G = 6.67430e-11; CL = 2.99792458e8; MPC = 3.0856775814913673e22
OMR = 2.4728e-5 * (1 + 3.046 * 7 / 8 * (4 / 11) ** (4 / 3))      # as f1a.py (photons + 3.046 massless neutrinos)
FOOT = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
SH0ES = (73.04, 1.04)    # FROM THE LITERATURE, not re-derived here: Riess et al. 2022, ApJL 934, L7
def _js(o):
    if isinstance(o, (np.bool_,)): return bool(o)
    if isinstance(o, np.integer): return int(o)
    return float(o)
def dump(name, obj): json.dump(obj, open(os.path.join(PARTS, name), "w"), indent=1, default=_js)
def load(name): return json.load(open(os.path.join(PARTS, name)))
def sig_from_chi2(chi2, dof):
    if chi2 <= 0: return 0.0
    logp = stats.chi2.logsf(chi2, dof); return float(-ndtri_exp(logp - math.log(2.0)))

# ------------------------------------------------------------------ DESI DR2 BAO: parsed from the record's on-disk table (CFG681)
src = open(os.path.join(REPO, "campaign_fresh_gravity/CFG681_bao_raw_geometry/cfg681_bao.py")).read()
ANISO = ast.literal_eval(re.search(r"ANISO = (\[.*?\])\n", src, re.S).group(1)); BGS = ast.literal_eval(re.search(r"BGS = (\(.*?\))\n", src).group(1))
def bao_vector(aniso=ANISO, bgs=BGS):
    d, z, kind = [], [], []; C = np.zeros((13, 13)); i = 0
    for (nm, zz, dm, sdm, dh, sdh, r) in aniso:
        d += [dm, dh]; z += [zz, zz]; kind += ["DM", "DH"]
        C[i, i] = sdm ** 2; C[i + 1, i + 1] = sdh ** 2; C[i, i + 1] = C[i + 1, i] = r * sdm * sdh; i += 2
    d.append(bgs[1]); z.append(bgs[0]); kind.append("DV"); C[i, i] = bgs[2] ** 2
    return np.array(d), np.array(z), kind, C
BD, BZ, BK, BC = bao_vector(); BCi = np.linalg.inv(BC)
NAMES_BAO = [f"{a[0]} {k}" for a in ANISO for k in ("DM/rd", "DH/rd")] + ["BGS DV/rd"]

# ------------------------------------------------------------------ DES-SN5YR Dovekie (CFG684 loader logic)
IN = os.path.join(REPO, "..", "_external_data", "cfg684_inputs", "des5")
def load_des(sample):
    rows = [l.split() for l in open(os.path.join(IN, "DES-Dovekie_HD.csv")) if l.startswith("SN:")]
    dz = np.array([float(r[3]) for r in rows]); dzh = np.array([float(r[4]) for r in rows]); dmu = np.array([float(r[5]) for r in rows])
    ids = np.array([int(r[2]) for r in rows])
    npz = np.load(os.path.join(IN, "STAT+SYS.npz")); n = int(npz[npz.files[0]][0]); Wd = np.zeros((n, n)); Wd[np.triu_indices(n)] = npz[npz.files[1]]
    Wd = Wd + np.triu(Wd, 1).T; Cfull = np.linalg.inv(Wd)
    sel = dz > 0
    if sample == "des_only": sel = sel & (ids == 10)
    Cd = Cfull[np.ix_(sel, sel)]; W = np.linalg.inv(Cd); one = np.ones(sel.sum())
    return dict(z=dz[sel], zh=dzh[sel], mu=dmu[sel], W=W, one=one, A=one @ W @ one, n=int(sel.sum()), nlegacy=int((sel & (ids != 10)).sum()))

# ------------------------------------------------------------------ expansion histories
def fde(z, model, p):
    if model == "LCDM": return np.ones_like(z)
    if model == "CPL": w0, wa = p
    elif model == "THAW": w0 = p[0]; wa = -1.58 * (1 + w0)
    elif model == "FREEZE": w0 = p[0]; wa = 1.0 * (1 + w0)
    return (1 + z) ** (3 * (1 + w0 + wa)) * np.exp(-3 * wa * z / (1 + z))
def wpair(model, p):
    if model == "LCDM": return (-1.0, 0.0)
    if model == "CPL": return tuple(p)
    return (p[0], -1.58 * (1 + p[0])) if model == "THAW" else (p[0], 1.0 * (1 + p[0]))
def E2(z, h, om, model, p): return om * (1 + z) ** 3 + OMR * (1 + z) ** 4 + (h * h - om - OMR) * fde(z, model, p)   # in (100 km/s/Mpc)^2
XG = np.linspace(0, math.log(1 + 1200.0), 6001)
def DM_star(zs, h, om, model, p):
    x = XG * math.log(1 + zs) / XG[-1]; z = np.expm1(x); f = (1 + z) / np.sqrt(E2(z, h, om, model, p))
    return CKM / 100 * float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(x)))
ZG = np.linspace(0, 2.5, 5001)
def dist_grid(h, om, model, p):
    e2 = E2(ZG, h, om, model, p)
    if np.any(e2 <= 0): return None
    f = 1 / np.sqrt(e2); I = np.r_[0, np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(ZG))]; return CKM / 100 * I, CKM / 100 * f   # D_C(z), D_H(z) in Mpc

# ------------------------------------------------------------------ carried early physics (L6 CMB fit)
REF = os.environ.get("CSA1_REF", "L6P"); SUF = "" if REF == "L6P" else "_" + REF
L6 = load(f"fit_{REF}.json"); H1 = load(f"hess_H1{SUF}.json")   # amendment A2: L6P is the reference
def camb_bg(pr):
    p = camb.CAMBparams(); p.set_cosmology(H0=100 * pr["h"], ombh2=pr["ob"], omch2=pr["oc"], tau=pr["tau"], mnu=0.0, num_massive_neutrinos=0, nnu=3.046, TCMB=2.7255)
    p.WantCls = False; return camb.get_background(p)
def early_lin():
    """r_d, r_s(z*), z* linear in (omega_b, omega_c) from CAMB central differences at L6's best fit."""
    pr = dict(L6["pars"]); R = camb_bg(pr); d = R.get_derived_params(); v0 = np.array([d["rdrag"], d["rstar"], d["zstar"]])
    J = np.zeros((3, 2))
    for j, (k, s) in enumerate((("ob", 1e-4), ("oc", 1e-3))):
        a = dict(pr); b = dict(pr); a[k] += s; b[k] -= s
        da = camb_bg(a).get_derived_params(); db = camb_bg(b).get_derived_params()
        J[:, j] = (np.array([da["rdrag"], da["rstar"], da["zstar"]]) - np.array([db["rdrag"], db["rstar"], db["zstar"]])) / (2 * s)
    return dict(v0=v0, J=J, ob0=pr["ob"], oc0=pr["oc"], theta_camb=d["thetastar"], DM_camb=d["rstar"] / (d["thetastar"] / 100))
EL = early_lin()
def early(ob, oc): return EL["v0"] + EL["J"] @ np.array([ob - EL["ob0"], oc - EL["oc0"]])
# carried Gaussian on (omega_b, omega_c, 100 theta*): Hessian covariance mapped by the CAMB Jacobian
Cx = np.array(H1["cov"]); Jth = np.array(H1["J_derived"])[1]
Jc = np.vstack([np.eye(6)[0], np.eye(6)[1], Jth]); CP = Jc @ Cx @ Jc.T; CPi = np.linalg.inv(CP)
MP = np.array([L6["pars"]["ob"], L6["pars"]["oc"], L6["thetastar100"]])

def solve_h(ob, oc, th100, model, p):
    rd, rs, zs = early(ob, oc); om = ob + oc
    g = lambda h: 100 * rs / DM_star(zs, h, om, model, p) - th100
    try: return brentq(g, 0.35, 1.2, xtol=1e-9), rd
    except Exception: return None, rd
def bao_model(h, om, rd, model, p, z=BZ, kind=BK):
    gr = dist_grid(h, om, model, p)
    if gr is None: return None
    DC, DH = gr; out = []
    for zz, k in zip(z, kind):
        dc = np.interp(zz, ZG, DC); dh = np.interp(zz, ZG, DH)
        out.append({"DM": dc, "DH": dh, "DV": (zz * dc * dc * dh) ** (1 / 3)}[k] / rd)
    return np.array(out)
def sn_chi2(h, om, model, p, S):
    gr = dist_grid(h, om, model, p); DC = gr[0]
    r = S["mu"] - 5 * np.log10((1 + S["zh"]) * np.interp(S["z"], ZG, DC)); b = S["one"] @ S["W"] @ r
    return float(r @ S["W"] @ r - b * b / S["A"])

# ------------------------------------------------------------------ MUSE a0(z) slope (MDZ1 weights, E1)
MZ = np.array([0.502, 0.824, 1.046, 1.274]); MA = np.array([1.99, 2.200, 2.572, 2.71]); ME = np.array([0.086, 0.105, 0.112, 0.136])
MT = np.array([0.0, 0.005, 0.005, 0.0]); MS = np.sqrt((ME / MA) ** 2 + (MT / MA) ** 2); MUSE_SLOPE, MUSE_SIG = 0.4262, 0.0806
def wslope(z, y, s):
    w = 1 / s ** 2; S, Sx, Sy, Sxx, Sxy = w.sum(), (w * z).sum(), (w * y).sum(), (w * z * z).sum(), (w * z * y).sum()
    return (S * Sxy - Sx * Sy) / (S * Sxx - Sx * Sx)
def a0_slope(model, p): return wslope(MZ, 0.5 * np.log(fde(MZ, model, p)), MS)
def a0_today(h, om):
    rc = 3 * (h * 100e3 / MPC) ** 2 / (8 * math.pi * G); ode = (h * h - om - OMR) / (h * h)
    return 0.5 * CL * math.sqrt(G * ode * rc), 0.5 * CL * math.sqrt(G * rc)

# ------------------------------------------------------------------ task 2: out-of-sample prediction of L6 (CAMB, no refit)
def camb_bao(pr):
    R = camb_bg(pr); rd = R.get_derived_params()["rdrag"]; out = []
    for zz, k in zip(BZ, BK):
        dm = R.comoving_radial_distance(zz); dh = CKM / R.hubble_parameter(zz)
        out.append({"DM": dm, "DH": dh, "DV": (zz * dm * dm * dh) ** (1 / 3)}[k] / rd)
    return np.array(out)
def do_predict():
    t0 = time.time(); names = H1["names"]; x = np.array(L6["x"]); C = np.array(H1["cov"]); stp = np.array(H1["steps"])
    def pr_of(xx): return dict(zip(names, xx))
    m0 = camb_bao(pr_of(x)); J = np.zeros((13, 6))
    for i in range(6):
        e = np.zeros(6); e[i] = stp[i] * 0.5; J[:, i] = (camb_bao(pr_of(x + e)) - camb_bao(pr_of(x - e))) / stp[i]
    Cm = J @ C @ J.T; r = BD - m0
    chiA = float(r @ BCi @ r); chiB = float(r @ np.linalg.inv(BC + Cm) @ r)
    # M2: LRG2 D_M/r_d shifted by +5 sigma
    Dm = BD.copy(); Dm[2] += 5 * ANISO[1][3]; rM = Dm - m0; chiM = float(rM @ BCi @ rM)
    Dn = BD.copy(); Dn[2] -= 5 * ANISO[1][3]; rN = Dn - m0; chiN = float(rN @ BCi @ rN)
    H0, sH0 = 100 * L6["pars"]["h"], H1["sig_derived"][0]
    pull = (SH0ES[0] - H0) / math.hypot(SH0ES[1], sH0)
    # form B footing-tied (F1A B2): h fixed by a0 and kappa = 1/2; sigma from omega_m only
    sig_om = math.sqrt(C[0, 0] + C[1, 1] + 2 * C[0, 1]); B5 = {}
    for foot in ("canonical", "alt"):
        f = json.load(open(os.path.join(REPO, f"closure_2026_11_07/F1A_primary_cmb_audit/parts/fit_B2_{foot}_cold.json")))
        hB = f["pars"]["h"]; sh = sig_om / (2 * hB) if foot == "canonical" else 0.0
        mB = camb_bao(dict(f["pars"])); rB = BD - mB
        B5[foot] = dict(H0=100 * hB, sigma_H0_from_omega_m=100 * sh, pull_SH0ES=(SH0ES[0] - 100 * hB) / math.hypot(SH0ES[1], 100 * sh),
                        chi2_PA=f["chi2"]["PA"], bao_chi2_pred_BAOerr=float(rB @ BCi @ rB), bao_sigma=sig_from_chi2(float(rB @ BCi @ rB), 13))
    out = dict(model_L6=m0.tolist(), data=BD.tolist(), names=NAMES_BAO, pulls_BAOerr=(r / np.sqrt(np.diag(BC))).tolist(),
               pulls_with_CMB=(r / np.sqrt(np.diag(BC + Cm))).tolist(),
               chi2_pred_BAOerr=chiA, sigma_BAOerr=sig_from_chi2(chiA, 13), chi2_pred_withCMB=chiB, sigma_withCMB=sig_from_chi2(chiB, 13),
               H0_L6=H0, sigma_H0_L6=sH0, SH0ES_literature=SH0ES, SH0ES_ref="Riess et al. 2022, ApJL 934, L7 (from the literature, not re-derived here)",
               pull_H0=pull, B5_footing_tied=B5, M2=dict(chi2_shifted=chiM, dchi2=chiM - chiA, pass_=chiM - chiA > 15), M2b_posthoc=dict(shift="-5 sigma", chi2_shifted=chiN, dchi2=chiN - chiA, pass_=chiN - chiA > 15),
               note="BAO distances are extracted by DESI with a fiducial template (data-team assumption). " + NOTE, wall_s=time.time() - t0)
    dump(f"predict{SUF}.json", out)
    print("PREDICT chi2 BAOerr %.2f (%.2f sigma), withCMB %.2f (%.2f sigma); H0 %.3f +- %.3f, pull vs SH0ES %.2f; M2 dchi2 %.1f, M2b (post hoc, -5 sigma) dchi2 %.1f" %
          (chiA, out["sigma_BAOerr"], chiB, out["sigma_withCMB"], H0, sH0, pull, chiM - chiA, chiN - chiA), flush=True)
    for n, a, b in zip(NAMES_BAO, out["pulls_BAOerr"], out["pulls_with_CMB"]): print(f"  {n:18s} pull {a:+.2f} (with CMB err {b:+.2f})")
    print("  B5", json.dumps(B5, default=float), flush=True)

# ------------------------------------------------------------------ task 3: late-time histories
NP = {"LCDM": 0, "CPL": 2, "THAW": 1, "FREEZE": 1}
STARTS = {"LCDM": [[]], "CPL": [[-0.9, -0.5], [-0.7, -1.0]], "THAW": [[-0.95], [-0.8]], "FREEZE": [[-0.95], [-0.8]]}
def make_chi2(model, S, bao=None, muse=False):
    bd = BD if bao is None else bao
    def parts(q):
        ob, oc, th = q[:3]; p = list(q[3:])
        if model != "LCDM":
            w0, wa = wpair(model, p)
            if not (-1.6 <= w0 <= -0.3) or w0 + wa >= 0 or (model == "CPL" and not (-3.5 <= wa <= 2.0)): return None
        h, rd = solve_h(ob, oc, th, model, p)
        if h is None: return None
        om = ob + oc; m = bao_model(h, om, rd, model, p)
        if m is None: return None
        dq = np.array([ob, oc, th]) - MP; cp = float(dq @ CPi @ dq); rb = bd - m; cb = float(rb @ BCi @ rb)
        cs = sn_chi2(h, om, model, p, S) if S is not None else 0.0
        cm = ((MUSE_SLOPE - a0_slope(model, p)) / MUSE_SIG) ** 2 if muse else 0.0
        return dict(prior=cp, bao=cb, sn=cs, muse=cm, tot=cp + cb + cs + cm, h=h, rd=rd)
    return parts
def fit_hist(model, S, bao=None, muse=False):
    parts = make_chi2(model, S, bao, muse); f = lambda q: (lambda r: 1e9 if r is None else r["tot"])(parts(q))
    runs = []
    for s in STARTS[model]:
        q0 = np.r_[MP, s]; step = np.r_[np.sqrt(np.diag(CP)), [0.05] * len(s)]
        simplex = [q0] + [q0 + np.eye(len(q0))[i] * step[i] for i in range(len(q0))]
        r = minimize(f, q0, method="Nelder-Mead", options=dict(initial_simplex=np.array(simplex), maxfev=4000, xatol=1e-7, fatol=1e-5))
        r = minimize(f, r.x, method="Nelder-Mead", options=dict(maxfev=4000, xatol=1e-8, fatol=1e-6))
        runs.append((float(r.fun), r.x.tolist()))
    runs.sort(); best = runs[0]; q = np.array(best[1]); P = parts(q); p = list(q[3:]); w0, wa = wpair(model, p)
    om = q[0] + q[1]; a0c, a0a = a0_today(P["h"], om); sl = a0_slope(model, p)
    return dict(model=model, k=NP[model], q=q.tolist(), w0=w0, wa=wa, chi2=P["tot"], chi2_parts={k: P[k] for k in ("prior", "bao", "sn", "muse")},
                H0=100 * P["h"], rd=P["rd"], Omega_m=om / P["h"] ** 2, a0_canonical_def=a0c, a0_alt_def=a0a, muse_slope=sl,
                muse_pull=(MUSE_SLOPE - sl) / MUSE_SIG, starts_chi2=[r[0] for r in runs], N2_pass=bool(runs[-1][0] - runs[0][0] <= 0.05),
                bao_pte_sigma=sig_from_chi2(P["bao"], 13))
def do_late():
    t0 = time.time()
    # KA2: own theta* at L6 best fit vs CAMB
    pr = L6["pars"]; rd, rs, zs = early(pr["ob"], pr["oc"]); th_own = 100 * rs / DM_star(zs, pr["h"], pr["ob"] + pr["oc"], "LCDM", [])
    ka2 = dict(theta_own=th_own, theta_camb=EL["theta_camb"], rel=th_own / EL["theta_camb"] - 1, pass_=abs(th_own / EL["theta_camb"] - 1) <= 2e-4)
    ka2 = {k: (bool(v) if isinstance(v, np.bool_) else v) for k, v in ka2.items()}; print("KA2", json.dumps(ka2, default=_js), flush=True)
    hS, _ = solve_h(*MP, "LCDM", []); print("carried prior mean", MP.tolist(), "sigmas", np.sqrt(np.diag(CP)).tolist(), "h(LCDM) at mean", hS, flush=True)
    out = dict(KA2=ka2, carried=dict(mean=MP.tolist(), cov=CP.tolist(), names=["omega_b", "omega_c", "100theta*"],
                                      early_lin=dict(v0=EL["v0"].tolist(), J=EL["J"].tolist(), names=["r_d", "r_s*", "z*"])), combos={})
    samples = {"BAO+CMBcarry": None}
    for smp in ("full", "des_only"):
        S = load_des(smp); samples[f"BAO+CMBcarry+DES5{smp}"] = S
        print(f"DES5 {smp}: n {S['n']} (legacy {S['nlegacy']})", flush=True)
    for cname, S in samples.items():
        nN = 13 + 3 + (S["n"] if S is not None else 0); rows = {}
        for model in ("LCDM", "CPL", "THAW", "FREEZE"):
            rows[model] = fit_hist(model, S)
        rows["CPL+MUSE"] = fit_hist("CPL", S, muse=True); rows["CPL+MUSE"]["k"] = 2
        c0 = rows["LCDM"]["chi2"]
        for m, r in rows.items():
            r["dchi2_vs_LCDM"] = r["chi2"] - c0; r["dAIC_vs_LCDM"] = r["chi2"] - c0 + 2 * r["k"]; r["dBIC_vs_LCDM"] = r["chi2"] - c0 + r["k"] * math.log(nN)
        best_aic = min(rows[m]["chi2"] + 2 * rows[m]["k"] for m in ("LCDM", "CPL", "THAW", "FREEZE"))
        for m in ("LCDM", "CPL", "THAW", "FREEZE"):
            r = rows[m]; r["dAIC_vs_best"] = r["chi2"] + 2 * r["k"] - best_aic
            r["distance_pass"] = bool(r["dAIC_vs_best"] <= 4 and r["bao_pte_sigma"] < 3.0)
            r["muse_pass"] = bool(r["muse_pull"] <= 2); r["both_pass"] = r["distance_pass"] and r["muse_pass"]
        dist_cpl = rows["CPL"]["chi2"]; rj = rows["CPL+MUSE"]; rj["distance_chi2_cost"] = (rj["chi2"] - rj["chi2_parts"]["muse"]) - dist_cpl
        out["combos"][cname] = dict(N=nN, rows=rows)
        print(f"\n== {cname} (N {nN})", flush=True)
        for m, r in rows.items():
            print(f"  {m:9s} w0 {r['w0']:+.3f} wa {r['wa']:+.3f} chi2 {r['chi2']:.2f} [prior {r['chi2_parts']['prior']:.2f} bao {r['chi2_parts']['bao']:.2f} sn {r['chi2_parts']['sn']:.2f} muse {r['chi2_parts']['muse']:.2f}]"
                  f" dchi2 {r['dchi2_vs_LCDM']:+.2f} dAIC {r['dAIC_vs_LCDM']:+.2f} dBIC {r['dBIC_vs_LCDM']:+.2f} H0 {r['H0']:.2f} Om {r['Omega_m']:.4f}"
                  f" a0c {r['a0_canonical_def']:.4e} a0alt {r['a0_alt_def']:.4e} muse slope {r['muse_slope']:+.4f} pull {r['muse_pull']:.2f}"
                  + (f" dist_pass {r['distance_pass']} muse_pass {r['muse_pass']} both {r['both_pass']}" if "distance_pass" in r else f" dist cost {r.get('distance_chi2_cost', 0):+.2f}")
                  + f" N2 {r['N2_pass']} {np.round(r['starts_chi2'], 3).tolist()}", flush=True)
    out["wall_s"] = time.time() - t0; out["note"] = "BAO from a fiducial-template extraction (DESI's assumption). Thawing calibration wa = -1.58(1+w0) quoted from memory (de Putter and Linder 2008). " + NOTE
    dump(f"late{SUF}.json", out); print(f"late done {time.time() - t0:.0f} s", flush=True)

def do_mut3():
    t0 = time.time(); p = [-0.7, -1.0]; h, rd = solve_h(*MP, "CPL", p); mock = bao_model(h, MP[0] + MP[1], rd, "CPL", p)
    rC = fit_hist("CPL", None, bao=mock); rL = fit_hist("LCDM", None, bao=mock)
    ok = abs(rC["w0"] + 0.7) <= 0.05 and abs(rC["wa"] + 1.0) <= 0.2 and rL["chi2"] - rC["chi2"] > 10
    STARTS["CPL"] = [[-0.95, -0.2], [-1.1, 0.3]]; rC2 = fit_hist("CPL", None, bao=mock)
    m3b = dict(w0=rC2["w0"], wa=rC2["wa"], chi2_CPL=rC2["chi2"], pass_=bool(abs(rC2["w0"] + 0.7) <= 0.05 and abs(rC2["wa"] + 1.0) <= 0.2))
    print("M3b (post hoc, starts away from truth)", json.dumps(m3b, default=_js), flush=True)
    out = dict(M3b_posthoc=m3b, M3=dict(w0=rC["w0"], wa=rC["wa"], chi2_CPL=rC["chi2"], chi2_LCDM=rL["chi2"], dchi2=rL["chi2"] - rC["chi2"], pass_=bool(ok)), wall_s=time.time() - t0, note=NOTE)
    dump("mut_M3.json", out); print("M3", json.dumps(out["M3"], default=_js), flush=True)

if __name__ == "__main__":
    a = sys.argv[1]; t0 = time.time(); {"predict": do_predict, "late": do_late, "mut3": do_mut3}[a](); print(f"done {a} {time.time() - t0:.0f} s", flush=True)
