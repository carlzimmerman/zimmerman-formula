#!/usr/bin/env python3
"""KHL1 (FROZEN_CRITERIA.md, commit 151693766d; AMENDMENT_A1.md, commit 9cbc8ff317): the KiDS host line on MK1's raw grader,
picture (A) MK1's capped static dust and picture (B) QX10's retained n = 1 core added as a source of the law inside ONE1's
finite capped halo (cap on the law's phantom only), at the record points 0.3149, 1, 3, 10 and the members 19.5, 39, 130 per
Mpc (lens epoch), both footings; rotation rows (MK1 row 5, QX10 G5) at the members' z 0 values 15, 30, 100.

Modes (one thread per process; a part file per point; SIGTERM stops cleanly between points; a rerun resumes):
    python3 khl1.py --prep            build picture (A) tables (MK1's own and neighbour tables, both footings, M-SIGN)
    python3 khl1.py --ka              KiDS known answers KA1, KA2, KA4 (part files)
    python3 khl1.py --small           KA3, KA5a, KA6 and the rotation rows (part file)
    python3 khl1.py --work I N        KiDS points, worker I of N
    python3 khl1.py --final           assemble, grade, write khl1.out / .json and khl1_MUT.out / .json
Large table caches go to $KHL1_CACHE (default: the system temp folder), never into this folder.
MK1's, ONE1's, QX10's and QX8's scripts are executed read-only; nothing is written next to them (no bytecode either).

How the core enters picture (B) (stated before any number): every lens of catalogue mass Mgal is a point host of mass
M_b = k Mgal (k the fitted mass factor). Its core is QX10's solve_static for that host (pointmass(M_b), retained target
f_cap x R x M_b with R = OD/OB = 5.5619, K = G lambda^2 / (2 pi), lambda = 2 pi / mu, QX10's r_ta(M_b), law on, host on),
so the core mass scales with the fitted factor. In units of r_M(M_b) and M_b the solve depends on m = mu r_M(M_b) and on
r_ta / r_M; at fixed mu and footing both are functions of m alone (M_b = a0 (m / mu)^2 / G), so one table in m per
(mu, footing) is exact in k: a lens at factor k reads the entry m = mu r_M(k Mgal), whose core was solved for that very
host mass. Source of the law = M_b (1 + kappa(x)), kappa the core's enclosed mass; the law's phantom ph = ell(ms, x) - ms
(ms = 1 + kappa) ends where it reaches X (PD1's share); beyond, ell = 1 + kappa(x) + X (the core keeps adding, unboosted).
Neighbours: the same table read at their own m = mu lambda r_MC (MK1's convention), total ell_end M_b, end radius
max(x_cap, x_core) r_M.

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
"""
# Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
import os, sys
sys.dont_write_bytecode = True
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
import json, math, time, signal, warnings, resource, tempfile, importlib.util, io, contextlib
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
warnings.filterwarnings("ignore")

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MK1D = os.path.join(REPO, "fable52_push", "MK1_one_dust_constant")
QX10P = os.path.join(REPO, "closure_2026_11_06", "QX10_window_hardening", "iter_2_capture_dynamics", "qx10_i2.py")
PARTS = os.path.join(HERE, "khl1_parts"); os.makedirs(PARTS, exist_ok=True)
CACHE = os.environ.get("KHL1_CACHE") or os.path.join(tempfile.gettempdir(), "khl1_cache")
CRIT = "151693766d (A1 9cbc8ff317)"
NOTE = "Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED."
T0 = time.time()
STOP = {"flag": False}
def tm(): return f"[{time.time() - T0:.0f} s, {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**30:.2f} GB]"
def P(s=""): print(s, flush=True)

MEMBERS = (19.5, 39.0, 130.0); RECORD = (0.3149, 1.0, 3.0, 10.0); MU_ALL = RECORD + MEMBERS
MEM_Z0 = {19.5: 15.0, 39.0: 30.0, 130.0: 100.0}
FCAP0 = 0.76; BAND = 0.45; STRICT = (-0.20, 0.45)

def clean(o):
    if isinstance(o, dict): return {(str(k) if not isinstance(k, tuple) else "|".join(map(str, k))): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, np.ndarray): return [clean(v) for v in o.tolist()]
    if isinstance(o, (np.floating, float)): return float(o) if np.isfinite(o) else None
    if isinstance(o, np.integer): return int(o)
    if isinstance(o, np.bool_): return bool(o)
    return o

def save_json(fn, obj):
    tmp = fn + ".tmp"; json.dump(clean(obj), open(tmp, "w"), indent=1); os.replace(tmp, fn)

def load_module(path, name):
    spec = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m

# ======================================================================== task list (KiDS points)
def task_id(t):
    if t["pic"] == "A":
        return f"A_{t['f']}_mu{t['mu']:.6g}_s{int(t['sig']):+d}"
    return f"B_{t['f']}_mu{t['mu']:.6g}_fc{t['fcap']:.6g}_{t['kind']}"

def all_tasks():
    T = []
    for f in ("canonical", "alt"):
        for mu in (0.0,) + MU_ALL: T.append(dict(pic="A", f=f, mu=mu, sig=1.0, role="primary" if mu > 0 else "KA1"))
    T.append(dict(pic="A", f="canonical", mu=1.13, sig=1.0, role="KA2"))
    T.append(dict(pic="A", f="alt", mu=0.7652, sig=1.0, role="KA2")); T.append(dict(pic="A", f="alt", mu=0.8748, sig=1.0, role="KA2"))
    T.append(dict(pic="A", f="canonical", mu=1.0, sig=-1.0, role="M3"))
    for f in ("canonical", "alt"):
        T.append(dict(pic="B", f=f, mu=39.0, fcap=0.0, kind="core", role="KA4"))
        for mu in MU_ALL: T.append(dict(pic="B", f=f, mu=mu, fcap=FCAP0, kind="core", role="primary"))
        for mu in MEMBERS:
            for fc in (0.25, 0.05): T.append(dict(pic="B", f=f, mu=mu, fcap=fc, kind="core", role="fcap"))
    T.append(dict(pic="B", f="canonical", mu=39.0, fcap=FCAP0, kind="shell1Mpc", role="M1"))
    T.append(dict(pic="B", f="canonical", mu=130.0, fcap=2 * FCAP0, kind="core", role="M4"))
    return T

# ======================================================================== the KiDS machinery (loaded only when needed)
NS = None; J = None; LB = None; QX = None

def load_qx10():
    global QX
    if QX is None:
        with contextlib.redirect_stdout(io.StringIO()):
            QX = load_module(QX10P, "qx10_readonly")
    return QX

def load_kids():
    """MK1's mk1_kids.py up to its grids (which executes ONE1's sections 1-6), read-only; PARTS redirected to the cache."""
    global NS, J, LB
    src = open(os.path.join(MK1D, "mk1_kids.py")).read(); cut = src.index("COARSE = [0.03")
    NS = dict(__file__=os.path.join(MK1D, "mk1_kids.py"), __name__="mk1_prefix_readonly")
    exec(compile(src[:cut], os.path.join(MK1D, "mk1_kids.py"), "exec"), NS)
    os.makedirs(os.path.join(CACHE, "A"), exist_ok=True); NS["PARTS"] = os.path.join(CACHE, "A")
    J = NS["J"]; LB = NS["LB"]
    signal.signal(signal.SIGTERM, lambda *a: STOP.update(flag=True))
    load_qx10()

# ------------------------------------------------------------------------ evaluator (ONE1's amps / fit, CO and fixed k as parameters)
CO4 = [0, 1, 2, 3]; CO3 = [0, 1, 2]

def amps_g(mk, f, Snum, CO, data=False):
    tw, sk, M, Ml = J.BASE[(mk, f)]; d = J.SD[mk]; t = Snum.sum(0)
    fac = 4 * J.G if data else 1.0
    N = fac * t / tw; Nl = fac * (t - Snum) / (tw - d["Sw"]); w2 = 1 / sk ** 2; CI = J.CI
    def A(Nx, Mx, cols): return (Nx[..., cols] * Mx[..., cols] * w2[cols]).sum(-1) / (Mx[..., cols] ** 2 * w2[cols]).sum(-1)
    return dict(out=A(N, M, CO), in_=A(N, M, CI), out_l=A(Nl, Ml, CO), in_l=A(Nl, Ml, CI), per=N[CO] / M[CO], per_l=Nl[:, CO] / Ml[:, CO])

DATC = {}
def dat_g(mk, f, CO):
    key = (mk, f, tuple(CO))
    if key not in DATC: DATC[key] = amps_g(mk, f, J.SD[mk]["Sg"], CO, data=True)
    return DATC[key]

def fit_g(mk, f, S_of_k, kvalid=None, CO=CO4, kfix=None):
    """ONE1's fit (verbatim logic) with the outer bins CO and, if kfix, k held fixed (full and every jackknife sample)."""
    KGRID, LKG, NPAT, jk = J.KGRID, J.LKG, J.NPAT, J.jk; nb = len(CO)
    d = dat_g(mk, f, CO); ain = np.zeros(len(KGRID)); aout = np.zeros(len(KGRID)); ainl = np.zeros((len(KGRID), NPAT)); aoutl = np.zeros((len(KGRID), NPAT))
    per = np.zeros((len(KGRID), nb)); perl = np.zeros((len(KGRID), NPAT, nb))
    for ik in range(len(KGRID)):
        if kvalid is not None and not kvalid[ik]: ain[ik] = np.nan; continue
        a = amps_g(mk, f, S_of_k[ik], CO); ain[ik], aout[ik], ainl[ik], aoutl[ik], per[ik], perl[ik] = a["in_"], a["out"], a["in_l"], a["out_l"], a["per"], a["per_l"]
    ok = np.isfinite(ain); L = LKG[ok]
    def solve(target, curve):
        c = curve[ok]
        hit = np.where((c[:-1] - target) * (c[1:] - target) <= 0)[0]
        if len(hit) == 0: return np.nan
        i = int(hit[0]); return float(L[i] + (target - c[i]) * (L[i + 1] - L[i]) / (c[i + 1] - c[i])) if c[i + 1] != c[i] else float(L[i])
    if kfix is None:
        lk = solve(d["in_"], ain); lkl = np.array([solve(d["in_l"][l], ainl[:, l]) for l in range(NPAT)])
        if not (np.isfinite(lk) and np.all(np.isfinite(lkl))): return None
    else:
        lk = math.log(kfix); lkl = np.full(NPAT, lk)
    def at(curve, lkx): return float(np.interp(lkx, L, curve[ok]))
    mo = at(aout, lk); mi = at(ain, lk); mol = np.array([at(aoutl[:, l], lkl[l]) for l in range(NPAT)]); mil = np.array([at(ainl[:, l], lkl[l]) for l in range(NPAT)])
    pm = np.array([at(per[:, c], lk) for c in range(nb)]) / mi; pml = np.array([[at(perl[:, l, c], lkl[l]) for c in range(nb)] for l in range(NPAT)]) / mil[:, None]
    Rd = d["out"] / d["in_"]; Rdl = d["out_l"] / d["in_l"]; Rm = mo / mi; Rml = mol / mil
    pdd = d["per"] / d["in_"]; pdl = d["per_l"] / d["in_l"][:, None]
    D = pdd - pm; Dl = pdl - pml; C = (NPAT - 1) / NPAT * ((Dl - Dl.mean(0)).T @ (Dl - Dl.mean(0))); chi2 = float(D @ np.linalg.solve(C, D)) * (NPAT - nb - 2) / (NPAT - 1)
    return dict(k=float(math.exp(lk)), Rs_data=Rd, s_data=jk(Rdl), Rs_model=Rm, diff=Rd - Rm, s_diff=jk(Rdl - Rml), diff_l=Rdl - Rml,
                z=(Rd - Rm) / jk(Rdl - Rml), chi2=chi2, A_in_model_over_data=mi / d["in_"], p_data=pdd, p_model=pm)

CHI2_LINE = {4: 9.49, 3: 7.815}

def band_read(k):
    lk = math.log10(k); return dict(log10k=lk, band=bool(abs(lk) <= BAND), strict=bool(STRICT[0] <= lk <= STRICT[1]))

def gates_from(res, nb):
    """MK1's grade_point gate logic on fit results res[sub]; returns lines, ok flags."""
    g = {}
    for sub in ("all", "late", "early"):
        q = res[sub]; g[f"G-K1 {sub}"] = dict(z=q["z"], diff=q["diff"], sigma=q["s_diff"], ok=bool(abs(q["diff"]) <= 2 * q["s_diff"]), Rs_model=q["Rs_model"],
                                              Rs_data=q["Rs_data"], s_data=q["s_data"], k=q["k"])
    qa = res["all"]; g["G-K2 all profile"] = dict(chi2=qa["chi2"], line=CHI2_LINE[nb], ok=bool(qa["chi2"] <= CHI2_LINE[nb]))
    qe, ql = res["early"], res["late"]; dd = qe["diff"] - ql["diff"]; sd = J.jk(qe["diff_l"] - ql["diff_l"])
    g["G-K3 type difference"] = dict(diff=dd, sigma=sd, z=dd / sd, ok=bool(abs(dd) <= 2 * sd))
    return g

def evaluate(f, OS, NBn, folded):
    """all readings of one point from the own sums OS[mk] (nk, 50, 10) and the per-unit-k neighbour term NBn (nlam, n1, 10)."""
    LAMS = NS["LAMS"]; lam_of_k = np.sqrt(J.KGRID * J.A0C / J.A0[f]); kval = (lam_of_k >= min(LAMS)) & (lam_of_k <= max(LAMS))
    SC = {}
    def Stot(mk):
        if mk not in SC:
            NBS = np.stack([J.psum(J.WW1 * NBn[il], J.MASKS[mk]) for il in range(len(LAMS))]); cs = CubicSpline(np.log(LAMS), NBS, axis=0)
            S_nb = np.stack([J.KGRID[ik] * cs(math.log(min(max(lam_of_k[ik], min(LAMS)), max(LAMS)))) for ik in range(len(J.KGRID))])
            SC[mk] = OS[mk] + S_nb
        return SC[mk]
    out = {}
    for name, F, CO, kfix in (("primary", 1.6, CO4, None), ("veto1.3", 1.3, CO4, None), ("outer0-2", 1.6, CO3, None), ("k_fixed_1", 1.6, CO4, 1.0)):
        res = {sub: fit_g(("KO1", F, sub), f, Stot(("KO1", F, sub)), kval, CO, kfix) for sub in ("all", "late", "early")}
        if any(v is None for v in res.values()):
            out[name] = dict(status="FAIL", reason="no k fit (model never reaches the data's inner amplitude)", k=None); continue
        g = gates_from(res, len(CO)); k = res["all"]["k"]; br = band_read(k)
        gates_ok = all(v["ok"] for v in g.values()) and not folded
        out[name] = dict(lines=g, k=k, k_late=res["late"]["k"], k_early=res["early"]["k"], band=br, gates_ok=bool(gates_ok),
                         status="PASS" if (gates_ok and br["band"]) else "FAIL", status_strict="PASS" if (gates_ok and br["strict"]) else "FAIL",
                         failing=[kk for kk, v in g.items() if not v["ok"]] + ([] if br["band"] else ["k outside the band"]) + (["folded"] if folded else []),
                         A_in_model_over_data=res["all"]["A_in_model_over_data"], chi2_4bin=None)
        if name == "outer0-2":   # the four-bin chi^2 at this fit's k is not defined; report the three-bin value and its line
            out[name]["note"] = "R_s with outer bins 0-2; G-K2 on the three-bin profile, line 7.815 (chi^2 3 dof, p 0.05); Hartlap (50-3-2)/49"
    q10 = fit_g(("KO1", 1.0, "all"), f, Stot(("KO1", 1.0, "all")), kval)
    out["reported_1.0_all"] = dict(z=q10["z"], Rs_model=q10["Rs_model"], k=q10["k"]) if q10 else None
    return out

# ------------------------------------------------------------------------ picture (A): MK1's tables and code path, unchanged
def a_tables(f, sig):
    X = J.XP[f]; return NS["own_table"](X, sig), NS["nb_tables"](X, sig)

def run_A(t):
    f, mu, sig = t["f"], t["mu"], t["sig"]; X = J.XP[f]; TAB, HT = a_tables(f, sig); mu_m = mu / J.Mpc
    OS, nfo = NS["own_sums_dust"](f, mu_m, TAB)
    NBn, nb_fold, npair = NS["nb_term"](X, mu_m, HT)
    folded = int(nfo.max()) > 0 or nb_fold > 0
    ev = evaluate(f, OS, NBn, folded)
    r = dict(task=t, folded=bool(folded), own_folded_max=int(nfo.max()), nb_folded=int(nb_fold), nb_pairs=int(npair), readings=ev)
    k = ev["primary"].get("k")
    if k and mu > 0:   # lenses read above MK1's table edge m = 10 (clipped to the edge, as MK1's code does)
        m = mu_m * np.sqrt(J.G * k * J.Mg1 / J.A0[f]); msk = J.MASKS[("KO1", 1.6, "all")]
        r["own_m_above_table_edge"] = dict(n=int(np.sum(m[msk] > 10.0)), of=int(msk.sum()), m_max=float(m[msk].max()))
    return r

# ------------------------------------------------------------------------ picture (B): the retained core inside the capped halo
def b_profile(m, mu, f, fcap, kind, X, n_out=6000):
    """profile (units r_M(M_b), M_b) of a point host M_b = a0 (m/mu)^2 / G with QX10's core, law on, phantom capped at X."""
    a0 = J.A0[f]; rM = m / (mu / J.Mpc); M = a0 * rM ** 2 / J.G / J.Msun        # Msun
    a0k = QX.A0K[f]; rMq = math.sqrt(QX.GK * M / a0k)                           # kpc, the solver's own unit (rel. diff 1.3e-4 from SI)
    meta = dict(m=m, M_b=M, rM_kpc=rMq)
    if fcap > 0:
        Mt = fcap * QX.R * M
        s = QX.solve_static(QX.pointmass(M), Mt, QX.K_of(2 * math.pi / mu * 1e3), QX.r_ta(M), a0k)
        meta.update(Rs_kpc=s["Rs"], rta_kpc=QX.r_ta(M), bound=bool(s["bound"]), retained_over_target=s["retained"] / Mt, its=int(s["its"]), err=float(s["err"]))
        if kind == "core":
            rr = s["r"] / rMq; KK = s["Md"] / M; RHO = s["rho"] * rMq ** 3 / M; xs = s["Rs"] / rMq
            lrr = np.log(rr)
            def kap(x):
                x = np.asarray(x, float); lx = np.log(x)
                v = np.interp(lx, lrr, KK); v = np.where(x < rr[0], KK[0] * (x / rr[0]) ** 3, v); return np.where(x > xs, KK[-1], v)
            def dkap(x):
                x = np.asarray(x, float); v = np.interp(np.log(x), lrr, RHO); v = np.where(x > xs, 0.0, v); return 4 * math.pi * x * x * v
        else:   # M1: the same retained mass in a thin uniform shell at 0.98-1.02 Mpc
            Mr = s["retained"] / M; x1, x2 = 980.0 / rMq, 1020.0 / rMq; xs = x2; rho_s = Mr / (4 * math.pi / 3 * (x2 ** 3 - x1 ** 3))
            def kap(x):
                x = np.asarray(x, float); return Mr * np.clip((x ** 3 - x1 ** 3) / (x2 ** 3 - x1 ** 3), 0.0, 1.0)
            def dkap(x):
                x = np.asarray(x, float); return np.where((x >= x1) & (x <= x2), 4 * math.pi * x * x * rho_s, 0.0)
            meta.update(shell_kpc=(980.0, 1020.0))
    else:
        xs = 0.0
        def kap(x): return np.zeros_like(np.asarray(x, float))
        def dkap(x): return np.zeros_like(np.asarray(x, float))
        meta.update(Rs_kpc=0.0, bound=True, retained_over_target=None)
    xt = math.sqrt(X * (X + 1))
    def ph(x):
        ms = 1.0 + kap(x); return LB.ell_of(ms, x) - ms
    xg = np.geomspace(LB.XMIN, xt * (1 + 1e-9), 40000); pg = ph(xg); i = int(np.argmax(pg >= X))
    if pg[i] < X: xc = xt
    else: xc = brentq(lambda z: float(ph(np.array([z]))[0]) - X, xg[max(i - 1, 0)], xg[i], xtol=1e-13 * xt, rtol=1e-13)
    xend = max(xc, xs)
    x = np.geomspace(LB.XMIN, xend, n_out)
    extra = [xc] + ([xs * (1 - 1e-6)] if 0 < xs < xend else [])
    if kind == "shell1Mpc" and fcap > 0: extra += list(np.linspace(x1, x2, 400))
    x = np.unique(np.concatenate([x, np.array(extra)])); x = x[x <= xend]
    k_ = kap(x); dk = dkap(x); ms = 1.0 + k_
    S = np.sqrt(0.25 * ms * ms + ms * x * x)
    inside = x <= xc
    ell = np.where(inside, LB.ell_of(ms, x), ms + X)
    dell = np.where(inside, dk * (0.5 + (0.5 * ms + x * x) / (2 * S)) + ms * x / S, dk)
    meta.update(x_cap=xc, x_core=xs, x_end=xend, ell_end=float(ell[-1]), kappa_end=float(k_[-1]))
    return dict(ok=True, x=x, ell=ell, dell=dell, xc=xend), meta, kap

def m_range_own(f, mu):
    a0 = J.A0[f]; mu_m = mu / J.Mpc
    return mu_m * math.sqrt(J.G * J.KGRID[0] * J.Mg1.min() / a0), mu_m * math.sqrt(J.G * J.KGRID[-1] * J.Mg1.max() / a0)

def m_range_nb(mu):
    rMC = np.sqrt(J.G * J.mN / J.A0C); mu_m = mu / J.Mpc; LAMS = NS["LAMS"]
    return mu_m * min(LAMS) * rMC.min(), mu_m * max(LAMS) * rMC.max()

def tkey(f, mu, fcap, kind): return f"B_{f}_mu{mu:.6g}_fc{fcap:.6g}_{kind}"

def b_tables(f, mu, fcap, kind):
    """own ratio table (0.05 dex in m) and neighbour kernel tables (0.1 dex) for one (mu, footing, f_cap, kind); cached."""
    X = J.XP[f]; d = os.path.join(CACHE, "B"); os.makedirs(d, exist_ok=True); key = tkey(f, mu, fcap, kind)
    fo, fn, fm = os.path.join(d, key + "_own.npz"), os.path.join(d, key + "_nb.npz"), os.path.join(d, key + "_meta.json")
    if os.path.exists(fo) and os.path.exists(fn) and os.path.exists(fm):
        a = np.load(fo); b = np.load(fn)
        return (dict(lm0=float(a["lm0"]), dlm=float(a["dlm"]), R=a["R"]),
                dict(lm0=float(b["lm0"]), dlm=float(b["dlm"]), HL=b["HL"], HU=b["HU"], CC=b["CC"], LD=b["LD"], fb=b["fb"], tot=b["tot"], xend=b["xend"]),
                json.load(open(fm)))
    t0 = time.time()
    lo, hi = m_range_own(f, mu); dlm = 0.05; lm0 = math.floor(math.log10(lo) / dlm) * dlm - dlm; n = int(math.ceil((math.log10(hi) - lm0) / dlm)) + 2
    R = np.ones((n, len(J.UG))); metas = []
    for i in range(n):
        prof, meta, _ = b_profile(10 ** (lm0 + dlm * i), mu, f, fcap, kind, X); R[i] = LB.dsig_profile(J.UG, prof) / J.D_INF; metas.append(meta)
    t1 = time.time()
    lo2, hi2 = m_range_nb(mu); dl2 = 0.1; l20 = math.floor(math.log10(lo2) / dl2) * dl2 - dl2; n2 = int(math.ceil((math.log10(hi2) - l20) / dl2)) + 2
    HL = HU = None; CC = []; fb = np.zeros(n2); tot = np.zeros(n2); xend = np.zeros(n2); metas2 = []; LD = None
    for i in range(n2):
        prof, meta, _ = b_profile(10 ** (l20 + dl2 * i), mu, f, fcap, kind, X); T = LB.build_H_prof(prof, X)
        if HL is None: HL = np.zeros((n2,) + T["HL"].shape, np.float32); HU = np.zeros_like(HL); LD = T["LD"]
        HL[i], HU[i] = T["HL"], T["HU"]; CC.append(T["CC"]); tot[i] = meta["ell_end"]; fb[i] = 1.0 / meta["ell_end"]; xend[i] = meta["x_end"]; metas2.append(meta)
    CC = np.array(CC)
    np.savez(fo + ".tmp.npz", lm0=lm0, dlm=dlm, R=R); os.replace(fo + ".tmp.npz", fo)
    np.savez(fn + ".tmp.npz", lm0=l20, dlm=dl2, HL=HL, HU=HU, CC=CC, LD=LD, fb=fb, tot=tot, xend=xend); os.replace(fn + ".tmp.npz", fn)
    meta = dict(own=metas, nb=metas2, own_range=(lo, hi), nb_range=(lo2, hi2), seconds_own=t1 - t0, seconds_nb=time.time() - t1)
    save_json(fm, meta)
    return (dict(lm0=lm0, dlm=dlm, R=R), dict(lm0=l20, dlm=dl2, HL=HL, HU=HU, CC=CC, LD=LD, fb=fb, tot=tot, xend=xend), json.load(open(fm)))

def cells_B(a0, k, mu_m, TAB, CH=6000):
    """MK1's cells_dust with the (B) table: bilinear in (log10 m, log u); returns cells and the number of lens-nodes off the table."""
    C = np.zeros((J.n1, 10)); R = TAB["R"]; n = R.shape[0]; LU0, DLU = J.LUG[0], J.LUG[1] - J.LUG[0]; noff = 0
    for c0 in range(0, J.n1, CH):
        sl = slice(c0, min(c0 + CH, J.n1))
        g = k * J.GB1[sl]; fl = J.glaw(g, a0); lu = 0.5 * np.log(a0 / g)
        m = mu_m * np.sqrt(J.G * k * J.Mg1[sl] / a0); fm = (np.log10(m) - TAB["lm0"]) / TAB["dlm"]; noff += int(np.sum((fm < 0) | (fm > n - 1)))
        im = np.clip(np.floor(fm).astype(np.int64), 0, n - 2); am = np.clip(fm - im, 0.0, 1.0)
        fu = (lu - LU0) / DLU; iu = np.clip(np.floor(fu).astype(np.int64), 0, len(J.UG) - 2); au = np.clip(fu - iu, 0.0, 1.0)
        a_ = im[:, None, None]; w_ = am[:, None, None]
        rat = (1 - w_) * ((1 - au) * R[a_, iu] + au * R[a_, iu + 1]) + w_ * ((1 - au) * R[a_ + 1, iu] + au * R[a_ + 1, iu + 1])
        C[sl] = np.where(J.OKC1[sl], (fl * rat * J.WGL[None, None, :]).sum(-1) / 2, 0.0)
    return C, noff

def own_sums_B(f, mu_m, TAB):
    out = {mk: np.zeros((len(J.KGRID), J.NPAT, 10)) for mk in J.MASKS}; noff = 0
    for ik, k in enumerate(J.KGRID):
        C, no = cells_B(J.A0[f], k, mu_m, TAB); noff = max(noff, no); W = J.WW1 * np.nan_to_num(C, nan=0.0)
        for mk, msk in J.MASKS.items(): out[mk][ik] = J.psum(W, msk)
    return out, noff

def H_eval_fb(rho, dl, TS, ti):
    """MK1's H_eval_multi with a per-element baryon fraction fb = 1 / ell_end of the table entry."""
    fb = TS["fb"][ti]; dl = np.maximum(dl, 1e-12); LD = TS["LD"]; NW = LB.NW
    Hpm = np.where(rho > dl, 2 * np.log(np.maximum(rho, 1e-300) / dl) - 1.0, 0.0)
    ld = np.clip(np.log(dl), LD[0], LD[-1]); fi = (ld - LD[0]) / (LD[1] - LD[0])
    i = np.clip(np.floor(fi).astype(np.int64), 0, len(LD) - 2); a = fi - i
    lo = np.maximum(0.0, dl - 1.0); above = rho >= dl + 1.0; below = rho <= lo; upper = (rho >= dl) & ~above
    with np.errstate(divide="ignore", invalid="ignore"):
        wl = np.clip(np.where(dl > lo, (rho - lo) / (dl - lo), 0.0), 0.0, 1.0)
    wu = np.clip(rho - dl, 0.0, 1.0)
    ww = np.where(upper, wu, wl) * (NW - 1); j = np.clip(np.floor(ww).astype(np.int64), 0, NW - 2); b = ww - j
    HL, HU, CC = TS["HL"], TS["HU"], TS["CC"]
    def row(ii):
        hl = (1 - b) * HL[ti, ii, j] + b * HL[ti, ii, j + 1]; hu = (1 - b) * HU[ti, ii, j] + b * HU[ti, ii, j + 1]
        return np.where(upper, hu, hl)
    hmid = (1 - a) * row(i) + a * row(i + 1) + np.where(upper, 2 * np.log1p(np.maximum(rho, 0.0)), 0.0)
    cc = (1 - a) * CC[ti, i] + a * CC[ti, i + 1]
    Hph = np.where(above, cc + 2 * np.log(np.maximum(rho, 1e-300)) - 1.0, np.where(below & (dl >= 1.0), 0.0, hmid))
    return fb * Hpm + (1 - fb) * Hph

def nb_term_B(mu_m, HT):
    """MK1's nb_term for picture (B): neighbour j at lambda reads the entry nearest m_j = mu lambda r_MC,j; total ell_end M_b,j,
    end radius lambda x_end r_MC,j; search radius R_h + the largest end radius over the lambda grid (per neighbour)."""
    LAMS = NS["LAMS"]; rMC = np.sqrt(J.G * J.mN / J.A0C); nT = len(HT["xend"])
    def tix(m): return np.clip(np.rint((np.log10(m) - HT["lm0"]) / HT["dlm"]).astype(np.int64), 0, nT - 1)
    rtmax = np.zeros(len(J.mN)); noff = 0
    for lam in LAMS:
        mm = mu_m * lam * rMC; ti = tix(mm); rtmax = np.maximum(rtmax, lam * HT["xend"][ti] * rMC)
    real = np.zeros((len(LAMS), J.n1, 10)); shuf = np.zeros((len(LAMS), J.n1, 10)); npair = 0; nset = 1 + len(J.PERMS)
    for iset, pos in enumerate([None] + list(range(len(J.PERMS)))):
        acc = real if iset == 0 else shuf
        Lx = J.XL1 if pos is None else J.XL1[J.PERMS[pos]]; Ls = J.SELF1 if pos is None else J.SELF1[J.PERMS[pos]]
        for (ii, tree) in J.TREES:
            if tree is None: continue
            rext = rtmax[ii].max()
            for i0 in range(0, J.n1, 400):
                i1 = min(i0 + 400, J.n1); th = (J.RH1[i0:i1] + rext) / J.DAl1[i0:i1]
                lists = tree.query_ball_point(Lx[i0:i1], r=2 * np.sin(np.minimum(th, math.pi) / 2))
                c = np.fromiter((len(x) for x in lists), dtype=np.int64, count=len(lists)); tot = int(c.sum())
                if tot == 0: continue
                li = i0 + np.repeat(np.arange(len(c)), c); j = ii[np.fromiter((jj for x in lists for jj in x), dtype=np.int64, count=tot)]
                keep = (j != Ls[li]) & (np.abs(J.chiN[j] - J.chil1[li]) < 230.0); li, j = li[keep], j[keep]
                d = 2 * np.arcsin(np.minimum(np.linalg.norm(J.xN[j] - Lx[li], axis=1) / 2, 1.0)) * J.DAl1[li]
                keep = d < (J.RH1[li] + rtmax[j]); li, j, d = li[keep], j[keep], d[keep]
                if len(j) == 0: continue
                if iset == 0: npair += len(j)
                pref = 4 * J.G * J.mN[j] / math.pi; R1c = J.R1e[li]; R2c = J.R2e[li]; OKc = J.OKC1[li]; RHc = J.RH1[li]
                for il, lam in enumerate(LAMS):
                    ti = tix(mu_m * lam * rMC[j]); rt = lam * HT["xend"][ti] * rMC[j]; TOT = HT["tot"][ti]
                    sel = d < (RHc + rt)
                    for cb in range(10):
                        r1, r2, okc = R1c[:, cb], R2c[:, cb], OKc[:, cb]
                        K = np.zeros(len(j)); act = okc & (d < r2 + rt) & sel
                        if act.any():
                            a_ = np.where(act)[0]; rta = rt[a_]
                            inside = r1[a_] > d[a_] + rta
                            K[a_[inside]] = 2 * np.log(r2[a_[inside]] / r1[a_[inside]])
                            g_ = a_[~inside]
                            if len(g_):
                                K[g_] = H_eval_fb(r2[g_] / rt[g_], d[g_] / rt[g_], HT, ti[g_]) - H_eval_fb(r1[g_] / rt[g_], d[g_] / rt[g_], HT, ti[g_])
                        val = np.where(okc, pref * TOT * K / (r2 ** 2 - r1 ** 2), 0.0)
                        acc[il, :, cb] += np.bincount(li, weights=val, minlength=J.n1)
    return real - shuf / (nset - 1), npair

def median_lens_core(f, mu, fcap, kind, k):
    """core radius and cold mass inside the inner window's edges (catalogue radii) for the median lens (1.6 R_h, all) at factor k."""
    msk = J.MASKS[("KO1", 1.6, "all")]; Mg = float(np.median(J.Mg1[msk])) / J.Msun
    Mb = k * Mg; a0 = J.A0[f]; m = (mu / J.Mpc) * math.sqrt(J.G * Mb * J.Msun / a0)
    prof, meta, kap = b_profile(m, mu, f, fcap, kind, J.XP[f])
    r_in = math.sqrt(J.G * Mg * J.Msun / J.EDGES[13]) / J.Mpc * 1e3; r_out = math.sqrt(J.G * Mg * J.Msun / J.EDGES[7]) / J.Mpc * 1e3   # kpc
    rM = meta["rM_kpc"]
    return dict(Mgal_median=Mg, k=k, M_b=Mb, core_radius_kpc=meta.get("Rs_kpc"), bound=meta.get("bound"), cap_radius_kpc=meta["x_cap"] * rM,
                inner_window_kpc=(r_in, r_out), cold_in_inner_edge_Mb=float(kap(np.array([r_in / rM]))[0]), cold_in_outer_edge_Mb=float(kap(np.array([r_out / rM]))[0]),
                cold_total_Mb=meta["kappa_end"])

def run_B(t):
    f, mu, fcap, kind = t["f"], t["mu"], t["fcap"], t["kind"]; X = J.XP[f]
    TAB, HT, meta = b_tables(f, mu, fcap, kind); mu_m = mu / J.Mpc
    OS, noff = own_sums_B(f, mu_m, TAB)
    NBn, npair = nb_term_B(mu_m, HT)
    ev = evaluate(f, OS, NBn, False)
    own = meta["own"]; cl = [e for e in own if e.get("retained_over_target") is not None]
    ka5b = dict(n=len(own), n_bound=sum(1 for e in cl if e["bound"]), max_dev_bound=max([abs(e["retained_over_target"] - 1) for e in cl if e["bound"]] or [0.0]),
                min_retained_unbound=min([e["retained_over_target"] for e in cl if not e["bound"]] or [None], key=lambda v: 9 if v is None else v),
                nb_n=len(meta["nb"]), nb_n_bound=sum(1 for e in meta["nb"] if e.get("bound")), nb_max_dev_bound=max([abs(e["retained_over_target"] - 1) for e in meta["nb"] if e.get("bound") and e.get("retained_over_target") is not None] or [0.0]))
    r = dict(task=t, readings=ev, own_nodes_off_table=noff, nb_pairs=int(npair), KA5b=ka5b, table_seconds=(meta["seconds_own"], meta["seconds_nb"]),
             x_end_max_own=max(e["x_end"] for e in own), x_cap_range_own=(min(e["x_cap"] for e in own), max(e["x_cap"] for e in own)))
    k = ev["primary"].get("k")
    if k: r["median_lens"] = median_lens_core(f, mu, fcap, kind, k)
    return r

def run_task(t):
    fn = os.path.join(PARTS, task_id(t) + ".json")
    if os.path.exists(fn): return json.load(open(fn))
    t0 = time.time(); r = run_A(t) if t["pic"] == "A" else run_B(t); r["seconds"] = time.time() - t0
    r["peak_GB_process"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**30
    save_json(fn, r); return json.load(open(fn))

def short(r):
    p = r["readings"]["primary"]
    if "lines" not in p: return f"{task_id(r['task'])}: {p['status']} ({p.get('reason')})"
    g = p["lines"]
    return (f"{task_id(r['task'])}: z {g['G-K1 all']['z']:+.2f}/{g['G-K1 late']['z']:+.2f}/{g['G-K1 early']['z']:+.2f}; R_s model {g['G-K1 all']['Rs_model']:.3f} data {g['G-K1 all']['Rs_data']:.3f}; "
            f"k {p['k']:.3f}; chi2 {g['G-K2 all profile']['chi2']:.2f}; G-K3 z {g['G-K3 type difference']['z']:+.2f} -> {p['status']} (strict {p['status_strict']})")

# ======================================================================== small tasks: KA3, KA5a, KA6, rotation rows
def run_small():
    fn = os.path.join(PARTS, "small.json")
    if os.path.exists(fn): return json.load(open(fn))
    load_qx10(); out = {}
    # KA3 QX10
    ka3 = {}
    for f, a0k in QX.A0K.items():
        bL, bE = QX.baselines(a0k); row = dict(G6_baseline=bL)
        for lam in (15.8489, 31.6228):
            o = QX.grade_cell(lam * 1e3, a0k); row[f"G6_shift_{lam}"] = o["G6_mean"] - bL
        ka3[f] = row
    out["KA3"] = ka3
    # KA5a isolated limit (law off, host off), members at the lens epoch
    ka5a = {}
    for mu in MEMBERS:
        lam = 2 * math.pi / mu * 1e3; Mt = 4.23 * 4.7e10
        s = QX.solve_static(QX.pointmass(0.0), Mt, QX.K_of(lam), 50 * lam, QX.A0K["canonical"], law=False, host=False)
        Rs = s["Rs"]; half = QX.Mdust_at(s, Rs / 2) / s["retained"]
        ka5a[f"{mu:g}"] = dict(Rs_kpc=Rs, pi_over_mu_kpc=math.pi / mu * 1e3, rel=Rs / (math.pi / mu * 1e3) - 1, half_frac=half, one_over_pi=1 / math.pi)
    out["KA5a"] = ka5a
    # rotation rows (B): QX10's G5 at the members' z 0 stiffness, f_cap 0.76 (and the f_cap rows 0.25, 0.05)
    g5 = {}
    for fc in (FCAP0, 0.25, 0.05):
        for mu in MEM_Z0.values():
            for f, a0k in QX.A0K.items():
                K = QX.K_of(2 * math.pi / mu * 1e3); rows = []
                for nm, Mb, Ro in QX.G5SYS:
                    s = QX.solve_static(QX.expdisc(Mb, Ro), fc * QX.R * Mb, K, QX.r_ta(Mb), a0k)
                    rows.append(dict(name=nm, Mb=Mb, Ropt=Ro, ratio=QX.Mdust_at(s, Ro) / Mb, Rs_kpc=s["Rs"], bound=s["bound"], retained_frac=s["retained"] / (fc * QX.R * Mb)))
                mx = max(x["ratio"] for x in rows)
                g5[f"fc{fc:g}|mu{mu:g}|{f}"] = dict(rows=rows, max_ratio=mx, ref_ratio=rows[0]["ratio"], status="PASS" if all(x["ratio"] <= 0.3 for x in rows) else "FAIL")
    out["G5"] = g5
    # rotation rows (A): MK1's row 5 grader (mk1_sparc.py up to its grid, read-only), KA6 at its edge
    src = open(os.path.join(MK1D, "mk1_sparc.py")).read(); cut = src.index("GRID = list(")
    NSS = dict(__file__=os.path.join(MK1D, "mk1_sparc.py"), __name__="mk1_sparc_readonly")
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(src[:cut], os.path.join(MK1D, "mk1_sparc.py"), "exec"), NSS)
    LBs = NSS["LB"]; row5 = {}; ka6 = {}
    EDGE = {"canonical": (10 ** (0.85 + 0.0), 10 ** 0.9), "alt": (10 ** 0.75, 10 ** 0.8)}   # MK1's grid points 7.0795 / 7.9433 and 5.6234 / 6.3096
    for f in LBs.FOOT:
        TAB = NSS["outer_table"](NSS["XP"][f], 1.0)
        for mu in EDGE[f]:
            r = NSS["grade"](f, mu, TAB); ka6[f"{f}|{mu:.4f}"] = dict(rms=r["rms"], U=r["U_median"], PASS=r["PASS"])
        for mu in MEM_Z0.values():
            r = NSS["grade"](f, mu, TAB); row5[f"mu{mu:g}|{f}"] = dict(rms=r["rms"], U_median=r["U_median"], folded=r["folded"], max_MK_over_Mb_at_last=r["max_MK_over_Mb_at_last"],
                                                                    status="PASS" if r["PASS"] else "FAIL")
        # the cold mass inside R_opt in units of M_b on picture (A)'s state: MK1's capped point-mass profile at m = mu r_M(M_b), QX10's G5 systems
        for mu in MEM_Z0.values():
            rows = []
            for nm, Mb, Ro in QX.G5SYS:
                rM = math.sqrt(LBs.G * Mb * LBs.MSUN / LBs.A0[f]); m = (mu / LBs.MPC) * rM
                p = LBs.capped_branch([m], NSS["XP"][f], 1.0)[0]
                if p["ok"]:
                    xo = Ro * LBs.KPC / rM; kap = float(np.interp(math.log(xo), np.log(p["x"]), p["kap"])) if xo < p["xc"] else float(p["kap"][-1])
                else: kap = None
                rows.append(dict(name=nm, Mb=Mb, Ropt=Ro, m=m, cold_in_Ropt_Mb=kap, core_end_kpc=(p["xc"] * rM / LBs.KPC if p["ok"] else None)))
            row5[f"mu{mu:g}|{f}"]["cold_in_Ropt"] = rows
    out["row5"] = row5; out["KA6"] = ka6
    save_json(fn, out); return json.load(open(fn))

# ======================================================================== final assembly and grading (reads part files only)
REF1 = {"canonical": dict(z=(-1.141, -1.459, -0.651), Rs=1.003, chi2=1.915), "alt": dict(z=(-0.232, -1.231, 0.214), Rs=0.847, chi2=0.868)}

def final():
    OUT, OUTM = [], []
    def W(s=""): print(s, flush=True); OUT.append(str(s))
    def WM(s=""): print("[MUT] " + s, flush=True); OUTM.append(str(s))
    T = all_tasks(); R = {}; missing = []
    for t in T:
        fn = os.path.join(PARTS, task_id(t) + ".json")
        if os.path.exists(fn): R[task_id(t)] = json.load(open(fn))
        else: missing.append(task_id(t))
    SM = json.load(open(os.path.join(PARTS, "small.json"))) if os.path.exists(os.path.join(PARTS, "small.json")) else None
    def get(pic, f, mu, **kw):
        t = dict(pic=pic, f=f, mu=mu); t.update(kw)
        if pic == "A": t.setdefault("sig", 1.0)
        else: t.setdefault("fcap", FCAP0); t.setdefault("kind", "core")
        return R.get(task_id(t))
    RES = dict(lane="KHL1", criteria=CRIT, note=NOTE, missing=missing, KA={}, points={}, rotation={}, brackets={}, fcap_rows={})
    W(f"KHL1 numbers (criteria {CRIT}). {NOTE}")
    if missing: W(f"MISSING part files ({len(missing)}): " + ", ".join(missing))
    # ---------------------------------------------------------------- known answers
    KA = RES["KA"]
    def lines(r, name="primary"): return r["readings"][name]["lines"]
    for f in ("canonical", "alt"):
        r = get("A", f, 0.0)
        if r:
            g = lines(r); zs = (g["G-K1 all"]["z"], g["G-K1 late"]["z"], g["G-K1 early"]["z"]); ref = REF1[f]
            dz = max(abs(a - b) for a, b in zip(zs, ref["z"])); dR = abs(g["G-K1 all"]["Rs_model"] - ref["Rs"]); dc = abs(g["G-K2 all profile"]["chi2"] - ref["chi2"])
            KA[f"KA1 {f}"] = dict(z=zs, Rs=g["G-K1 all"]["Rs_model"], chi2=g["G-K2 all profile"]["chi2"], dz=dz, dRs=dR, dchi2=dc, ok=bool(dz <= 0.02 and dR <= 0.005 and dc <= 0.1))
        r4 = get("B", f, 39.0, fcap=0.0)
        if r4:
            g = lines(r4); zs = (g["G-K1 all"]["z"], g["G-K1 late"]["z"], g["G-K1 early"]["z"]); ref = REF1[f]
            dz = max(abs(a - b) for a, b in zip(zs, ref["z"])); dR = abs(g["G-K1 all"]["Rs_model"] - ref["Rs"]); dc = abs(g["G-K2 all profile"]["chi2"] - ref["chi2"])
            KA[f"KA4 {f}"] = dict(z=zs, Rs=g["G-K1 all"]["Rs_model"], chi2=g["G-K2 all profile"]["chi2"], dz=dz, dRs=dR, dchi2=dc, ok=bool(dz <= 0.02 and dR <= 0.005 and dc <= 0.1))
    ka2 = {}
    for f, mu, want in (("canonical", 1.0, True), ("canonical", 1.13, False), ("alt", 0.7652, True), ("alt", 0.8748, False)):
        r = get("A", f, mu)
        if r: ka2[f"{f} {mu:g}"] = dict(gates_ok=r["readings"]["primary"].get("gates_ok"), want=want, ok=bool(r["readings"]["primary"].get("gates_ok") == want))
    r = get("A", "canonical", 10.0)
    if r:
        g = lines(r); ka2["canonical 10 R_s, z"] = dict(Rs=g["G-K1 all"]["Rs_model"], z=g["G-K1 all"]["z"], ok=bool(f"{g['G-K1 all']['Rs_model']:.3f}" == "0.130" and f"{g['G-K1 all']['z']:+.2f}" == "+5.09"))
    KA["KA2"] = dict(rows=ka2, ok=bool(len(ka2) == 5 and all(v["ok"] for v in ka2.values())))
    if SM:
        k3 = SM["KA3"]; REF3 = {"canonical": (0.14171, -0.0567, -0.0149), "alt": (0.10160, -0.0619, -0.0163)}; ok3 = True
        for f, (b, s1, s2) in REF3.items():
            v = k3[f]; ok3 &= f"{v['G6_baseline']:.5f}" == f"{b:.5f}" and f"{v['G6_shift_15.8489']:.4f}" == f"{s1:.4f}" and f"{v['G6_shift_31.6228']:.4f}" == f"{s2:.4f}"
        KA["KA3"] = dict(values=k3, ok=bool(ok3))
        k5 = SM["KA5a"]; KA["KA5a"] = dict(values=k5, ok=bool(all(abs(v["rel"]) <= 1e-3 and abs(v["half_frac"] - v["one_over_pi"]) <= 1e-3 for v in k5.values())))
        k6 = SM["KA6"]
        KA["KA6"] = dict(values=k6, ok=bool(k6["canonical|7.0795"]["PASS"] and not k6["canonical|7.9433"]["PASS"] and k6["alt|5.6234"]["PASS"] and not k6["alt|6.3096"]["PASS"]))
    k5b = {}
    for f in ("canonical", "alt"):
        for mu in MEMBERS:
            r = get("B", f, mu)
            if r: k5b[f"{f} {mu:g}"] = dict(r["KA5b"], ok=bool(r["KA5b"]["max_dev_bound"] <= 1e-3 and r["KA5b"]["nb_max_dev_bound"] <= 1e-3))
    KA["KA5b"] = dict(rows=k5b, ok=bool(len(k5b) == 6 and all(v["ok"] for v in k5b.values())))
    ka_ok = all(v["ok"] for v in KA.values()) and all(k in KA for k in ("KA1 canonical", "KA1 alt", "KA2", "KA3", "KA4 canonical", "KA4 alt", "KA5a", "KA5b", "KA6"))
    RES["KA_all_pass"] = bool(ka_ok)
    W("== Known answers")
    for k, v in KA.items():
        if k.startswith(("KA1", "KA4")):
            W(f"{k}: z {v['z'][0]:+.3f}/{v['z'][1]:+.3f}/{v['z'][2]:+.3f}, R_s {v['Rs']:.4f}, chi2 {v['chi2']:.3f}; |dz| {v['dz']:.3f}, |dRs| {v['dRs']:.4f}, |dchi2| {v['dchi2']:.3f} -> {'PASS' if v['ok'] else 'FAIL'}")
        elif k == "KA2":
            W("KA2: " + "; ".join(f"{a}: " + (f"gates {'pass' if b['gates_ok'] else 'fail'} (want {'pass' if b['want'] else 'fail'})" if "want" in b else f"R_s {b['Rs']:.4f}, z {b['z']:+.3f}") for a, b in v["rows"].items()) + f" -> {'PASS' if v['ok'] else 'FAIL'}")
        elif k == "KA3":
            W("KA3: " + "; ".join(f"{f} baseline {x['G6_baseline']:.5f}, shift 15.85 Mpc {x['G6_shift_15.8489']:+.4f}, 31.62 Mpc {x['G6_shift_31.6228']:+.4f}" for f, x in v["values"].items()) + f" -> {'PASS' if v['ok'] else 'FAIL'}")
        elif k == "KA5a":
            W("KA5a (law off, host off): " + "; ".join(f"mu {a}: R {x['Rs_kpc']:.3f} kpc vs pi/mu {x['pi_over_mu_kpc']:.3f} (rel {x['rel']:+.1e}), M(R/2)/M {x['half_frac']:.5f} vs {x['one_over_pi']:.5f}" for a, x in v["values"].items()) + f" -> {'PASS' if v['ok'] else 'FAIL'}")
        elif k == "KA5b":
            W("KA5b (host and law on, every table entry): " + "; ".join(f"{a}: own {x['n_bound']}/{x['n']} closed (max |ret/target - 1| {x['max_dev_bound']:.1e}; unclosed min retained {x['min_retained_unbound']}), nb {x['nb_n_bound']}/{x['nb_n']} closed ({x['nb_max_dev_bound']:.1e})" for a, x in v["rows"].items()) + f" -> {'PASS' if v['ok'] else 'FAIL'}")
        elif k == "KA6":
            W("KA6 (MK1 row 5 at its edge): " + "; ".join(f"{a}: rms {x['rms']:.4f} @ U {x['U']:.2f} {'PASS' if x['PASS'] else 'FAIL'}" for a, x in v["values"].items()) + f" -> {'PASS' if v['ok'] else 'FAIL'}")
    W(f"Known answers: {'ALL PASS' if ka_ok else 'NOT ALL PASS -> NOT EVALUABLE'}")
    # ---------------------------------------------------------------- the points
    def row_of(r, name="primary"):
        p = r["readings"][name]
        if "lines" not in p: return dict(status=p["status"], status_strict=p["status"], reason=p.get("reason"))
        g = p["lines"]
        return dict(z=(g["G-K1 all"]["z"], g["G-K1 late"]["z"], g["G-K1 early"]["z"]), Rs_model=g["G-K1 all"]["Rs_model"], Rs_data=g["G-K1 all"]["Rs_data"],
                    Rs_model_late=g["G-K1 late"]["Rs_model"], Rs_model_early=g["G-K1 early"]["Rs_model"], s_diff=g["G-K1 all"]["sigma"],
                    chi2=g["G-K2 all profile"]["chi2"], chi2_line=g["G-K2 all profile"]["line"], GK3_z=g["G-K3 type difference"]["z"], GK3_ok=g["G-K3 type difference"]["ok"],
                    k=p["k"], log10k=p["band"]["log10k"], band=p["band"]["band"], strict=p["band"]["strict"], gates_ok=p["gates_ok"], status=p["status"], status_strict=p["status_strict"],
                    failing=p["failing"])
    def fmt(x, tag):
        if "z" not in x: return f"{tag}: {x['status']} ({x.get('reason')})"
        return (f"{tag}: z {x['z'][0]:+.2f}/{x['z'][1]:+.2f}/{x['z'][2]:+.2f}; R_s {x['Rs_model']:.3f} vs {x['Rs_data']:.3f}; chi2 {x['chi2']:.2f} ({x['chi2_line']}); G-K3 z {x['GK3_z']:+.2f}; "
                f"k {x['k']:.3f} (log10 {x['log10k']:+.3f}; band {'in' if x['band'] else 'out'}, strict {'in' if x['strict'] else 'out'}) -> {x['status']} / strict {x['status_strict']}"
                + ("" if x["status"] == "PASS" else f" [{', '.join(x['failing'])}]"))
    CL = {}
    for pic in ("A", "B"):
        W(f"== Picture ({pic}) {'capped (MK1)' if pic == 'A' else 'retained core (QX10 core inside the capped halo)'}, 1.6 R_h, k fitted")
        for mu in MU_ALL:
            for f in ("canonical", "alt"):
                r = get(pic, f, mu)
                if not r: W(f"({pic}) mu {mu:g} {f}: MISSING"); continue
                x = row_of(r); CL[(pic, mu, f)] = x; RES["points"][f"{pic}|{mu:g}|{f}"] = dict(x, nb_pairs=r.get("nb_pairs"), seconds=r.get("seconds"))
                W(fmt(x, f"({pic}) mu {mu:g} {f}"))
                if pic == "A" and "own_m_above_table_edge" in r and r["own_m_above_table_edge"]["n"]:
                    W(f"     lenses read above MK1's table edge m 10 (clipped, as MK1): {r['own_m_above_table_edge']['n']} of {r['own_m_above_table_edge']['of']} (m max {r['own_m_above_table_edge']['m_max']:.2f})")
                if pic == "B" and "median_lens" in r:
                    ml = r["median_lens"]
                    W(f"     median lens Mgal {ml['Mgal_median']:.3g}, M_b = k Mgal {ml['M_b']:.3g}: core radius {ml['core_radius_kpc']:.1f} kpc ({'closed' if ml['bound'] else 'unclosed'}), cap {ml['cap_radius_kpc']:.0f} kpc; "
                      f"inner window {ml['inner_window_kpc'][0]:.0f}-{ml['inner_window_kpc'][1]:.0f} kpc: cold mass inside {ml['cold_in_inner_edge_Mb']:.3f} / {ml['cold_in_outer_edge_Mb']:.3f} M_b (total {ml['cold_total_Mb']:.3f})")
                    RES["points"][f"{pic}|{mu:g}|{f}"]["median_lens"] = ml
                    if r.get("own_nodes_off_table"): W(f"     own lens-nodes off the m table: {r['own_nodes_off_table']}")
    # ---------------------------------------------------------------- rotation rows
    ROT = {}
    if SM:
        W("== Rotation rows at the members' z 0 stiffness (A: MK1 row 5, rms <= 0.110 and median U in [0.50, 0.80]; B: QX10 G5, cold mass inside R_opt <= 0.3 M_b)")
        for mem, mu0 in MEM_Z0.items():
            for f in ("canonical", "alt"):
                a = SM["row5"][f"mu{mu0:g}|{f}"]; b = SM["G5"][f"fc{FCAP0:g}|mu{mu0:g}|{f}"]
                ROT[("A", mem, f)] = a["status"]; ROT[("B", mem, f)] = b["status"]
                ca = a["cold_in_Ropt"]; cav = [x["cold_in_Ropt_Mb"] for x in ca if x["cold_in_Ropt_Mb"] is not None]
                W(f"(A) row 5 mu {mu0:g} {f}: rms {a['rms']:.4f} @ U {a['U_median']:.2f}, folded {a['folded']}, max M_K/M_b at last point {a['max_MK_over_Mb_at_last']:.3g} -> {a['status']}; "
                  f"cold mass inside R_opt (capped point-mass state, G5 systems): reference {ca[0]['cold_in_Ropt_Mb']:.3f} M_b, max {max(cav):.3f}")
                W(f"(B) G5 mu {mu0:g} {f}: reference {b['ref_ratio']:.3f} M_b (R_s {b['rows'][0]['Rs_kpc']:.1f} kpc), max over G5 {b['max_ratio']:.3f} -> {b['status']}")
                RES["rotation"][f"A|{mem:g}|{f}"] = a; RES["rotation"][f"B|{mem:g}|{f}"] = b
    # ---------------------------------------------------------------- brackets (members; picture A only where its primary passes)
    W("== Brackets (veto 1.3 R_h; outer bins 0-2, three-bin G-K2 line 7.815)")
    BR = {}
    for pic in ("A", "B"):
        for mem in MEMBERS:
            for f in ("canonical", "alt"):
                r = get(pic, f, mem)
                if not r: continue
                if pic == "A" and CL.get((pic, mem, f), {}).get("status") != "PASS": continue
                for bn in ("veto1.3", "outer0-2"):
                    x = row_of(r, bn); BR[(pic, mem, f, bn)] = x; RES["brackets"][f"{pic}|{mem:g}|{f}|{bn}"] = x
                    ch = x["status"] != CL[(pic, mem, f)]["status"]
                    W(fmt(x, f"({pic}) mu {mem:g} {f} [{bn}]") + ("  CHANGES THE CLASS" if ch else ""))
    W("== f_cap rows (picture B, members; own rows, set no word)")
    for fc in (0.25, 0.05):
        for mem in MEMBERS:
            for f in ("canonical", "alt"):
                r = get("B", f, mem, fcap=fc)
                if not r: continue
                x = row_of(r); RES["fcap_rows"][f"{fc:g}|{mem:g}|{f}"] = x; g5 = SM["G5"][f"fc{fc:g}|mu{MEM_Z0[mem]:g}|{f}"] if SM else None
                W(fmt(x, f"(B) f_cap {fc:g} mu {mem:g} {f}") + (f"; G5 at z 0: ref {g5['ref_ratio']:.3f}, max {g5['max_ratio']:.3f} -> {g5['status']}" if g5 else ""))
                if "median_lens" in r:
                    ml = r["median_lens"]; W(f"     median lens: core {ml['core_radius_kpc']:.1f} kpc; cold inside inner window edges {ml['cold_in_inner_edge_Mb']:.3f} / {ml['cold_in_outer_edge_Mb']:.3f} M_b")
    # ---------------------------------------------------------------- mutations
    MUT = dict(lane="KHL1", criteria=CRIT, note=NOTE, arms={})
    bites = {}
    r39, rM1 = get("B", "canonical", 39.0), get("B", "canonical", 39.0, kind="shell1Mpc")
    if r39 and rM1:
        a, b = row_of(r39), row_of(rM1); d = (b.get("Rs_model", float("nan")) - a["Rs_model"]) if "Rs_model" in b else float("nan")
        bites["M1"] = bool(abs(d) >= 0.10); MUT["arms"]["M1"] = dict(member=a, shell=b, dRs=d, bites=bites["M1"])
        WM(f"M1 core moved to a thin shell at 1 Mpc, (B) mu 39 canonical: R_s {a['Rs_model']:.4f} -> {b.get('Rs_model', float('nan')):.4f} (|d| {abs(d):.4f} vs 0.10) -> {'BITES' if bites['M1'] else 'DOES NOT BITE'}")
        WM("   " + fmt(b, "shell"))
    r130 = get("B", "canonical", 130.0)
    if r130:
        x = row_of(r130, "k_fixed_1"); bites["M2"] = bool(x["status"] == "FAIL"); MUT["arms"]["M2"] = dict(k1=x, A_in_model_over_data=r130["readings"]["k_fixed_1"].get("A_in_model_over_data"), bites=bites["M2"])
        WM(f"M2 k held at 1, (B) mu 130 canonical: " + fmt(x, "k = 1") + f"; inner amplitude model / data at k = 1 {r130['readings']['k_fixed_1'].get('A_in_model_over_data', float('nan')):.3f} -> {'BITES' if bites['M2'] else 'DOES NOT BITE'}")
    r1, rS = get("A", "canonical", 1.0), get("A", "canonical", 1.0, sig=-1.0)
    if r1 and rS:
        a, b = row_of(r1), row_of(rS); bites["M3"] = bool(a.get("gates_ok") != b.get("gates_ok", False) or a["status"] != b["status"])
        MUT["arms"]["M3"] = dict(primary=a, msign=b, folded=rS.get("folded"), bites=bites["M3"])
        WM(f"M3 M-SIGN on (A) at mu 1.00 canonical (MK1's rule: the point's class moves): primary {a['status']} (gates {'pass' if a['gates_ok'] else 'fail'}) -> M-SIGN "
           f"{b['status']} (folded own/nb {rS.get('own_folded_max')}/{rS.get('nb_folded')}) -> {'BITES' if bites['M3'] else 'DOES NOT BITE'}")
    r4 = get("B", "canonical", 130.0, fcap=2 * FCAP0)
    if r130 and r4:
        k1, k2 = row_of(r130)["k"], row_of(r4).get("k"); fac = k1 / k2 if k2 else float("nan"); bites["M4"] = bool(1.5 <= fac <= 2.5)
        MUT["arms"]["M4"] = dict(k_primary=k1, k_doubled=k2, factor=fac, doubled=row_of(r4), bites=bites["M4"])
        WM(f"M4 core mass doubled, (B) mu 130 canonical: k {k1:.4f} -> {k2:.4f}, factor {fac!r} (window 1.5-2.5) -> {'BITES' if bites['M4'] else 'DOES NOT BITE'}")
        WM("   " + fmt(row_of(r4), "doubled"))
    mut_ok = len(bites) == 4 and all(bites.values()); MUT["all_bite"] = bool(mut_ok)
    WM(f"Mutations: {sum(bites.values())} of 4 bite"); WM(NOTE)
    # ---------------------------------------------------------------- the word
    def word_of(classes, use_strict=False):
        st = "status_strict" if use_strict else "status"
        kb = {(p, m): all(classes.get((p, m, f), {}).get(st) == "PASS" for f in ("canonical", "alt")) for p in ("A", "B") for m in MEMBERS}
        rb = {(p, m): all(ROT.get((p, m, f)) == "PASS" for f in ("canonical", "alt")) for p in ("A", "B") for m in MEMBERS}
        rec = {(p, m): all(classes.get((p, m, f), {}).get(st) == "PASS" for f in ("canonical", "alt")) for p in ("A", "B") for m in (3.0, 10.0)}
        if any(kb[x] and rb[x] for x in kb): return "KIDS HOST LINE MOVES INTO THE FOREST RANGE (a hit awaiting re-check, not a pass)", [x for x in kb if kb[x] and rb[x]]
        if any(kb.values()): return "KIDS DOES NOT BIND THE MEMBERS; THE ROTATION ROW DOES", [x for x in kb if kb[x]]
        if any(rec.values()): return "KIDS HOST LINE LOOSENS, STILL BINDS", [x for x in rec if rec[x]]
        return "KIDS HOST LINE HOLDS", []
    word, setters = word_of(CL); suff = []
    if not ka_ok or not mut_ok:
        final_word = "NOT EVALUABLE"
    else:
        if word_of(CL, True)[0] != word: suff.append("K-FRAGILE")
        frag = False; fr_detail = []
        for bn in ("veto1.3", "outer0-2"):
            alt = dict(CL)
            for (p, m, f, b), x in BR.items():
                if b == bn: alt[(p, m, f)] = x
            w2 = word_of(alt)[0]
            if w2 != word: frag = True; fr_detail.append(f"{bn}: {w2}")
        if frag: suff.append("FRAGILE")
        final_word = word + ("; " + ", ".join(suff) if suff else "")
        RES["fragile_detail"] = fr_detail
    RES.update(word=final_word, word_before_gates=word, setters=[list(s) for s in setters], mutations_all_bite=bool(mut_ok))
    W("== Lane word")
    W(f"LANE WORD: {final_word}" + (f" (set by {', '.join(f'({p}) mu {m:g}' for p, m in setters)})" if setters and final_word != "NOT EVALUABLE" else ""))
    if final_word == "NOT EVALUABLE": W(f"   known answers all pass: {ka_ok}; mutations all bite: {mut_ok}; the word the classes would give: {word}")
    W(NOTE)
    save_json(os.path.join(HERE, "khl1.json"), RES); open(os.path.join(HERE, "khl1.out"), "w").write("\n".join(OUT) + "\n")
    save_json(os.path.join(HERE, "khl1_MUT.json"), MUT); open(os.path.join(HERE, "khl1_MUT.out"), "w").write("\n".join(OUTM) + "\n")

# ======================================================================== modes
if __name__ == "__main__":
    args = sys.argv[1:]
    if not args: sys.exit(__doc__)
    if args[0] == "--small":
        o = run_small(); P(json.dumps(o["KA3"])); P(json.dumps(o["KA5a"])); P(json.dumps(o["KA6"])); P(f"small done {tm()}"); sys.exit(0)
    if args[0] in ("--prep", "--ka", "--work", "--one"):
        load_kids(); P(f"KHL1 ({CRIT}): MK1 / ONE1 prefixes loaded read-only; cache in KHL1_CACHE  {tm()}")
        if args[0] == "--prep":
            for f in ("canonical", "alt"):
                a_tables(f, 1.0); P(f"(A) tables {f} ready {tm()}")
            a_tables("canonical", -1.0); P(f"(A) M-SIGN tables ready {tm()}")
            sys.exit(0)
        T = all_tasks()
        if args[0] == "--ka":
            T = [t for t in T if t["role"] in ("KA1", "KA2", "KA4")]
        elif args[0] == "--one":
            T = [t for t in T if task_id(t) == args[1]]
        else:
            I, N = int(args[1]), int(args[2])
            T = [t for t in T if t["role"] not in ("KA1", "KA2", "KA4")]
            T = [t for i, t in enumerate(T) if i % N == I]
        for t in T:
            if STOP["flag"]: P("SIGTERM: stopped between points; rerun resumes"); sys.exit(3)
            r = run_task(t); P(short(r) + f"  ({r['seconds']:.0f} s) {tm()}")
        P(f"done {tm()}"); sys.exit(0)
    if args[0] == "--final":
        final(); sys.exit(0)
# Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
