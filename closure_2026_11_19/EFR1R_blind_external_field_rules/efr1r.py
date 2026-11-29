#!/usr/bin/env python3
"""EFR1R (criteria FROZEN_CRITERIA.md, sha256 65044068e912...): blind re-run. Is there any external-field rule, or one simple
frozen principle, that lifts row 36 (DF2, DF4, NGC 147, IC 1613) while keeping rows 35, 37 and 38?

    python3 -I -B efr1r.py            -> efr1r.out / efr1r.json
    python3 -I -B efr1r.py --mutate   -> efr1r_MUTATE.out / efr1r_MUTATE.json

Definitions, the X1 build and the edges come from verbatim copies of rb2.py (efr1r_rb2_base.py) and dsb1.py
(efr1r_dsb1_base.py, two hook lines marked). Every rule is a candidate, NOT ADOPTED. kappa = 1/2 FITTED; not theory
closed; footings never pooled; cold dark energy is a gravitating field component, no particle."""
import os, sys, json, math, time, resource, glob
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
T0 = time.time()
MUT = "--mutate" in sys.argv
TAG = "efr1r_MUTATE" if MUT else "efr1r"
import numpy as np
import efr1r_rb2_base as A          # noqa: E402
import efr1r_dsb1_base as Bm        # noqa: E402

OUT = []
def P(s=""):
    print(s); OUT.append(str(s))
CHK = {}
def check(name, ok, msg):
    CHK[name] = bool(ok); P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}")

FOOTS = A.FOOTS; A0 = A.A0; R12 = A.R12; PC = A.PC; KPC = A.KPC; G = A.G; MSUN = A.MSUN
LN10 = math.log(10.0)
ROW36 = ("NGC 147", "IC 1613", "DF2", "DF4")
CTRL_DE = ("NGC 185", "NGC 205")
RULES = ["R0", "R1", "R2", "R3", "R4", "R5", "R6", "R7", "R8"]
RULE_TXT = {
    "R0": "form B as frozen (isolated law, tidal cut, no external field)",
    "R1": "external field everywhere (action's static limit: v3 AQUAL + host field)",
    "R2": "hosted systems Newtonian (static dust identity Xi = Phi + C)",
    "R3": "external field iff host field e >= 0.1 a0",
    "R4": "external field iff host field >= the dwarf's own isolated-law field",
    "R5": "satellites of hosts above v* (rule 6 carried to hosts) Newtonian",
    "R6": "maximal tides (host's whole charge share as a point mass, strong edge)",
    "R7": "formation origin: collision / tidal-debris systems (DF2, DF4) Newtonian",
    "R8": "stellar-mass threshold: M* >= 1e8 Msun Newtonian",
    "MU1": "ORACLE (mutation only): the four row-36 objects Newtonian by name",
}
EC = {"R3": 0.1}
MSTAR_THR = {"R8": 1e8}
# ------------------------------------------------------------------ crossing speed (JNT2's boundary)
H0 = 67.4 * 1e3 / (1e6 * PC)                 # s^-1 (JNT2's v* reproduces with this H0; KA0 below)
def vstar(a0): return a0 / (10 * 6.41 * H0) / 1e3
def vL(Mtot_msun): return (10 * G * Mtot_msun * MSUN * H0) ** (1 / 3) / 1e3
MB_HOST = {"MW": 6.0e10, "M31": 1.0e11, "NGC1052": 1.0e11}
def coma_M(r_kpc=2000.0): return A.g_beta(r_kpc) * (r_kpc * A.KPC_C) ** 2 / A.G_ / A.MSUN_
VL_HOST = {"MW": vL(6.41 * MB_HOST["MW"]), "M31": vL(6.41 * MB_HOST["M31"]), "NGC1052": vL(6.41 * MB_HOST["NGC1052"]),
           "Coma": vL(coma_M())}
def above_vstar(host, f): return VL_HOST[host] > vstar(A0[f])

# ------------------------------------------------------------------ dSph predictions, log10(g_pred / g_bar) on draws
def Xf(ly, la): return {"ly": {0: np.atleast_1d(ly)}, "la": {0: np.atleast_1d(la)}, "lb": {0: np.zeros(np.shape(np.atleast_1d(ly)))}}
def pred_reading(f, r, ly, la, rd):
    D, _ = A.dsph_reading(Xf(ly, la), 0, r, f, rd, A.EDGE); return -D
LOGFWN = math.log10(A.FW_N)
def pred_N(ly): return np.full(np.shape(np.atleast_1d(ly)), LOGFWN)
def pred_R1(f, r, ly, la, xe_scale=1.0):
    return A.pred_draws_one(A.X1TAB[f][r["name"]], {"ly": {0: np.atleast_1d(ly)}, "la": {0: np.atleast_1d(la)}}, 0, "emb_floor", 0, A.LFLOOR[f])
def xe_of(f, r): return A.X1TAB[f][r["name"]]["xe"]["E_mid"]
def gint_of(f, r): return float(A.gl(A.gNp(R12, A.X1TAB[f][r["name"]]["y0"])))
def hosted(r): return r["host"] in A.VC
def pred_R6(f, r, ly, la):
    if not hosted(r): return pred_reading(f, r, ly, la, "iso")
    y = 10 ** np.atleast_1d(ly); a_m = 10 ** np.atleast_1d(la) * PC; a0 = A0[f]
    Vc = A.VC[r["host"]] * 1e3; Mb = MB_HOST[r["host"]] * MSUN
    def K(d): return 3.0 * max(Vc * Vc * d / G, 60.5 * G * Mb / G) * G / d ** 3 * a_m / a0
    rJ = A.rJ_iso(y, K(A.Rh_X1(r))); e = A.EDGE[r["name"]]; cand = rJ / 3 ** (2 / 3)
    if e.get("d_strong_kpc") is not None:
        c2 = A.rJ_iso(y, K(e["d_strong_kpc"] * KPC))
        cand = np.minimum(c2, rJ) if e["kind"] == "orbit" else np.minimum(cand, c2)
    return np.log10(A.gB(R12, y, cand) / (y / (2 * R12 ** 2)))
def newton_by_rule(rule, f, name, host, logms):
    if rule == "R2": return host in ("MW", "M31", "NGC1052", "Coma")
    if rule == "R5": return host in VL_HOST and above_vstar(host, f)
    if rule == "R7": return name in ("DF2", "DF4")
    if rule == "R8": return logms >= math.log10(MSTAR_THR["R8"])
    if rule == "MU1": return name in ROW36
    return False
def efe_by_rule(rule, f, xe, gint):
    if rule == "R1": return True
    if rule == "R3": return xe >= EC["R3"]
    if rule == "R4": return xe >= gint
    return False
def pred_rule(rule, f, r, ly, la):
    if newton_by_rule(rule, f, r["name"], r["host"], r["logms"]): return pred_N(ly)
    if rule in ("R1", "R3", "R4") and efe_by_rule(rule, f, xe_of(f, r), gint_of(f, r)): return pred_R1(f, r, ly, la)
    if rule == "R6": return pred_R6(f, r, ly, la)
    if rule == "R2" and not hosted(r): return pred_reading(f, r, ly, la, "iso")
    return pred_reading(f, r, ly, la, "prim")
def idx_of(f, name): return [i for i, r in enumerate(A.DS[f]["rows"]) if r["name"] == name][0]
def dsph_row(rule, f, name, lb_shift=0.0):
    X = A.DS[f]; i = idx_of(f, name); r = X["rows"][i]
    D = X["lb"][i] + lb_shift - pred_rule(rule, f, r, X["ly"][i], X["la"][i])
    y0 = A.X1TAB[f][name]["y0"]; h = 0.01; ly0 = math.log10(y0); la0 = math.log10(r["rh"])
    # k = d log10 g / d log10 M_b at central values; pred is log10(g / gbar) with gbar ~ M_b, so k = 1 + d pred / d ly
    k = 1.0 + float(pred_rule(rule, f, r, ly0 + h, la0)[0] - pred_rule(rule, f, r, ly0 - h, la0)[0]) / (2 * h)
    med, sd = float(np.median(D)), float(np.std(D)); s = math.hypot(sd, A.UPS_PRIOR * k)
    return dict(Delta=med, sd=sd, k=k, s=s, LOW=bool(med + 2 * s < 0))

# ------------------------------------------------------------------ DF2 / DF4
SV_CACHE = {}
def solve_g(y, xe, Lam, rr):
    """copied D10 solver (S1's grid): monopole field at radius rr (a units), a0 = 1."""
    key = (float(y), float(xe), float(Lam))
    if key not in SV_CACHE:
        if A.GR2 is None: A.GR2 = A.S.Grid2D(nper=24, Nt=16)
        iso = xe <= 0
        sv = A.S.Solver2D(A.GR2, y, 0.0 if iso else xe, Lam, isolated=iso)
        U, res, it = sv.solve(tol=1e-10); rf, gr = sv.field_monopole(); SV_CACHE[key] = (rf, gr, res)
    rf, gr, res = SV_CACHE[key]
    return float(np.exp(np.interp(math.log(rr), np.log(rf), np.log(np.abs(gr))))), res
def df_geo(nm, a0):
    gg = A.DFG[nm]; r12 = R12 * gg["Re"] * A.KPC_U; aP = r12 / 1.30477; y = A.G_U * gg["Ms"] * A.MSUN_U / (aP ** 2 * a0)
    d = A.df_geom(nm); xe = float(A.gl(A.G_U * A.MH_1052 * A.MSUN_U / d ** 2 / a0)); return r12, aP, y, d, xe
def df_from_g(nm, g, a0, r12):
    sp = math.sqrt(r12 * g * a0 / 3) / 1e3; so, up, lo = A.DFG[nm]["obs"]; e = lo if so > sp else up
    return 2 * math.log(so / sp), 2 * e / so, sp
def df_row(rule, f, nm, sig_fac=1.0):
    a0 = A0[f]; r12, aP, y, d, xe = df_geo(nm, a0); rev = 1.30477
    gint = float(A.gl(A.gNp(rev, y)))
    if newton_by_rule(rule, f, nm, "NGC1052", math.log10(A.DFG[nm]["Ms"])): g = float(A.gNp(rev, y)); how = "Newton"
    elif rule in ("R1", "R3", "R4") and efe_by_rule(rule, f, xe, gint):
        g, res = solve_g(y, xe, A.LFLOOR[f] * PC / aP, rev); how = f"external field x_e {xe:.4f}"
    elif rule == "R6":
        K = 3.0 * G * 60.5 * MB_HOST["NGC1052"] * MSUN / d ** 3 * aP / a0
        rJ = float(A.rJ_iso(np.array([y]), np.array([K]))[0]); g = float(A.gB(rev, np.array([y]), rJ)[0]); how = f"r_J/r12 {rJ / rev:.2f}"
    else:
        E, u, sp, rJr = A.df_E(nm, a0, "B"); g = (sp * 1e3) ** 2 * 3 / (r12 * a0); how = f"B, r_J/r12 {rJr:.2f}"
    E, u, sp = df_from_g(nm, g, a0, r12)
    if sig_fac != 1.0:
        E += 2 * math.log(sig_fac); so, up, lo = A.DFG[nm]["obs"]; so *= sig_fac; u = 2 * (lo * sig_fac if so > sp else up * sig_fac) / so
    return dict(E=E, u=u, sigma_pred=sp, x_e=xe, g_int=gint, how=how, LOW=bool(E + 2 * u < 0), dex_g=E / LN10)

# ------------------------------------------------------------------ Coma (RB2's S1 / SE2 copies)
def coma_E_N(c, a0, edge="prim", est=0, mfac=1.0, dfac=1.0, sfac=1.0):
    Ms = c["Ms"] * mfac * dfac ** 2; Re = c["Re"] * dfac; a = Re * 1e3 * A.PC_
    y = A.G_ * Ms * A.MSUN_ / (a * a * a0)
    s2 = float(R12 * A.gNp(R12, y) / 3.0) if est == 0 else A.vir_B(y, 1e-12)
    sp = math.sqrt(s2 * a0 * a) / 1e3; so = c["sig"] * sfac; e = c["esig"] * sfac
    return 2 * math.log(so / sp), 2 * e / so, 0.0, y
def coma_central(c, a0):
    a = c["Re"] * 1e3 * A.PC_; y = A.G_ * c["Ms"] * A.MSUN_ / (a * a * a0)
    return y, A.g_beta(c["dmean"]) / a0, float(A.gl(A.gNp(R12, y)))
def coma_mode(rule, f, c):
    if newton_by_rule(rule, f, c["name"], "Coma", math.log10(c["Ms"])): return "N"
    y, xe, gint = coma_central(c, A0[f])
    if rule in ("R1", "R3", "R4") and efe_by_rule(rule, f, xe, gint): return "EFE"
    return "B"
def coma_E_rule(rule, f, c, **kw):
    m = coma_mode(rule, f, c); a0 = A0[f]
    if m == "N": return coma_E_N(c, a0, **kw)
    if m == "EFE": return A.coma_E(c, a0, field="EFE", Lst=A.LFLOOR[f], **kw)
    return A.coma_E(c, a0, **kw)
def coma_grade(rule, f):
    mv = lambda smp=A.ADM, **kw: float(np.mean([coma_E_rule(rule, f, c, **kw)[0] for c in smp]))
    base = mv()
    sk = dict(s_M=abs(mv(mfac=10 ** 0.2) - mv(mfac=10 ** -0.2)) / 2, s_A=abs(mv(sfac=1.15) - mv(sfac=1 / 1.15)) / 2,
              s_D=abs(mv(dfac=1.05) - mv(dfac=0.95)) / 2, s_aniso=abs(mv(est=1) - base), s_mem=abs(mv(A.COMA) - base),
              s_pos=abs(mv(edge="strong") - base))
    Es = {c["name"]: coma_E_rule(rule, f, c)[0] for c in A.ADM}
    cm = A.coma_post(f, Es, sk)
    st = cm["main"]["post"]
    modes = {c["name"]: coma_mode(rule, f, c) for c in A.ADM}
    return dict(main=st, label=("CONSISTENT" if st["ci95"][0] <= 0 <= st["ci95"][1] else ("FAILS HIGH" if st["ci95"][0] > 0 else "FAILS LOW")),
                sk=sk, modes=modes, Es=Es)

# ------------------------------------------------------------------ C2 classes (RB2 / XF1 statistic)
CLASSES = ("MW ultra-faint", "bright M31", "MW classical", "LG field")
def c2_classes(rule, f):
    X = A.DS[f]; per = {}
    for i, r in enumerate(X["rows"]):
        D = X["lb"][i] - pred_rule(rule, f, r, X["ly"][i], X["la"][i]); per[r["name"]] = (float(np.median(D)), float(np.std(D)))
    o = {}
    for cls in CLASSES:
        st = A.class_stat(per, cls); lo, hi = st["ci95"]
        o[cls] = dict(median=st["median"], ci95=st["ci95"], label="CONSISTENT" if lo <= 0 <= hi else ("FAILS HIGH" if lo > 0 else "FAILS LOW"))
    return o, per

# ------------------------------------------------------------------ DSB1 budget with the rule (hooks)
CUR = {"rule": "R0"}
OFF_R1 = {}
def r1_offset(f, name, cls):
    """central log10(g_R1 / g_iso) from X1's tables; rows not in X1 (censored) take their class median."""
    key = (f, name)
    if key in OFF_R1: return OFF_R1[key]
    if name in A.X1TAB[f]:
        i = idx_of(f, name); r = A.DS[f]["rows"][i]; ly0 = math.log10(A.X1TAB[f][name]["y0"]); la0 = math.log10(r["rh"])
        v = float(pred_R1(f, r, ly0, la0)[0] - pred_reading(f, r, ly0, la0, "iso")[0])
    else:
        v = float(np.median([r1_offset(f, rr["name"], cls) for rr in Bm.dsph_rows(cls) if rr["name"] in A.X1TAB[f]]))
    OFF_R1[key] = v; return v
def r1_applies(rule, f, name, cls):
    if rule == "R1": return True
    if name not in A.X1TAB[f]:
        # censored rows (not in X1's tables): decided on their class medians of x_e and g_int (implementation detail, disclosed)
        rr = [A.DS[f]["rows"][idx_of(f, q["name"])] for q in Bm.dsph_rows(cls) if q["name"] in A.X1TAB[f]]
        return efe_by_rule(rule, f, float(np.median([xe_of(f, q) for q in rr])), float(np.median([gint_of(f, q) for q in rr])))
    i = idx_of(f, name); r = A.DS[f]["rows"][i]
    return efe_by_rule(rule, f, xe_of(f, r), gint_of(f, r))
CENS_EFE = {}
def hook_d(cls, f, g, y, rJ, rows, ixf, a_m, a0, reading):
    rule = CUR["rule"]
    if rule == "R0": return g
    g = g.copy()
    for i, r in enumerate(rows):
        m = (ixf == i)
        if not m.any(): continue
        if newton_by_rule(rule, f, r["name"], r["host"], r["logms"]):
            g[m] = A.gNp(R12, y[m]); continue
        if rule in ("R1", "R3", "R4"):
            app = r1_applies(rule, f, r["name"], cls)
            if r["name"] not in A.X1TAB[f]: CENS_EFE[f"{rule}|{f}|{r['name']}"] = app
            if app:
                g[m] = A.gl(A.gNp(R12, y[m])) * 10 ** r1_offset(f, r["name"], cls)
            continue
        if rule == "R6" and r["host"] in A.VC:
            Vc = A.VC[r["host"]] * 1e3; Mb = MB_HOST[r["host"]] * MSUN
            def K(d, am): return 3.0 * max(Vc * Vc * d, 60.5 * G * Mb) / d ** 3 * am / a0
            am = a_m[m]; yy = y[m]; rJp = A.rJ_iso(yy, K(Bm.Rh_X1(r), am)); kind, ds = Bm.edge_of(r); cand = rJp / 3 ** (2 / 3)
            if ds is not None:
                c2 = A.rJ_iso(yy, K(ds * KPC, am)); cand = np.minimum(c2, rJp) if kind == "orbit" else np.minimum(cand, c2)
            g[m] = A.gB(R12, yy, cand); continue
        if rule == "R2" and r["host"] not in A.VC:
            g[m] = A.gl(A.gNp(R12, y[m])); continue
    return g
def hook_c(f, res, rows, ix):
    rule = CUR["rule"]
    if rule == "R0": return res
    dl = np.zeros(len(rows))
    for j, c in enumerate(rows):
        EB = A.coma_E(c, A0[f])[0]; ER = coma_E_rule(rule, f, c)[0]
        dl[j] = (EB - ER) / LN10          # = log10(g_rule / g_B)
    return res - dl[ix]
Bm.HOOK_D = hook_d; Bm.HOOK_C = hook_c
BUDGET_CLASSES = ("MW ultra-faint", "bright M31", "MW classical", "Coma UDGs", "LG field")
def budget(rule, f):
    CUR["rule"] = rule; o = {}
    for cls in BUDGET_CLASSES:
        st = Bm.run_class(cls, f, "prim", seed=Bm.seed_of(cls, f, "prim")); S = Bm.summ(st); md = Bm.mdo(st)
        o[cls] = dict(median=S["median"], ci95=S["ci95"], MDO=md, label=Bm.label_of(S, md))
    CUR["rule"] = "R0"; return o

# ------------------------------------------------------------------ grading of one rule
def fails(lab): return "FAILS" in lab
def grade_rule(rule, f, mu3=False):
    o = dict(rule=rule, text=RULE_TXT[rule])
    sh = 2 * math.log10(2.5) if mu3 else 0.0
    r36 = {n: dsph_row(rule, f, n, lb_shift=sh) for n in ("NGC 147", "IC 1613")}
    for n in ("DF2", "DF4"): r36[n] = df_row(rule, f, n, sig_fac=(2.5 if mu3 else 1.0))
    o["row36"] = r36; nlow = sum(v["LOW"] for v in r36.values())
    o["row36_fixed"] = nlow == 0; o["row36_nlow"] = nlow
    o["controls_dE"] = {n: dsph_row(rule, f, n) for n in CTRL_DE}
    c2, per = c2_classes(rule, f); o["c2"] = c2
    cg = coma_grade(rule, f); o["coma"] = {k: cg[k] for k in ("main", "label", "sk", "modes")}
    bud = budget(rule, f); o["budget"] = bud
    o["row35_kept"] = not any(fails(bud[c]["label"]) for c in ("MW ultra-faint", "bright M31"))
    o["row37_kept"] = (cg["label"] == "CONSISTENT" and c2["MW classical"]["label"] == "CONSISTENT"
                       and not fails(bud["Coma UDGs"]["label"]) and not fails(bud["MW classical"]["label"]))
    o["row38_unchanged"] = True
    o["works"] = o["row36_fixed"] and o["row35_kept"] and o["row37_kept"] and o["row38_unchanged"]
    bad = []
    if not o["row36_fixed"]: bad.append(f"36 ({nlow} of 4 still LOW: " + ", ".join(n for n, v in r36.items() if v["LOW"]) + ")")
    if not o["row35_kept"]: bad.append("35")
    if not o["row37_kept"]: bad.append("37")
    o["word"] = "WORKS" if o["works"] else "FAILS ON " + "; ".join(bad)
    ctrl = []
    if fails(bud["LG field"]["label"]) or c2["LG field"]["label"] != "CONSISTENT": ctrl.append("LG field")
    for n, v in o["controls_dE"].items():
        if v["LOW"]: ctrl.append(n + " LOW")
    o["controls_broken"] = ctrl
    return o
def show(o, f):
    P(f"\n--- {o['rule']} [{f}]: {o['text']}")
    for n, v in o["row36"].items():
        if "E" in v:
            P(f"   {n:8s} E {v['E']:+.3f} ln ({v['dex_g']:+.3f} dex in g), u {v['u']:.3f}, E+2u {v['E'] + 2 * v['u']:+.3f}, sigma_pred {v['sigma_pred']:.2f} km/s [{v['how']}] -> {'LOW' if v['LOW'] else 'not LOW'}")
        else:
            P(f"   {n:8s} Delta {v['Delta']:+.3f} sd {v['sd']:.3f} k {v['k']:.2f} s {v['s']:.3f}, Delta+2s {v['Delta'] + 2 * v['s']:+.3f} -> {'LOW' if v['LOW'] else 'not LOW'}")
    for n, v in o["controls_dE"].items():
        P(f"   control {n}: Delta {v['Delta']:+.3f} s {v['s']:.3f} -> {'LOW' if v['LOW'] else 'not LOW'}")
    for cls, v in o["c2"].items():
        b = o["budget"][cls]
        P(f"   {cls:15s} C2 {v['median']:+.3f} [{v['ci95'][0]:+.3f}, {v['ci95'][1]:+.3f}] {v['label']:10s} | budget {b['median']:+.3f} [{b['ci95'][0]:+.3f}, {b['ci95'][1]:+.3f}] MDO {b['MDO']} {b['label']}")
    c = o["coma"]; b = o["budget"]["Coma UDGs"]
    nN = sum(1 for m in c["modes"].values() if m == "N"); nE = sum(1 for m in c["modes"].values() if m == "EFE")
    P(f"   Coma UDGs       SE2 main {c['main']['median']:+.3f} [{c['main']['ci95'][0]:+.3f}, {c['main']['ci95'][1]:+.3f}] {c['label']:10s} | budget {b['median']:+.3f} "
      f"[{b['ci95'][0]:+.3f}, {b['ci95'][1]:+.3f}] MDO {b['MDO']} {b['label']}  (galaxies: {nN} Newton, {nE} external field, {9 - nN - nE} B)")
    P(f"   => row 36 {'FIXED' if o['row36_fixed'] else 'NOT FIXED'}; row 35 {'KEPT' if o['row35_kept'] else 'BROKEN'}; row 37 {'KEPT' if o['row37_kept'] else 'BROKEN'}; "
      f"row 38 UNCHANGED -> {o['word']}" + (f"  [controls broken: {', '.join(o['controls_broken'])}]" if o["controls_broken"] else ""))

# ------------------------------------------------------------------ SPARC control (rules acting on isolated galaxies)
def sparc_newton(thr):
    L = {}
    for ln in open(os.path.join(A.DATA, "SPARC_Lelli2016c.mrt"), encoding="utf-8", errors="ignore"):
        t = ln.split()   # AMENDMENT A1: the file's byte columns are shifted from its header; read by whitespace fields
        if len(t) < 18: continue
        try: int(t[1]); L[t[0]] = float(t[7]) * 1e9
        except ValueError: continue
    resN, resL, n = [], [], 0
    for fp in sorted(glob.glob(os.path.join(A.DATA, "sparc_data", "*_rotmod.dat"))):
        nm = os.path.basename(fp).replace("_rotmod.dat", "")
        if nm not in L or 0.5 * L[nm] < thr: continue
        rows = [list(map(float, l.split()[:6])) for l in open(fp) if l.strip() and not l.startswith("#")]
        if not rows: continue
        R, Vo, eV, Vg, Vd, Vb = rows[-1]
        if R <= 0 or Vo <= 0: continue
        gN = (Vg * abs(Vg) + 0.5 * Vd * Vd + 0.7 * Vb * Vb) * 1e6 / (R * KPC); go = Vo * Vo * 1e6 / (R * KPC)
        if gN <= 0: continue
        n += 1; resN.append(math.log10(go / gN)); resL.append(math.log10(go / (A0["canonical"] * float(A.gl(gN / A0["canonical"])))))
    return dict(n=n, median_newton=float(np.median(resN)) if n else None, median_law_canonical=float(np.median(resL)) if n else None)

# ================================================================== RUN
RES = dict(lane="EFR1R", tag=TAG, criteria_sha256="65044068e912689b4f0355410d799706147d7857412580717c23bccc24d3954b",
           note="BLIND re-run; TEST lane; every rule a candidate, NOT ADOPTED; kappa = 1/2 FITTED; not theory closed", KA={}, rules={}, MUTATE={})
P(f"EFR1R {'MUTATE' if MUT else 'MAIN'}: external-field and charge rules against rows 35-38. Candidates, NOT ADOPTED. kappa = 1/2 FITTED; not theory closed.")
P(f"v*(0) {vstar(A0['canonical']):.1f} / {vstar(A0['alt']):.1f} km/s; host v_L: " + ", ".join(f"{k} {v:.0f}" for k, v in VL_HOST.items())
  + f" km/s (Coma total mass inside 2 Mpc from its beta model {coma_M():.2e} Msun)")

RB2J = json.load(open(os.path.join(REPO, "closure_2026_11_09", "RB2_form_b_hosted_rows", "rb2.json")))
DSBJ = json.load(open(os.path.join(REPO, "closure_2026_11_10", "DSB1_dwarf_systematics_blind", "dsb1_amended.json")))
XF1J = A.XF1J

if not MUT:
    P("\n=== KNOWN ANSWERS ===")
    ka0 = max(abs(vstar(A0["canonical"]) - 668.53), abs(vstar(A0["alt"]) - 807.93))
    check("KA0", ka0 < 0.05, f"JNT2's v* 668.53 / 807.93 km/s from H0 67.4: |d| {ka0:.3f}")
    # KA1 RB2 row-36
    d1 = 0.0
    for f in FOOTS:
        fr = RB2J["footings"][f]; ps = {r["name"]: r for r in fr["per_system"]}
        for n in ("NGC 147", "IC 1613"):
            i = idx_of(f, n); r = A.DS[f]["rows"][i]; X = A.DS[f]
            D = X["lb"][i] - pred_reading(f, r, X["ly"][i], X["la"][i], "iso")
            y0 = A.X1TAB[f][n]["y0"]; h = 1e-4
            ki = (math.log10(A.gl(A.gNp(R12, y0 * 10 ** h))) - math.log10(A.gl(A.gNp(R12, y0 * 10 ** -h)))) / (2 * h)
            s_i = math.hypot(float(np.std(D)), A.UPS_PRIOR * ki)
            d1 = max(d1, abs(float(np.median(D)) - ps[n]["Delta"]["iso"]), abs(s_i - ps[n]["s_i"]))
            P(f"  [{f}] {n}: Delta_iso {float(np.median(D)):+.4f} (RB2 {ps[n]['Delta']['iso']:+.4f}), s_i {s_i:.4f} (RB2 {ps[n]['s_i']:.4f})")
        for n in ("DF2", "DF4"):
            E, u, sp, _ = A.df_E(n, A0[f], "iso"); ref = fr["df"][n]
            d1 = max(d1, abs(E - ref["E_iso"]), abs(u - ref["e_iso"]))
            P(f"  [{f}] {n}: E_iso {E:+.4f} ln = {E / LN10:+.4f} dex in g (RB2 {ref['E_iso']:+.4f}), u {u:.4f}")
    check("KA1", d1 <= 1e-9, f"RB2's row-36 residuals reproduced, max |d| {d1:.1e} (line 1e-9)")
    RES["KA"]["KA1"] = d1
    # KA2 DSB1 row-35 budget (R0 through the hooked copy)
    d2 = 0.0
    for f in FOOTS:
        CUR["rule"] = "R0"
        for cls in ("MW ultra-faint", "bright M31"):
            S = Bm.summ(Bm.run_class(cls, f, "prim", seed=Bm.seed_of(cls, f, "prim"))); ref = DSBJ["footings"][f][cls]["prim"]
            d2 = max(d2, abs(S["median"] - ref["median"]), abs(S["ci95"][0] - ref["ci95"][0]), abs(S["ci95"][1] - ref["ci95"][1]))
            P(f"  [{f}] {cls}: {S['median']:+.3f} [{S['ci95'][0]:+.3f}, {S['ci95'][1]:+.3f}] (DSB1 {ref['median']:+.3f} [{ref['ci95'][0]:+.3f}, {ref['ci95'][1]:+.3f}])")
    check("KA2", d2 <= 1e-9, f"DSB1's row-35 budget reproduced, max |d| {d2:.1e} (line 1e-9)")
    RES["KA"]["KA2"] = d2
    # KA3 RB2 C2 classes + Coma main (R0)
    d3 = 0.0
    for f in FOOTS:
        fr = RB2J["footings"][f]
        X = A.DS[f]; per = {}
        for i, r in enumerate(X["rows"]):
            D = X["lb"][i] - pred_reading(f, r, X["ly"][i], X["la"][i], "prim"); per[r["name"]] = (float(np.median(D)), float(np.std(D)))
        for cls in ("MW classical", "MW ultra-faint", "bright M31"):
            st = A.class_stat(per, cls); ref = fr["classes"][cls]["stats"]["prim"]
            d3 = max(d3, abs(st["median"] - ref["median"]), abs(st["ci95"][0] - ref["ci95"][0]), abs(st["ci95"][1] - ref["ci95"][1]))
        cg = coma_grade("R0", f); ref = fr["coma"]["post"]["prim"]["main"]["post"]
        d3 = max(d3, abs(cg["main"]["median"] - ref["median"]), abs(cg["main"]["ci95"][0] - ref["ci95"][0]))
        P(f"  [{f}] Coma main {cg['main']['median']:+.4f} [{cg['main']['ci95'][0]:+.4f}, {cg['main']['ci95'][1]:+.4f}] (RB2 {ref['median']:+.4f})")
    check("KA3", d3 <= 1e-9, f"RB2's class C2 and Coma main reproduced, max |d| {d3:.1e} (line 1e-9)")
    RES["KA"]["KA3"] = d3
    # KA4 R1 = RB2's M1
    d4 = 0.0
    for f in FOOTS:
        c2, _ = c2_classes("R1", f)
        for cls in ("MW classical", "bright M31"):
            ref = XF1J["footings"][f]["C2"][cls]["record"]["median"]; d4 = max(d4, abs(c2[cls]["median"] - ref))
            P(f"  [{f}] R1 {cls} {c2[cls]['median']:+.4f} (record law-alone static {ref:+.4f})")
        cg = coma_grade("R1", f); ref = XF1J["footings"][f]["C2"]["Coma_UDGs"]["record"]["main"]["post"]["median"]
        d4 = max(d4, abs(cg["main"]["median"] - ref)); P(f"  [{f}] R1 Coma main {cg['main']['median']:+.4f} (record {ref:+.4f})")
    check("KA4", d4 <= 1e-4, f"R1 reproduces RB2's M1 / the record's law with the external field, max |d| {d4:.1e} (line 1e-4)")
    RES["KA"]["KA4"] = d4
    # KA5 Newton
    d5 = 0.0
    for f in FOOTS:
        csvf = {r_["name"]: r_ for r_ in A.X1CSV if r_["footing"] == f}; X = A.DS[f]
        for i, r in enumerate(X["rows"]):
            D = X["lb"][i] - pred_N(X["ly"][i]); d5 = max(d5, abs(float(np.median(D)) - float(csvf[r["name"]]["Delta[Newton]"])))
    check("KA5", d5 <= 1e-9, f"Newton equals X1's Delta[Newton] on every row, max |d| {d5:.1e}")
    RES["KA"]["KA5"] = d5
    # KA6 solver limits
    a0 = A0["canonical"]; r12, aP, y, d, xe = df_geo("DF2", a0); rev = 1.30477
    g0, _ = solve_g(y, 1e-8, 0.0, rev); gi = float(A.gl(A.gNp(rev, y)))
    gq, _ = solve_g(1e-3, 10.0, 0.0, R12); gn = float(A.gNp(R12, 1e-3)); muq = 10.0 / 11.0
    k6a = abs(g0 / gi - 1); k6b = abs(gq / (gn / muq) - 1)
    check("KA6", k6a < 2e-3 and k6b < 0.10, f"solver: x_e -> 0 gives the isolated law (rel {k6a:.1e}); x_e = 10 gives g_N / mu(x_e) to {k6b:.3f}")
    RES["KA"]["KA6"] = dict(iso=k6a, quasiN=k6b)
    if not all(CHK.values()):
        P("A KNOWN ANSWER FAILED: grading stops."); RES["stopped"] = True
    else:
        P("\n=== GRADING (every rule a candidate, NOT ADOPTED) ===")
        for rule in RULES:
            RES["rules"][rule] = {}
            for f in FOOTS:
                o = grade_rule(rule, f); RES["rules"][rule][f] = o; show(o, f)
        # ------------------------------------------------------------ bracket argument, required fields, sweeps
        P("\n=== R3 / R4 at every threshold (bracket) ===")
        br = {}
        for f in FOOTS:
            for n in ROW36:
                lo0 = RES["rules"]["R0"][f]["row36"][n]["LOW"]; lo1 = RES["rules"]["R1"][f]["row36"][n]["LOW"]
                br[f"{f}|{n}"] = dict(R0_LOW=lo0, R1_LOW=lo1, LOW_for_every_threshold=lo0 and lo1)
                P(f"  [{f}] {n:8s} LOW under R0 {lo0}, under R1 {lo1} -> LOW for every threshold: {lo0 and lo1}")
        RES["bracket"] = br
        P("\n=== External field each dSph row would need (central values, solver scan; reported) ===")
        need = {}
        for f in FOOTS:
            for n in ("NGC 147", "IC 1613"):
                i = idx_of(f, n); r = A.DS[f]["rows"][i]; y0 = A.X1TAB[f][n]["y0"]
                base = RES["rules"]["R0"][f]["row36"][n]; iso_c = math.log10(float(A.gl(A.gNp(R12, y0))))
                found = {}
                for lab, Lam in (("L*0", 0.0), ("L*floor", A.LFLOOR[f] / r["rh"])):
                    hit = None
                    for xe in np.geomspace(0.01, 1000, 61):
                        g, _ = solve_g(y0, xe, Lam, R12)
                        if base["Delta"] + (iso_c - math.log10(g)) + 2 * base["s"] >= 0: hit = float(xe); break
                    found[lab] = hit
                need[f"{f}|{n}"] = dict(xe_now=xe_of(f, r), needed=found)
                P(f"  [{f}] {n}: host field now x_e {xe_of(f, r):.3f}; field that would end LOW: L*0 {found['L*0']}, L*floor {found['L*floor']} (a0 units)")
        RES["needed_field"] = need
        P("\n=== R8 stellar-mass threshold scan (reported, not graded) ===")
        sweep = {}
        for lt in (7.0, 7.5, 7.7, 8.0, 8.13, 8.15, 8.18, 8.3, 8.5, 9.0):
            MSTAR_THR["R8"] = 10 ** lt; row = {}
            for f in FOOTS:
                o = grade_rule("R8", f)
                row[f] = dict(row36_nlow=o["row36_nlow"], coma=o["coma"]["label"], coma_main=o["coma"]["main"]["median"],
                              coma_budget=o["budget"]["Coma UDGs"]["label"], r35=o["row35_kept"], r37=o["row37_kept"], word=o["word"],
                              ctrl=o["controls_broken"], n_coma_newton=sum(1 for m in o["coma"]["modes"].values() if m == "N"))
            sp = sparc_newton(10 ** lt); row["SPARC"] = sp
            sweep[f"{lt:.2f}"] = row
            P(f"  log M* >= {lt:.2f}: " + " | ".join(f"{f[:3]} 36 LOW {row[f]['row36_nlow']}, Coma {row[f]['n_coma_newton']} Newton {row[f]['coma']} "
              f"({row[f]['coma_main']:+.2f}) budget {row[f]['coma_budget']}, {row[f]['word']}" for f in FOOTS)
              + f" | SPARC turned Newtonian {sp['n']} of 175, median last-point log(g_obs/g_N) {sp['median_newton'] if sp['n'] else float('nan'):+.2f} (law {sp['median_law_canonical'] if sp['n'] else float('nan'):+.2f})")
        MSTAR_THR["R8"] = 1e8
        RES["R8_sweep"] = sweep
        RES["SPARC_R8_primary"] = sparc_newton(1e8)
        # ------------------------------------------------------------ table and label
        P("\n=== TABLE: rules x rows (canonical / alt) ===")
        P("| rule | row 36 (objects still LOW) | row 35 | row 37 | row 38 | word | controls |")
        any_work = False
        for rule in RULES:
            c, a = RES["rules"][rule]["canonical"], RES["rules"][rule]["alt"]
            w = c["works"] and a["works"]; any_work |= w
            P(f"| {rule} | {c['row36_nlow']} / {a['row36_nlow']} | {'kept' if c['row35_kept'] else 'BROKEN'} / {'kept' if a['row35_kept'] else 'BROKEN'} | "
              f"{'kept' if c['row37_kept'] else 'BROKEN'} / {'kept' if a['row37_kept'] else 'BROKEN'} | unchanged | {'WORKS' if w else 'FAILS'} | "
              f"{', '.join(sorted(set(c['controls_broken'] + a['controls_broken']))) or '-'} |")
        RES["lane_label"] = "A RULE WORKS" if any_work else "NO RULE WORKS"
        P(f"\nLANE LABEL: {RES['lane_label']}")
else:
    P("\n=== MUTATE ===")
    for f in FOOTS:
        o = grade_rule("MU1", f); show(o, f); RES["MUTATE"][f"MU1|{f}"] = dict(word=o["word"], works=o["works"])
    mu1 = all(RES["MUTATE"][f"MU1|{f}"]["works"] for f in FOOTS)
    check("MU1", mu1, "oracle (per-object Newton for the four row-36 objects) reads WORKS on both footings: the machinery can say yes")
    d = 0.0
    for f in FOOTS:
        EC["R3"] = 1e9; a = grade_rule("R3", f); b = grade_rule("R0", f)
        EC["R3"] = 0.0; c = grade_rule("R3", f); e = grade_rule("R1", f); EC["R3"] = 0.1
        for n in ROW36:
            k = "E" if "E" in a["row36"][n] else "Delta"
            d = max(d, abs(a["row36"][n][k] - b["row36"][n][k]), abs(c["row36"][n][k] - e["row36"][n][k]))
        for cls in CLASSES:
            d = max(d, abs(a["c2"][cls]["median"] - b["c2"][cls]["median"]), abs(c["c2"][cls]["median"] - e["c2"][cls]["median"]),
                    abs(a["budget"][cls]["median"] - b["budget"][cls]["median"]), abs(c["budget"][cls]["median"] - e["budget"][cls]["median"]))
        d = max(d, abs(a["coma"]["main"]["median"] - b["coma"]["main"]["median"]), abs(c["coma"]["main"]["median"] - e["coma"]["main"]["median"]))
    check("MU2", d == 0.0, f"R3 at e_c 1e9 equals R0 and at e_c 0 equals R1: max |d| {d:.1e}")
    ok3 = True
    for f in FOOTS:
        o = grade_rule("R0", f, mu3=True); ok3 &= o["row36_fixed"]
        P(f"  MU3 [{f}] row-36 dispersions x 2.5 under R0: " + ", ".join(f"{n} {'LOW' if v['LOW'] else 'not LOW'}" for n, v in o["row36"].items()))
    check("MU3", ok3, "planted lift reads row 36 FIXED on both footings")
    RES["MUTATE"]["checks"] = dict(CHK)

RES["checks"] = CHK
ru = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
RES["runtime_s"] = time.time() - T0; RES["peak_rss_gb"] = ru / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)
P(f"\nruntime {RES['runtime_s']:.0f} s, peak RSS {RES['peak_rss_gb']:.2f} GB. Candidates, NOT ADOPTED. kappa = 1/2 FITTED; not theory closed.")
def clean(o):
    if isinstance(o, dict): return {str(k): clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [clean(v) for v in o]
    if isinstance(o, (np.floating, np.integer)): return o.item()
    if isinstance(o, np.bool_): return bool(o)
    if isinstance(o, float) and not math.isfinite(o): return None
    return o
json.dump(clean(RES), open(os.path.join(HERE, TAG + ".json"), "w"), indent=1)
open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(OUT) + "\n")
