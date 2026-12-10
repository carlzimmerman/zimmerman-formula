"""CLU1: the clue ledger. Signed residuals (data minus form B, dex) of every row the record grades, one feature set,
the frozen tests (FROZEN_CRITERIA.md, committed alone first, origin 30601cc146).  Record modules imported read-only:
LAW2 law2_core (HUD, AGC 114905, SPARC-R5 rows; HLD1 core for FRIDA, COMA, TDG, MCQ), QX8 load_sparc (the G10a
grader, statistic as SOC1 runs it), QX18's Humphrey ellipticals.  Family-level rows are the record's printed numbers,
each with its source.  Adopts nothing; changes no gate word; kappa = 1/2 and 5.41 FITTED; footings never pooled.
No network.  usage: python3 clu1.py [--mutate]   (writes clu1.json, clu1_master.csv)"""
import os, sys, io, csv, json, math, contextlib
import numpy as np
from scipy import stats

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = "--mutate" in sys.argv; TAG = "clu1_MUTATE" if MUT else "clu1"
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09", "LAW2_first_principles_search"))
with contextlib.redirect_stdout(io.StringIO()):
    import law2_core as L2                                                              # noqa: E402
HC = L2.HC
sys.path.insert(0, os.path.join(REPO, "closure_2026_11_06", "QX8_sparc_exact_field")); _a = sys.argv; sys.argv = [_a[0]]
with contextlib.redirect_stdout(io.StringIO()):
    import qx8 as Q8                                                                    # noqa: E402
sys.argv = _a
G, MSUN, KPC = L2.G, L2.MSUN, L2.KPC
C = 2.99792458e8
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
H0 = 5.79 * A0["canonical"] / C                       # LAW2's V9 constant (canonical)
FOOTS = ("canonical", "alt")
SEED = 20261209; NB = 2000
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def nuB(y): y = np.asarray(y, float); return 0.5 + np.sqrt(0.25 + 1.0 / np.maximum(y, 1e-300))

FEAT = ["F1_logy", "F2_fg", "F3_logSigs", "F4_logMb", "F5_logMs", "F6_logR", "F7_logR_rh", "F8_logH0tdyn", "F9_inc", "F10_D"]
def feats(gbar, gobs, a0, fg, Ms, rh_kpc, Mb, R_kpc, inc, Dmpc):
    sig = Ms / (2 * math.pi * (rh_kpc * 1e3) ** 2) if (Ms and rh_kpc and rh_kpc > 0 and Ms > 0) else float("nan")
    R = R_kpc * KPC
    tdyn = R / math.sqrt(gobs * R) if gobs and gobs > 0 else float("nan")
    return {"F1_logy": math.log10(gbar / a0), "F2_fg": fg, "F3_logSigs": math.log10(sig) if sig == sig else float("nan"),
            "F4_logMb": math.log10(Mb), "F5_logMs": math.log10(Ms) if Ms and Ms > 0 else float("nan"),
            "F6_logR": math.log10(R_kpc), "F7_logR_rh": math.log10(R_kpc / rh_kpc) if rh_kpc and rh_kpc > 0 else float("nan"),
            "F8_logH0tdyn": math.log10(H0 * tdyn) if tdyn == tdyn else float("nan"), "F9_inc": inc, "F10_D": Dmpc}

# ====================================================================== per-object galaxy rows
L2ROWS = L2.build()
RAW10 = {x["name"]: x for x in csv.DictReader(open(os.path.join(REPO, "closure_2026_12_09", "RAW10_g10c_raw_hi", "raw10_table.csv")))}
SCAT = L2.KD.load_sparc_cat()
QGALS = Q8.load_sparc(); UPS = Q8.UPS
QMETA = {q["name"]: q["meta"] for q in QGALS}
HUDT = L2._all_huds()
TYPE = {"HUD": ("HUD", 2, "raw", "field"), "AGC114905": ("HUD", 2, "raw", "field"), "SPARC": ("disc", 3, "catalogue", "field"),
        "FRIDA": ("LSB dwarf", 2, "catalogue", "field"), "COMA": ("UDG", 2, "catalogue", "cluster"),
        "TDG": ("tidal dwarf", 1, "catalogue", "group"), "MCQ": ("gas-rich dwarf", 2, "catalogue", "field"),
        "G10d": ("elliptical", 4, "catalogue", "group")}

def galaxy_rows(foot):
    a0 = A0[foot]; rows = []
    # HUD: all 105 RAW10 rows (as SOC1 builds them); M_gas from RAW10's S and D, M_* and r_h from the record's HUD table
    for x in RAW10.values():
        if x["kind"] != "hud": continue
        Mb = float(x["Mb"]); R = float(x["R_kpc"]); Dm = float(x["D"]); Mg = 1.33 * 2.356e5 * Dm ** 2 * float(x["S"])
        h = HUDT.get(x["name"], {}); Ms = Mb - Mg; rh = h.get("rh", float("nan"))
        gbar = G * Mb * MSUN / (R * KPC) ** 2
        D0 = {"canonical": float(x["Delta_can"]), "alt": float(x["Delta_alt"])}
        gobs = gbar * float(nuB(gbar / A0["canonical"])) * 10 ** D0["canonical"]
        f = feats(gbar, gobs, a0, Mg / Mb, Ms, rh, Mb, R, L2.incl_q(float(x["q"])), Dm)
        t = TYPE["HUD"]
        rows.append(dict(family="HUD", name=x["name"], foot=foot, res=D0[foot], err=float("nan"), unit_value=D0[foot], unit="dex",
                         type=t[0], youth=t[1], source=t[2], env=t[3], **f))
    for o in L2ROWS:
        if o["group"] not in ("AGC114905", "SPARC"): continue
        if foot not in o["D"]: continue
        gbar = o["gbar"]; gobs = o["gobs"]
        if o["group"] == "SPARC":
            Dmpc = QMETA[o["name"]]["D"] if o["name"] in QMETA else float("nan")
        else:
            Dmpc = float("nan")
        fg = o["Mgas"] / o["Mb"] if o["Mb"] > 0 else float("nan")
        f = feats(gbar, gobs, a0, fg, o["Ms"], o["rh"], o["Mb"], o["R_kpc"], o["inc"], Dmpc)
        t = TYPE[o["group"]]
        rows.append(dict(family=o["group"] if o["group"] != "SPARC" else "SPARC-R5", name=o["name"], foot=foot,
                         res=float(o["D"][foot]), err=float("nan"), unit_value=float(o["D"][foot]), unit="dex",
                         type=t[0], youth=t[1], source=t[2], env=t[3], **f))
    S = HC.build(foot)
    for st in ("FRIDA", "COMA", "TDG", "MCQ"):
        for r in S[st]:
            ft = dict(zip(HC.FEATS, r["x"]))
            Mb = r.get("Mb", 10 ** (ft["lmb"] + 8)) if "Mb" in r else 10 ** (ft["lmb"] + 8)
            Ms = 10 ** (ft["lms"] + 8) if np.isfinite(ft["lms"]) else float("nan")
            fg = ft["fg"] if np.isfinite(ft["fg"]) else (0.0 if st == "COMA" else float("nan"))
            rh = 10 ** ft["lrh"] if np.isfinite(ft["lrh"]) else float("nan")
            gbar = r["y"] * a0; gobs = gbar * r["nu"] * 10 ** r["D"]
            inc = float(HC.H.T2[r["name"]][4]) if (st == "FRIDA" and r["name"] in HC.H.T2) else float("nan")
            f = feats(gbar, gobs, a0, fg, Ms, rh, Mb, r["r_kpc"], inc, float("nan"))
            t = TYPE[st]
            rows.append(dict(family=st, name=r["name"], foot=foot, res=float(r["D"]), err=float(r["sig"]), unit_value=float(r["D"]),
                             unit="dex", type=t[0], youth=t[1], source=t[2], env=t[3], **f))
    # G10d: QX18's 7 Humphrey ellipticals, per-galaxy Kroupa offsets as QX18 stores them; features at 4 Re
    rows += g10d_rows(foot)
    return rows

def g10d_rows(foot):
    src = open(os.path.join(REPO, "closure_2026_11_06", "QX18_elliptical_gate", "qx18.py")).read()
    cut = src.index("def offsets(")
    ns = {"__file__": os.path.join(REPO, "closure_2026_11_06", "QX18_elliptical_gate", "qx18.py"), "__name__": "qx18_exec"}
    a = sys.argv; sys.argv = [a[0]]
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(src[:cut], "qx18.py", "exec"), ns)
    sys.argv = a
    J = json.load(open(os.path.join(REPO, "closure_2026_11_06", "QX18_elliptical_gate", "qx18.json")))
    per = QX18_PER(J, foot)
    out = []; a0 = A0[foot]
    for g in ns["GAL"]:
        r = 4.0 * g["Re"]; Ms = g["Mstar"](r, g["uk"]); Mtot = g["uk"] * g["LK"]
        gbar = G * Ms * MSUN / (r * KPC) ** 2; gobs = G * g["Mobs"](r) * MSUN / (r * KPC) ** 2
        f = feats(gbar, gobs, a0, 0.0, Mtot, g["Re"], Mtot, r, float("nan"), float("nan"))
        t = TYPE["G10d"]
        out.append(dict(family="G10d", name=g["name"], foot=foot, res=float(per[g["name"]]), err=float("nan"),
                        unit_value=float(per[g["name"]]), unit="dex", type=t[0], youth=t[1], source=t[2], env=t[3], **f))
    return out

def QX18_PER(J, foot):
    """QX18's per-galaxy Kroupa offset for this footing (key path found in qx18.json; printed once)."""
    def find(x, path=()):
        if isinstance(x, dict):
            if foot in x and isinstance(x[foot], dict) and "per_galaxy" in x[foot]:
                return x[foot]["per_galaxy"], path + (foot, "per_galaxy")
            for k, v in x.items():
                r = find(v, path + (k,))
                if r: return r
        elif isinstance(x, list):
            for i, v in enumerate(x):
                r = find(v, path + (i,))
                if r: return r
        return None
    pg, path = find(J)
    out = {}
    for nm, v in pg.items():
        out[nm] = v["kroupa"]
    if not hasattr(QX18_PER, "said"): P(f"  QX18 per-galaxy key path: {path}"); QX18_PER.said = True
    return out

# ====================================================================== SPARC-G10a per galaxy (Q2)
LINE = {"canonical": dict(rms=0.05604648661757261 + 0.010, massive=0.037514303790206184 + 0.010),
        "alt": dict(rms=0.055825899993940685 + 0.010, massive=0.032597834214805194 + 0.010)}
MASSIVE = [i for i, q in enumerate(QGALS) if q["meta"]["Vflat"] >= 250.0]
IFIX = int(np.argmin(np.abs(UPS - 0.5)))
def g10a_per(foot):
    a0 = A0[foot]; per = []; wr2a = wra = wsa = 0.0; wr2m = wsm = wrm = 0.0
    for gi, q in enumerate(QGALS):
        gp = q["GB"] * nuB(q["GB"] / a0)
        r = np.where(q["OK"], np.log10(q["GO"])[:, None] - np.log10(np.maximum(gp, 1e-300)), 0.0)
        Wm = np.where(q["OK"], q["W"][:, None], 0.0)
        wr2 = (Wm * r * r).sum(0); wr = (Wm * r).sum(0); ws = Wm.sum(0)
        k = int(np.argmin(wr2 / np.maximum(ws, 1e-300)))
        wr2a += wr2[k]; wra += wr[k]; wsa += ws[k]
        if gi in MASSIVE: wr2m += wr2[k]; wrm += wr[k]; wsm += ws[k]
        m = q["meta"]; ok = q["OK"]
        Ms = 0.5 * m["L36"] * 1e9; Mg = 1.33 * m["MHI"] * 1e9
        ok_k, ok_f = ok[:, k], ok[:, IFIX]
        lyk = float(np.median(np.log10(q["GB"][ok_k, k] / a0))) if ok_k.any() else float("nan")
        lyf = float(np.median(np.log10(q["GB"][ok_f, IFIX] / a0))) if ok_f.any() else float("nan")
        Rmax = float(np.max(q["R"][ok_k])) if ok_k.any() else float("nan")
        sigs = m["SBeff"] * 0.5 if m["SBeff"] > 0 else float("nan")       # L_sun pc^-2 at [3.6] x Ups 0.5
        per.append(dict(name=q["name"], res_grader=float(wr[k] / ws[k]) if ws[k] > 0 else float("nan"),
                        res_fixed=float(wr[IFIX] / ws[IFIX]) if ws[IFIX] > 0 else float("nan"), U=float(UPS[k]),
                        F1_logy_grader=lyk, F1_logy_fixed=lyf, F2_fg=Mg / (Ms + Mg) if Ms + Mg > 0 else float("nan"),
                        F3_logSigs=math.log10(sigs) if sigs == sigs else float("nan"),
                        F4_logMb=math.log10(Ms + Mg), F6_logR=math.log10(Rmax) if Rmax == Rmax and Rmax > 0 else float("nan"),
                        F9_inc=m["Inc"], F10_D=m["D"]))
    rms = math.sqrt(wr2a / wsa)
    return per, dict(rms=rms, mean=wra / wsa, massive_rms=math.sqrt(wr2m / wsm), massive_mean=wrm / wsm)

# ====================================================================== family-level rows (record numbers, with sources)
def fam_rows(foot):
    a0 = A0[foot]; c = foot == "canonical"; out = []
    def add(family, name, res, err, unit_value, unit, typ, youth, src, env, gbar, gobs, fg, Ms, rh, Mb, R_kpc, note, in_q1=True, sign=None):
        f = feats(gbar, gobs, a0, fg, Ms, rh, Mb, R_kpc, float("nan"), float("nan"))
        out.append(dict(family=family, name=name, foot=foot, res=res, err=err, unit_value=unit_value, unit=unit, type=typ,
                        youth=youth, source=src, env=env, note=note, in_q1=in_q1, sign_override=sign, **f))
    # lensing: FBR1 audit CENTRAL (processed B21; G11a's graded row) and RAW11 CENTRAL (raw KiDS); lens Mb 10^10.8,
    # stars 10^10.6 (KiDS isolated lenses, representative), r_h 5 kpc; gobs from the point-mass law at R, x 10^res
    fbr = {"canonical": [0.036, 0.028, 0.052, 0.142, -0.316], "alt": [-0.003, 0.009, 0.043, 0.139, -0.317]}
    fbr_z = {"canonical": [None, None, None, 6.2, -8.6], "alt": [None, None, None, 6.0, -8.6]}
    raw = {"canonical": [-0.012, 0.004, 0.004, 0.068, -0.425], "alt": [-0.035, 0.006, 0.022, 0.086, -0.408]}
    raw_z = {"canonical": [-0.3, None, None, 1.8, -7.4], "alt": [None, None, None, 2.3, None]}
    Rg = [0.105, 0.20, 0.365, 0.80, 2.0]; nm = ["0.08-0.13", "0.15-0.25", "0.28-0.45", "0.5-1.1", "1.3-2.7"]
    Mb = 10 ** 10.8; Ms = 10 ** 10.6
    for i in range(5):
        R = Rg[i] * 1e3; gbar = G * Mb * MSUN / (R * KPC) ** 2
        for tag, vals, zs in (("FBR1", fbr, fbr_z), ("RAW11", raw, raw_z)):
            v = vals[foot][i]; z = zs[foot][i]; err = abs(v / z) if z else float("nan")
            gobs = gbar * float(nuB(gbar / a0)) * 10 ** v
            add("G11a-" + tag, nm[i] + " Mpc", v, err, v, "dex (log A)", "lensing", 4, "catalogue" if tag == "FBR1" else "raw",
                "field", gbar, gobs, 0.15, Ms, 5.0, Mb, R, "FBR1 RESULT A2 table / RAW11 RESULT CENTRAL table",
                in_q1=(i < 4 and tag == "FBR1"))
    # clusters: ZN4 Z +4.41 / +4.07 (MUT2 erratum E1), level from the 0.25-0.27 relative shortfall (erratum E1)
    Mbc = 10 ** 14.2; R = 2000.0; gbar = G * Mbc * MSUN / (R * KPC) ** 2; v = math.log10(1.26)
    add("G13a", "outer cluster shear", v, v / (4.41 if c else 4.07), 4.41 if c else 4.07, "Z (ZN4)", "cluster", 4, "catalogue", "cluster",
        gbar, gbar * float(nuB(gbar / a0)) * 10 ** v, 0.85, 0.15 * Mbc, 500.0, Mbc, R, "ZN4 / MUT2 erratum E1; RAW13 +1.32/+1.14 NOT EVALUABLE beside")
    # wide binaries: RAW2 raw-DR4 gamma-hat vs form B's 1 + 8.1e-6
    gh = 1.068269954517887 if c else 1.0757126340991292; sb = 0.033942467974817966 if c else 0.033316365345715825
    v = math.log10(gh / (1 + 8.1e-6)); M = 1.6; R = 10000 * 1.495978707e11 / KPC
    gbar = G * M * MSUN / (R * KPC) ** 2
    add("WB-RAW2", "DR4 raw, 2-20 kAU", v, sb / gh / math.log(10), gh, "gamma", "binary", 4, "raw", "MW disc", gbar,
        gbar * 10 ** v, 0.0, M, R, M, R, "RAW2 raw2_result.json primary; law anchor 1.1614/1.1917 -> " +
        f"{math.log10(gh / (1.1614 if c else 1.1917)):+.3f} dex against the bare law")
    # globulars: PAL1 (static form B, central cell); M = 1.6 L_V (PAL1's Ups), r_h,l from CFG332
    for nmg, sp, so, eso, LV, rhl, inq in (("Pal 4", 1.233 if c else 1.239, 0.88, 0.185, 18381.9, 15.88, True),
                                           ("NGC 2419", 5.43 if c else 5.51, 4.77, 0.48, 502102.1, 19.76, True),
                                           ("Pal 14", 0.867, 0.71, 0.16, 11564.3, 27.63, False)):
        M = 1.6 * LV; R = rhl / 1e3; v = 2 * math.log10(so / sp); err = 2 * eso / so / math.log(10)
        gbar = G * 0.5 * M * MSUN / (R * KPC) ** 2
        add("GC-" + nmg.replace(" ", ""), nmg, v, err, so, "sigma km/s (obs; form B " + f"{sp})", "globular", 4, "catalogue", "MW halo",
            gbar, gbar * 10 ** v, 0.0, M, R, M, R, "PAL1 RESULT; Pal 14 NOT EVALUABLE (TIDES)", in_q1=inq)
    # Milky Way G16 (PSR1: HALO PREFERRED, law's vertical pull too strong): sign only
    gb = 2.0e-10
    add("MW-G16", "pulsar a_los (vertical)", float("nan"), float("nan"), float("nan"), "chi2 law 34-39 vs halo 31-37", "MW disc", 3,
        "catalogue", "MW", gb, gb, 0.15, 5e10, 3.0, 6e10, 0.5, "PSR1 RESULT: sign negative, no dex", in_q1=False, sign=-1)
    add("MW-G12", "DR4 rotation curve", 0.0, float("nan"), float("nan"), "LEVEL pass", "MW disc", 3, "raw", "MW", gb, gb, 0.15, 5e10,
        3.0, 6e10, 15.0, "G12 LEVEL: sign undefined", in_q1=False, sign=0)
    add("SS-G1G3", "Cassini / planets", 0.0, float("nan"), float("nan"), "bound", "Solar System", 4, "catalogue", "MW", 1e-3, 1e-3, 0.0,
        1.0, 1e-8, 1.0, 1e-8, "inside bounds: sign undefined", in_q1=False, sign=0)
    return out

# ====================================================================== statistics
def spearman_ci(x, y, rng):
    x = np.asarray(x, float); y = np.asarray(y, float); m = np.isfinite(x) & np.isfinite(y); x, y = x[m], y[m]; n = len(x)
    if n < 4: return dict(n=n, rho=float("nan"), p=float("nan"), ci=[float("nan")] * 2)
    rho, p = stats.spearmanr(x, y)
    bs = []
    for _ in range(NB):
        i = rng.integers(0, n, n)
        if np.ptp(x[i]) > 0 and np.ptp(y[i]) > 0: bs.append(stats.spearmanr(x[i], y[i])[0])
    return dict(n=n, rho=float(rho), p=float(p), ci=[float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))])

def partial_spearman(x, y, Z, rng, boot=True):
    x = np.asarray(x, float); y = np.asarray(y, float); Z = np.atleast_2d(np.asarray(Z, float))
    if Z.shape[0] != len(x): Z = Z.T
    m = np.isfinite(x) & np.isfinite(y) & np.all(np.isfinite(Z), axis=1); x, y, Z = x[m], y[m], Z[m]; n = len(x)
    if n < 6 or np.ptp(x) == 0: return dict(n=n, rho=float("nan"), p=float("nan"), ci=[float("nan")] * 2)
    def core(x, y, Z):
        rx, ry = stats.rankdata(x), stats.rankdata(y); RZ = np.column_stack([np.ones(len(x))] + [stats.rankdata(z) for z in Z.T])
        ex = rx - RZ @ np.linalg.lstsq(RZ, rx, rcond=None)[0]; ey = ry - RZ @ np.linalg.lstsq(RZ, ry, rcond=None)[0]
        if np.std(ex) == 0 or np.std(ey) == 0: return float("nan")
        return float(np.corrcoef(ex, ey)[0, 1])
    r = core(x, y, Z); k = Z.shape[1]; dof = n - 2 - k
    t = r * math.sqrt(dof / max(1e-300, 1 - r * r)); p = float(2 * stats.t.sf(abs(t), dof))
    ci = [float("nan")] * 2
    if boot:
        bs = []
        for _ in range(NB):
            i = rng.integers(0, n, n); v = core(x[i], y[i], Z[i])
            if v == v: bs.append(v)
        ci = [float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))]
    return dict(n=n, rho=r, p=p, ci=ci)

def holm(ps, alpha=0.05):
    idx = sorted(range(len(ps)), key=lambda i: (ps[i] if ps[i] == ps[i] else 2.0)); m = len(ps); surv = [False] * m
    for j, i in enumerate(idx):
        if ps[i] == ps[i] and ps[i] <= alpha / (m - j): surv[i] = True
        else: break
    return surv
def bh(ps):
    m = len(ps); idx = sorted(range(m), key=lambda i: (ps[i] if ps[i] == ps[i] else 2.0)); q = [float("nan")] * m; prev = 1.0
    for j in range(m - 1, -1, -1):
        i = idx[j]; v = ps[i] * m / (j + 1) if ps[i] == ps[i] else float("nan"); prev = min(prev, v) if v == v else prev; q[i] = prev
    return q

Q1A_FEATS = ["F1_logy", "F2_fg", "F3_logSigs", "F4_logMb", "F5_logMs", "F6_logR", "F8_logH0tdyn", "youth"]
Q1C_FEATS = ["F2_fg", "F3_logSigs", "F6_logR", "F7_logR_rh", "F8_logH0tdyn", "F9_inc"]
Q2_FEATS = ["F2_fg", "F3_logSigs", "F4_logMb", "F6_logR", "F9_inc", "F10_D"]
GAL_FAMS = ("SPARC-R5", "HUD", "AGC114905", "FRIDA", "COMA", "TDG", "MCQ", "G10d")

def family_points(rows):
    fams = {}
    for r in rows:
        if r["family"] in GAL_FAMS or r.get("in_q1"):
            key = "G11a" if r["family"].startswith("G11a") else r["family"]
            fams.setdefault(key, []).append(r)
    pts = []
    for k, rs in fams.items():
        res = np.array([r["res"] for r in rs]); pt = dict(family=k, n=len(rs), res=float(np.median(res)))
        for f in Q1A_FEATS:
            v = np.array([r[f] for r in rs], float); v = v[np.isfinite(v)]
            pt[f] = float(np.median(v)) if len(v) else float("nan")
        pts.append(pt)
    return pts

def run_tests(rows, g10a, rng, boot=True):
    T = []
    pts = family_points(rows)
    y = [p["res"] for p in pts]
    for f in Q1A_FEATS:
        s = spearman_ci([p[f] for p in pts], y, rng) if boot else dict(zip(("rho", "p"), stats.spearmanr([p[f] for p in pts], y, nan_policy="omit")))
        T.append(dict(q="Q1a", test=f"family Spearman res vs {f}", **s))
    # Q1b: pair (F2, F8) OLS on family points, F-test
    X = np.array([[p["F2_fg"], p["F8_logH0tdyn"]] for p in pts], float); yy = np.array(y)
    m = np.all(np.isfinite(X), 1) & np.isfinite(yy); X1 = np.column_stack([np.ones(m.sum()), X[m]])
    beta, *_ = np.linalg.lstsq(X1, yy[m], rcond=None); rss = float(np.sum((yy[m] - X1 @ beta) ** 2)); tss = float(np.sum((yy[m] - yy[m].mean()) ** 2))
    n = int(m.sum()); Fst = ((tss - rss) / 2) / (rss / (n - 3)); pF = float(stats.f.sf(Fst, 2, n - 3))
    T.append(dict(q="Q1b", test="family OLS res ~ F2 + F8 (F-test)", n=n, rho=float(1 - rss / tss), p=pF, ci=[float("nan")] * 2,
                  beta=[float(b) for b in beta]))
    # Q1c: per-object galaxy rows pooled within the footing, partial controlling F1, F4
    G_ = [r for r in rows if r["family"] in GAL_FAMS]
    res = [r["res"] for r in G_]; Z = [[r["F1_logy"], r["F4_logMb"]] for r in G_]
    for f in Q1C_FEATS:
        T.append(dict(q="Q1c", test=f"objects partial(res, {f} | F1, F4)", **partial_spearman([r[f] for r in G_], res, Z, rng, boot)))
    # Q1d: sign test, families with a defined sign
    sg = []
    for p in pts:
        rs = [r for r in rows if (("G11a" if r["family"].startswith("G11a") else r["family"]) == p["family"])]
        if len(rs) >= 5:
            v = np.array([r["res"] for r in rs]); bm = [np.median(v[rng.integers(0, len(v), len(v))]) for _ in range(500)]
            lo, hi = np.percentile(bm, [2.5, 97.5]); s = 1 if lo > 0 else (-1 if hi < 0 else 0)
        else:
            r0 = rs[0] if len(rs) == 1 else None
            if p["family"] == "G11a":
                z = [r for r in rs if r["name"].startswith("0.5-1.1")][0]; s = int(np.sign(z["res"])) if abs(z["res"] / z["err"]) >= 2 else 0
            elif r0 is not None and r0["err"] == r0["err"]:
                s = int(np.sign(r0["res"])) if abs(r0["res"] / r0["err"]) >= 2 else 0
            else:
                s = int(np.sign(p["res"]))
        sg.append((p["family"], p["F2_fg"], s))
    for r in rows:
        if r.get("sign_override") not in (None, 0): sg.append((r["family"], r["F2_fg"], r["sign_override"]))
    dfn = [(f, fg, s) for f, fg, s in sg if s != 0 and fg == fg]
    conc = sum(1 for f, fg, s in dfn if (fg >= 0.5 and s < 0) or (fg < 0.5 and s > 0))
    pS = float(stats.binomtest(conc, len(dfn), 0.5, alternative="greater").pvalue) if dfn else float("nan")
    T.append(dict(q="Q1d", test="sign test: gas-rich (fg>=0.5) low, gas-poor high", n=len(dfn), rho=conc / max(1, len(dfn)), p=pS,
                  ci=[float("nan")] * 2, concordant=conc, families=[[f, fg, s] for f, fg, s in sg]))
    # Q2: SPARC-G10a, both variants, partial | F1
    for var in ("grader", "fixed"):
        rr = [g["res_" + var] for g in g10a]; Zv = [[g["F1_logy_" + var]] for g in g10a]
        for f in Q2_FEATS:
            T.append(dict(q="Q2", test=f"SPARC-G10a[{var}] partial(res, {f} | F1)", **partial_spearman([g[f] for g in g10a], rr, Zv, rng, boot)))
    H = [r for r in rows if r["family"] == "HUD"]
    for f in Q2_FEATS:
        T.append(dict(q="Q2", test=f"HUD partial(res, {f} | F1)", **partial_spearman([r[f] for r in H], [r["res"] for r in H],
                                                                                         [[r["F1_logy"]] for r in H], rng, boot)))
    assert len(T) == 34, len(T)
    ps = [t["p"] for t in T]; hs = holm(ps); qs = bh(ps)
    for t, h, q in zip(T, hs, qs): t["holm"] = bool(h); t["bh_q"] = q
    return T, pts

# ====================================================================== main
OUT = dict(lane="CLU1", mutate=MUT, foot={}, controls={}, master_csv="clu1_master.csv")
ALLROWS = []; TESTS = {}; G10A = {}
for foot in FOOTS:
    P(f"\n================ {foot}")
    rows = galaxy_rows(foot) + fam_rows(foot)
    if MUT:
        for r in rows:
            if r["family"] == "HUD": r["res"] = -r["res"]
    per, stat = g10a_per(foot); G10A[foot] = (per, stat)
    rng = np.random.default_rng(SEED)
    T, pts = run_tests(rows, per, rng)
    TESTS[foot] = T; ALLROWS += rows
    P("family points (median residual, dex):")
    for p in sorted(pts, key=lambda p: p["res"]):
        P(f"  {p['family']:12s} n {p['n']:3d} res {p['res']:+.3f}  logy {p['F1_logy']:+.2f} fg {p['F2_fg']:.2f} logSig {p['F3_logSigs']:+.2f} "
          f"logMb {p['F4_logMb']:5.2f} logR {p['F6_logR']:+.2f} logH0t {p['F8_logH0tdyn']:+.2f} youth {p['youth']}")
    P("tests (Holm over 34):")
    for t in T:
        P(f"  {t['q']:4s} {t['test']:52s} n {t['n']:4d} rho {t['rho']:+.3f} [{t['ci'][0]:+.3f},{t['ci'][1]:+.3f}] p {t['p']:.2e} "
          f"BH q {t['bh_q']:.2e} {'HOLM' if t['holm'] else ''}")
    OUT["foot"][foot] = dict(tests=T, family_points=pts, g10a_stat=stat,
                             g10a_per=per)

# ---------------------------------------------------------------------- per-test words (both footings)
words = []
for i in range(34):
    a, b = TESTS["canonical"][i], TESTS["alt"][i]
    if a["holm"] and b["holm"]: w = "SIGNIFICANT"
    elif a["p"] < 0.05 and b["p"] < 0.05: w = "SUGGESTIVE"
    else: w = "NOISE"
    words.append(dict(test=a["test"], q=a["q"], word=w, rho=[a["rho"], b["rho"]], p=[a["p"], b["p"]]))
OUT["words"] = words

# ====================================================================== controls
CTRL = {}
SOC1 = json.load(open(os.path.join(REPO, "closure_2026_12_09", "SOC1_stars_only_coupling", "soc1.json")))
RIV = json.load(open(os.path.join(REPO, "closure_2026_12_09", "LAW2_first_principles_search", "law2_rival.json")))
k0 = {}
for foot in FOOTS:
    rows = [r for r in ALLROWS if r["foot"] == foot]; stat = G10A[foot][1]
    med = lambda fam: float(np.median([r["res"] for r in rows if r["family"] == fam]))
    ref_hold = SOC1["OUT"][foot]["grid"][-1]["hold"]
    chk = {"g10a_rms": (stat["rms"], SOC1["CTRL"][foot]["K0"]["g10a_rms"], 1e-9),
           "HUD": (med("HUD"), SOC1["CTRL"][foot]["K0"]["hud"], 5e-5),
           "AGC114905": (med("AGC114905"), RIV["law"][foot]["AGC114905"], 1e-9),
           "SPARC-R5": (med("SPARC-R5"), RIV["law"][foot]["SPARC"], 1e-9),
           "FRIDA": (med("FRIDA"), ref_hold["FRIDA"], 1e-9), "COMA": (med("COMA"), ref_hold["COMA"], 1e-9),
           "TDG": (med("TDG"), ref_hold["TDG"], 1e-9), "MCQ": (med("MCQ"), ref_hold["MCQ"], 1e-9)}
    k0[foot] = {k: dict(val=v, ref=r, dev=abs(v - r), tol=t, pass_=bool(abs(v - r) <= t * max(1.0, abs(r)))) for k, (v, r, t) in chk.items()}
    P(f"K0 {foot}: " + "; ".join(f"{k} {d['val']:+.6f} vs {d['ref']:+.6f} {'ok' if d['pass_'] else 'FAIL'}" for k, d in k0[foot].items()))
CTRL["K0"] = dict(rows=k0, pass_=all(d["pass_"] for f in k0 for d in k0[f].values()))

# K1 planted driver (canonical rows): res = 0.15 z(F3) + noise with each family's rms
rng = np.random.default_rng(SEED + 1)
rows = [dict(r) for r in ALLROWS if r["foot"] == "canonical"]
Gr = [r for r in rows if r["family"] in GAL_FAMS and np.isfinite(r["F3_logSigs"])]
v = np.array([r["F3_logSigs"] for r in Gr]); z = (v - v.mean()) / v.std()
for r, zz in zip(Gr, z):
    sd = float(np.std([q["res"] for q in rows if q["family"] == r["family"]])) or 0.1
    r["res"] = 0.15 * zz + rng.normal(0, sd)
T1, _ = run_tests(Gr + [r for r in rows if r["family"] not in GAL_FAMS], G10A["canonical"][0], rng, boot=False)
q1c = [t for t in T1 if t["q"] == "Q1c"]; top = max(q1c, key=lambda t: abs(t["rho"]) if t["rho"] == t["rho"] else -1)
CTRL["K1"] = dict(top=top["test"], rho=top["rho"], holm=top["holm"], pass_=bool("F3_logSigs" in top["test"] and top["holm"]))
P(f"K1 planted F3: top {top['test']} rho {top['rho']:+.3f} holm {top['holm']} -> {'ok' if CTRL['K1']['pass_'] else 'FAIL'}")

# K2 shuffled-feature null: 200 shuffles of per-object feature rows (canonical), any Holm survivor among Q1c / Q2 tests
rng = np.random.default_rng(SEED + 2); hits = 0; NS = 200
base = [r for r in ALLROWS if r["foot"] == "canonical"]
FK = [k for k in FEAT if k != "F1_logy"] + ["F1_logy"]
for s in range(NS):
    rows = [dict(r) for r in base]
    for fam in GAL_FAMS:
        idx = [i for i, r in enumerate(rows) if r["family"] == fam]
        perm = rng.permutation(idx)
        for f in FK:
            vals = [base[j][f] for j in perm]
            for i, val in zip(idx, vals): rows[i][f] = val
    per = [dict(g) for g in G10A["canonical"][0]]; pp = rng.permutation(len(per))
    for f in Q2_FEATS + ["F1_logy_grader", "F1_logy_fixed"]:
        vals = [G10A["canonical"][0][j][f] for j in pp]
        for g, val in zip(per, vals): g[f] = val
    Ts, _ = run_tests(rows, per, rng, boot=False)
    if any(t["holm"] for t in Ts if t["q"] in ("Q1c", "Q2")): hits += 1
CTRL["K2"] = dict(n=NS, rate=hits / NS, pass_=bool(hits / NS <= 0.10))
P(f"K2 shuffled null: {hits}/{NS} shuffles with a Holm survivor (rate {hits / NS:.3f}) -> {'ok' if CTRL['K2']['pass_'] else 'FAIL'}")

OUT["controls"] = CTRL
ok = all(c["pass_"] for c in CTRL.values())
P(f"controls: {'ALL PASS' if ok else 'FAIL'}")

# ====================================================================== master CSV (both footings, never pooled)
if not MUT:
    cols = ["foot", "family", "name", "res", "err", "unit_value", "unit", "type", "youth", "source", "env"] + FEAT + ["note"]
    with open(os.path.join(HERE, "clu1_master.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=cols, extrasaction="ignore"); w.writeheader()
        for r in ALLROWS:
            w.writerow({k: (f"{r.get(k):.5g}" if isinstance(r.get(k), float) else r.get(k, "")) for k in cols})
    with open(os.path.join(HERE, "clu1_sparc_g10a.csv"), "w", newline="") as fh:
        keys = list(G10A["canonical"][0][0].keys())
        w = csv.writer(fh); w.writerow(["foot"] + keys)
        for foot in FOOTS:
            for g in G10A[foot][0]: w.writerow([foot] + [f"{g[k]:.5g}" if isinstance(g[k], float) else g[k] for k in keys])
OUT["log"] = LOG
json.dump(OUT, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=float)
sys.exit(0 if ok else 1)
