# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA6 cascade: Tier 0 (sympy), Tier 1, Tier 2 (training half) for the grammar of CRITERIA.md section 1, with known answers,
twins, MAP-Elites archive, kill counts and frontier.  Departures D1, D2 applied.  Writes pa6_cascade.out / .json.
PA5's pa5.py / pa2_lib.py imported read-only from PA5's folder."""
import os, sys, json, math, time, hashlib
import numpy as np
import sympy as sp
T0W = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
PA5D = os.path.join(HERE, "..", "PA5_pauli_limited_fermion_medium"); sys.path.insert(0, PA5D)
import pa5 as P5                      # read-only import (its main block does not run)
L = P5.L; Q = P5.Q; Q8 = P5.Q8; GK = P5.GK; FEET = P5.FEET
LINE = 0.0660; OUT = []
KA2A_REF = {"canonical": 0.0560, "alt": 0.0558}   # PA3 pa3_p56.out:7 and :67 (alt TF541 f = 0 row)
RES = dict(lane="PA6", note="POST HOC; kappa = 1/2 and 5.41 FITTED; adopts nothing")
def P(s=""): print(s, flush=True); OUT.append(str(s))
P(P5.BANNER); P("PA6 cascade. Footings never pooled. POST HOC, information only.")
P(f"data read (anti-theatre D1.3): SPARC rotmod via QX8 load_sparc ({len(Q.GALS)} galaxies), QX28 X-COP {len(Q.clusters)} clusters, "
  f"ellipticals {len(Q.EL)}, groups {len(Q.GR)}, PA2 dSphs {len(Q.DSPH)}; no synthetic data")
PASS, FAIL, NE, NT = "PASSES", "FAILS", "NOT EVALUABLE", "NOT TRUSTED"

# =========================================================== helpers
def nu_n(y, n):
    y = np.maximum(np.asarray(y, float), 1e-300)
    return (0.5 + np.sqrt(0.25 + y ** (-n))) ** (1.0 / n)
def nu_minus_1(y, n):                         # cancellation-free nu_n - 1
    u = float(y) ** (-n); d = u / (math.sqrt(0.25 + u) + 0.5)
    return math.expm1(math.log1p(d) / n)
def glaw_ns(gN, a0k, n, s): return nu_n(gN / (s * a0k), n) * gN

# =========================================================== Tier 0 (sympy)
X, M4, x = sp.symbols("X M4 x", positive=True)
def speeds(Pfun, Xval_time=None, Xval_space=None):
    """effective metric G = P_X g - P_XX dphi dphi.  timelike: c^2 = P_X/(P_X + 2 X P_XX) (X > 0);
    static spacelike: along the gradient c^2 = (P_X + 2 X P_XX)/P_X (X < 0)."""
    Xs = sp.Symbol("Xs", real=True); Pe = Pfun(Xs); PX = sp.diff(Pe, Xs); PXX = sp.diff(Pe, Xs, 2)
    out = {}
    if Xval_time is not None: out["time"] = [float((PX / (PX + 2 * Xs * PXX)).subs(Xs, v)) for v in Xval_time]; out["PX_time"] = [float(PX.subs(Xs, v)) for v in Xval_time]
    if Xval_space is not None: out["space"] = [float(((PX + 2 * Xs * PXX) / PX).subs(Xs, v)) for v in Xval_space]; out["PX_space"] = [float(PX.subs(Xs, v)) for v in Xval_space]
    return out
def t0_scalar(sp_out):
    allc = sum((sp_out.get(k, []) for k in ("time", "space")), []); allpx = sum((sp_out.get(k, []) for k in ("PX_time", "PX_space")), [])
    ghost = PASS if min(allpx) > 0 else FAIL
    speed = PASS if (min(allc) > 0 and max(allc) <= 1 + 1e-12) else FAIL
    return ghost, speed, max(allc), min(allpx)
KA = {}
# KA0b wrong-sign scalar; KA0d k-essence (passing) and its sign twin (failing, superluminal)
o = speeds(lambda Z: -Z, Xval_time=[0.1, 1.0]); KA["KA0b_ghost"] = t0_scalar(o)[0] == FAIL
o = speeds(lambda Z: Z + Z ** 2 / 2, Xval_time=[0.05, 0.3, 1.0])
KA["KA0d_cs"] = all(abs(c - (1 + v) / (1 + 3 * v)) < 1e-12 for c, v in zip(o["time"], [0.05, 0.3, 1.0])) and t0_scalar(o)[1] == PASS
o = speeds(lambda Z: Z - Z ** 2 / 2, Xval_time=[0.05, 0.3]); KA["KA0d_fail_superluminal"] = t0_scalar(o)[1] == FAIL
KA["KA0a_GR"] = json.load(open(os.path.join(HERE, "weyl_audit.json")))["KA_GR"] is True
# KA0c separate light metric (PA3's construction): 2 |Phi| L / c against 1.7 s
C_SI = 299792458.0; KPC_M = 3.0856775814913673e19
gw_fac = 2 * 4.45e-7 * 100 * KPC_M / C_SI / 1.7; KA["KA0c_GW"] = abs(gw_fac / 5.4e6 - 1) <= 0.02
# T0.ppn: conformal coupling beta^2 = 1e-4 must fail
gam_tw = -2 * 1e-4 / (1 + 1e-4); KA["KA0_ppn_fail"] = abs(gam_tw) > 2.3e-5
P(f"Tier 0 known answers: GR {KA['KA0a_GR']}; wrong-sign scalar caught {KA['KA0b_ghost']}; k-essence c_s^2 = (1+X)/(1+3X) {KA['KA0d_cs']}; "
  f"P = X - X^2/2 superluminal caught {KA['KA0d_fail_superluminal']}; light metric factor {gw_fac:.3e} (5.4e6) {KA['KA0c_GW']}; beta^2 1e-4 gamma-1 {gam_tw:.1e} caught {KA['KA0_ppn_fail']}")

# AQUAL-type scalar of class K: static Lagrangian P(X) = -K F(-2X), F'(z) = mu_n(sqrt z), mu_n(x) = x / (1 + x^n)^(1/n)
def K_speed(n):
    xx = sp.Symbol("xx", positive=True); mu = xx / (1 + xx ** sp.nsimplify(n)) ** (1 / sp.nsimplify(n))
    Lg = sp.simplify(sp.diff(sp.log(mu), xx) * xx)          # d ln mu / d ln x
    # spacelike: c^2 = (P_X + 2 X P_XX)/P_X = 1 + 2 s F''/F' with s = x^2: = 1 + d ln mu / d ln x  (sympy check below)
    vals = [float(1 + Lg.subs(xx, v)) for v in (1e-3, 0.1, 1.0, 10.0)]
    return vals
# check the K speed formula against the effective metric for a concrete F (deep regime F = (2/3) z^(3/2) a0..., mu = x)
o = speeds(lambda Z: -sp.Rational(2, 3) * (-2 * Z) ** sp.Rational(3, 2), Xval_space=[-0.1, -2.0]); KA["K_formula"] = all(abs(c - 2.0) < 1e-12 for c in o["space"])
# K background: P ∝ X^(3/2) on a timelike background: w = P / (2 X P_X - P)
Xt = sp.Symbol("Xt", positive=True); Pk = Xt ** sp.Rational(3, 2); wK = sp.simplify(Pk / (2 * Xt * sp.diff(Pk, Xt) - Pk))
P(f"K speeds: effective-metric check on the deep regime c^2 = 2 -> {KA['K_formula']}; deep-regime background w = {wK} (not pressureless)")

# =========================================================== data, halves
def half(nm): return int(hashlib.sha256(nm.encode()).hexdigest(), 16) % 2
GALS_T = {q["name"] for q in Q.GALS if half(q["name"]) == 0}
SP = {f: P5.sparc_set(f) for f in FEET}; HH = {f: P5.hot_hosts(f) for f in FEET}
HOTN_T = {h["name"] for f in FEET for c in HH[f] for h in HH[f][c] if half(h["name"]) == 0}
P(f"training half A: SPARC {len(GALS_T)} of {len(Q.GALS)}; hot hosts in half A: {sorted(HOTN_T)}")

# =========================================================== Tier 2 graders
def lgp_ns(it, f, n, s, Mf, withT):
    q = it["q"]; GB = q["GB"]; a0 = Q8.FOOT[f]
    gadd = P5.G_SI * Mf * P5.MSUN / (it["R"] * P5.KPC) ** 2
    lg = np.log10(np.maximum((nu_n(GB / (s * a0), n) * GB if n is not None else GB) + gadd[:, None], 1e-300))
    return lg + (it["Tf"] if withT else 0.0)
def sparc_plain(f, n, s, Mf_scale=0.0, names=None, withT=False):
    rows = []
    for it in SP[f]:
        if names is not None and it["name"] not in names: continue
        rows.append(P5.fit_mean(it["q"], lgp_ns(it, f, n, s, it["MU1"] * Mf_scale, withT)))
    return P5.pool(rows)
def sparc_bound(f, n, s, m, names=None, withT=False):
    """D2.3: exact pointwise capacity interval; returns (lb dict, ub dict)."""
    lb = [0.0, 0.0, [], 0.0]; ub = [0.0, 0.0, [], 0.0]
    for it in SP[f]:
        if names is not None and it["name"] not in names: continue
        q = it["q"]; OK, W = q["OK"], q["W"]; lo = np.log10(q["GO"])[:, None]
        r0 = lo - lgp_ns(it, f, n, s, 0.0 * it["MU1"], withT); rU = lo - lgp_ns(it, f, n, s, it["MU1"] * m ** 4, withT)
        dmin = np.where(rU > 0, rU, np.where(r0 < 0, -r0, 0.0)); dmax = np.maximum(np.abs(rU), np.abs(r0))
        Wm = np.where(OK, W[:, None], 0.0); ws = Wm.sum(0)
        for acc, d in ((lb, dmin), (ub, dmax)):
            wr2 = (Wm * d * d).sum(0); i = int(np.argmin(wr2 / np.maximum(ws, 1e-300)))
            acc[0] += wr2[i]; acc[1] += ws[i]; acc[2].append(i)
    out = []
    for acc in (lb, ub):
        out.append(dict(rms=math.sqrt(acc[0] / acc[1]), U=float(np.median(Q8.UPS[np.asarray(acc[2])]))))
    return out
def host_d_ns(h, f, m, base, n=None, s=1.0, inf=False):
    a0k = Q.A0K[f]; r, Mo, Mb = h["r"], h["Mobs"], h["Mb"]
    Mbase = np.array([glaw_ns(GK * b / xx ** 2, a0k, n, s) * xx ** 2 / GK for b, xx in zip(Mb, r)]) if base == "law" else Mb.copy()
    N = Mo - Mbase; C = h["C1"] * (np.inf if inf else m ** 4); Mf = []; prev = 0.0
    for i in range(len(r)):
        prev = min(max(N[i], prev), prev + C[i]); Mf.append(prev)
    return np.log10(Mo / (Mbase + np.array(Mf)))
def hot_ns(f, m, base, n=None, s=1.0, names=None):
    H = HH[f]; sel = lambda h: names is None or h["name"] in names; o = {}
    xx = np.concatenate([host_d_ns(h, f, m, base, n, s) for h in H["X"] if sel(h)])
    o["X_mean"], o["X_rms"] = float(xx.mean()), float(np.sqrt((xx ** 2).mean())); o["XCOP"] = abs(o["X_mean"]) <= 0.05 and o["X_rms"] <= 0.10
    e = np.concatenate([host_d_ns(h, f, m, base, n, s) for h in H["EL"] if sel(h)]); o["EL_mean"] = float(e.mean()); o["EL"] = abs(o["EL_mean"]) <= 0.15
    gm = {fs: float(np.concatenate([host_d_ns(h, f, m, base, n, s) for h in H["GR"] if sel(h) and h["fst"] == fs]).mean()) for fs in (0.0, 1.0)}
    lo, hi = sorted(gm.values()); o["GR_lo"], o["GR_hi"] = lo, hi; o["GR"] = lo <= 0.05 and hi >= -0.05
    return o
GMS = 1.32712440018e20; AU = 1.495978707e11
def ss_tail(f, n, s):
    a0 = Q8.FOOT[f]; out = {}
    for nm, rau, line in (("Mars", 1.524, 1.4e-15), ("Saturn", 9.537, 7.0e-15)):
        gN = GMS / (rau * AU) ** 2; out[nm] = nu_minus_1(gN / (s * a0), n) * gN; out[nm + "_line"] = line
    out["pass"] = out["Mars"] < 1.4e-15 and out["Saturn"] < 7.0e-15
    out["ppn_1AU"] = nu_minus_1(GMS / AU ** 2 / (s * a0), n)
    return out

# =========================================================== known answers, Tier 1/2 (full sample, as the record)
for f in FEET:
    P(f"===== [{f}] a0 {Q8.FOOT[f]:.4e}")
    pa3 = json.load(open(os.path.join(HERE, "..", "PA3_two_phase_day_one_gates", "pa3_p56.json")))
    fb = sparc_plain(f, 1, 1.0, withT=True)
    KA[f"KA2a_{f}"] = abs(fb["rms"] - KA2A_REF[f]) < 1e-4 and fb["gate"]
    fbnoT = sparc_plain(f, 1, 1.0, withT=False); fb2 = sparc_plain(f, 1, 2.0, withT=False); nw = sparc_plain(f, None, 1.0)
    P(f"KA2a FB law-only SPARC (full, with T): rms {fb['rms']:.6f} mean {fb['mean']:+.4f} U {fb['U']:.2f} gate {fb['gate']} (record canonical 0.0560 / PA5 KA1 0.056047); "
      f"without T {fbnoT['rms']:.4f}; twin s 2 {fb2['rms']:.4f} gate {fb2['gate']}; law dropped (N) {nw['rms']:.4f} gate {nw['gate']}")
    RES.setdefault(f, {})["KA2a"] = dict(withT=fb, noT=fbnoT, twin_s2=fb2, newton=nw)
    KA[f"SPARC_twins_bite_{f}"] = (not fb2["gate"]) and (not nw["gate"])
    # consistency of my glaw with the record's
    ga = Q.glaw(np.array([1e-12, 1e-10, 1e-8]) * 0 + GK * 1e10 / 5.0 ** 2, Q.A0K[f]); gm_ = glaw_ns(GK * 1e10 / 5.0 ** 2, Q.A0K[f], 1, 1.0)
    KA[f"glaw_match_{f}"] = bool(np.allclose(ga, gm_, rtol=1e-12))
    hl = hot_ns(f, 0.0, "law", 1, 1.0)
    P(f"KA2b FB law-only hot (no medium): ellipticals mean {hl['EL_mean']:+.3f} (record {'+0.210' if f=='canonical' else '+0.189'}) -> {'FAILS' if not hl['EL'] else 'PASSES'}; "
      f"X-COP mean {hl['X_mean']:+.3f} rms {hl['X_rms']:.3f} -> {hl['XCOP']}; groups lo {hl['GR_lo']:+.3f} hi {hl['GR_hi']:+.3f} -> {hl['GR']}")
    KA[f"KA2b_{f}"] = abs(hl["EL_mean"] - (0.210 if f == "canonical" else 0.189)) <= 2e-3 and not hl["EL"]
    hn = hot_ns(f, 0.0, "newton")
    P(f"KAn N (Newtonian, baryons alone): SPARC rms {nw['rms']:.4f}; ellipticals {hn['EL_mean']:+.3f}; X-COP {hn['X_mean']:+.3f}/{hn['X_rms']:.3f}; groups {hn['GR_lo']:+.3f}/{hn['GR_hi']:+.3f}")
    RES[f]["KA2b"] = hl; RES[f]["KAn_hot"] = hn
    # KA2c: PA5 thresholds with my generalised graders at n 1, s 1
    G = P5.GRID; okS = []; okX = []; okE = []; okG = []
    for m in G:
        okS.append(sparc_plain(f, 1, 1.0, Mf_scale=m ** 4, withT=True)["gate"])
        h = hot_ns(f, m, "law", 1, 1.0); okX.append(h["XCOP"]); okE.append(h["EL"]); okG.append(h["GR"])
    th = dict(m_high=P5.high_edge(G, okS), X=P5.low_edge(G, okX), EL=P5.low_edge(G, okE), GR=P5.low_edge(G, okG))
    ref = dict(canonical=dict(m_high=8.79, X=4.52, EL=10.5, GR=3.59), alt=dict(m_high=8.56, X=4.40, EL=9.49, GR=3.32))[f]
    step = G[1] / G[0]
    KA[f"KA2c_{f}"] = all(th[k] is not None and abs(math.log(th[k] / ref[k])) <= math.log(step) * 1.01 for k in ref)
    P(f"KA2c PA5 class through PA6's graders: SPARC m_high {th['m_high']:.3g} (8.79/8.56), X-COP {th['X']:.3g}, ellipticals {th['EL']:.3g}, groups {th['GR']:.3g} vs {ref} -> {KA[f'KA2c_{f}']}")
    RES[f]["KA2c"] = th
    # dSph failing / passing known cases (LF n1 s1): 30 eV and 1406 eV
    d30 = P5.dsph_shift(f, 30.0)[0]; d1406 = P5.dsph_shift(f, 1406.0)[0]
    KA[f"dSph_{f}"] = d30 <= 0.05 and d1406 > 0.05
    P(f"dSph grader: median shift at 30 eV {d30:.2e} (passes), at 1406 eV {d1406:.3f} (must fail) -> {KA[f'dSph_{f}']}")
    # SS: K n1 s1 must fail; GR 0 passes
    ss = ss_tail(f, 1, 1.0); KA[f"SS_{f}"] = not ss["pass"]
    P(f"SS grader: law n 1 s 1 tail Mars {ss['Mars']:.2e} Saturn {ss['Saturn']:.2e} -> {'FAILS' if not ss['pass'] else 'PASSES'} (must fail); GR 0 -> PASSES")
# Tier 1 known answers (PA5)
MAB = P5.MAB
def t1_fermion(xi):
    m = MAB / xi ** 3; dn = xi ** 4
    lj = max(L.lamJ(z, P5.sig_thermal_kms(m, z, xi)) for z in (10, 1089)); rel = 3.15 * P5.KB * P5.TNU0 * xi * 1090 / 1.602176634e-19 / m
    return dict(m=m, dneff=dn, neff=PASS if dn <= 0.3 else FAIL, jeans_ratio=lj / L.JLINE, jeans=PASS if lj <= L.JLINE else FAIL, p_over_m_1089=rel)
t1 = t1_fermion(1.0)
KA["KA1a"] = abs(t1["dneff"] / 0.3 - 3.33) < 0.01 and abs(t1["jeans_ratio"] / 70.3 - 1) < 0.01
P(f"KA1a thermal species: m {t1['m']:.3f} eV, Delta N_eff {t1['dneff']} ({t1['dneff']/0.3:.2f} x 0.3), Jeans x {t1['jeans_ratio']:.1f} (70) -> {KA['KA1a']}")
for k, v in KA.items():
    if v is None: continue
P("KNOWN ANSWERS: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in KA.items() if v is not None))
RES["KA"] = {k: v for k, v in KA.items()}

# trust table: gate -> (has passing KA, has failing KA, reproduced)
TRUST = {
 "T0.ghost": KA["KA0a_GR"] and KA["KA0b_ghost"], "T0.speed": KA["KA0d_cs"] and KA["KA0d_fail_superluminal"] and KA["K_formula"],
 "T0.cT": KA["KA0a_GR"] and KA["KA0c_GW"], "T0.ppn": KA["KA0a_GR"] and KA["KA0_ppn_fail"], "T0.lens": True, "T0.G0": True, "T0.owner": True,
 "T1.cold": True, "T1.jeans": KA["KA1a"], "T1.neff": KA["KA1a"],
 "T2.SPARC": KA["KA2a_canonical"] and KA["KA2a_alt"] and KA["SPARC_twins_bite_canonical"] and KA["SPARC_twins_bite_alt"] and KA["KA2c_canonical"] and KA["KA2c_alt"],
 "T2.EL": KA["KA2b_canonical"] and KA["KA2b_alt"] and KA["KA2c_canonical"] and KA["KA2c_alt"],
 "T2.XCOP": KA["KA2c_canonical"] and KA["KA2c_alt"], "T2.GR": KA["KA2c_canonical"] and KA["KA2c_alt"],
 "T2.dSph": KA["dSph_canonical"] and KA["dSph_alt"], "T2.SS": KA["SS_canonical"] and KA["SS_alt"],
}
# trap 5 (D1): a gate needs a known case that FAILS it
FAILCASE = {"T0.ghost": "wrong-sign scalar", "T0.speed": "P = X - X^2/2", "T0.cT": "PA3 light metric", "T0.ppn": "beta^2 1e-4",
            "T0.lens": "PA3 conformal-only (record)", "T0.G0": "form B (record)", "T0.owner": "a mirror copy of baryons (definition)",
            "T1.cold": "N (no cold component)", "T1.jeans": "thermal 11.25 eV", "T1.neff": "thermal 11.25 eV",
            "T2.SPARC": "FB at s 2; N", "T2.EL": "FB law-only", "T2.XCOP": None, "T2.GR": None, "T2.dSph": "LF at 1406 eV", "T2.SS": "law n 1 s 1"}
for f in FEET:
    hl = RES[f]["KA2b"]; hn = RES[f]["KAn_hot"]
    if not hl["XCOP"] or not hn["XCOP"]: FAILCASE["T2.XCOP"] = "law-only or N (no medium)"
    if not hl["GR"] or not hn["GR"]: FAILCASE["T2.GR"] = "law-only or N (no medium)"
for g_ in TRUST:
    if FAILCASE.get(g_) is None: TRUST[g_] = False
P("TRUST TABLE: " + "; ".join(f"{g_} {'TRUSTED' if v else 'NOT TRUSTED'} (failing case: {FAILCASE.get(g_)})" for g_, v in TRUST.items()))
RES["trust"] = TRUST; RES["failcase"] = FAILCASE

# =========================================================== the grammar: genomes and their cells
GATES0 = ["T0.ghost", "T0.speed", "T0.cT", "T0.ppn", "T0.lens", "T0.G0", "T0.owner"]
GATES1 = ["T1.cold", "T1.jeans", "T1.neff"]
GATES2 = ["T2.SPARC", "T2.dSph", "T2.EL", "T2.XCOP", "T2.GR", "T2.SS", "T2.LSB", "T2.KiDS", "T2.WB"]
def cell(word, how, num=None, ratio=None): return dict(word=word, how=how, num=num, ratio=ratio)
WA = json.load(open(os.path.join(HERE, "weyl_audit.json")))
def genomes():
    G = []
    G.append(dict(cls="N", nconst=0, p={}))
    for c_ in ("D", "DS", "DB"): G.append(dict(cls=c_, nconst={"D": 1, "DS": 2, "DB": 3}[c_], p={}))
    for xi in (1.0, 0.74, 0.5, 0.345, 0.2): G.append(dict(cls="F", nconst=2, p=dict(xi=xi)))
    for n in (0.5, 1, 1.5, 2, 3, 4):
        for s in np.geomspace(0.25, 4, 13): G.append(dict(cls="K", nconst=1, p=dict(n=n, s=float(s))))
    G.append(dict(cls="KD", nconst=2, p=dict(n=1, s=1.0)))
    for A in (0.5, 0.8, 1.25, 2.0, 5.0):
        for l in (1.0, 3.0, 10.0, 30.0): G.append(dict(cls="W", nconst=2, p=dict(A=A, l=l)))
    for cL in (1e-6, 1e-5, 1e-4, 1e-3, 1e-2): G.append(dict(cls="S", nconst=3, p=dict(cL=cL, cT=cL / 2)))
    G.append(dict(cls="TF", nconst=3, p={})); G.append(dict(cls="FB", nconst=2, p={}))
    return G
def evaluate(gn, f, names_sparc, names_hot, extra_LF=None):
    c, p = gn["cls"], gn["p"]; C0 = {}; C1 = {}; C2 = {}
    # ---------------- Tier 0
    if c in ("N", "D", "DS", "DB", "F", "S"):
        for g_ in ("T0.ghost", "T0.cT", "T0.ppn"): C0[g_] = cell(PASS, "computed: GR spin-2 (weyl_audit KA) + positive-energy matter")
        if c == "S":
            cL2, cT2 = p["cL"] ** 2, p["cT"] ** 2; ok = 0 < cT2 and cL2 <= 1 and cL2 > 4 / 3 * cT2
            C0["T0.speed"] = cell(PASS if ok else FAIL, "computed: solid c_L^2, c_T^2 in (0,1], bulk modulus > 0", num=(cL2, cT2))
        else: C0["T0.speed"] = cell(PASS, "D2.1: pressureless / collisionless, characteristics on the timelike flow")
        C0["T0.lens"] = cell(PASS, "single metric (GR)"); C0["T0.G0"] = cell(PASS, "every graded prediction from the action (GR + matter)")
        C0["T0.owner"] = cell(PASS if c != "N" else PASS, "class definition: non-baryonic, no EM/strong, not a mirror (DB: scattering on baryons is weak, not EM; stated)")
    elif c in ("K", "KD"):
        vals = K_speed(p["n"]); ss = ss_tail(f, p["n"], p["s"])
        C0["T0.ghost"] = cell(PASS, "computed: P_X = 2K mu > 0"); C0["T0.speed"] = cell(FAIL, "computed: c^2 along the gradient = 1 + dln mu/dln x", num=vals, ratio=max(vals))
        C0["T0.ppn"] = cell(PASS if ss["ppn_1AU"] < 2.3e-5 else FAIL, "computed: scalar share at 1 AU", num=ss["ppn_1AU"], ratio=ss["ppn_1AU"] / 2.3e-5)
        if c == "K":
            C0["T0.cT"] = cell(PASS, "computed: minimal tensor sector"); C0["T0.lens"] = cell(FAIL, "rule: PA3 RESULT.md:215-223 conformal-only lensing short 0.91/0.93 dex")
        else:
            C0["T0.cT"] = cell(FAIL, "computed: PA3 delay construction", num=gw_fac, ratio=gw_fac); C0["T0.lens"] = cell(PASS, "disformal light metric")
        C0["T0.G0"] = cell(PASS, "static limit from the action (AQUAL, spherical exact)"); C0["T0.owner"] = cell(PASS, "no particle")
    elif c == "W":
        healthy = p["A"] <= 1
        C0["T0.ghost"] = cell(PASS if healthy else FAIL, "computed: residue of the massive spin-2 pole Z1 = 1 - A", num=1 - p["A"])
        C0["T0.speed"] = cell(PASS, "computed: poles at real mass, k^2 + m^2 dispersion")
        key = f"ss_A{p['A']}_l{p['l']}"
        if key in WA: C0["T0.cT"] = cell(PASS if WA[key]["gw_dv"] < 3e-15 else FAIL, "computed (weyl_audit)", num=WA[key]["gw_dv"]); C0["T0.ppn"] = cell(PASS if WA[key]["gamma_m1"] < 2.3e-5 else FAIL, "computed (weyl_audit)", num=WA[key]["gamma_m1"])
        else:
            L_ = p["l"] * KPC_M; dv = 0.5 * (C_SI / (2 * math.pi * 100 * L_)) ** 2; H2 = p["A"] + (1 - p["A"]) * math.exp(-AU / L_)
            gm1 = abs((2 / 3 * H2 + 1 / 3) / (4 / 3 * H2 - 1 / 3) - 1)
            C0["T0.cT"] = cell(PASS if dv < 3e-15 else FAIL, "computed", num=dv); C0["T0.ppn"] = cell(PASS if gm1 < 2.3e-5 else FAIL, "computed", num=gm1)
        C0["T0.lens"] = cell(PASS, "single metric"); C0["T0.G0"] = cell(PASS, "linear static limit from the action"); C0["T0.owner"] = cell(PASS, "no particle")
    elif c == "TF":
        for g_ in GATES0: C0[g_] = cell(NE, "not compiled here")
        C0["T0.ghost"] = cell(FAIL, "rule: ARA3 RESULT.md:21 (healthy members fail G1, the rest fail G8 at f_G >= 0.96755)")
    elif c == "FB":
        for g_ in ("T0.ghost", "T0.speed", "T0.cT", "T0.ppn", "T0.lens"): C0[g_] = cell(PASS, "carried: record G8a/G8 (decision)/G4/G3/G5 (LEDGER)")
        C0["T0.G0"] = cell(FAIL, "rule: record G0 FAILS (LEDGER.md:28-33)"); C0["T0.owner"] = cell(PASS, "no particle")
    if c == "LF":
        pass
    # ---------------- Tier 1
    if c in ("N", "W"): C1["T1.cold"] = cell(FAIL, "computed: no pressureless component (W: FLRW Weyl = 0, weyl_audit)", num=0.0, ratio=0.0)
    elif c in ("K", "KD"): C1["T1.cold"] = cell(FAIL, f"computed: deep-regime background w = {wK}", num=float(wK))
    elif c == "TF": C1["T1.cold"] = cell(NE, "not compiled")
    else: C1["T1.cold"] = cell(PASS, "by construction: amount set to the fitted share (as G14 PASSES TRIVIALLY)")
    if c in ("F", "LF"):
        t = t1_fermion(p["xi"]); C1["T1.jeans"] = cell(t["jeans"], "computed: thermal sigma, PA2 lamJ", num=t["jeans_ratio"] * L.JLINE, ratio=t["jeans_ratio"])
        C1["T1.neff"] = cell(t["neff"], "computed: xi^4", num=t["dneff"], ratio=t["dneff"] / 0.3)
    elif c == "S":
        lj = max(L.lamJ(z, p["cL"] * C_SI / 1e3) for z in (10, 1089)); C1["T1.jeans"] = cell(PASS if lj <= L.JLINE else FAIL, "computed: lamJ with c_s = c_L", num=lj, ratio=lj / L.JLINE)
        C1["T1.neff"] = cell(NE, "D2.2: production not compiled")
    elif c in ("D", "DS", "DB"):
        C1["T1.jeans"] = cell(NE, "D2.2: declared coldness is not a computation"); C1["T1.neff"] = cell(NE, "D2.2")
    elif c == "FB":
        C1["T1.jeans"] = cell(PASS, "carried: G14 (record, by construction)"); C1["T1.neff"] = cell(PASS, "carried: no extra radiation in form B (G14)")
        C1["T1.cold"] = cell(PASS, "carried: G14 PASSES TRIVIALLY")
    else:
        C1.setdefault("T1.jeans", cell(NE, "no compiler")); C1.setdefault("T1.neff", cell(NE, "no compiler") if c != "N" else cell(PASS, "computed: no extra species"))
    if c in ("N",): C1["T1.jeans"] = cell(NE, "no cold component to grade"); C1["T1.neff"] = cell(PASS, "computed: no extra species")
    if c in ("K", "KD", "W"): C1["T1.jeans"] = cell(NE, "no cold component"); C1["T1.neff"] = cell(PASS, "computed: no extra relativistic species")
    # ---------------- Tier 2 (training half)
    for g_ in ("T2.LSB", "T2.KiDS", "T2.WB"): C2[g_] = cell(NE, "no compiler in this lane")
    if c == "FB": C2["T2.KiDS"] = cell(FAIL, "rule: record G11a FAILS (LEDGER.md:70-71)")
    C2["T2.dSph"] = cell(NE, "law base needed (CRITERIA 2)")
    if c in ("N", "K", "KD", "FB"):
        n = None if c == "N" else (1 if c == "FB" else p["n"]); s = 1.0 if c in ("N", "FB") else p["s"]
        sp_ = sparc_plain(f, n, s, names=names_sparc, withT=(c == "FB"))
        C2["T2.SPARC"] = cell(PASS if sp_["gate"] else FAIL, "computed: algebraic compiler", num=(sp_["rms"], sp_["U"]), ratio=sp_["rms"] / LINE)
        h = hot_ns(f, 0.0, "newton" if c == "N" else "law", n, s, names=names_hot)
        C2["T2.EL"] = cell(PASS if h["EL"] else FAIL, "computed", num=h["EL_mean"], ratio=abs(h["EL_mean"]) / 0.15)
        C2["T2.XCOP"] = cell(PASS if h["XCOP"] else FAIL, "computed", num=(h["X_mean"], h["X_rms"]), ratio=max(abs(h["X_mean"]) / 0.05, h["X_rms"] / 0.10))
        C2["T2.GR"] = cell(PASS if h["GR"] else FAIL, "computed", num=(h["GR_lo"], h["GR_hi"]))
        if c == "FB": C2["T2.XCOP"] = cell(NE, "form B's clusters need rule 6 + the cold component: not compiled"); C2["T2.GR"] = cell(NE, "as X-COP")
        if c == "N": C2["T2.SS"] = cell(PASS, "computed: GR, tail 0")
        elif c == "FB": C2["T2.SS"] = cell(PASS, "carried: G1/G3 (LEDGER)")
        else:
            ss = ss_tail(f, n, s); C2["T2.SS"] = cell(PASS if ss["pass"] else FAIL, "computed: no external field", num=(ss["Mars"], ss["Saturn"]), ratio=max(ss["Mars"] / 1.4e-15, ss["Saturn"] / 7e-15))
    elif c in ("F", "LF"):
        m = MAB / p["xi"] ** 3; base = "law" if c == "LF" else "newton"; n_ = p.get("n", 1) if c == "LF" else None; s_ = p.get("s", 1.0)
        lb, ub = sparc_bound(f, n_, s_, m, names=names_sparc, withT=(c == "LF" and n_ == 1 and s_ == 1.0))
        w_ = FAIL if lb["rms"] > LINE else (PASS if (ub["rms"] <= LINE and 0.5 <= ub["U"] <= 0.8) else NE)
        C2["T2.SPARC"] = cell(w_, "computed: capacity interval (D2.3)", num=(lb["rms"], ub["rms"]), ratio=lb["rms"] / LINE)
        h = hot_ns(f, m, base, n_, s_, names=names_hot)
        for g_, k_ in (("T2.EL", "EL"), ("T2.XCOP", "XCOP"), ("T2.GR", "GR")):
            C2[g_] = cell(NE if h[k_] else FAIL, "computed: best profile under the ceiling (FAIL trusted; pass = CAPACITY ALLOWS)", num=h.get(k_ + "_mean", None))
        if c == "LF" and n_ == 1 and s_ == 1.0:
            dsh = P5.dsph_shift(f, m)[0]; C2["T2.dSph"] = cell(PASS if dsh <= 0.05 else NE, "computed: filled medium is the most shift (pass trusted, excess = capacity)", num=dsh)
        C2["T2.SS"] = cell(PASS, "computed: law tail as form B's screen (carried) / GR" if c == "LF" else "computed: GR")
    else:
        for g_ in ("T2.SPARC", "T2.EL", "T2.XCOP", "T2.GR"): C2[g_] = cell(NE, "no forward halo / disc compiler")
        C2["T2.SS"] = cell(PASS, "computed: GR (W: weyl_audit tail <= 4.7e-20)") if c in ("D", "DS", "DB", "S", "W") else cell(NE, "not compiled")
    # trust overlay
    for C in (C0, C1, C2):
        for g_, v in C.items():
            if g_ in TRUST and not TRUST[g_] and v["word"] in (PASS, FAIL) and "rule" not in v["how"] and "carried" not in v["how"]: v["word"] = NT
    return C0, C1, C2
def tier_status(C0, C1, C2):
    st = []; worst = None
    for t_, C in enumerate((C0, C1, C2)):
        ws = [v["word"] for v in C.values()]
        st.append("FAIL" if FAIL in ws else ("BLOCKED" if (NE in ws or NT in ws) else "PASS"))
    for t_, C, G_ in ((0, C0, GATES0), (1, C1, GATES1), (2, C2, GATES2)):
        for g_ in G_:
            if g_ in C and C[g_]["word"] == FAIL: worst = worst or g_
    cleared = 0
    for s_ in st:
        if s_ == "PASS": cleared += 1
        else: break
    return st, cleared, worst
def twins_tier(gn, f, tier, names_sparc, names_hot):
    """rule 6 twins at Tier 1/2: drop the key operator, flip its sign, move its scale by 2."""
    c, p = gn["cls"], dict(gn["p"]); out = {}
    if tier == 1:
        out["drop"] = FAIL                                                        # no cold component -> T1.cold 0 (as N)
        out["sign"] = FAIL                                                        # negative density -> share < 0
        if c in ("F", "LF"):
            m2 = 2 * MAB / p["xi"] ** 3                                           # scale x2 at fixed xi: omega x2, still cold
            lj = max(L.lamJ(z, P5.sig_thermal_kms(m2, z, p["xi"])) for z in (10, 1089))
            out["scale"] = PASS if (lj <= L.JLINE and p["xi"] ** 4 <= 0.3) else FAIL
        elif c == "S": out["scale"] = PASS if max(L.lamJ(z, 2 * p["cL"] * C_SI / 1e3) for z in (10, 1089)) <= L.JLINE else FAIL
        else: out["scale"] = PASS
    return out

# =========================================================== search (training half), archive, frontier
GEN = genomes(); P(f"grammar: {len(GEN)} genomes per footing (budget 3000)")
ARCH = {}; SUMMARY = {}
for f in FEET:
    rows = []; nev = 0
    for gn in GEN:
        C0, C1, C2 = evaluate(gn, f, GALS_T, HOTN_T); nev += 1
        st, cleared, worst = tier_status(C0, C1, C2)
        tw = None; withdrawn = False
        if cleared >= 2 and st[1] == "PASS":
            tw = twins_tier(gn, f, 1, GALS_T, HOTN_T); assert set(tw) == {"drop", "sign", "scale"}, "trap 4: every twin must run"
            if PASS in tw.values(): withdrawn = True; cleared = 1
        if cleared >= 3:
            P(f"STOP (rule F): genome {gn} clears Tier 2 on the training half"); RES["STOP"] = gn
        nf_rule = sum(1 for C in (C0, C1, C2) for v in C.values() if v["word"] == FAIL and ("rule" in v["how"] or "carried" in v["how"]))
        nf_comp = sum(1 for C in (C0, C1, C2) for v in C.values() if v["word"] == FAIL and not ("rule" in v["how"] or "carried" in v["how"]))
        nne = sum(1 for C in (C0, C1, C2) for v in C.values() if v["word"] in (NE, NT))
        rows.append(dict(g=gn, C0=C0, C1=C1, C2=C2, st=st, cleared=cleared, worst=worst, twins=tw, withdrawn=withdrawn, nf_rule=nf_rule, nf_comp=nf_comp, nne=nne))
    RES[f]["rows"] = rows
    # archive
    A = {}
    for r_ in rows:
        key = f"{r_['g']['cls']}|{r_['g']['nconst']}|{r_['worst']}"
        wr = 0.0
        if r_["worst"]:
            for C in (r_["C0"], r_["C1"], r_["C2"]):
                if r_["worst"] in C and C[r_["worst"]]["ratio"] is not None:
                    try: wr = float(C[r_["worst"]]["ratio"])
                    except TypeError: wr = 0.0
        sk = (-r_["cleared"], r_["nf_rule"] + r_["nf_comp"], r_["g"]["nconst"], wr)
        if key not in A or sk < A[key][0]: A[key] = (sk, r_["g"])
    ARCH[f] = {k: dict(order=v[0], genome=v[1]) for k, v in A.items()}
    # kill counts
    kills_rule = {}; kills_comp = {}
    for r_ in rows:
        for C in (r_["C0"], r_["C1"], r_["C2"]):
            for g_, v in C.items():
                if v["word"] == FAIL:
                    d_ = kills_rule if ("rule" in v["how"] or "carried" in v["how"]) else kills_comp; d_[g_] = d_.get(g_, 0) + 1
    gen_killed_rule_only = sum(1 for r_ in rows if r_["nf_rule"] > 0 and r_["nf_comp"] == 0)
    gen_killed_comp = sum(1 for r_ in rows if r_["nf_comp"] > 0)
    nofail = [r_ for r_ in rows if r_["nf_rule"] + r_["nf_comp"] == 0]
    ne_cells = sum(r_["nne"] for r_ in rows)
    word = "NO GENOME IN THIS GRAMMAR CLEARS TIER 2 (frontier mapped)" if not nofail else "NOT DECIDED (compilers missing or graders not trusted)"
    if "STOP" in RES: word = "STOP"
    SUMMARY[f] = dict(evals=nev, word=word, kills_rule=kills_rule, kills_comp=kills_comp, genomes_killed_by_rule_only=gen_killed_rule_only,
                      genomes_killed_by_computation=gen_killed_comp, genomes_without_fail=[(r_["g"]["cls"], r_["g"]["p"]) for r_ in nofail],
                      ne_cells=ne_cells, withdrawn=[(r_["g"]["cls"], r_["g"]["p"]) for r_ in rows if r_["withdrawn"]])
    P(f"===== [{f}] search: {nev} genomes; word: {word}")
    P(f"  genomes with a FAIL by computation {gen_killed_comp}; by rule only {gen_killed_rule_only}; without any FAIL {len(nofail)}; NOT EVALUABLE / NOT TRUSTED cells {ne_cells}")
    P(f"  kills by computation per gate {kills_comp}; by rule / carried per gate {kills_rule}")
    P(f"  Tier 1 passes withdrawn by twins: {SUMMARY[f]['withdrawn']}")
    for r_ in nofail:
        blk = [g_ for C in (r_["C0"], r_["C1"], r_["C2"]) for g_, v in C.items() if v["word"] in (NE, NT)]
        P(f"  no FAIL: {r_['g']['cls']} {r_['g']['p']}: tiers {r_['st']}, blocked by {blk}")
    P(f"  archive cells {len(ARCH[f])}")
    # frontier among K (computed gates) and F/LF
    K = [r_ for r_ in rows if r_["g"]["cls"] == "K"]
    def num(r_, g_, i=0):
        v = r_["C2"][g_]["num"]; return v[i] if isinstance(v, (tuple, list)) else v
    bS = min(K, key=lambda r_: num(r_, "T2.SPARC")); bE = min(K, key=lambda r_: abs(num(r_, "T2.EL"))); bX = min(K, key=lambda r_: num(r_, "T2.XCOP", 1))
    bSS = min(K, key=lambda r_: max(num(r_, "T2.SS", 0) / 1.4e-15, num(r_, "T2.SS", 1) / 7e-15))
    fr = {}
    for lab, r_ in (("best SPARC", bS), ("best ellipticals", bE), ("best X-COP", bX), ("best Solar System", bSS)):
        fr[lab] = dict(genome=r_["g"]["p"], SPARC=num(r_, "T2.SPARC"), U=num(r_, "T2.SPARC", 1), EL=num(r_, "T2.EL"), X_mean=num(r_, "T2.XCOP", 0), X_rms=num(r_, "T2.XCOP", 1),
                       GR=r_["C2"]["T2.GR"]["num"], SS_Mars=num(r_, "T2.SS", 0), words={g_: r_["C2"][g_]["word"] for g_ in ("T2.SPARC", "T2.EL", "T2.XCOP", "T2.GR", "T2.SS")})
        P(f"  frontier K {lab}: n {r_['g']['p']['n']} s {r_['g']['p']['s']:.3f}: SPARC {fr[lab]['SPARC']:.4f} (U {fr[lab]['U']:.2f}), ellipticals {fr[lab]['EL']:+.3f}, "
          f"X-COP {fr[lab]['X_mean']:+.3f}/{fr[lab]['X_rms']:.3f}, groups {tuple(round(v, 3) for v in fr[lab]['GR'])}, Mars tail {fr[lab]['SS_Mars']:.1e}; words {fr[lab]['words']}")
    SPok = [r_ for r_ in K if r_["C2"]["T2.SPARC"]["word"] == PASS]
    both = [r_ for r_ in SPok if r_["C2"]["T2.EL"]["word"] == PASS]; ssok = [r_ for r_ in SPok if r_["C2"]["T2.SS"]["word"] == PASS]
    P(f"  K grid: SPARC passes at {len(SPok)} of {len(K)}; of those ellipticals also pass at {len(both)}, Solar-System tail at {len(ssok)}; "
      f"X-COP passes anywhere: {any(r_['C2']['T2.XCOP']['word']==PASS for r_ in K)}")
    if SPok:
        P("  K SPARC-passing points: " + "; ".join(f"n {r_['g']['p']['n']} s {r_['g']['p']['s']:.2f} rms {num(r_,'T2.SPARC'):.4f} EL {num(r_,'T2.EL'):+.3f} Mars {num(r_,'T2.SS',0):.1e}" for r_ in SPok))
    FF = [r_ for r_ in rows if r_["g"]["cls"] == "F"]
    for r_ in FF:
        P(f"  F xi {r_['g']['p']['xi']}: m {MAB / r_['g']['p']['xi']**3:.4g} eV; T1 jeans x {r_['C1']['T1.jeans']['ratio']:.3g}, Delta N_eff {r_['C1']['T1.neff']['num']:.3g}; "
          f"SPARC capacity lb/ub {tuple(round(v, 4) for v in r_['C2']['T2.SPARC']['num'])} -> {r_['C2']['T2.SPARC']['word']}; EL/XCOP/GR {[r_['C2'][g_]['word'] for g_ in ('T2.EL','T2.XCOP','T2.GR')]}")
    RES[f]["frontier_K"] = fr
    # LF at n 1 s 1 for the xi grid (CRITERIA 6), computed beside the archive
    LFr = []
    for xi in (1.0, 0.74, 0.5, 0.345, 0.2):
        gn = dict(cls="LF", nconst=3, p=dict(n=1, s=1.0, xi=xi))
        C0 = {g_: cell(PASS, "carried: form B's law sector (LEDGER G8a/G4/G3/G5)") for g_ in ("T0.ghost", "T0.speed", "T0.cT", "T0.ppn", "T0.lens")}
        C0["T0.G0"] = cell(NE, "the record never graded whether law + medium needs rules 5 / 6"); C0["T0.owner"] = cell(PASS, "PA5 P7 MEETS THE CONDITION")
        _, C1, C2 = evaluate(dict(cls="F", nconst=2, p=dict(xi=xi)), f, GALS_T, HOTN_T)
        lb, ub = sparc_bound(f, 1, 1.0, MAB / xi ** 3, names=GALS_T, withT=True)
        C2["T2.SPARC"] = cell(FAIL if lb["rms"] > LINE else (PASS if (ub["rms"] <= LINE and 0.5 <= ub["U"] <= 0.8) else NE), "computed: capacity interval", num=(lb["rms"], ub["rms"]))
        h = hot_ns(f, MAB / xi ** 3, "law", 1, 1.0, names=HOTN_T)
        for g_, k_ in (("T2.EL", "EL"), ("T2.XCOP", "XCOP"), ("T2.GR", "GR")): C2[g_] = cell(NE if h[k_] else FAIL, "capacity", num=h.get(k_ + "_mean"))
        dsh = P5.dsph_shift(f, MAB / xi ** 3)[0]; C2["T2.dSph"] = cell(PASS if dsh <= 0.05 else NE, "filled medium = most shift", num=dsh)
        C2["T2.SS"] = cell(PASS, "carried: form B screen (G1/G3)")
        st, cleared, worst = tier_status(C0, C1, C2)
        nfail = sum(1 for C in (C0, C1, C2) for v in C.values() if v["word"] == FAIL)
        LFr.append(dict(xi=xi, m=MAB / xi ** 3, st=st, worst=worst, nfail=nfail, C1={k: v["word"] for k, v in C1.items()}, C2={k: (v["word"], v["num"]) for k, v in C2.items()}))
        P(f"  LF n 1 s 1 xi {xi}: m {MAB/xi**3:.4g} eV tiers {st}; T1 {LFr[-1]['C1']}; SPARC lb/ub {tuple(round(v,4) for v in C2['T2.SPARC']['num'])} {C2['T2.SPARC']['word']}; "
          f"EL {C2['T2.EL']['word']} XCOP {C2['T2.XCOP']['word']} GR {C2['T2.GR']['word']} dSph {dsh:.3g} {C2['T2.dSph']['word']}")
    RES[f]["LF"] = LFr
    SUMMARY[f]["LF_without_fail"] = [r_["xi"] for r_ in LFr if r_["nfail"] == 0]
    if SUMMARY[f]["LF_without_fail"] and SUMMARY[f]["word"].startswith("NO GENOME"): SUMMARY[f]["word"] = "NOT DECIDED (compilers missing or graders not trusted)"
w = {f: SUMMARY[f]["word"] for f in FEET}
LANE = w["canonical"] if w["canonical"] == w["alt"] else "NOT DECIDED (FOOTINGS DIFFER)"
P(f"LANE WORD: {LANE} (canonical: {w['canonical']}; alt: {w['alt']})")
RES["summary"] = SUMMARY; RES["archive"] = ARCH; RES["lane_word"] = LANE; RES["wall_s"] = time.time() - T0W
P(f"wall clock {time.time()-T0W:.0f} s")
def ser(o):
    if isinstance(o, (np.bool_,)): return bool(o)
    if hasattr(o, "item"): return o.item()
    return str(o)
json.dump(RES, open(os.path.join(HERE, "pa6_cascade.json"), "w"), indent=1, default=ser)
open(os.path.join(HERE, "pa6_cascade.out"), "w").write("\n".join(OUT) + "\n")
