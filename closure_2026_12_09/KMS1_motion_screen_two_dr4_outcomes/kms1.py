"""KMS1: a MOTION screen (the phantom charge relaxes along the khronon clock: tau u.dQ + Q = Q_law), graded on the
seventeen gates under BOTH DR4 outcomes (B registered, N Newtonian), per footing, never pooled.
Criteria: FROZEN_CRITERIA.md (committed alone first). Graders reused read-only from MUT1's mut1_core.py.
Run:  OMP_NUM_THREADS=1 nice -n 15 python3 -B kms1.py [--mutate]
kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.  No network."""
import os, sys, json, math, copy, time, hashlib
import numpy as np
import sympy as sp

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(REPO, "closure_2026_12_09/MUT1_lagrangian_mutation_search"))
import mut1_core as M
MUT = "--mutate" in sys.argv
TAG = "_MUTATE" if MUT else ""
P = M.P
G, MSUN, AU, PC, KPC = M.G, M.MSUN, M.AU, M.PC, M.KPC
C_LIGHT = 2.99792458e8; YR = 3.15576e7; KMS = 1e3
FOOT = M.FOOT; A0 = M.A0; ROWS = M.ROWS
SIGB = {"canonical": 0.0629, "alt": 0.0572}                 # G15 row, DR4 outcome map c0fc9548db
RAW2 = {"canonical": (1.0683, 0.0339), "alt": (1.0757, 0.0333)}
CK = {"TK0": {"canonical": 0.834, "alt": 0.895}, "TK9": {"canonical": 4.9e-5, "alt": 5.3e-5}}   # km/s (KFR1 / MVS2)
TAUS = ["TH", "TC", "TL", "TD", "TK0", "TK9"]
V_SUN, V_WB, V_P4, V_GAL_FC = 229.8, 229.8, (50.0, 150.0), 627.0
R_SUN = 6.957e8

# ======================================================================== the motion key, plugged into MUT1's screen
BODY = {"v": 0.0}                    # the velocity (km/s) of the body the current grader evaluates
def tau_of(tid, Mb, a0):
    Mb = np.asarray(Mb, float)
    if tid == "TH": return C_LIGHT / (5.79 * a0) * np.ones_like(Mb)
    if tid == "TC": return C_LIGHT / a0 * np.ones_like(Mb)
    if tid == "TL": return np.sqrt(G * Mb * MSUN / a0) / C_LIGHT
    if tid == "TD": return (G * Mb * MSUN / a0 ** 3) ** 0.25
    if tid == "INF": return 1e300 * np.ones_like(Mb)
    raise ValueError(tid)
_key_x0, _h0 = M.key_x, M.h_shape
def key_x(f, ctx, a0):
    if f["key"] != "Mv": return _key_x0(f, ctx, a0)
    v = BODY["v"] * KMS; r = np.asarray(ctx["r"], float); Mb = np.asarray(ctx["M"], float)
    shape = np.broadcast(r, Mb).shape
    if v <= 0.0: return np.full(shape, np.inf)
    if f["tau"] in ("TK0", "TK9"):
        return np.full(shape, CK[f["tau"]][f["foot"]] * KMS / v)
    L = v * tau_of(f["tau"], Mb, a0) * f.get("twopi", 1.0)
    with np.errstate(all="ignore"): return r / L
def h_shape(shape, x, f):
    if shape in ("din", "dmod"):
        x = np.asarray(x, float)
        with np.errstate(all="ignore"):
            q = np.where(np.isinf(x), 0.0, 1.0 / np.maximum(x, 1e-300) ** 2)
            return 1.0 / (1.0 + q) if shape == "din" else 1.0 / np.sqrt(1.0 + q)
    return _h0(shape, x, f)
M.key_x = key_x; M.h_shape = h_shape

def mfac(tau, foot, shape="din", twopi=1.0): return dict(key="Mv", shape=shape, tau=tau, foot=foot, twopi=twopi)
STEP25 = M.factor("B", "step", L=25 * PC)
def scr_of(tau, comb, foot, shape="din", twopi=1.0):
    fs = [mfac(tau, foot, shape, twopi)] + ([dict(STEP25)] if comb == "P" else [])
    return M.single(*fs)
M_ERF = M.switch(1e-10, [M.factor("B", "erf", L=11.74e3 * AU, w=1.23)], [M.factor("B", "step", L=49.99 * PC)])

# ======================================================================== graders
def sun(scr, foot, a0m=None, v=V_SUN):
    BODY["v"] = v; return M.sun_grade(scr, foot, a0m)

def pooled(scr, foot, a0x, v=V_WB):
    """Pooled gamma on S4 and EXT (MUT1's pool, fitted for every member)."""
    BODY["v"] = v; A = M.harness("arm"); a0 = A.A0[foot]; out = {}
    SPS = {(tag, k_): np.round(M.pair_S(scr, pop, foot, a0x), 12) for tag, pops in ((0, A.SAVED[foot]), (1, A.EXT)) for k_, pop in enumerate(pops)}
    key = (foot, hashlib.sha256(b"".join(SPS[k].tobytes() for k in sorted(SPS))).hexdigest())
    if key in _POOL: return dict(_POOL[key])
    for tag, pops in ((0, A.SAVED[foot]), (1, A.EXT)):
        vals = []
        for k_, pop in enumerate(pops):
            Sp = SPS[(tag, k_)]
            gam = 1.0 + Sp * (A.SPQ[foot].gamma_avg((pop["g_true"] / a0) ** -0.5) - 1.0)
            vv = A.vt_custom(pop, np.sqrt(np.maximum(gam, 0.0)))
            vals.append(A.fit(foot, vv, pop, np.random.default_rng([20261208, 0 if foot == "canonical" else 1, k_, tag])))
        out["S4" if tag == 0 else "EXT"] = float(np.mean(vals))
    _POOL[key] = dict(out); return out
_POOL = {}   # memo: identical per-pair S (rounded 1e-12) on every population gives the identical deterministic fit

def g2_both(scr, foot, a0x, v=V_WB):
    BODY["v"] = v; B = M.harness("bins")
    S = M.pair_S(scr, B.pop, foot, a0x, TAU=B.TAU0); gb = B.gate_s(S, foot)
    pl = pooled(scr, foot, a0x, v)
    wB = "PASSES" if (gb["chi2"] <= 14.067 and M.band_dist(pl["S4"], foot) <= 1 and M.band_dist(pl["EXT"], foot) <= 1) else "FAILS"
    lim = 2 * SIGB[foot]
    wN = "PASSES" if (abs(pl["S4"] - 1) <= lim and abs(pl["EXT"] - 1) <= lim) else "FAILS"
    return dict(chi2=float(gb["chi2"]), S4=pl["S4"], EXT=pl["EXT"], Smax_pairs=float(np.max(S)), B=wB, N=wN)

def pal4_both(scr, foot, a0x):
    vals = []
    for v in V_P4:
        BODY["v"] = v; vals.append(M.pal4(scr, foot, a0x))
    return max(vals), vals

def alpha_eff(su, scr, foot, a0x, v=V_SUN):
    w2 = (v * KMS / C_LIGHT) ** 2; gE = G * MSUN / AU ** 2
    a1 = su["planets"]["Earth"] * M.PLAN["Earth"][1] / (gE * w2)
    BODY["v"] = v; r = np.array([R_SUN]); ctx = dict(r=r, M=1.0, T=2 * G * MSUN / r ** 3 + M.T_HOST, g=G * MSUN / r ** 2, rho=0 * r)
    S = float(M.S_member(scr, ctx, a0x, M.GE_SUN)[0]); gs = G * MSUN / R_SUN ** 2
    a2 = S * (float(M.nu_law(gs / A0[foot])) - 1.0) / w2
    return a1, a2

def g10a_word(lens_pc, foot):
    L = lens_pc * PC
    if L > M.LMAX * (1 + 1e-9): return "NOT GRADED"
    return M.CW[foot][M.label_down(L)]["G10a"]

def card(tau, comb, foot, a0m=None, shape="din", twopi=1.0, v_wb=V_WB, scr=None):
    a0x = A0[foot] if a0m is None else a0m
    if scr is None: scr = scr_of(tau, comb, foot, shape, twopi)
    r = {}; num = {}; carried = ["G4 (tensor sector form B's)", "G5 (V3W)", "G14 (share, CJ1)", "G9 PPN alpha = 0 (X15)"]
    r["G0"] = "FAILS"                                                   # G0a NOT GRADED (dissipative), G0b FAILS
    su = sun(scr, foot, a0m); num["G1_park"] = su["park"]; num["planets"] = su["planets"]; num["ppn"] = su["ppn"]
    r["G1"] = "PASSES" if su["park"] <= 1.0 else "FAILS"
    r["G3"] = "PASSES" if (su["worst_planet"] <= 1.0 and su["ppn"] <= 2.3e-5) else "FAILS"
    g2 = g2_both(scr, foot, a0x, v_wb); num["G2"] = g2
    r["G4"] = "PASSES"; r["G5"] = "PASSES"
    p4, p4v = pal4_both(scr, foot, a0x); num["pal4_maxS"] = p4; num["pal4_at_50_150"] = p4v
    r["G6"] = "PASSES" if p4 <= 0.02 else "FAILS"
    r["G7"] = "PASSES"
    ok, msg = M.bkey_kinetic_ok([f for f in M.all_factors(scr)], a0x); num["G8_kinetic"] = msg
    r["G8"] = "PASSES" if (ok and RELAX_DECAYS) else "FAILS"
    a1, a2 = alpha_eff(su, scr, foot, a0x); num["alpha1_eff"] = a1; num["alpha2_eff"] = a2
    r["G9"] = "PASSES" if (a1 <= 4e-5 and a2 <= 2e-9) else "FAILS"
    BODY["v"] = 0.0
    lsp = max(M.r99(scr, Mg, ge, a0x) for Mg in (1e7, 1e8, 1e9, 1e10, 1e11) for ge in M.GE[foot]["SP"]) / PC
    num["SPARC_length_pc_FG"] = lsp; g10a = g10a_word(lsp, foot); num["G10a_FG"] = g10a
    r["G10"] = M.worst([g10a, "FAILS"])
    r["G11"] = "FAILS"
    num["MW_source_length_pc"] = M.r99(scr, 6e10, 0.0, a0x) / PC
    r["G12"] = "PASSES" if num["MW_source_length_pc"] * PC <= M.LMAX * (1 + 1e-9) else "NOT GRADED"
    r["G13"] = "FAILS"; r["G14"] = "PASSES"; r["G15"] = "NOT DECIDED"
    r["G16"] = "NOT DECIDED" if r["G12"] == "PASSES" else "NOT GRADED"
    # FC beside (information)
    BODY["v"] = V_GAL_FC
    lfc = max(M.r99(scr, Mg, ge, a0x) for Mg in (1e7, 1e8, 1e9, 1e10, 1e11) for ge in M.GE[foot]["SP"]) / PC
    num["SPARC_length_pc_FC"] = lfc; num["G10a_FC"] = g10a_word(lfc, foot)
    suc = sun(scr, foot, a0m, v=369.0); num["FC_sun"] = dict(park=suc["park"], worst_planet=suc["worst_planet"])
    out = {}
    for oc in ("B", "N"):
        rr = dict(r); rr["G2"] = g2[oc]; row = tuple(rr[k] for k in ROWS)
        out[oc] = dict(row=dict(zip(ROWS, row)), tally=M.tally(row))
    return dict(tau=tau, comb=comb, foot=foot, out=out, num=num, carried=carried)

# ======================================================================== G8: relaxation symbol (sympy)
w_, t_, tt = sp.symbols("omega t tau", positive=True)
om = sp.symbols("w")
root = sp.solve(sp.Eq(1 - sp.I * om * tt, 0), om)[0]
Qt = sp.Function("Q")
sol = sp.dsolve(sp.Eq(tt * Qt(t_).diff(t_) + Qt(t_), 0), Qt(t_)).rhs
RELAX_DECAYS = bool(sp.simplify(root + sp.I / tt) == 0) and bool(sp.limit(sol.subs("C1", 1), t_, sp.oo) == 0)

RES = dict(mutate=MUT, checks={})
def check(name, ok, msg):
    M.check(name, ok, msg); RES["checks"][name] = dict(ok=bool(ok), msg=msg)

P(f"KMS1{TAG}: motion screen, two DR4 outcomes. kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing")
P(f"G8 relaxation symbol: root omega = {root}; free mode {sol}; decays for tau > 0: {RELAX_DECAYS}")

# ======================================================================== controls
P("\n== K3 MUT1 grader self-checks")
check("K3a", len(M.ASG1_SELFCHECK_FAILS) == 0, f"ASG1 slice self-check fails: {M.ASG1_SELFCHECK_FAILS}")
for f in FOOT:
    a4 = M.single(M.factor("Tf", "pow", Ts=10 ** (-203 / 8), m=0.7))
    c = M.g2_grade(a4, f, A0[f], full=False)["chi2"]; ref = {"canonical": 8.186896, "alt": 9.1168}[f]
    check(f"K3b_{f}", abs(c / ref - 1) <= 1e-4, f"TSS1 A4 bins chi2 {c:.6f} (ref {ref})")

P("\n== K0 form B's card (MUT1 evaluate) and form B under both outcomes")
FB = {}
for f in FOOT:
    fb = M.evaluate(M.FORM_B, f)
    check(f"K0a_{f}", fb["stage"] == "card" and fb["row"] == M.FRZ_ROW, f"form B {fb.get('tally')} = FRZ1 row")
    g2 = g2_both(M.FORM_B["scr"], f, A0[f])
    rowB = dict(fb["row"]); rowN = dict(fb["row"]); rowB["G2"] = g2["B"]; rowN["G2"] = g2["N"]
    FB[f] = dict(B=M.tally(tuple(rowB[k] for k in ROWS)), N=M.tally(tuple(rowN[k] for k in ROWS)), G2=g2)
    check(f"K0b_{f}", g2["B"] == fb["row"]["G2"], f"form B G2 (B) {g2['B']} = record {fb['row']['G2']}; S4 {g2['S4']:.4f} EXT {g2['EXT']:.4f}")
    P(f"  [{f}] form B: (B) {FB[f]['B']}  (N) {FB[f]['N']}  (G2 N: |S4-1| {abs(g2['S4']-1):.4f}, |EXT-1| {abs(g2['EXT']-1):.4f}, line {2*SIGB[f]:.4f})")

P("\n== K1 HHG1 / MVS1 MOVING numbers, and the tau -> infinity limit")
mvs1 = open(os.path.join(REPO, "closure_2026_12_04/MVS1_moving_sources_at_p9/RESULT.md")).read()
hhg1 = open(os.path.join(REPO, "closure_2026_12_08/HHG1_hedgehog_g2_g3_squeeze/RESULT.md")).read()
k1rec = ("gamma_v - 1 = 4.9e-8 / 5.7e-8" in mvs1) and ("**4.9e-8 / 5.7e-8**" in hhg1) and ("The Mars anomaly is 0 at linear order" in hhg1)
for f in FOOT:
    sinf = M.single(mfac("INF", f)); B = M.harness("bins"); BODY["v"] = V_WB
    Sp = float(np.max(M.pair_S(sinf, B.pop, f, A0[f], TAU=B.TAU0)))
    BODY["v"] = V_SUN; rM = np.array([1.524 * AU]); Sm = float(M.S_member(sinf, dict(r=rM, M=1.0, T=0 * rM, g=0 * rM, rho=0 * rM), A0[f], M.GE_SUN)[0])
    check(f"K1_{f}", k1rec and Sp <= 1e-12 and Sm <= 1e-12, f"record strings found {k1rec}; tau -> inf: max S at DR4 pairs {Sp:.1e}, at Mars {Sm:.1e} (<= 1e-12)")

P("\n== K2 a static source (v = 0) recovers the unscreened law exactly")
for f in FOOT:
    s0 = scr_of("TD", "R", f); BODY["v"] = 0.0
    rr = np.geomspace(1e-3 * AU, 1e6 * PC, 500)
    S0 = M.S_member(s0, M.class_ctx(1.0, rr), A0[f], 0.0)
    a = sun(s0, f, v=0.0); b = M.sun_grade(None, f)
    dq = abs(a["Q2"] / b["Q2"] - 1); dp = max(abs(a["planets"][k] / b["planets"][k] - 1) for k in a["planets"])
    check(f"K2_{f}", bool(np.all(S0 == 1.0)) and dq <= 1e-12 and dp <= 1e-12, f"S = 1 at all {rr.size} radii: {bool(np.all(S0 == 1.0))}; Q2 rel {dq:.1e}; planets rel {dp:.1e}")

# ======================================================================== the graded members
P("\n== members (frame FG), per footing; rows under (B) and (N)")
CARDS = {f: [] for f in FOOT}
a0mul = 10.0 if MUT else 1.0
for f in FOOT:
    for tau in TAUS:
        for comb in ("R", "P"):
            c = card(tau, comb, f, a0m=A0[f] * a0mul if MUT else None); CARDS[f].append(c)
            n = c["num"]; g2 = n["G2"]
            P(f"  [{f}] {comb}-{tau}: (B) {c['out']['B']['tally']}  (N) {c['out']['N']['tally']} | G1 {n['G1_park']:.3g} Park; "
              f"planets worst {max(n['planets'].values()):.3g}; bins chi2 {g2['chi2']:.2f}; S4 {g2['S4']:.4f} EXT {g2['EXT']:.4f} "
              f"(maxS pairs {g2['Smax_pairs']:.2e}); Pal4 maxS {n['pal4_maxS']:.3g} ({n['pal4_at_50_150'][0]:.3g} / {n['pal4_at_50_150'][1]:.3g}); "
              f"a1 {n['alpha1_eff']:.2e} a2 {n['alpha2_eff']:.2e}; G10a FG {n['G10a_FG']} (L {n['SPARC_length_pc_FG']:.3g} pc) FC {n['G10a_FC']} (L {n['SPARC_length_pc_FC']:.3g} pc)")
            P(f"      rows (N): {c['out']['N']['row']}")

# ======================================================================== words
def better(t, fb): return t[0] > fb[0] and t[1] <= fb[1]
WORDS = {}
for f in FOOT:
    WORDS[f] = {}
    for oc in ("B", "N"):
        fb = FB[f][oc]; ts = [(c["comb"] + "-" + c["tau"], c["out"][oc]["tally"]) for c in CARDS[f]]
        beat = [m for m, t in ts if better(t, fb)]; tie = [m for m, t in ts if t == fb]
        w = "BEATS FORM B" if beat else ("TIES" if tie else "NO MEMBER BEATS FORM B")
        best = max(ts, key=lambda x: (x[1][0], -x[1][1], -x[1][3]))
        WORDS[f][oc] = dict(word=w, form_B=fb, beats=beat, ties=tie, best=best)
        P(f"  WORD [{f}] outcome ({oc}): {w}; form B {fb}; best {best}; ties {tie}; beats {beat}")
    ex = []
    for c in CARDS[f]:
        rN = c["out"]["N"]["row"]
        if rN["G2"] == "PASSES":
            broke = [k for k in ("G1", "G3", "G6") if rN[k] != "PASSES"]
            if c["num"]["G10a_FG"] != M.CW[f][M.label_down(25 * PC)]["G10a"]: broke.append("G10a")
            ex.append((c["comb"] + "-" + c["tau"], broke))
    clean = [m for m, b in ex if not b]
    if clean: sw = "MOTION KEY EXPLAINS A NEWTONIAN DR4 WITHOUT BREAKING DWARFS"
    elif ex: sw = "EXPLAINS A NEWTONIAN DR4 BUT BREAKS " + ", ".join(sorted({k for _, b in ex for k in b}))
    else: sw = "DOES NOT EXPLAIN A NEWTONIAN DR4"
    WORDS[f]["separate"] = dict(word=sw, clean=clean, explainers=ex)
    P(f"  SEPARATE WORD [{f}]: {sw}; clean members {clean}")

# ======================================================================== beside (information)
P("\n== beside: MUT1's M_ERF member (field-switched erf) under both outcomes")
ERF = {}
for f in FOOT:
    BODY["v"] = 0.0
    e = M.evaluate(M.member(scr=M_ERF), f); g2 = g2_both(M_ERF, f, A0[f])
    rB = dict(e["row"]); rN = dict(e["row"]); rB["G2"] = g2["B"]; rN["G2"] = g2["N"]
    ERF[f] = dict(B=M.tally(tuple(rB[k] for k in ROWS)), N=M.tally(tuple(rN[k] for k in ROWS)), S4=g2["S4"], EXT=g2["EXT"], chi2=g2["chi2"])
    P(f"  [{f}] M_ERF: (B) {ERF[f]['B']} (N) {ERF[f]['N']}; S4 {g2['S4']:.4f} EXT {g2['EXT']:.4f} chi2 {g2['chi2']:.2f}")

P("\n== beside: D-mod shape and the x 2 pi map (G1, G2, G3, G6) for every R member")
VAR = {f: {} for f in FOOT}
if not MUT:
    for f in FOOT:
        for tau in TAUS:
            for lab, kw in (("dmod", dict(shape="dmod")), ("2pi", dict(twopi=2 * math.pi))):
                c = card(tau, "R", f, **kw); n = c["num"]
                VAR[f][f"R-{tau}-{lab}"] = dict(B=c["out"]["B"]["tally"], N=c["out"]["N"]["tally"], G1=n["G1_park"], planets=max(n["planets"].values()),
                                               S4=n["G2"]["S4"], EXT=n["G2"]["EXT"], pal4=n["pal4_maxS"])
                P(f"  [{f}] R-{tau} {lab}: (B) {c['out']['B']['tally']} (N) {c['out']['N']['tally']}; G1 {n['G1_park']:.3g}; planets {max(n['planets'].values()):.3g}; S4 {n['G2']['S4']:.4f}; Pal4 {n['pal4_maxS']:.3g}")

P("\n== beside: G2 velocity scan (FL is contradicted by E1; 180 / 280 km/s the disc spread), R-TD and R-TK0")
VSCAN = {f: {} for f in FOOT}
if not MUT:
    for f in FOOT:
        for tau in ("TD", "TK0"):
            for v in ((1.0, 3.0, 20.0, 180.0, 280.0) if tau == "TD" else (180.0, 280.0)):
                pl = pooled(scr_of(tau, "R", f), f, A0[f], v); VSCAN[f][f"{tau}@{v}"] = pl
                P(f"  [{f}] R-{tau} v {v:g} km/s: S4 {pl['S4']:.4f} EXT {pl['EXT']:.4f} (N line |g-1| <= {2*SIGB[f]:.4f})")

P("\n== beside: prediction, onset velocity v* = r / tau (M 1.5 Msun) and gamma - 1 scaling")
PRED = {}
for f in FOOT:
    PRED[f] = {}
    for tau in ("TH", "TC", "TL", "TD"):
        t = float(tau_of(tau, 1.5, A0[f]))
        PRED[f][tau] = {f"{k} kAU": k * 1e3 * AU / t / KMS for k in (2, 10, 20)}
        P(f"  [{f}] {tau}: tau {t / YR:.3g} yr; v* = {', '.join(f'{k}: {v:.3g} km/s' for k, v in PRED[f][tau].items())}; L_v at 229.8 km/s = {229.8e3 * t / PC:.4g} pc")
    for tau in ("TK0", "TK9"):
        S = 1 / (1 + (V_WB / CK[tau][f]) ** 2); PRED[f][tau] = dict(S_at_vc=S)
        P(f"  [{f}] {tau}: size-free S(v) = 1/(1 + (v/c_K)^2), c_K {CK[tau][f]:g} km/s; S at 229.8 km/s {S:.3g}")
    PRED[f]["LvTD_sun_over_Lstar"] = 229.8e3 * float(tau_of("TD", 1.0, A0[f])) / (25 * PC)
    P(f"  [{f}] v_c x TD(1 Msun) / 25 pc = {PRED[f]['LvTD_sun_over_Lstar']:.4f} (form B's L*; D10 window 21.68 / 22.85 - 25 pc); one of 6 candidates: look-elsewhere, not a derivation")

P("\n== beside: MW satellites (approximate inputs typed from the literature from memory; information only)")
SATS = {"Fornax": (4e7, 0.71, 150.), "Sculptor": (3e6, 0.28, 200.), "Draco": (5e5, 0.22, 150.), "Carina": (5e5, 0.25, 180.),
        "Leo I": (6e6, 0.25, 180.), "Crater II": (4e5, 1.07, 110.)}
SATOUT = {}
for f in FOOT:
    SATOUT[f] = {}
    for nm, (Mb, rh, v) in SATS.items():
        row = {}
        for tau in ("TH", "TD", "TK0"):
            BODY["v"] = v; ctx = dict(r=np.array([rh * KPC]), M=Mb, T=0.0, g=0.0, rho=0.0)
            row[tau] = float(M.S_member(M.single(mfac(tau, f)), ctx, A0[f], 0.0)[0])
        SATOUT[f][nm] = row
        P(f"  [{f}] {nm} (M_b {Mb:.0e}, r_h {rh} kpc, v {v:g} km/s): S at r_h moving through the MW's clock: " + ", ".join(f"{k} {x:.3g}" for k, x in row.items()) + "; carrying its own clock: 1")

P("\n== beside: clusters (member galaxies at 1000 km/s lose their own phantom) and KiDS lenses")
CL = {}
for f in FOOT:
    a0 = A0[f]; CL[f] = {}
    for rmpc in (0.5, 1.0, 2.0, 3.0):
        Mr = 1e15 * MSUN * (rmpc / 1.0) ** 0.6               # an illustrative enclosed-mass run, M(<1 Mpc) = 1e15 Msun
        gc = G * Mr / (rmpc * 1e3 * KPC) ** 2; nu = float(M.nu_law(gc / a0))
        frac = 0.15 * (nu - 1) / nu; CL[f][rmpc] = dict(g_over_a0=gc / a0, nu=nu, dlogM_bound=math.log10(1 - frac))
        P(f"  [{f}] r {rmpc} Mpc: g_c/a0 {gc / a0:.3g}, nu {nu:.3f}; lensing mass change >= {math.log10(1 - frac):+.4f} dex (bound, sign: LESS lensing; G13a / G11a need MORE)")
    BODY["v"] = 1000.0; t = float(tau_of("TD", 1e11, a0))
    P(f"  [{f}] TD for a 1e11 Msun member at 1000 km/s: L_v {1000e3 * t / KPC:.3g} kpc; TH: L_v {1000e3 * C_LIGHT / (5.79 * a0) / KPC / 1e3:.3g} Mpc")
P("  KiDS isolated lenses: v = 0 in their own clock (unscreened); satellites' own phantom screened: WEB1 bounds the whole")
P("  environment's effect at <= 0.003 dex, so G11a moves by <= 0.003 dex, toward LESS lensing. Word unchanged (FAILS).")

# ======================================================================== MUTATE
if MUT:
    P("\n== MUTATE m1: every DR4 pair at v = 0 (members that pass G2 (N) must fail it)")
    bite = []
    for f in FOOT:
        for tau in TAUS:
            c = card(tau, "R", f)
            if c["out"]["N"]["row"]["G2"] == "PASSES":
                pl = pooled(scr_of(tau, "R", f), f, A0[f], v=0.0)
                fl = not (abs(pl["S4"] - 1) <= 2 * SIGB[f] and abs(pl["EXT"] - 1) <= 2 * SIGB[f])
                bite.append(fl); P(f"  [{f}] R-{tau}: v = 0 S4 {pl['S4']:.4f} EXT {pl['EXT']:.4f} -> G2 (N) {'FAILS (bites)' if fl else 'PASSES (does not bite)'}")
    RES["m1_bites"] = bool(bite) and all(bite)
    check("MUTATE_m1", RES["m1_bites"], f"v = 0 flips G2 (N) for every member that passed it: {RES['m1_bites']} ({len(bite)} members)")
    P("  m2 (a0 x 10 in tau and law) is the member table above.")

fails = [k for k, v in M.CHECKS.items() if not v["ok"]]
P(f"\nfailed checks: {fails}; wall {time.time() - T0:.0f} s")
RES.update(form_B=FB, words=WORDS, cards={f: [dict(tau=c["tau"], comb=c["comb"], out=c["out"], num=c["num"], carried=c["carried"]) for c in CARDS[f]] for f in FOOT},
           M_ERF=ERF, variants=VAR, vscan=VSCAN, prediction=PRED, satellites=SATOUT, clusters=CL, relax_decays=RELAX_DECAYS)
json.dump(RES, open(os.path.join(HERE, f"kms1{TAG}.json"), "w"), indent=1,
          default=lambda o: float(o) if isinstance(o, (np.floating, np.integer)) else (bool(o) if isinstance(o, np.bool_) else str(o)))
open(os.path.join(HERE, f"kms1{TAG}.out"), "w").write("\n".join(M.LOG) + "\n")
sys.exit(1 if fails else 0)
