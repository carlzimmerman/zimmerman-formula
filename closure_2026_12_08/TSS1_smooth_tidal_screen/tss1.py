#!/usr/bin/env python3
"""TSS1: a smooth field-zeroing tidal screen S(T/T*) = 1/(1+(T/T*)^n) against DR4's seven bins, Cassini, the planets,
SPARC's floor and the pooled gamma. Criteria TSS1_CRITERIA.md (committed alone first).

    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B tss1.py sun             -> tss1_sun.json      (Cassini Q2, planets; KL, KH, K1 Cassini)
    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B tss1.py bins            -> tss1_bins.json     (TWS1's harness; K0, K1, K2 bins)
    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B tss1.py bins --mutate   -> tss1_bins_MUTATE.json (S on the phantom density)
    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B tss1.py g2              -> tss1_g2.json       (registered pipeline; K0, K1, K2 pooled)
    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B tss1.py grade           -> tss1_grade.json / .out (words)
    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B tss1.py ext             -> tss1_ext.json (TWR1's 16 extended populations at each
                                                                          footing's best points; then grade is re-run to print them)

One process at a time. Every piece of ARA6, TWR1 and CW1 used here is exec'd from its source text after its SHA-256 is
checked. Each mode checkpoints and exits 143 on SIGTERM. kappa = 1/2 and 5.41 FITTED; footings never pooled; changes no
gate word; adopts nothing."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, re, time, hashlib, resource, signal, contextlib, io, inspect
sys.dont_write_bytecode = True
import numpy as np
from scipy.stats import chi2 as CHI2DIST
from scipy.optimize import brentq
from scipy.special import erf
from scipy.interpolate import CubicSpline

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); LANE = os.path.relpath(HERE, REPO)
MODE = sys.argv[1] if len(sys.argv) > 1 else ""; MUTF = "--mutate" in sys.argv
if MODE not in ("sun", "bins", "g2", "grade", "ext") or (MUTF and MODE != "bins"): sys.exit(__doc__)
SFX = f"{MODE}_MUTATE" if MUTF else MODE
ADD1 = "--add1" in sys.argv; ADD = "_add1" if ADD1 else ""; SFX += ADD   # addendum 1 (after the result): n 0.6-0.9, T* 1e-26 to 1e-24
OUT, FAILS = [], []; RES = dict(lane="TSS1", mode=MODE, mutate=MUTF, checks={})
def P(s=""): print(s, flush=True); OUT.append(str(s))
def peak_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)
def check(name, ok, msg):
    ok = bool(ok); P(f"{name} {'PASS' if ok else 'FAIL'}: {msg}"); RES["checks"][name] = dict(ok=ok, msg=msg)
    if not ok: FAILS.append(name)
STOP = {"flag": False}; signal.signal(signal.SIGTERM, lambda *_: STOP.__setitem__("flag", True))
P(f"TSS1 {SFX}; kappa = 1/2 and 5.41 FITTED; footings never pooled; changes no gate word; adopts nothing")

# ------------------------------------------------------------------ pins
PINS = {
    "closure_2026_12_03/ARA6_form_b_screen_moved/ara6.py": "7227fcd889223b20c5ce0da30a4832ede0001a80ac34128cfca19b5739b02e2f",
    "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.py": "3004660c6302fca2fd9af843a2f6ae8a6fbc66c38463b97b56867b506586926f",
    "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.json": "2b2a0709dd346c4b2b841df25fe152c62cf34e9ef1c49316a591a6250a586efd",
    "closure_2026_12_02/DR4HIS1_every_prediction_tested/wb_score_dr4.out": "e1cb17e7ffddf958c22d201c8e899b0755d40261d06bc55fd4b6f4a143f4a623",
    "cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.py": "b3be0ab95404fef23600ac05f178a13637b16e9da684fba2575de60701dfe0cc",
    "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py": "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9",
    "cq_lanes_2026_11_04/CQ1_screening_window/cq1.json": "66b8da504aaed4e5980e8b8c2c8cf7e266be5e649cc5b8dfff52c465f5b0a51d",
}
INFO_PINS = ["closure_2026_12_08/TWS1_tidal_step_on_dr4_bins/tws1_stage2.json", "cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.json",
             "real_research/cross_thread_review_2026_09_26/XR22_common.py"]
sha = lambda p_: hashlib.sha256(open(os.path.join(REPO, p_), "rb").read()).hexdigest()
for p_, h in PINS.items():
    got = sha(p_)
    if got != h: sys.exit(f"pin {p_} MISMATCH; stop")
RES["pins"] = dict(PINS, **{p_: sha(p_) for p_ in INFO_PINS}); P(f"pins: {len(PINS)} OK; info pins " + ", ".join(f"{p_.split('/')[-1]} {RES['pins'][p_][:12]}" for p_ in INFO_PINS))
TWR1J = json.load(open(os.path.join(REPO, "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.json")))
TWS1J = json.load(open(os.path.join(REPO, "closure_2026_12_08/TWS1_tidal_step_on_dr4_bins/tws1_stage2.json")))
CQ1 = json.load(open(os.path.join(REPO, "cq_lanes_2026_11_04/CQ1_screening_window/cq1.json")))

# ------------------------------------------------------------------ the family and the grid (criteria section 2)
FOOT = ("canonical", "alt")
INF = math.inf
N_GRADED = [0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0]; N_EXT = [0.25, 0.35]; N_CTRL = [64.0, INF]
TGRID = [10 ** (k / 8) for k in range(-216, -183)]
if ADD1: N_GRADED, N_EXT, N_CTRL, TGRID = [0.6, 0.7, 0.8, 0.9], [], [], [10 ** (k / 8) for k in range(-208, -191)]
TSTAR = {"canonical": 3.651741272548382e-26, "alt": 2.981698996229883e-26}       # TWS1's frozen points
T_LINE = {f: CQ1["G6"]["smallest"][f]["T_line"] for f in FOOT}                  # UGC 4483, 0.1 r_M
def sparc_primary(n, f): return T_LINE[f] * (9.0 ** (1.0 / n) if n != INF else 1.0)
def tlist(n, f, extra=()):
    return sorted(set(TGRID + [sparc_primary(n, f), T_LINE[f], TSTAR[f]] + list(extra)))
def Sfun(tau, n):
    """S = 1 / (1 + tau^n); n = infinity: the step, S = 0 where tau > 1 (to 1e-12, TWR1's strict inequality at a node)."""
    tau = np.asarray(tau, float)
    if n == INF: return np.where(tau > 1.0 + 1e-12, 0.0, 1.0)
    with np.errstate(divide="ignore", over="ignore"): lt = n * np.log(tau)
    return np.exp(-np.logaddexp(0.0, lt))
def key(f, n, T): return f"{f}|{n!r}|{T!r}"
def mix(S, g):
    """gamma_S = 1 + S (g - 1), written so that S = 1 gives g and S = 0 gives 1 bit for bit (TWR1's np.where(scr, 1, g))."""
    return np.where(S == 1.0, g, np.where(S == 0.0, 1.0, 1 + S * (g - 1)))
def fmt(v, spec=".4g"): return "none" if v is None else format(v, spec)

ARA6_SRC = open(os.path.join(REPO, "closure_2026_12_03/ARA6_form_b_screen_moved/ara6.py")).read()
TWR1_SRC = open(os.path.join(REPO, "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.py")).read()
def sl(src, a, b):
    i = src.index(a); j = src.index(b, i); assert src.count(a) == 1, a; return src[i:j]
SRC_TC = sl(TWR1_SRC, "G, MS, AU, CL = 6.6743e-11", "PLAN = {")
SRC_TB = sl(TWR1_SRC, "SRC = open(os.path.join(REPO, \"cw_lanes_2026_11_04", "def qcurve(sv):")
PLAN = {"Earth": (1.0, 8.6e-15), "Mars": (1.524, 1.40e-15), "Saturn": (9.58, 6.9e-15)}   # TWR1's PLAN (criteria 3(c))
NS_T = dict(np=np, math=math, os=os, json=json, brentq=brentq, erf=erf, CubicSpline=CubicSpline, REPO=REPO, sys=sys,
            RB=os.path.join(REPO, "rebuild_2026_10_22"), MUT=False, P=P, check=check)
exec(compile(SRC_TC, "twr1.py:constants", "exec"), NS_T); exec(compile(SRC_TB, "twr1.py:build", "exec"), NS_T)
G, MS, AU = NS_T["G"], NS_T["MS"], NS_T["AU"]; A0, GCAS, GPRI, HEES, PARK, T_HOST, BAND = (NS_T[k] for k in ("A0", "GCAS", "GPRI", "HEES", "PARK", "T_HOST", "BAND"))
eta_newton = NS_T["eta_newton"]
# the S-patched solver: CW1's Solver with F_r, F_theta multiplied by S at every node (the field, not the density)
ADD_S = "        if getattr(s, 'Sfn', None) is not None: _S = s.Sfn(X); Fr = Fr * _S; Ft = Ft * _S   # TSS1: smooth screen\n"
NSS = NS_T["build"](NS_T["SOL_SRC"].replace(NS_T["ANCHOR"], NS_T["ANCHOR"] + ADD_S))
class SolverS(NSS["Solver"]):
    def __init__(s, eta, form="PQ", Sfn=None, **k): s.Sfn = Sfn; super().__init__(eta, form, **k)
SPQ = {f: SolverS(eta_newton(GPRI, a0), "PQ") for f, a0 in A0.items()}      # the binaries' unscreened gamma_PQ,avg (TWR1's SPQ)

def dump(path, obj): tmp = path + ".tmp"; json.dump(obj, open(tmp, "w"), indent=1, default=float); os.replace(tmp, path)
def finish(code):
    rss = peak_gb(); RES.update(peak_rss_gb=rss, wall_s=time.time() - T0, failed=FAILS)
    P(f"\nfailed checks: {len(FAILS)} {FAILS}; wall {time.time() - T0:.0f} s; peak RSS {rss:.3f} GB")
    dump(os.path.join(HERE, f"tss1_{SFX}.json"), RES); open(os.path.join(HERE, f"tss1_{SFX}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)
try: NICE = os.nice(0)
except Exception: NICE = None
def kr(line=3.5):
    check("KR", peak_gb() < line and (NICE is None or NICE >= 15) and os.environ["OMP_NUM_THREADS"] == "1",
          f"one thread, niceness {NICE} (>= 15), peak RSS {peak_gb():.3f} GB (line {line} GB)")

# ================================================================================================ SUN
if MODE == "sun":
    P("\n== The Sun in CW1 / CQ1's solver (eta from 2.32e-10), F x S at every node: Cassini Q2 and the planets")
    CK = os.path.join(HERE, f"tss1_sun{ADD}_ckpt.json"); R = json.load(open(CK)) if os.path.exists(CK) else {}
    def sun_tide(a0, Th=T_HOST):
        rM = math.sqrt(G * MS / a0); return lambda X: 2 * G * MS / (X * rM) ** 3 + Th
    def solve(f, n, T, Th=T_HOST):
        a0 = A0[f]; rM = math.sqrt(G * MS / a0); tide = sun_tide(a0, Th); eta = eta_newton(GCAS, a0)
        sv = SolverS(eta, "PQ", Sfn=(lambda X: Sfun(tide(X) / T, n)))
        Q2 = sv.q() * 1.5 * a0 / rM
        an = {nm: abs(float(sv.gamma_avg(np.array([r * AU / rM]))[0]) - 1) * G * MS / (r * AU) ** 2 for nm, (r, _) in PLAN.items()}
        return sv, dict(Q2=Q2, hees=Q2 / HEES, park=Q2 / PARK, planets={nm: an[nm] / PLAN[nm][1] for nm in PLAN})
    # K1 (Cassini): S = 1 reproduces cq1.json's plain Cassini
    e1 = 0.0; BARE = {}
    for f, a0 in A0.items():
        rM = math.sqrt(G * MS / a0); sv = SolverS(eta_newton(GCAS, a0), "PQ", Sfn=lambda X: np.ones_like(X))
        plain = sv.q() * 1.5 * a0 / rM / PARK; e1 = max(e1, abs(plain / CQ1["PQ_plain_x_ceiling"][f] - 1))
        an = {nm: abs(float(sv.gamma_avg(np.array([r * AU / rM]))[0]) - 1) * G * MS / (r * AU) ** 2 / PLAN[nm][1] for nm, (r, _) in PLAN.items()}
        BARE[f] = dict(park=plain, hees=plain * PARK / HEES, planets=an)
        P(f"  [{f}] S = 1: Q2 {plain:.6f} x Park = {plain * PARK / HEES:.4f} x Hees; planets / line (bare law): " + ", ".join(f"{k} {v:.3g}" for k, v in an.items()))
    check("K1_cassini", e1 <= 1e-9, f"S = 1 plain Cassini equals cq1.json 6.063 / 6.601 x Park, max rel {e1:.1e} (line 1e-9)")
    # KL: local factor on l = 0 and q = S-weighted tail of the unscreened d_2
    ekl, ekq = 0.0, 0.0
    for f, a0 in A0.items():
        rM = math.sqrt(G * MS / a0); tide = sun_tide(a0); eta = eta_newton(GCAS, a0); base = SolverS(eta, "PQ")
        d2 = base.a[:, 2] - 2 * base.b[:, 2]
        for n, T in ((1.0, 1e-25), (0.5, 3.162e-25), (3.0, 5e-26)):
            sv = SolverS(eta, "PQ", Sfn=lambda X: Sfun(tide(X) / T, n)); Sx = Sfun(tide(base.x) / T, n)
            ekl = max(ekl, float(np.max(np.abs(sv.a[:, 0] - Sx * base.a[:, 0]) / np.max(np.abs(base.a[:, 0])))))
            qw = 2 * abs(0.6 * float(np.trapz(Sx * d2 / base.x, base.u))); ekq = max(ekq, abs(sv.q() / qw - 1))
    check("KL", ekl <= 1e-12 and ekq <= 1e-9, f"S-patched a_0 = S x unscreened a_0 at every node, max |d| / max|a_0| {ekl:.1e} (line 1e-12); "
          f"q = S-weighted tail of the unscreened d_2, max rel {ekq:.1e} (line 1e-9)")
    # KH: n = infinity, T_host left out, at TWR1's Hees end
    eh = 0.0
    for f, a0 in A0.items():
        _, r = solve(f, INF, TWR1J["G1"][f]["T_hi_hees"], Th=0.0)
        eh = max(eh, abs(r["hees"] / TWR1J["G1"][f]["direct_q_over_hees_at_xs"] - 1))
        P(f"  [{f}] KH: n = inf, T* {TWR1J['G1'][f]['T_hi_hees']:.6g} (no T_host): q {r['hees']:.6f} x Hees; twr1.json {TWR1J['G1'][f]['direct_q_over_hees_at_xs']:.6f}")
    check("KH", eh <= 1e-6, f"n = infinity Q2 at TWR1's Hees end equals twr1.json's direct value, max rel {eh:.1e} (line 1e-6)")
    # the map
    for f in FOOT:
        for n in N_GRADED + N_EXT + N_CTRL:
            for T in tlist(n, f):
                k = key(f, n, T)
                if k in R: continue
                if STOP["flag"]: dump(CK, R); P("SIGTERM: checkpoint written"); sys.exit(143)
                _, R[k] = solve(f, n, T)
            dump(CK, R)
        P(f"  [{f}] {sum(1 for k in R if k.startswith(f + '|'))} points")
    # Cassini edge per n (information points for the other modes): the largest T* with Q2 <= Hees, by bisection in log T*
    EDGE = {}
    for f in FOOT:
        EDGE[f] = {}
        for n in N_GRADED + N_EXT + N_CTRL:
            ts = tlist(n, f); ok = [T for T in ts if R[key(f, n, T)]["hees"] <= 1.0]; bad = [T for T in ts if R[key(f, n, T)]["hees"] > 1.0]
            if not ok: EDGE[f][repr(n)] = None; continue
            lo = max(ok); his = [T for T in bad if T > lo]
            if not his: EDGE[f][repr(n)] = dict(T=lo, hees=R[key(f, n, lo)]["hees"], note="grid top"); continue
            hi = min(his); la, lb = math.log(lo), math.log(hi)
            for _ in range(30):
                lm = 0.5 * (la + lb); _, r = solve(f, n, math.exp(lm))
                if r["hees"] <= 1.0: la = lm
                else: lb = lm
            Te = math.exp(la); _, r = solve(f, n, Te); R[key(f, n, Te)] = r; EDGE[f][repr(n)] = dict(T=Te, hees=r["hees"], monotone_check=all(
                (R[key(f, n, T)]["hees"] <= 1.0) == (T <= Te) for T in ts))
            P(f"  [{f}] n {n}: Cassini (Hees) edge T* {Te:.5g} (Q2 {r['hees']:.4f} x Hees); grid monotone in T*: {EDGE[f][repr(n)]['monotone_check']}")
    RES.update(points=R, bare=BARE, edge=EDGE, T_line=T_LINE)
    kr();
    if os.path.exists(CK): os.remove(CK)
    finish(1 if FAILS else 0)

# ================================================================================================ BINS
if MODE == "bins":
    SUN = json.load(open(os.path.join(HERE, f"tss1_sun{ADD}.json")))
    SRC_DATA = sl(ARA6_SRC, "FOOT = (\"canonical\", \"alt\")\nSEPBINS", "CI = C.chain_inputs()")
    SRC_POP = sl(ARA6_SRC, "PL = C.load_pipeline()", "\n\n\ndef key(M, s, th):")
    SRC_SB = sl(ARA6_SRC, "def sepbins(B, foot, boot=100, seed=5):", "\n\n\ndef chi2(T):")
    SRC_CHI2 = sl(ARA6_SRC, "def chi2(T):", "\n\n\n# ")
    SRC_TG = sl(TWR1_SRC, "SPQ = {foot: Screened(", "def vt_custom(pop, gv):")
    NS_A = dict(np=np, re=re, os=os, math=math, ROOT=REPO, P=P, check=lambda n, ok, m: check("K0_ara6read", ok, m))
    exec(compile(SRC_DATA, "ara6.py:data", "exec"), NS_A); SEPBINS, RBD, SBD = NS_A["SEPBINS"], NS_A["RB"], np.asarray(NS_A["SB"], float)
    ns = dict(np=np, RB=np.asarray(RBD, float), SB=SBD); exec(compile(SRC_CHI2, "ara6.py:chi2", "exec"), ns); chi2 = ns["chi2"]
    sys.path.insert(0, os.path.join(REPO, "real_research/cross_thread_review_2026_09_26")); import XR22_common as C; sys.path.pop(0)
    NS_A["C"] = C; NS_A["check"] = lambda n, ok, m: check("K1p_ara6", ok, m)
    exec(compile(SRC_POP, "ara6.py:population", "exec"), NS_A); PL, popF = NS_A["PL"], NS_A["popF"]
    exec(compile(SRC_SB, "ara6.py:sepbins", "exec"), NS_A); sepbins = NS_A["sepbins"]
    P(f"ARA6 population {len(popF['s_obs'])} pairs; peak RSS {peak_gb():.3f} GB")
    NS_T.update(GP=PL["G"], MSP=PL["MSUN"], MUT=False); exec(compile(SRC_TG, "twr1.py:gam_pair", "exec"), NS_T); gam_pair = NS_T["gam_pair"]
    def template(B, f): return np.array([r["ratio"] for r in sepbins(B, f, boot=4)])
    GPQ = {f: SPQ[f].gamma_avg((popF["g_true"] / A0[f]) ** -0.5) for f in FOOT}
    TAU0 = 2 * PL["G"] * popF["Mt"] * PL["MSUN"] / popF["r3d"] ** 3 + T_HOST        # the pair's Newtonian tide (TWR1's T)
    # MUTATE: S on the phantom density: gamma - 1 = integral of S d(gamma_PQ - 1) from the centre out (TWR1's V2 at n = inf)
    UG = np.linspace(math.log(1e-4), math.log(float(np.max((popF["g_true"] / min(A0.values())) ** -0.5))) + 0.01, 1201)
    def gam_density(f, n, T, chunk=4000):
        x = (popF["g_true"] / A0[f]) ** -0.5; ux = np.log(x); gtab = SPQ[f].gamma_avg(np.exp(UG)) - 1
        Apair = 2 * PL["G"] * popF["Mt"] * PL["MSUN"] / np.sqrt(PL["G"] * popF["Mt"] * PL["MSUN"] / A0[f]) ** 3   # tide = Apair x^-3 + T_host
        um = 0.5 * (UG[:-1] + UG[1:]); dg = np.diff(gtab); out = np.empty_like(x)
        for i in range(0, x.size, chunk):
            sl_ = slice(i, i + chunk); tau = (Apair[sl_, None] * np.exp(-3 * um)[None, :] + T_HOST) / T; Sm = Sfun(tau, n)
            w = np.clip((ux[sl_, None] - UG[None, :-1]) / (UG[1] - UG[0]), 0.0, 1.0)        # cells fully / partly inside x
            gin = Sfun((Apair[sl_] * np.exp(-3 * UG[0]) + T_HOST) / T, n) * gtab[0]
            out[sl_] = 1 + gin + np.sum(Sm * dg[None, :] * w, axis=1)
        return out
    def gam_S(f, n, T):
        if MUTF: return gam_density(f, n, T)
        return mix(Sfun(TAU0 / T, n), GPQ[f])
    CK = os.path.join(HERE, f"tss1_{SFX}_ckpt.json"); R = json.load(open(CK)) if os.path.exists(CK) else {}
    if not MUTF:
        P("\n== K0, K1, K2 on the bins")
        e0p, e0c, e1, e2 = 0.0, 0.0, 0.0, abs(chi2(np.zeros(7)) - 27.67)
        for f in FOOT:
            gp, _ = gam_pair(popF, f, TSTAR[f]); gs = gam_S(f, INF, TSTAR[f]); e0p = max(e0p, float(np.mean(gp != gs)))
            c = chi2(template(gs, f)); e0c = max(e0c, abs(c - TWS1J["graded"][f]["F1"]["chi2"]))
            cb = chi2(template(GPQ[f], f)); e1 = max(e1, abs(cb - {"canonical": 48.83, "alt": 84.54}[f]))
            P(f"  [{f}] n = inf at T* {TSTAR[f]:.6g}: chi2 {c:.4f} (TWS1 {TWS1J['graded'][f]['F1']['chi2']:.4f}); S = 1: {cb:.4f}; pairs differing from gam_pair {np.mean(gp != gs):.2e}")
        check("K0_bins", e0p <= 1e-6 and e0c <= 1e-3, f"n = infinity equals TWR1's gam_pair per pair (worst fraction differing {e0p:.1e}, line 1e-6) and TWS1's step chi2 (max |d| {e0c:.1e}, line 1e-3)")
        check("K1_bins", e1 <= 0.01, f"S = 1 reproduces the bare law's 48.83 / 84.54, max |d| {e1:.3f} (line 0.01)")
        check("K2_bins", e2 <= 0.01, f"S = 0 (the zero template) gives {chi2(np.zeros(7)):.4f} (27.67, line 0.01)")
        RES["templates_ctrl"] = {f: dict(BARE=template(GPQ[f], f).tolist(), NEWTON=[0.0] * 7) for f in FOOT}
        pts = {f: [(n, T, "grid") for n in N_GRADED + N_EXT + N_CTRL for T in tlist(n, f)] + [(float(n_) if n_ != "inf" else INF, e["T"], "cassini_edge")
               for n_, e in SUN["edge"][f].items() if e is not None] for f in FOOT}
    else:
        P("\n== MUTATE: S applied to the phantom density (the smooth V2)")
        pts = {f: [(n, T, "mutate") for n in (0.5, 1.0, 2.0, 6.0, INF) for T in (TSTAR[f], 1e-25, 10 ** (-196 / 8))] for f in FOOT}
    for f in FOOT:
        for n, T, tag in pts[f]:
            k = key(f, n, T)
            if k in R: continue
            if STOP["flag"]: dump(CK, R); P("SIGTERM: checkpoint written"); sys.exit(143)
            t = template(gam_S(f, n, T), f); z = ((np.asarray(RBD) - t) / SBD) ** 2
            R[k] = dict(f=f, n=n, T=T, tag=tag, template=t.tolist(), chi2=float(chi2(t)), inner4=float(z[:4].sum()), outer3=float(z[4:].sum()))
            if len(R) % 10 == 0: dump(CK, R)
        dump(CK, R); P(f"  [{f}] {sum(1 for v in R.values() if v['f'] == f)} templates; peak RSS {peak_gb():.3f} GB")
    if MUTF:
        BIN = json.load(open(os.path.join(HERE, "tss1_bins.json")))["points"]; dm = {}
        for f in FOOT:
            ds = [abs(R[key(f, n, T)]["chi2"] - BIN[key(f, n, T)]["chi2"]) for n, T, _ in pts[f]]; dm[f] = max(ds)
            for n, T, _ in pts[f]: P(f"  [{f}] n {n} T* {T:.4g}: density chi2 {R[key(f, n, T)]['chi2']:.3f} vs field {BIN[key(f, n, T)]['chi2']:.3f}")
            v2 = R[key(f, INF, TSTAR[f])]["chi2"]; P(f"  [{f}] n = inf density at TWS1's point: {v2:.3f} (TWS1's V2: {TWS1J['graded'][f]['variants']['V2']['chi2']:.3f})")
        check("MUTATE_bites", all(v >= 1 for v in dm.values()), f"S on the density changes the bins: max |Delta chi2| {dm} (line >= 1 on each footing)")
    RES.update(points=R, RB=list(map(float, RBD)), SB=SBD.tolist(), n_pairs=int(len(popF["s_obs"])))
    kr()
    if os.path.exists(CK): os.remove(CK)
    finish(0 if (MUTF or not FAILS) else 1)

# ================================================================================================ G2 (pooled gamma)
if MODE in ("g2", "ext"):
    SUN = json.load(open(os.path.join(HERE, f"tss1_sun{ADD}.json")))
    CW1J = json.load(open(os.path.join(REPO, "cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.json")))
    SRC_PIPE = sl(TWR1_SRC, "# ---------------- the pipeline (read only)", "# ---------------- grid ----------------")
    NS_T.update(CW1J=CW1J, inspect=inspect, contextlib=contextlib, io=io, Screened=NS_T["Screened"], FAILS=FAILS, RES=RES)
    P("\n== TWR1's pipeline block exec'd from its source (its KP, K0b, K2 replay CW1 exactly)")
    exec(compile(SRC_PIPE, "twr1.py:pipeline", "exec"), NS_T)
    SAVED, fit, vt_custom, draw, GP, MSP = (NS_T[k] for k in ("SAVED", "fit", "vt_custom", "draw", "GP", "MSP"))
    CK = os.path.join(HERE, f"tss1_{MODE}{ADD}_ckpt.json"); R = json.load(open(CK)) if os.path.exists(CK) else {}
    rngE = np.random.default_rng(20261209); EXT = [draw(rngE) for _ in range(16)]
    def gpool(f, n, T, set_="S4"):
        pops = SAVED[f] if set_ == "S4" else EXT; out = []
        for k_, pop in enumerate(pops):
            kk = f"{set_}|{key(f, n, T)}|{k_}"
            if kk not in R:
                if STOP["flag"]: dump(CK, R); P("SIGTERM: checkpoint written"); sys.exit(143)
                if n == "one": gam = SPQ[f].gamma_avg((pop["g_true"] / A0[f]) ** -0.5)
                elif n == "zero": gam = np.ones_like(pop["g_true"])
                else:
                    tau = (2 * GP * pop["Mt"] * MSP / pop["r3d"] ** 3 + T_HOST) / T
                    gam = mix(Sfun(tau, n), SPQ[f].gamma_avg((pop["g_true"] / A0[f]) ** -0.5))
                R[kk] = fit(f, vt_custom(pop, np.sqrt(np.maximum(gam, 0))), pop, np.random.default_rng([20261208, 0 if f == "canonical" else 1, k_, 0 if set_ == "S4" else 1]))
        return float(np.mean(out or [R[f"{set_}|{key(f, n, T)}|{k_}"] for k_ in range(len(pops))])), [R[f"{set_}|{key(f, n, T)}|{k_}"] for k_ in range(len(pops))]
    if MODE == "ext":
        GR = json.load(open(os.path.join(HERE, "tss1_grade.json")))["words"]; EXTR = {}
        for f in FOOT:
            for lab in ("best", "best_within_lines", "best_extension", "least_chi2_overall"):
                r = GR[f].get(lab)
                if not r: continue
                n = INF if r["n"] in ("inf", "Infinity") or (isinstance(r["n"], float) and math.isinf(r["n"])) else float(r["n"])
                m4 = gpool(f, n, r["T"])[0]; me, each = gpool(f, n, r["T"], "EXT")
                EXTR[f"{f}|{lab}"] = dict(n=n, T=r["T"], S4=m4, EXT=me, EXT_each=each, EXT_spread=float(np.std(each)),
                                          S4_in=bool(BAND[f][0] <= m4 <= BAND[f][1]), EXT_in=bool(BAND[f][0] <= me <= BAND[f][1]))
                P(f"  [{f}] {lab}: n {n} T* {r['T']:.4g}: S4 {m4:.4f}, EXT {me:.4f} +- {np.std(each):.4f} (band {BAND[f]})"
                  + ("  FRAGILE" if EXTR[f"{f}|{lab}"]["S4_in"] != EXTR[f"{f}|{lab}"]["EXT_in"] else ""))
        RES.update(ext=EXTR); kr()
        if os.path.exists(CK): os.remove(CK)
        finish(1 if FAILS else 0)
    P("\n== K0, K1, K2 on the pooled estimator (TWR1's four PQ populations, its per-population seeds)")
    e0 = e1 = e2 = 0.0
    for f in FOOT:
        g0 = gpool(f, INF, TSTAR[f])[0]; g1 = gpool(f, "one", 0.0)[0]; g2 = gpool(f, "zero", 0.0)[0]
        r0 = TWR1J["G2"][f]["rows"]; ref0 = {"canonical": 1.17875, "alt": 1.22625}[f]
        e0 = max(e0, abs(g0 - ref0)); e1 = max(e1, abs(g1 - r0[0]["mean"])); e2 = max(e2, abs(g2 - r0[-1]["mean"]))
        P(f"  [{f}] n = inf at TWS1's T*: {g0:.5f} (TWR1 {ref0}); S = 1: {g1:.5f} (TWR1 {r0[0]['mean']:.6f}); S = 0: {g2:.5f} (TWR1 {r0[-1]['mean']:.6f})")
    check("K0_g2", e0 <= 1e-4, f"n = infinity reproduces TWR1's pooled gamma at its in-band points, max |d| {e0:.1e} (line 1e-4)")
    check("K1_g2", e1 <= 1e-4, f"S = 1 reproduces TWR1's bare row 1.146875 / 1.206875, max |d| {e1:.1e} (line 1e-4)")
    check("K2_g2", e2 <= 1e-4, f"S = 0 reproduces TWR1's all-screened row 0.9925 / 1.013125, max |d| {e2:.1e} (line 1e-4)")
    MAP = {}
    for f in FOOT:
        pts = [(n, T) for n in N_GRADED + N_EXT + N_CTRL for T in tlist(n, f)] + [(float(n_) if n_ != "inf" else INF, e["T"]) for n_, e in SUN["edge"][f].items() if e is not None]
        for n, T in pts:
            m, each = gpool(f, n, T); MAP[key(f, n, T)] = dict(mean=m, each=each)
            if ADD1: me, ee = gpool(f, n, T, "EXT"); MAP[key(f, n, T)].update(ext=me, ext_each=ee)
            if len(MAP) % 20 == 0: dump(CK, R)
        dump(CK, R); P(f"  [{f}] {sum(1 for k in MAP if k.startswith(f + '|'))} points; peak RSS {peak_gb():.3f} GB")
    RES.update(points=MAP, raw=R)
    kr()
    if os.path.exists(CK): os.remove(CK)
    finish(1 if FAILS else 0)

# ================================================================================================ GRADE
if MODE == "grade":
    SUN = json.load(open(os.path.join(HERE, f"tss1_sun{ADD}.json"))); BIN = json.load(open(os.path.join(HERE, "tss1_bins.json")))
    G2J = json.load(open(os.path.join(HERE, "tss1_g2.json"))); MUTJ = json.load(open(os.path.join(HERE, "tss1_bins_MUTATE.json")))
    CRIT = float(CHI2DIST.isf(0.05, 7))
    up = [k for J in (SUN, BIN, G2J) for k, v in J["checks"].items() if not v["ok"]]
    up += [] if MUTJ["checks"].get("MUTATE_bites", {}).get("ok") else ["MUTATE_bites"]
    for J, nm in ((SUN, "sun"), (BIN, "bins"), (G2J, "g2"), (MUTJ, "bins_MUTATE")):
        for k, v in J["checks"].items(): P(f"[{nm}] {k} {'PASS' if v['ok'] else 'FAIL'}: {v['msg']}")
    if up: P(f"FAILED CONTROLS: {up}")
    rows = {}
    for k, b in BIN["points"].items():
        f, n, T = b["f"], b["n"], b["T"]; n = INF if n in ("inf", "Infinity") or (isinstance(n, float) and math.isinf(n)) else float(n)
        s = SUN["points"].get(key(f, n, T)); g = G2J["points"].get(key(f, n, T))
        if s is None: continue
        p = float(CHI2DIST.sf(b["chi2"], 7)); wp = max(s["planets"].values())
        rows[k] = dict(f=f, n=n, T=T, tag=b["tag"], chi2=b["chi2"], p=p, inner4=b["inner4"], outer3=b["outer3"], template=b["template"],
                       hees=s["hees"], park=s["park"], planets=s["planets"], worst_planet=wp, sparc_primary=T / sparc_primary(n, f), sparc_half=T / T_LINE[f],
                       gamma=None if g is None else g["mean"], bins_ok=p >= 0.05, cas_ok=s["hees"] <= 1.0, park_ok=s["park"] <= 1.0, pl_ok=wp <= 1.0,
                       sp_ok=T >= sparc_primary(n, f) * (1 - 1e-12), sh_ok=T >= T_LINE[f] * (1 - 1e-12))
        r = rows[k]; r["in_band"] = None if g is None else bool(BAND[f][0] <= g["mean"] <= BAND[f][1])
        r["all_ok"] = r["bins_ok"] and r["cas_ok"] and r["pl_ok"] and r["sp_ok"]
        r["all_ok_park"] = r["bins_ok"] and r["park_ok"] and r["pl_ok"] and r["sp_ok"]; r["all_ok_half"] = r["bins_ok"] and r["cas_ok"] and r["pl_ok"] and r["sh_ok"]
    WORDS = {}; LEAN = {}
    def nm(n): return "inf" if n == INF else f"{n:g}"
    for f in FOOT:
        P(f"\n================ [{f}]  (bins: chi2 line {CRIT:.3f}; Cassini Hees 9.0e-27; SPARC primary T* >= 9^(1/n) x {T_LINE[f]:.4g}; band {BAND[f]})")
        for nset, lab in ((N_GRADED, "graded"), (N_EXT, "extension"), (N_CTRL, "control")):
            for n in nset:
                rs = sorted([r for r in rows.values() if r["f"] == f and r["n"] == n and r["tag"] == "grid"], key=lambda r: r["T"])
                P(f"-- n {nm(n)} ({lab}); SPARC primary floor {sparc_primary(n, f):.4g}; Cassini edge {fmt((SUN['edge'][f].get(repr(n)) or {}).get('T'))}")
                for r in rs:
                    flags = "".join(c if ok else "." for c, ok in (("B", r["bins_ok"]), ("C", r["cas_ok"]), ("P", r["pl_ok"]), ("S", r["sp_ok"])))
                    P(f"   T* {r['T']:.4g}: chi2 {r['chi2']:7.3f} (p {r['p']:.3g}; in/out {r['inner4']:.2f}/{r['outer3']:.2f}) | Q2 {r['hees']:.3g} x Hees ({r['park']:.3g} x Park) | worst planet {r['worst_planet']:.2g} | SPARC T*/floor {r['sparc_primary']:.3g} | gamma {r['gamma'] if r['gamma'] is None else round(r['gamma'], 4)} | {flags}{'  <== ALL' if r['all_ok'] else ''}")
                ce = [r for r in rows.values() if r["f"] == f and r["n"] == n and r["tag"] == "cassini_edge"]
                for r in ce: P(f"   [information] at the Cassini edge T* {r['T']:.5g}: chi2 {r['chi2']:.3f} (p {r['p']:.3g}); SPARC T*/floor {r['sparc_primary']:.3g}; gamma {r['gamma'] if r['gamma'] is None else round(r['gamma'], 4)}")
        def word(nset, okkey):
            if up: return "NOT EVALUABLE", None
            gr = [r for r in rows.values() if r["f"] == f and r["n"] in nset and r["tag"] == "grid"]
            ps = [r for r in gr if r[okkey]]
            if ps: return "A SMOOTH SCREEN FITS", min(ps, key=lambda r: r["chi2"])
            return "NO SMOOTH SCREEN FITS", None
        w, best = word(N_GRADED, "all_ok"); wpk, bpk = word(N_GRADED, "all_ok_park"); wh, bh = word(N_GRADED, "all_ok_half"); we, be = word(N_EXT, "all_ok")
        gr = [r for r in rows.values() if r["f"] == f and r["n"] in N_GRADED and r["tag"] == "grid"]
        lines_ok = [r for r in gr if r["cas_ok"] and r["pl_ok"] and r["sp_ok"]]
        b_lines = min(lines_ok, key=lambda r: r["chi2"]) if lines_ok else None; b_all = min(gr, key=lambda r: r["chi2"])
        per_n = {}
        for n in N_GRADED + N_EXT:
            rn = [r for r in rows.values() if r["f"] == f and r["n"] == n and r["tag"] == "grid"]
            okT = [r["T"] for r in rn if r["cas_ok"] and r["sp_ok"] and r["pl_ok"]]
            bl = min([r for r in rn if r["cas_ok"] and r["sp_ok"] and r["pl_ok"]], key=lambda r: r["chi2"]) if okT else None
            e = SUN["edge"][f].get(repr(n))
            per_n[nm(n)] = dict(sparc_floor=sparc_primary(n, f), cassini_edge=None if not e else e["T"], range_empty=(not e) or e["T"] < sparc_primary(n, f),
                                best_inside=None if bl is None else dict(T=bl["T"], chi2=bl["chi2"], p=bl["p"], gamma=bl["gamma"]),
                                least_chi2_any=min(r["chi2"] for r in rn))
        def desc(r):
            if r is None: return "none"
            fails = [nm_ for nm_, ok in (("bins", r["bins_ok"]), ("Cassini", r["cas_ok"]), ("planets", r["pl_ok"]), ("SPARC", r["sp_ok"])) if not ok]
            return (f"n {nm(r['n'])}, T* {r['T']:.4g}: chi2 {r['chi2']:.3f} (p {r['p']:.3g}), Q2 {r['hees']:.3f} x Hees, worst planet {r['worst_planet']:.2g}, "
                    f"SPARC T*/floor {r['sparc_primary']:.3g}, pooled gamma {r['gamma'] if r['gamma'] is None else round(r['gamma'], 4)}"
                    f" ({'in band' if r['in_band'] else 'not in band'}); fails: {', '.join(fails) or 'nothing'}")
        WORDS[f] = dict(word=w, best=best, word_park=wpk, word_half=wh, word_extension=we, best_extension=be, best_within_lines=b_lines, least_chi2_overall=b_all, per_n=per_n)
        P(f"\n[{f}] WORD: {w}" + (f"; best {desc(best)}" if best else ""))
        P(f"[{f}] beside: on Park's line {wpk}; on SPARC's half-point reading {wh}" + (f" (best {desc(bh)})" if bh else "") + f"; extension n 0.25 / 0.35: {we}" + (f" (best {desc(be)})" if be else ""))
        P(f"[{f}] least chi2 among points inside Cassini, planets and SPARC: {desc(b_lines)}")
        P(f"[{f}] least chi2 anywhere on the graded grid: {desc(b_all)}")
        for n_, v in per_n.items():
            P(f"[{f}] n {n_}: SPARC floor {v['sparc_floor']:.4g}, Cassini edge {v['cassini_edge'] if v['cassini_edge'] is None else format(v['cassini_edge'], '.4g')} -> "
              + ("NO T* PASSES BOTH" if v["range_empty"] else f"allowed T* [{v['sparc_floor']:.4g}, {v['cassini_edge']:.4g}]")
              + (f"; least chi2 inside {v['best_inside']['chi2']:.3f} (p {v['best_inside']['p']:.3g}) at {v['best_inside']['T']:.4g}" if v["best_inside"] else "")
              + f"; least chi2 at any T* {v['least_chi2_any']:.3f}")
        LEAN[f] = [dict(n=nm(r["n"]), chi2=int(math.floor(r["chi2"] * 1e4)), hees=int(math.ceil(r["hees"] * 1e6)), pl=int(math.ceil(r["worst_planet"] * 1e6)),
                        sp=int(math.floor(r["sparc_primary"] * 1e6 * (1 + 1e-12)))) for r in sorted(gr, key=lambda r: (r["n"], r["T"]))]
    EXP = os.path.join(HERE, "tss1_ext.json")
    if os.path.exists(EXP):
        EJ = json.load(open(EXP)); P("\n== Extended set (TWR1's 16 independent populations) at the best points")
        for k, v in EJ["ext"].items():
            P(f"  {k}: n {v['n']} T* {v['T']:.4g}: S4 {v['S4']:.4f} ({'in' if v['S4_in'] else 'not in'} band), EXT {v['EXT']:.4f} +- {v['EXT_spread']:.4f} "
              f"({'in' if v['EXT_in'] else 'not in'} band){'  FRAGILE' if v['S4_in'] != v['EXT_in'] else ''}")
        RES["ext"] = EJ["ext"]; RES["ext_checks"] = EJ["checks"]
    RES.update(rows=rows, words=WORDS, lean=LEAN, crit95=CRIT, failed_controls=up)
    P("\nFIRST LINE: " + "; ".join(f"[{f}] {WORDS[f]['word']}" for f in FOOT))
    finish(0)
