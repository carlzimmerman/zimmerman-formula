#!/usr/bin/env python3
"""TWS1: the tidal screen's step (TWR1's per-pair rule) against DR4's seven registered separation bins.
Criteria TWS1_CRITERIA.md (committed alone first).

    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B tws1.py stage1            -> tws1_stage1.out / tws1_stage1.json
    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B tws1.py stage1 --mutate   -> tws1_stage1_MUTATE.out (K3 must fail; no json)
    OMP_NUM_THREADS=1 nice -n 15 python3 -I -B tws1.py stage2            -> tws1_stage2.out / tws1_stage2.json (run ONCE)

Stage 1 is blind to the graded numbers: it never compares the STEP template (or V1, V2, the T* scan) with DR4's r_b.
Every piece of ARA6 and TWR1 used here is taken from their SOURCE TEXT by slicing and exec'ing (never imported, never run),
after their SHA-256 is checked. kappa = 1/2 and 5.41 FITTED; footings never pooled; changes no gate word; adopts nothing."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, re, time, hashlib, resource, types
sys.dont_write_bytecode = True
import numpy as np
from scipy.stats import chi2 as CHI2DIST
from scipy.optimize import brentq
from scipy.special import erf
from scipy.interpolate import CubicSpline

T0 = time.time()
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(HERE))
LANE = os.path.relpath(HERE, REPO)
STAGE = sys.argv[1] if len(sys.argv) > 1 else ""
MUT = "--mutate" in sys.argv
if STAGE not in ("stage1", "stage2"): sys.exit("usage: tws1.py stage1 [--mutate] | stage2")
if STAGE == "stage2" and MUT: sys.exit("stage2 has no --mutate")

OUT, FAILS = [], []
RES = dict(lane="TWS1", stage=STAGE, mutate=MUT, checks={})
def P(s=""): print(s, flush=True); OUT.append(str(s))
def peak_gb(): return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)
def check(name, ok, msg):
    ok = bool(ok); P(f"{name} {'PASS' if ok else 'FAIL'}: {msg}"); RES["checks"][name] = dict(ok=ok, msg=msg)
    if not ok: FAILS.append(name)

# ------------------------------------------------------------------ pins (full SHA-256; prefixes as in the criteria)
PINS = {
    "closure_2026_12_03/ARA6_form_b_screen_moved/ara6.py": "7227fcd889223b20c5ce0da30a4832ede0001a80ac34128cfca19b5739b02e2f",
    "closure_2026_12_03/ARA6_form_b_screen_moved/ara6_results.json": "b6add8d3437f8be45870c13170b1cc1b75c62097d710a750d233d751e9754f3c",
    "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.py": "3004660c6302fca2fd9af843a2f6ae8a6fbc66c38463b97b56867b506586926f",
    "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.json": "2b2a0709dd346c4b2b841df25fe152c62cf34e9ef1c49316a591a6250a586efd",
    "closure_2026_12_02/DR4HIS1_every_prediction_tested/wb_score_dr4.out": "e1cb17e7ffddf958c22d201c8e899b0755d40261d06bc55fd4b6f4a143f4a623",
    # pinned inside twr1.json["pins"] (the CW1 solver source TWR1 exec's, and the frozen pipeline both lanes use)
    "cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.py": "b3be0ab95404fef23600ac05f178a13637b16e9da684fba2575de60701dfe0cc",
    "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py": "7c884e0e0a4cb9cb5d6280d558cf64c829974ed14143a90261bd6a6fbf3007c9",
}
INFO_PINS = ["real_research/cross_thread_review_2026_09_26/XR22_common.py", "cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.json"]
sha = lambda p_: hashlib.sha256(open(os.path.join(REPO, p_), "rb").read()).hexdigest()
P(f"TWS1 {STAGE}{'  [MUTATE: screen inequality reversed, a pair screened iff r_3D > r_s]' if MUT else ''}; "
  f"kappa = 1/2 and 5.41 FITTED; footings never pooled; changes no gate word; adopts nothing")
pin_ok = True
for p_, h in PINS.items():
    got = sha(p_); ok = got == h; pin_ok &= ok; P(f"pin {p_}: {got[:16]}... {'OK' if ok else 'MISMATCH'}")
if not pin_ok: sys.exit("pinned input changed; stop")
TWR1J = json.load(open(os.path.join(REPO, "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.json")))
for p_ in ("cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.py", "prep_2026/gaia_dr4_prep/wide_binary_pipeline.py"):
    if TWR1J["pins"][p_] != PINS[p_]: sys.exit(f"{p_} pin differs from twr1.json's; stop")
RES["pins"] = dict(PINS, **{p_: sha(p_) for p_ in INFO_PINS})
for p_ in INFO_PINS: P(f"info pin {p_}: {RES['pins'][p_][:16]}...")

FOOT = ("canonical", "alt")
TSTAR = {"canonical": 3.651741272548382e-26, "alt": 2.981698996229883e-26}   # frozen points (criteria section 3)
ARA6_SRC = open(os.path.join(REPO, "closure_2026_12_03/ARA6_form_b_screen_moved/ara6.py")).read()
def sl(src, a, b):
    i = src.index(a); j = src.index(b, i); assert src.count(a) == 1, a; return src[i:j]
# ARA6 slices: bins / seed / RB, SB and their regex read (lines 36-47); population (57-62); sepbins + chi2 (104-120)
SRC_DATA = sl(ARA6_SRC, "FOOT = (\"canonical\", \"alt\")\nSEPBINS", "CI = C.chain_inputs()")
SRC_POP = sl(ARA6_SRC, "PL = C.load_pipeline()", "\n\n\ndef key(M, s, th):")
SRC_SB = sl(ARA6_SRC, "def sepbins(B, foot, boot=100, seed=5):", "\n\n\ndef chi2(T):")
SRC_CHI2 = sl(ARA6_SRC, "def chi2(T):", "\n\n\n# ")


def make_chi2(data):
    """ARA6's own chi2 (no offset, diagonal), exec'd from its source with RB bound to the given data vector."""
    ns = dict(np=np, RB=np.asarray(data, float), SB=SB); exec(compile(SRC_CHI2, "ara6.py:chi2", "exec"), ns); return ns["chi2"]


def f1_word(p): return "STEP FITS THE BINS" if p >= 0.05 else "STEP DOES NOT FIT THE BINS"
def f2_word(d, X): return f"{X} PREFERRED" if d >= 4 else ("STEP PREFERRED" if d <= -4 else "NOT SEPARATED")
INNER, OUTER = slice(0, 4), slice(4, 7)     # bins 2-3, 3-5, 5-7, 7-10 kAU | 10-15, 15-20, 20-30 kAU


def grade_all(data, J, label="DR4"):
    """the graded numbers of criteria section 3 for a data vector of seven r_b (DR4's in stage 2; planted ones in stage 1's
    twins). J holds stage 1's templates. Returns (lines, results). Pure: reads nothing, writes nothing."""
    c2 = make_chi2(data); L, R = [], {}
    for foot in FOOT:
        T = J["templates"][foot]; st = np.array(T["STEP"]); r = {}
        cs = c2(st); p = float(CHI2DIST.sf(cs, 7)); r["F1"] = dict(chi2=cs, p=p, word=f1_word(p))
        r["F2"] = {}
        for X in ("BARE", "NEWTON", "SMOOTH"):
            cx = c2(np.array(T[X])); d = cs - cx; r["F2"][X] = dict(chi2_X=cx, Delta=d, word=f2_word(d, X))
        pw = J["power"][foot]
        r["no_power_against"] = [A for A in ("NEWTON", "BARE", "SMOOTH") if not pw[A]["powered"]] if r["F1"]["word"] == "STEP FITS THE BINS" else []
        def split(t):
            t = np.array(t); z = ((np.asarray(data, float) - t) / SB) ** 2; return dict(inner4=float(z[INNER].sum()), outer3=float(z[OUTER].sum()))
        r["split"] = {X: split(T[X]) for X in ("STEP", "BARE", "NEWTON", "SMOOTH")}
        r["variants"] = {}
        for V in ("V2", "V1"):
            if T.get(V) is None: r["variants"][V] = None; continue
            cv = c2(np.array(T[V])); r["variants"][V] = dict(chi2=cv, p=float(CHI2DIST.sf(cv, 7)), split=split(T[V]))
        sc = J["scan"][foot]; cc = [c2(np.array(t)) for t in sc["templates"]]; k = int(np.argmin(cc))
        r["scan"] = dict(T=sc["T"], chi2=cc, p=[float(CHI2DIST.sf(x, 7)) for x in cc], k_min=k, T_min=sc["T"][k], chi2_min=cc[k],
                         at_edge=k in (0, len(cc) - 1), twr1_gamma=sc["twr1_gamma"], twr1_gamma_ext=sc["twr1_gamma_ext"])
        R[foot] = r
        L.append(f"[{foot}] ({label}) F1: chi2_STEP {cs:.3f} / 7 bins, p {p:.4g} -> {r['F1']['word']}  (T* {J['Tstar'][foot]:.6g}; TWR1 pooled gamma there {J['twr1_gamma_frozen'][foot]:.4f})")
        L.append(f"[{foot}] ({label}) F2: " + "; ".join(f"vs {X} chi2 {v['chi2_X']:.3f}, Delta {v['Delta']:+.3f} -> {v['word']}" for X, v in r["F2"].items())
                 + f"  (SMOOTH's one fitted length L-hat {J['smooth'][foot]['L_hat_pc']:.5f} pc)")
        L.append(f"[{foot}] power: " + "; ".join(f"{A} {pw[A]['power']:.4f} {'POWERED' if pw[A]['powered'] else 'NO POWER'}" for A in ("NEWTON", "BARE", "SMOOTH"))
                 + f"; true-model pass rate {pw['STEP_pass_rate']:.4f}" + ("".join(f"; no power against {A}" for A in r["no_power_against"])))
        L.append(f"[{foot}] ({label}) chi2 split inner 4 (2-10 kAU) / outer 3 (10-30 kAU): " + "; ".join(f"{X} {v['inner4']:.2f} / {v['outer3']:.2f}" for X, v in r["split"].items()))
        for V, v in r["variants"].items():
            L.append(f"[{foot}] ({label}) {V}: " + ("NOT AVAILABLE" if v is None else f"chi2 {v['chi2']:.3f}, p {v['p']:.4g}, split {v['split']['inner4']:.2f} / {v['split']['outer3']:.2f}"))
        L.append(f"[{foot}] ({label}) T* scan over TWR1's window grid ({len(cc)} points): least chi2 {cc[k]:.3f} at T* {sc['T'][k]:.4g} (index {k}{', ON THE GRID EDGE' if r['scan']['at_edge'] else ''})")
        for Tv, x, g, ge in zip(sc["T"], cc, sc["twr1_gamma"], sc["twr1_gamma_ext"]):
            L.append(f"      T* {Tv:.4g}: chi2 {x:.3f} (p {CHI2DIST.sf(x, 7):.4g}); TWR1 pooled gamma {g:.4f} (ext {ge:.4f})")
    first = ("FIRST LINE: " + "; ".join(f"[{f}] F1 {R[f]['F1']['word']} (chi2 {R[f]['F1']['chi2']:.2f}, p {R[f]['F1']['p']:.3g})" for f in FOOT)
             + " | F2 " + "; ".join(f"[{f}] " + ", ".join(f"{X}: {R[f]['F2'][X]['word']} ({R[f]['F2'][X]['Delta']:+.2f})" for X in ("BARE", "NEWTON", "SMOOTH")) for f in FOOT)
             + " | power " + "; ".join(f"[{f}] " + ", ".join(f"{A} {J['power'][f][A]['power']:.2f}" for A in ("NEWTON", "BARE", "SMOOTH")) for f in FOOT))
    R["first_line"] = first
    return L, R


# =========================================================================================== STAGE 2 (light: reads stage 1)
if STAGE == "stage2":
    S1P = os.path.join(HERE, "tws1_stage1.json"); S2P = os.path.join(HERE, "tws1_stage2.json")
    if os.path.exists(S2P): sys.exit("tws1_stage2.json already exists: stage 2 runs once; refusing")
    if not os.path.exists(S1P): sys.exit("tws1_stage1.json missing; refusing")
    J = json.load(open(S1P))
    if not J.get("ready") or J.get("mutate"): sys.exit("tws1_stage1.json does not say ready; refusing")
    if any(J["pins"][k] != v for k, v in PINS.items()): sys.exit("stage 1 ran on other pins; refusing")
    P(f"stage 1 json sha256 {sha(os.path.join(LANE, 'tws1_stage1.json'))[:16]}...")
    ns = dict(np=np, re=re, os=os, ROOT=REPO, P=P, check=lambda n, ok, m: check("K0_ara6read", ok, m)); exec(compile(SRC_DATA, "ara6.py:data", "exec"), ns)
    RB, SB = ns["RB"], ns["SB"]
    if not (np.array_equal(RB, np.array(J["RB"])) and np.array_equal(SB, np.array(J["SB"]))) or FAILS: sys.exit("DR4 bins differ from stage 1's; refusing")
    P("\n== STAGE 2: graded numbers (DR4's seven registered r_b)")
    L, R = grade_all(RB, J, "DR4")
    for f in FOOT:
        T = J["templates"][f]
        P(f"[{f}] templates bin by bin (2-3, 3-5, 5-7, 7-10, 10-15, 15-20, 20-30 kAU); DR4 {np.round(RB, 4).tolist()} +- {np.round(SB, 4).tolist()}")
        for X in ("STEP", "BARE", "NEWTON", "SMOOTH", "V2", "V1"):
            if T.get(X) is not None: P(f"      {X:6s} {np.round(T[X], 4).tolist()}")
        P(f"      share of pairs outside r_s per bin: STEP {np.round(J['shares'][f]['STEP'], 4).tolist()}")
    for ln in L: P(ln)
    P("\n" + R["first_line"])
    lean = {f: dict(chi2_STEP_x1e4=int(math.floor(R[f]["F1"]["chi2"] * 1e4)), p_x1e6=int(math.floor(R[f]["F1"]["p"] * 1e6)),
                    crit95_7dof_x1e4=int(math.floor(CHI2DIST.isf(0.05, 7) * 1e4)),
                    Delta_x1e4={X: int(math.floor(R[f]["F2"][X]["Delta"] * 1e4)) for X in R[f]["F2"]},
                    words=dict(F1=R[f]["F1"]["word"], **{f"F2_{X}": R[f]["F2"][X]["word"] for X in R[f]["F2"]})) for f in FOOT}
    rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)
    RES.update(graded=R, lean_ints=lean, RB=RB.tolist(), SB=SB.tolist(), wall_s=time.time() - T0, peak_rss_gb=rss)
    P(f"\nwall {time.time() - T0:.1f} s; peak RSS {rss:.3f} GB")
    json.dump(RES, open(S2P, "w"), indent=1, default=float); open(os.path.join(HERE, "tws1_stage2.out"), "w").write("\n".join(OUT) + "\n")
    sys.exit(0)

# =========================================================================================== STAGE 1
try: NICE = os.nice(0)
except Exception: NICE = None
P(f"niceness {NICE}; threads env OMP/OPENBLAS/VECLIB = {os.environ['OMP_NUM_THREADS']}/{os.environ['OPENBLAS_NUM_THREADS']}/{os.environ['VECLIB_MAXIMUM_THREADS']}")

# ---- ARA6's data block, exec'd from source (defines FOOT, SEPBINS, POPSEED, G_PRI, RB, SB, the regex read and its check)
NS_A = dict(np=np, re=re, os=os, math=math, ROOT=REPO, P=P, check=lambda n, ok, m: check("K0_ara6read", ok, m))
exec(compile(SRC_DATA, "ara6.py:data", "exec"), NS_A)
SEPBINS, POPSEED, RB, SB = NS_A["SEPBINS"], NS_A["POPSEED"], NS_A["RB"], NS_A["SB"]
SB = np.asarray(SB, float)
ARA6R = json.load(open(os.path.join(REPO, "closure_2026_12_03/ARA6_form_b_screen_moved/ara6_results.json")))

# chi2 against DR4 is allowed in stage 1 ONLY for the zero template and ARA6's stored smooth template (control K0)
_chi2_dr4 = make_chi2(RB)
def chi2_dr4_allowed(T, label):
    assert label in ("NEWTON", "SMOOTH"), "stage 1 is blind: no chi2 of STEP / V1 / V2 / scan against DR4"
    return _chi2_dr4(T)

P("\n== K0: pins, DR4 bins, Newton's chi2, ARA6's stored smooth fits")
c_newton = chi2_dr4_allowed(np.zeros(7), "NEWTON")
SMOOTH = {}; e_sm = 0.0
for f in FOOT:
    s1 = ARA6R["S1"][f]; t = np.array(s1["template_at_L_hat"]); c = chi2_dr4_allowed(t, "SMOOTH"); e_sm = max(e_sm, abs(c - s1["chi2_min"]))
    SMOOTH[f] = dict(template=t.tolist(), chi2_min_stored=s1["chi2_min"], chi2_recomputed=c, L_hat_pc=s1["L_hat"])
    P(f"  [{f}] SMOOTH (ARA6 S1 v3s at L-hat {s1['L_hat']:.5f} pc): stored chi2_min {s1['chi2_min']:.6f}, recomputed {c:.6f}; template {np.round(t, 4).tolist()}")
tw_ok = (TWR1J["words"]["canonical|i|hees"]["bisect"][-1][0] == TSTAR["canonical"]) and (TWR1J["windows"]["alt|i|hees"]["lo"][1] == TSTAR["alt"])
check("K0", pin_ok and "K0_ara6read" not in FAILS and round(c_newton, 2) == 27.67 and e_sm <= 1e-9
      and abs(SMOOTH["canonical"]["chi2_min_stored"] - 5.38) < 0.005 and abs(SMOOTH["alt"]["chi2_min_stored"] - 6.46) < 0.005 and tw_ok,
      f"pins match; DR4 r_b / errors by ARA6's pattern equal its printed values; chi2(0) {c_newton:.4f} (27.67); smooth chi2 "
      f"{SMOOTH['canonical']['chi2_recomputed']:.4f} / {SMOOTH['alt']['chi2_recomputed']:.4f} vs stored, max |d| {e_sm:.1e} (line 1e-9); "
      f"frozen T* equal twr1.json's bisection point / alt window floor: {tw_ok}")

# ---- ARA6's population block (PL, A0P, EST, popF, K1p identity, SYS), exec'd from source
P("\n== ARA6's population (exec'd from its source; 1,500,000 drawn, seed 20261216, orientation seed +22)")
sys.path.insert(0, os.path.join(REPO, "real_research/cross_thread_review_2026_09_26"))
import XR22_common as C   # noqa: E402  (read only; as ara6.py imports it)
sys.path.pop(0)
NS_A["C"] = C
NS_A["check"] = lambda n, ok, m: check("K1p_ara6", ok, m)
P(f"  [peak RSS before the population block {peak_gb():.3f} GB]")
exec(compile(SRC_POP, "ara6.py:population", "exec"), NS_A)
P(f"  [peak RSS after the population block {peak_gb():.3f} GB]")
PL, EST, popF = NS_A["PL"], NS_A["EST"], NS_A["popF"]
exec(compile(SRC_SB, "ara6.py:sepbins", "exec"), NS_A)
sepbins = NS_A["sepbins"]
idf = {f: all(np.array_equal(popF[k], EST[f].pop[k]) for k in EST[f].pop) for f in FOOT}
check("K1", "K1p_ara6" not in FAILS and all(idf.values()),
      f"population equals ARA6's: its K1p identity (canonical estimator) and the same on both footings' estimators {idf}; {len(popF['s_obs'])} pairs kept")
RES["n_pairs"] = int(len(popF["s_obs"]))
# units: popF["r3d"] in m, popF["Mt"] / ["M1"] in Msun, popF["g_true"] in m/s^2 (= G Mt MSUN / r3d^2), PL["KAU"] = 1e3 AU in m.
# M1 is the drawn primary; M2 = clip(q M1, 0.15) with q <= 1 and M1 >= 0.45, so M1 is the heavier star's mass (V1 available).
assert np.all(popF["M1"] >= popF["M2"])

# ---- TWR1's per-pair boost: constants, CW1's solver with CQ1's one line (build / Screened), SPQ and gam_pair, from twr1.py
TWR1_SRC = open(os.path.join(REPO, "closure_2026_12_08/TWR1_tidal_window_reopened/twr1.py")).read()
SRC_TC = sl(TWR1_SRC, "G, MS, AU, CL = 6.6743e-11", "PLAN = {")
SRC_TB = sl(TWR1_SRC, "SRC = open(os.path.join(REPO, \"cw_lanes_2026_11_04", "def qcurve(sv):")
SRC_TG = sl(TWR1_SRC, "SPQ = {foot: Screened(", "def vt_custom(pop, gv):")
# MUT for the solver build is False in both runs: SPQ has rscr = 0, so CQ1's in-solver line never acts on gamma_PQ,avg.
# The lane's MUTATE is the per-pair inequality in gam_pair (MUT below), exactly TWR1's own pair-rule mutation.
NS_T = dict(np=np, math=math, os=os, json=json, brentq=brentq, erf=erf, CubicSpline=CubicSpline, REPO=REPO,
            RB=os.path.join(REPO, "rebuild_2026_10_22"), MUT=False)
exec(compile(SRC_TC, "twr1.py:constants", "exec"), NS_T)
exec(compile(SRC_TB, "twr1.py:build", "exec"), NS_T)
# TWR1: GP, MSP = wbp.G, wbp.MSUN of the frozen pipeline; PL is that same pinned file exec'd by XR22_common.load_pipeline
NS_T.update(GP=PL["G"], MSP=PL["MSUN"], MUT=MUT)
exec(compile(SRC_TG, "twr1.py:gam_pair", "exec"), NS_T)
SPQ, gam_pair, A0T, T_HOST = NS_T["SPQ"], NS_T["gam_pair"], NS_T["A0"], NS_T["T_HOST"]
P(f"  [peak RSS after the TWR1 solver {peak_gb():.3f} GB]")
P(f"TWR1 slices exec'd: A0 {A0T}; T_host {T_HOST:.6g}; GP {PL['G']}, MSP {PL['MSUN']}; per-pair x = (g_true / a0)^-1/2 = r_3D / sqrt(G M_tot / a0)")

def bare_gamma(pop, foot):
    """the same boost with no screen: gamma_PQ,avg(x) at x = r_3D / r_M (TWR1's x)"""
    return SPQ[foot].gamma_avg((pop["g_true"] / A0T[foot]) ** -0.5)

def r_s_info(pop, T, var="S"):
    """r_s as gam_pair forms it (information only: per-bin shares; cross-checked against gam_pair's own screened fraction)"""
    return (2 * PL["G"] * (pop["M1"] if var == "V1" else pop["Mt"]) * PL["MSUN"] / (T - T_HOST)) ** (1 / 3)

def template(B, foot, sb=None):
    return np.array([r["ratio"] for r in (sb or sepbins)(B, foot, boot=4)])

def shares(pop, T, var="S"):
    sk = pop["s_obs"] / PL["KAU"]; rs = r_s_info(pop, T, var); out_ = (pop["r3d"] < rs) if MUT else (pop["r3d"] > rs)
    return [float(np.mean(out_[(sk >= lo) & (sk < hi)])) for lo, hi in zip(SEPBINS[:-1], SEPBINS[1:])], float(1 - np.mean(out_))

# ---- K2
P("\n== K2: gamma_PQ,avg against CW1's printed curves; r_s = 0 boost equals the unscreened one")
CW1J = json.load(open(os.path.join(REPO, "cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.json")))
CW1OUT = open(os.path.join(REPO, "cw_lanes_2026_11_04/CW1_wide_binary_seal_dr4/cw1.out")).read().splitlines()
e2a, nprint = 0.0, 0
for f in FOOT:
    for m in (0.5, 1.0, 1.5, 2.5):
        cu = CW1J["curves"][f"{f}|1.9e-10|M{m}|PQ"]; mine = SPQ[f].gamma_avg(np.array(cu["x"]))
        e2a = max(e2a, float(np.max(np.abs(mine / np.array(cu["avg"]) - 1))))
    # the printed line: "[foot] g_obs 1.9e-10 ...", then "M 1.0 Msun ...", then "PQ    avg  ..." (3 decimals)
    i0 = [i for i, l in enumerate(CW1OUT) if l.startswith(f"[{f}] g_obs 1.9e-10")][0]
    iM = [i for i in range(i0, i0 + 40) if CW1OUT[i].strip().startswith("M 1.0 Msun")][0]
    pl = CW1OUT[iM + 1]; assert pl.strip().startswith("PQ    avg")
    printed = [float(v) for v in pl.split("avg")[1].split("par")[0].split()]
    mine = SPQ[f].gamma_avg(np.array(CW1J["curves"][f"{f}|1.9e-10|M1.0|PQ"]["x"]))
    okp = [f"{v:6.3f}".strip() for v in mine] == [f"{v:.3f}" for v in printed]; nprint += okp
    P(f"  [{f}] CW1 printed (cw1.out, g_obs 1.9e-10, M 1.0 Msun, PQ avg, s 1-30 kAU): {printed}; this lane {np.round(mine, 3).tolist()}; equal at 3 decimals: {okp}")
e2b = 0.0
for f in FOOT:
    g0, _ = gam_pair(popF, f, 0.0); e2b = max(e2b, float(np.max(np.abs(g0 - bare_gamma(popF, f)))))
check("K2", e2a <= 1e-12 and nprint == 2 and e2b == 0.0,
      f"gamma_PQ,avg at CW1's stored x reproduces cw1.json curves '<foot>|1.9e-10|M<m>|PQ' avg (M 0.5/1/1.5/2.5, both footings), max rel {e2a:.1e} "
      f"(line 1e-12), and CW1's printed PQ avg row at M 1.0 (cw1.out) to its 3 decimals on {nprint}/2 footings; with r_s = 0 (T* = 0) the per-pair "
      f"boost equals the unscreened gamma_PQ,avg(r_3D / r_M) exactly, max |d| {e2b:.1e}")

# ---- templates
P("\n== Templates (per footing; ARA6's sepbins, boot 4, seed 5); bins 2-3, 3-5, 5-7, 7-10, 10-15, 15-20, 20-30 kAU")
TPL, SHR, SCAN, TW_G = {}, {}, {}, {}
e3 = 0.0
for f in FOOT:
    t_bare = template(bare_gamma(popF, f), f)
    g_inf, fr_inf = gam_pair(popF, f, math.inf); t_all = template(g_inf, f)
    g_zero, _ = gam_pair(popF, f, 0.0); t_zero = template(g_zero, f)
    e3 = max(e3, float(np.max(np.abs(t_all))), float(np.max(np.abs(t_zero - t_bare))))
    P(f"  [{f}] K3 parts: r_s infinite (screened fraction {fr_inf:.4f}) max |T| {np.max(np.abs(t_all)):.1e}; r_s = 0 vs BARE max |d| {np.max(np.abs(t_zero - t_bare)):.1e}")
    g_s, fr_s = gam_pair(popF, f, TSTAR[f]); t_step = template(g_s, f)
    sh, fr_chk = shares(popF, TSTAR[f])
    g_v2, _ = gam_pair(popF, f, TSTAR[f], "V2"); t_v2 = template(g_v2, f)
    g_v1, fr_v1 = gam_pair(popF, f, TSTAR[f], "V1"); t_v1 = template(g_v1, f)
    sh_v1, _ = shares(popF, TSTAR[f], "V1")
    TPL[f] = dict(STEP=t_step.tolist(), BARE=t_bare.tolist(), NEWTON=[0.0] * 7, SMOOTH=SMOOTH[f]["template"], V2=t_v2.tolist(), V1=t_v1.tolist())
    SHR[f] = dict(STEP=sh, V2=sh, V1=sh_v1, screened_fraction_STEP=fr_s, screened_fraction_V1=fr_v1, screened_fraction_check=fr_chk)
    P(f"  [{f}] T* {TSTAR[f]:.6g}: screened fraction {fr_s:.4f} (gam_pair) / {fr_chk:.4f} (r_s recomputed for the shares)")
    for X in ("STEP", "BARE", "NEWTON", "SMOOTH", "V2", "V1"): P(f"      {X:6s} {np.round(TPL[f][X], 4).tolist()}")
    P(f"      share of pairs outside r_s per bin: STEP/V2 {np.round(sh, 4).tolist()}; V1 {np.round(sh_v1, 4).tolist()}")
    # T* scan on TWR1's window grid (family i, Hees line)
    w = TWR1J["windows"][f"{f}|i|hees"]; lo, hi = w["lo"][1], w["hi"][1]
    rows = [r for r in TWR1J["G2"][f]["rows"] if isinstance(r["T"], (int, float)) and lo <= r["T"] <= hi]
    st_ = []; shs = []
    for r in rows:
        gs_, _ = gam_pair(popF, f, r["T"]); st_.append(template(gs_, f).tolist()); shs.append(shares(popF, r["T"])[0])
    SCAN[f] = dict(T=[r["T"] for r in rows], templates=st_, shares=shs, twr1_gamma=[r["mean"] for r in rows], twr1_gamma_ext=[r["ext_mean"] for r in rows], window=[lo, hi])
    fz = [r for r in TWR1J["G2"][f]["rows"] if r["T"] == TSTAR[f]]
    TW_G[f] = fz[0]["mean"] if fz else [g for T_, g in TWR1J["words"][f"{f}|i|hees"]["bisect"] if T_ == TSTAR[f]][-1]
    P(f"  [{f}] T* scan: {len(rows)} grid points in TWR1's window [{lo:.4g}, {hi:.4g}] (family i, Hees); TWR1 pooled gamma at the frozen point {TW_G[f]:.4f}")
    for Tv, t_, g_ in zip(SCAN[f]["T"], st_, SCAN[f]["twr1_gamma"]): P(f"      T* {Tv:.4g}: {np.round(t_, 4).tolist()} (TWR1 gamma {g_:.4f})")
mut_note = "  [MUTATE: expected to FAIL]" if MUT else ""
P(f"  [peak RSS after the templates {peak_gb():.3f} GB]")
check("K3", e3 <= 1e-12, f"every pair screened -> template 0 in every bin; r_s = 0 -> template equals BARE; max |d| {e3:.1e} (line 1e-12){mut_note}")
sh_ok = all(abs(SHR[f]["screened_fraction_STEP"] - SHR[f]["screened_fraction_check"]) <= 1e-12 for f in FOOT)
check("KS", sh_ok, "the shares' r_s reproduces gam_pair's screened fraction (to 1e-12) at both frozen points (information rows' consistency)")

# ---- K4: second population seed (built once; reused by the twins)
P(f"\n== K4: STEP from a second population (seed {POPSEED + 1}, orientation seed {POPSEED + 23})")
popF2 = C.make_population_full(PL, 1_500_000, np.random.default_rng(POPSEED + 1), rng_orient=np.random.default_rng(POPSEED + 23))
P(f"  [peak RSS after the second population {peak_gb():.3f} GB]")
NS_B = dict(np=np, PL=PL, SEPBINS=SEPBINS, EST={f: types.SimpleNamespace(pop=popF2) for f in FOOT})
exec(compile(SRC_SB, "ara6.py:sepbins(second population)", "exec"), NS_B); sepbins2 = NS_B["sepbins"]
TPL2 = {}; e4 = 0.0
for f in FOOT:
    t2s = template(gam_pair(popF2, f, TSTAR[f])[0], f, sepbins2); t2b = template(bare_gamma(popF2, f), f, sepbins2)
    TPL2[f] = dict(STEP=t2s.tolist(), BARE=t2b.tolist())
    d = np.abs(t2s - np.array(TPL[f]["STEP"])) / SB; e4 = max(e4, float(d.max()))
    P(f"  [{f}] second-seed STEP {np.round(t2s, 4).tolist()}; |d| / SB per bin {np.round(d, 3).tolist()}")
    P(f"  [{f}] second-seed BARE {np.round(t2b, 4).tolist()}; |d| / SB per bin {np.round(np.abs(t2b - np.array(TPL[f]['BARE'])) / SB, 3).tolist()}")
check("K4", e4 <= 0.2, f"STEP from the second seed differs from the first by at most {e4:.3f} of DR4's error in any bin (line 0.2)")
RES["n_pairs_seed2"] = int(len(popF2["s_obs"]))
del popF2

# ---- power (templates and errors only)
P("\n== Power: 20,000 Gaussian mocks (default_rng(8), one draw matrix shared by every alternative and footing) with DR4's errors")
Z = np.random.default_rng(8).standard_normal((20000, 7)); CRIT = float(CHI2DIST.isf(0.05, 7)); POW = {}
ek = 0.0
for f in FOOT:
    st = np.array(TPL[f]["STEP"]); POW[f] = {}
    for A in ("NEWTON", "BARE", "SMOOTH", "STEP"):
        mocks = np.array(TPL[f][A])[None, :] + SB[None, :] * Z
        c = np.sum(((mocks - st[None, :]) / SB[None, :]) ** 2, axis=1); pv = CHI2DIST.sf(c, 7)
        for i in range(25): ek = max(ek, abs(make_chi2(mocks[i])(st) - c[i]))
        fr_nf = float(np.mean(pv < 0.05))
        if A == "STEP": POW[f]["STEP_pass_rate"] = 1 - fr_nf
        else: POW[f][A] = dict(power=fr_nf, powered=fr_nf >= 0.80)
    P(f"  [{f}] " + "; ".join(f"{A}: power {POW[f][A]['power']:.4f} -> {'POWERED' if POW[f][A]['powered'] else 'NO POWER'}" for A in ("NEWTON", "BARE", "SMOOTH"))
      + f"; true-model (STEP) pass rate {POW[f]['STEP_pass_rate']:.4f} (nominal 0.95); critical chi2 {CRIT:.4f}")
check("KC", ek <= 1e-9, f"vectorised mock chi2 equals ARA6's exec'd chi2 on the first 25 mocks of every set, max |d| {ek:.1e}")

# ---- twins through the stage 2 grader
P("\n== Twins (planted data through grade_all, the function stage 2 runs on DR4)")
JMEM = dict(templates=TPL, power=POW, scan=SCAN, Tstar=TSTAR, twr1_gamma_frozen=TW_G, smooth={f: dict(L_hat_pc=SMOOTH[f]["L_hat_pc"]) for f in FOOT})
rn = np.random.default_rng(9); TW = {}; twin_ok = True
for f in FOOT:
    n1 = rn.standard_normal(7)
    planted = {"STEP_clean": np.array(TPL2[f]["STEP"]), "STEP_noisy": np.array(TPL2[f]["STEP"]) + SB * n1,
               "BARE_clean": np.array(TPL2[f]["BARE"]), "BARE_noisy": np.array(TPL2[f]["BARE"]) + SB * n1}
    TW[f] = {}
    for nm, dv in planted.items():
        _, R = grade_all(dv, JMEM, f"twin {nm}"); r = R[f]["F1"]
        TW[f][nm] = dict(data=dv.tolist(), chi2=r["chi2"], p=r["p"], word=r["word"], F2={X: R[f]["F2"][X]["word"] for X in R[f]["F2"]})
        if nm.startswith("STEP"): ok = r["word"] == "STEP FITS THE BINS"
        elif nm == "BARE_clean": ok = (r["word"] == "STEP DOES NOT FIT THE BINS") if POW[f]["BARE"]["powered"] else True
        else: ok = True   # noisy planted BARE: information (one draw; can pass with probability 1 - power)
        if nm != "BARE_noisy": twin_ok &= ok
        P(f"  [{f}] planted {nm}: chi2_STEP {r['chi2']:.3f}, p {r['p']:.4g} -> {r['word']}; F2 " + ", ".join(f"{X} {w}" for X, w in TW[f][nm]["F2"].items())
          + ("" if nm == "BARE_noisy" else f"  [{'as required' if ok else 'NOT as required'}]") + ("  (information)" if nm == "BARE_noisy" else "")
          + ("  (BARE not powered: no requirement)" if nm == "BARE_clean" and not POW[f]["BARE"]["powered"] else ""))
check("TWINS", twin_ok, "planted STEP (second seed, clean and one noise draw rng 9) reads STEP FITS on both footings; planted clean BARE reads DOES NOT FIT where POWERED against BARE")

# ---- KR
rss = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1024 ** 3 if sys.platform == "darwin" else 1024 ** 2)
check("KR", rss < 3.5 and (NICE is None or NICE >= 15) and os.environ["OMP_NUM_THREADS"] == "1",
      f"one thread (thread env 1), niceness {NICE} (>= 15), peak RSS {rss:.3f} GB (line 3.5 GB by departure 1; the criteria's line was 2 GB)")

ready = not FAILS and not MUT
P(f"\nfailed checks: {len(FAILS)} {FAILS}; wall {time.time() - T0:.0f} s; peak RSS {rss:.3f} GB")
P("No chi2 of STEP, V1, V2 or the T* scan against DR4's r_b was computed in this stage.")
P(f"STAGE 1: {'READY' if ready else 'NOT READY'}")
if MUT:
    open(os.path.join(HERE, "tws1_stage1_MUTATE.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1)
RES.update(ready=ready, failed=FAILS, RB=np.asarray(RB).tolist(), SB=SB.tolist(), Tstar=TSTAR, templates=TPL, templates_seed2=TPL2, shares=SHR,
           scan=SCAN, twr1_gamma_frozen=TW_G, smooth=SMOOTH, power=POW, crit95_7dof=CRIT, twins=TW, wall_s=time.time() - T0, peak_rss_gb=rss,
           niceness=NICE, note="stage 1 is blind: no chi2 of STEP / V1 / V2 / scan against DR4's r_b")
json.dump(RES, open(os.path.join(HERE, "tws1_stage1.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "tws1_stage1.out"), "w").write("\n".join(OUT) + "\n")
sys.exit(0 if ready else 1)
