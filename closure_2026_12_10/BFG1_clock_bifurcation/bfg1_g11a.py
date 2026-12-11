"""BFG1 part D, groups: G11a graded with the record's harness (GLX1's glx1_core.py prefix, exec'd read only, which loads
ISO1 / KRR1) on layout BFG: the law capped at the share inside the orbit-count lock radius x_lock (N_orb = N_c), the
record's FZS1 junction to the reference shape outside. Spec: FROZEN_CRITERIA.md. K1: C0 and C2 reproduce GLX1.
K2: the junction reproduces every rgk1 mode-1 node; BFG with x_lock := the node's x_set equals C0.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Adopts nothing; changes no gate word. No network."""
import os, sys, json, math, time
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import quad

sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
GLX = os.path.join(REPO, "closure_2026_12_09", "GLX1_g11a_cold_layout_neighbours", "glx1_core.py")
SRC = open(GLX).read(); CUT = SRC.index("# ================= K0 and the ladder (step 1)")
D = {"__file__": os.path.join(HERE, "bfg1_g11a_glx1_prefix.py"), "__name__": "glx1_prefix"}
exec(compile(SRC[:CUT], GLX, "exec"), D)
P, NS, E, node, LAY, comps, run_cc, FOOTS = D["P"], D["NS"], D["E"], D["node"], D["LAY"], D["comps"], D["run_cc"], D["FOOTS"]
LOG = D["LOG"]; T0 = time.time()
OUT = dict(lane="BFG1", part="D groups (G11a)", checks={}, runs={}, xlock={})

H0 = 67.4e3 / 3.0856775814913673e22; OL = 0.6847; OM = 1 - OL
t0 = quad(lambda a: 1.0 / (a * H0 * math.sqrt(OM / a ** 3 + OL)), 1e-12, 1.0, limit=200)[0]
G_SI, MS_, MPC_ = NS["G"], NS["MS"], NS["MPC"]
Mph, m_nfw = E.Mph, E.m_nfw
NC = {"v": 1.0}

def N_orb(x, Mb, rM_m, X):
    r = x * rM_m; V = math.sqrt(G_SI * Mb * MS_ * (1.0 + min(float(Mph(x)), X)) / r)
    return t0 * V / (2 * math.pi * r)

def x_lock(Mb, rM_m, X, Nc):
    f = lambda lx: N_orb(math.exp(lx), Mb, rM_m, X) - Nc
    lo, hi = math.log(1e-3), math.log(1e6)
    if f(hi) > 0: return math.exp(hi)
    return math.exp(brentq(f, lo, hi, xtol=1e-12))

def junction(p, xset):
    X, xs, xta, mt = p["X"], p["xs"], p["xta"], p["mt"]
    CR = lambda x: X * m_nfw(min(x, xta) / xs) / mt
    Cin = min(float(Mph(xset)), X); CRs = CR(xset); t = (X - Cin) / (X - CRs) if X - CRs > 0 else 0.0
    return Cin, CRs, t

def bfg_cold(p, x, xl):
    X, xs, xta, mt = p["X"], p["xs"], p["xta"], p["mt"]
    xset = min(xl, xta); Cin, CRs, t = junction(p, xset)
    CR = X * m_nfw(np.minimum(x, xta) / xs) / mt
    law = np.minimum(Mph(x), X)
    return np.where(x <= xset, law, np.minimum(Cin + t * (CR - CRs), X) if xset < xta else np.minimum(law, X) * 0 + Cin)

XL_LOG = {}
M3_C0 = NS["M3_formB"]
def M3_layout(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    if LAY["name"] not in ("BFG", "BFGSELF"): return M3_C0(f, Mb, z, k, sup, mult, t1)
    lg = math.log10(Mb); p = node(f, "c", lg); rM = NS["rM_Mpc"](Mb, NS["A0"][f])
    xl = p["xset"] if LAY["name"] == "BFGSELF" else x_lock(Mb, rM * MPC_, p["X"], NC["v"])
    XL_LOG[(f, round(lg, 3))] = (xl, xl * rM * 1e3, p["xset"] * rM * 1e3, p["xta"] * rM * 1e3)
    return lambda r, p=p, rM=rM, xl=xl: Mb * (1.0 + bfg_cold(p, np.asarray(r, float) / rM, xl))
NS["M3_formB"] = M3_layout

# ---------------- K2: the junction against every mode-1 rgk1 node; BFGSELF == C0
RG = np.load(os.path.join(REPO, "closure_2026_11_29/RGK1_kids_stack_rows_adopted_rule/rgk1_layout.npz"))
worst = 0.0; n1 = 0
for fi in range(2):
    for vi in range(3):
        for i in range(len(RG["LMG"])):
            for j in range(len(RG["ZG"])):
                if RG["mode"][fi, vi, i, j] != 1: continue
                p = {k: float(RG[k][fi, vi, i, j]) for k in E.KEYS}; Cin, CRs, t = junction(p, p["xset"]); n1 += 1
                worst = max(worst, abs(Cin / p["Cin"] - 1), abs(CRs / p["CRs"] - 1), abs(t / p["t"] - 1))
OUT["checks"]["K2_junction"] = dict(nodes=n1, max_rel=worst, pass_=bool(worst <= 1e-9))
P(f"K2 junction vs {n1} mode-1 rgk1 nodes: max rel {worst:.2e} -> {'PASS' if worst <= 1e-9 else 'FAIL'}")
for f in FOOTS:
    for lg in (10.3, 10.7, 11.1):
        p = node(f, "c", lg); x = np.geomspace(0.01, 2 * p["xta"], 400)
        d = float(np.max(np.abs((1 + bfg_cold(p, x, p["xset"])) / (1 + E.M3(p, x)) - 1)))
        worst = max(worst, d)
    OUT["checks"][f"K2_self|{f}"] = dict(max_rel=d, pass_=bool(d <= 1e-12))
    P(f"K2 BFG(x_lock = x_set) vs C0 [{f}]: max rel {d:.1e}")

ISOJ = json.load(open(os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection", "iso1_g11a.json")))
GJ = json.load(open(os.path.join(REPO, "closure_2026_12_09", "GLX1_g11a_cold_layout_neighbours", "glx1_core.json")))
def short(r): return {h: {c: {k: r[h][c][k] for k in ("chi2", "n", "p", "pass_")} | {g: r[h][c][g]["logA"] for g in D["GROUPS"]} for c in ("CENTRAL", "FAVOURABLE")} | {"word": r[h]["word"]} for h in r}
for f in FOOTS:
    P(f"\n===== {f}  [{time.time() - T0:.0f} s]")
    LAY.update(name="C0", scale=1.0); cc = comps("B", f, 3, "R6cX"); r0 = run_cc("C0 record", cc, "a1", f, hows=("LIN",))
    ref = ISOJ["regrade"][f"R6cX|{f}"]["CENTRAL"]["chi2"]; rel = abs(r0["LIN"]["CENTRAL"]["chi2"] / ref - 1)
    OUT["checks"][f"K1_C0|{f}"] = dict(got=r0["LIN"]["CENTRAL"]["chi2"], ref=ref, rel=rel, pass_=bool(rel <= 1e-9))
    LAY.update(name="C2"); cc2 = comps("B", f, 3, "R6cX"); r2 = run_cc("C2 all off (reference everywhere)", cc2, "a1", f, hows=("LIN",))
    ref2 = GJ["layouts"][f"C2 (bracket, not allowed)|{f}"]["LIN"]["CENTRAL"]["chi2"]; rel2 = abs(r2["LIN"]["CENTRAL"]["chi2"] / ref2 - 1)
    OUT["checks"][f"K1_C2|{f}"] = dict(got=r2["LIN"]["CENTRAL"]["chi2"], ref=ref2, rel=rel2, pass_=bool(rel2 <= 1e-9))
    LAY.update(name="BFGSELF"); ccs = comps("B", f, 3, "R6cX"); rs = run_cc("BFG x_lock = x_set (K2)", ccs, "a1", f, hows=("LIN",))
    rels = abs(rs["LIN"]["CENTRAL"]["chi2"] / r0["LIN"]["CENTRAL"]["chi2"] - 1)
    OUT["checks"][f"K2_BFGSELF_chi2|{f}"] = dict(rel=rels, pass_=bool(rels <= 1e-12))
    OUT["runs"][f"C0|{f}"] = short(r0); OUT["runs"][f"C2|{f}"] = short(r2)
    for nc in (1.0, 0.5, 2.0, 3.0):
        NC["v"] = nc; XL_LOG.clear(); LAY.update(name="BFG"); ccb = comps("B", f, 3, "R6cX")
        rb = run_cc(f"BFG N_c = {nc}", ccb, "a1", f, hows=("LIN", "PAIR", "QNL") if nc == 1.0 else ("LIN",))
        OUT["runs"][f"BFG N_c={nc}|{f}"] = short(rb)
        lens = sorted(XL_LOG.items())
        OUT["xlock"][f"N_c={nc}|{f}"] = [(k[1], v[1], v[2], v[3]) for k, v in lens][:: max(1, len(lens) // 12)]
        P(f"  lock radius (kpc) vs R_set, r_ta at a few nodes [lgMb, R_lock, R_set, r_ta]: " +
          "; ".join(f"{k[1]:.2f} {v[1]:.0f} {v[2]:.0f} {v[3]:.0f}" for k, v in lens[:: max(1, len(lens) // 6)]))
    json.dump(OUT, open(os.path.join(HERE, "bfg1_g11a.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else (float(o) if isinstance(o, (np.floating, np.integer, np.bool_)) else str(o)))
for k, v in OUT["checks"].items(): P(f"check {k}: {v}")
OUT["seconds"] = round(time.time() - T0, 1)
json.dump(OUT, open(os.path.join(HERE, "bfg1_g11a.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else (float(o) if isinstance(o, (np.floating, np.integer, np.bool_)) else str(o)))
open(os.path.join(HERE, "bfg1_g11a.out"), "w").write("\n".join(LOG) + "\n")
