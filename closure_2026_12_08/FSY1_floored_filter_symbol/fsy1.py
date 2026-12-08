#!/usr/bin/env python3
"""FSY1 (FSY1_CRITERIA.md 5241f13005; DEPARTURES.md 7a286d5414): a floored filter symbol F_eta = eta + (1 - eta) G,
Mars line against A5's 10 e-fold growth line.

  OMP_NUM_THREADS=1 nice -n 15 python3 -I -B fsy1.py                 -> fsy1.json, fsy1.out
  FSY1_MUTATE=1 OMP_NUM_THREADS=1 nice -n 15 python3 -I -B fsy1.py   -> fsy1_MUTATE.json, fsy1_MUTATE.out (no 1/eta)

SFA1's operators are text-sliced from sfa1.py and executed after a sha256 check (they check their own pins).
Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and ell FITTED. Footings never pooled.
"""
import sys
sys.dont_write_bytecode = True
import os, math, json, hashlib
import numpy as np
from scipy.optimize import brentq
from scipy.special import erf
from scipy.interpolate import CubicSpline, RegularGridInterpolator

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
MUT = os.environ.get("FSY1_MUTATE") == "1"
SFA1 = os.path.join(REPO, "closure_2026_12_08/SFA1_symmetric_filter_action/sfa1.py")
SFA1_SHA = None   # set below from the file at its committed state; printed
SFR1A2 = os.path.join(REPO, "closure_2026_12_08/SFR1_filter_relativistic_lift/sfr1_a2.py")
A2JSON = os.path.join(REPO, "closure_2026_12_08/SFR1_filter_relativistic_lift/sfr1_a2.json")
A1JSON = os.path.join(REPO, "closure_2026_12_08/SFA1_symmetric_filter_action/sfa1_a1.json")
ELL = 6.978305848598663                       # kAU, the A1 grid point RGT2 calls 6.978
INFO_ELL = {"canonical": 6.731703824144982, "alt": 7.1049741144267875}
ETAS = [0.0] + [10 ** (-7 + i / 7) for i in range(43)] + [1.0]       # 1e-7 .. 1e-1, 7 per decade; 0 and 1
V_SUN, KAU_M, YR = 3.7e5, 1.495978707e14, 3.15576e7
OUT, RES, FAILS = [], {"mutate": MUT}, []
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(name, ok, msg):
    P(f"  [{'PASS' if ok else 'FAIL'}] {name}: {msg}"); RES.setdefault("checks", {})[name] = dict(ok=bool(ok), msg=msg)
    if not ok: FAILS.append(name)
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()

# ------------------------------------------------------------ D1 (sympy, departure D1)
import sympy as sp
src = open(SFR1A2).read(); RES["sfr1_a2_sha256"] = sha(SFR1A2)
ns = {"sp": sp}
exec(src[src.index("k, w, m, a, Ph"):src.index("kin, ratio, Pi = analyse")], ns)
k, w, F, FC = ns["k"], ns["w"], ns["F"], ns["FC"]
ok = True; rows = []
for fa, fw in ((1, F * FC), (1, -F * FC), (-1, F * FC), (-1, -F * FC)):
    kin, ratio, Pi = ns["analyse"](fa, FC, fw)
    r1 = sp.simplify(kin / (k ** 2 * w) - F ** 2); r2 = sp.simplify(ratio - (1 + F ** 2 * ns["m"]))
    rows.append(dict(F_A=str(fa), F_W=str(fw), kin=str(sp.factor(kin)), kin_minus_F2=str(r1), law_minus_SFA1=str(r2)))
    ok &= (r1 == 0) and (r2 == 0)
k1 = ns["analyse"](1, 1, 1)[0]; ok &= sp.simplify(k1 - k ** 2 * w) == 0
P("FSY1 " + ("MUTATE (growth without 1/eta)" if MUT else "") + "; kappa = 1/2, 5.41, ell FITTED")
for r in rows: P(f"  D1 branch F_A={r['F_A']}, F_W={r['F_W']}: kinetic = {r['kin']}; kinetic/(k^2 w) - F^2 = {r['kin_minus_F2']}; law - SFA1 = {r['law_minus_SFA1']}")
check("D1", ok, "on every law-keeping branch kinetic = F^2 k^2 w and the law is SFA1's; F = 1 gives the unfiltered k^2 w. "
      "With the background charge rho~ fixed, omega^2 = rho~ / (w F(k)^2)")
RES["D1"] = rows

# ------------------------------------------------------------ SFA1's operators (text slice, executed unchanged)
S = open(SFA1).read(); RES["sfa1_sha256"] = sha(SFA1)
blk = S[S.index("# ------------------------------------------------------------------ K0 pins"):S.index("def nodes(sv, lo=1e-3")]
NS = dict(np=np, math=math, os=os, json=json, hashlib=hashlib, sys=sys, brentq=brentq, erf=erf, CubicSpline=CubicSpline,
          RegularGridInterpolator=RegularGridInterpolator, REPO=REPO, HERE=os.path.dirname(SFA1), __file__=SFA1, P=P, check=check, RES={}, FAILS=FAILS)
exec(compile(blk, "sfa1.py:operators", "exec"), NS)
A0, G, MS, AU, GCAS, KAU = NS["A0"], NS["G"], NS["MS"], NS["AU"], NS["GCAS"], NS["KAU"]
PLAN, SW, eta_newton = NS["PLAN"], NS["SW"], NS["eta_newton"]
if FAILS: P("SFA1 pins failed; stop"); sys.exit(1)


def brackets(f, ell):
    """Signed anomalous radial (inward) accelerations at each planet, m/s^2, for the four brackets."""
    a0 = A0[f]; rM = math.sqrt(G * MS / a0); xi = ell * KAU / rM; eta_e = eta_newton(GCAS, a0)
    sv_f = SW["GA"](eta_e, xi); sv_0 = SW["GA"](eta_e, None)
    nc_ff = NS["ncen"](sv_f, "GA", xi); nc_0f = NS["ncen"](sv_0, "GA", xi)
    out = {}
    for nm, (r, line) in PLAN.items():
        x = r * AU / rM; gN = G * MS / (r * AU) ** 2
        lin = lambda nc: a0 * (4 * math.pi / 3) * x * nc
        out[nm] = dict(line=line,
                       GmG=lin(nc_ff),                                                         # SFA1's GA
                       Gm=lin(nc_0f),                                                          # outer filter, unfiltered phantom
                       mG=(float(sv_f.gamma_avg(np.array([x]))[0]) - 1) * gN,                  # inner filter only (hedgehog)
                       m=(float(sv_0.gamma_avg(np.array([x]))[0]) - 1) * gN,                   # unfiltered law
                       analytic_m=a0 * (gN / a0) * (float(NS["nu"](gN / a0)) - 1))
    return out


def planets(B, eta):
    rat = {}
    for nm, b in B.items():
        a = (1 - eta) ** 2 * b["GmG"] + eta * (1 - eta) * (b["Gm"] + b["mG"]) + eta ** 2 * b["m"]
        rat[nm] = abs(a) / b["line"]
    return rat


A2 = json.load(open(A2JSON))["numbers"]
def band(f, ell):
    e = [x for x in A2 if x["foot"] == f and abs(x["ell_kAU"] - ell) < 1e-3]
    assert len(e) == 1, (f, ell); return e[0]


def growth(f, ell, eta, v=V_SUN, chord=2.0):
    b = band(f, ell); G0 = math.sqrt(abs(b["rho_min"]) / b["w"])
    Gm = G0 if MUT else G0 / max(eta, 1e-300)
    return Gm * chord * b["r_kAU"] * KAU_M / v, 1 / G0 / YR / 1e6


def lane(f, ell, label, record=None):
    B = brackets(f, ell); res = {"ell": ell, "brackets": B, "grid": []}
    for eta in ETAS:
        pr = planets(B, eta); e, _ = growth(f, ell, eta)
        res["grid"].append(dict(eta=eta, planets=pr, worst=max(pr.values()), pl_ok=max(pr.values()) <= 1, gain=e, gr_ok=e <= 10,
                                gain_v300=growth(f, ell, eta, 3.0e5)[0], gain_v450=growth(f, ell, eta, 4.5e5)[0],
                                gain_r=growth(f, ell, eta, chord=1.0)[0]))
    g = res["grid"]; pz = [x for x in g if 0 < x["eta"] < 1]
    plp = [x["eta"] for x in pz if x["pl_ok"]]; grp = [x["eta"] for x in pz if x["gr_ok"]]
    res["eta_P"] = max(plp) if plp else None
    res["P_interval"] = bool(plp) and all(x["pl_ok"] for x in pz if x["eta"] <= res["eta_P"])
    res["eta_H"] = min(grp) if grp else None
    both = [x["eta"] for x in pz if x["pl_ok"] and x["gr_ok"]]
    res["window"] = [min(both), max(both)] if both else None
    # slope of log(anomaly - eta0 part) at small eta, from the bracket sum (information)
    sl = {}
    for nm, b in B.items():
        lin_part = b["Gm"] + b["mG"] - 2 * b["GmG"]
        sl[nm] = dict(eta1_coeff_over_line=abs(lin_part) / b["line"], eta2_coeff_over_line=abs(b["m"] - b["Gm"] - b["mG"] + b["GmG"]) / b["line"],
                      dominant_eta1_term="mG" if abs(b["mG"]) > abs(b["Gm"]) else "Gm")
    res["small_eta"] = sl
    _, t0 = growth(f, ell, 1.0)
    res["t_grow_eta1_Myr"] = t0
    P(f"[{f:9s}] {label} ell {ell:.3f} kAU: eta_P {res['eta_P']} (interval {res['P_interval']}), eta_H {res['eta_H']}, window {res['window']}")
    for nm, b in B.items():
        P(f"    {nm:6s} GmG {b['GmG']:+.3e}  Gm {b['Gm']:+.3e}  mG {b['mG']:+.3e}  m {b['m']:+.3e}  analytic m {b['analytic_m']:+.3e}  "
          f"(line {b['line']:.2e}); eta^1 coeff/line {sl[nm]['eta1_coeff_over_line']:.3e}, eta^2 coeff/line {sl[nm]['eta2_coeff_over_line']:.3e}")
    return res


R = {}
for f in ("canonical", "alt"):
    R[f] = lane(f, ELL, "primary")
    # controls
    g0 = R[f]["grid"][0]; rec = json.load(open(A1JSON))["rows"][f"{f}|{ELL!r}"]["planets"]
    check(f"K1[{f}]", all(abs(g0["planets"][nm] / rec[nm] - 1) <= 0.01 for nm in rec),
          "eta 0 = SFA1 GA: " + ", ".join(f"{nm} {g0['planets'][nm]:.4f} vs {rec[nm]:.4f}" for nm in rec))
    B = R[f]["brackets"]
    check(f"K2[{f}]", all(abs(B[nm]["m"] / B[nm]["analytic_m"] - 1) <= 0.05 for nm in B),
          "eta 1 = analytic a0 y (nu - 1): " + ", ".join(f"{nm} {B[nm]['m']:.4e} vs {B[nm]['analytic_m']:.4e}" for nm in B))
    t_rec = band(f, ELL)["t_grow_Myr"]
    check(f"K3[{f}]", abs(R[f]["t_grow_eta1_Myr"] / t_rec - 1) <= 0.01, f"growth time at eta 1 {R[f]['t_grow_eta1_Myr']:.4f} vs A2 {t_rec:.4f} Myr")
    R[f]["info_A1b"] = lane(f, INFO_ELL[f], "info A1b")
    # words
    if FAILS: R[f]["word"] = "NOT EVALUABLE"
    elif R[f]["window"]: R[f]["word"] = "A FLOOR WINDOW EXISTS"
    else: R[f]["word"] = "NO FLOOR WINDOW"
    eH, eP = R[f]["eta_H"], R[f]["eta_P"]
    R[f]["shortfall_dex"] = (math.log10(eH / eP) if (eH and eP and not R[f]["window"]) else None)
    R[f]["lean"] = {"lH": round(math.log10(eH) * 1e4) if eH else None, "lP": round(math.log10(eP) * 1e4) if eP else None}
    P(f"  [{f}] WORD: {R[f]['word']}  (eta_H {eH}, eta_P {eP}, window {R[f]['window']}, shortfall dex {R[f]['shortfall_dex']})")
RES["lanes"] = R; RES["failed"] = FAILS
name = "fsy1_MUTATE" if MUT else "fsy1"
json.dump(RES, open(os.path.join(HERE, f"{name}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"{name}.out"), "w").write("\n".join(OUT) + "\n")
