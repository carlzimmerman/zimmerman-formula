"""MBS1 screen of the specification C* (FROZEN_CRITERIA.md, sha256 278eb3b3...). Light compute only.
Usage: python3 -I -B mbs1_screen.py OUT.json [MUTATE]   (MUTATE runs arms M1-M3 beside the main arm)"""
import sys, json, math, os
import numpy as np
from scipy.optimize import brentq
from scipy.stats import chi2, norm

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
C21 = os.path.join(ROOT, "closure_2026_11_21"); C20 = os.path.join(ROOT, "closure_2026_11_20")
G, MSUN, GYR, KPC, MPC, CL = 6.6743e-11, 1.98892e30, 3.15576e16, 3.0856775814913673e19, 3.0856775814913673e22, 2.99792458e8
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
SHARE = 5.41
KIDS = (9.4, 10.45, 10.7, 10.9)
MUTATE = len(sys.argv) > 2 and sys.argv[2] == "MUTATE"

def Xlaw(x): return 2 * x * x / (math.sqrt(1 + 4 * x * x) + 1)
def dXdx(x): return 2 * x / math.sqrt(1 + 4 * x * x)
def xt(X): return math.sqrt(X * (1 + X))
def E_H(X): return (2/3) * X**1.5 * math.asinh(1 / math.sqrt(X)) - (2/3) * math.sqrt(X * (1 + X)) - (4/3) * math.asinh(math.sqrt(X))
def D_vir(X): return (2/3) * X**1.5 * math.asinh(1 / math.sqrt(X)) - (1/6) * math.sqrt(X * (1 + X)) - (5/6) * math.asinh(math.sqrt(X))

def scales(lM, fo):
    Mb = 10 ** lM * MSUN; a0 = A0[fo]
    rM = math.sqrt(G * Mb / a0); vf = (G * Mb * a0) ** 0.25
    return Mb, rM, vf

def D_ta(X, lM, fo, t_gyr):
    Mb, rM, vf = scales(lM, fo)
    M = (1 + 1 / SHARE) * X * Mb
    Rta = ((8 / math.pi ** 2) * G * M * (t_gyr * GYR / 2) ** 2) ** (1 / 3)
    E_ta = -(3 / 5) * X * (1 + 1 / SHARE) * X * rM / Rta          # in eps0 = G Mb^2 / rM
    return E_H(X) - E_ta

out = {"lane": "MBS1", "criteria_sha256": "278eb3b3a3767f453199d8aa7f17fbaeb6d8674fde66fea90ef6f29a04e00b2c",
       "note": "Adopts nothing. kappa = 1/2 FITTED; not theory closed.", "known_answers": {}}

# ---------------- known answers ----------------
cpf = json.load(open(os.path.join(C21, "CPF1_clock_past_the_fold", "cpf1_screen.json")))
q = cpf["known_answers"]["KA2"]["Qta"]
sg = json.load(open(os.path.join(C20, "SLR2a_action_level_keys", "slr2a_k1_MUTATE.json")))
def find_key(d, key):
    if isinstance(d, dict):
        for k, v in d.items():
            if k == key: return v
            r = find_key(v, key)
            if r is not None: return r
    elif isinstance(d, list):
        for v in d:
            r = find_key(v, key)
            if r is not None: return r
    return None
qsg = find_key(sg, "M1_self_gravity_Q_ta_over_Mb")
ka1 = (abs(q["canonical"]["ramp"] - 1.1208) < 1e-4 and abs(q["canonical"]["once"] - 1.5835) < 1e-4 and
       abs(q["alt"]["ramp"] - 1.1209) < 1e-4 and abs(q["alt"]["once"] - 1.5836) < 1e-4 and abs(qsg - 1.727) < 1e-3)
out["known_answers"]["KA1"] = dict(Qta=q, self_gravity=qsg, ok=bool(ka1))
X0 = brentq(D_vir, 2.0, 3.0, xtol=1e-15)
dv595 = D_vir(59.5)
out["known_answers"]["KA2"] = dict(X0=X0, Dvir_59p5=dv595, ok=bool(abs(X0 - 2.366767551578) < 1e-9 and abs(dv595 - 27.2731) < 1e-4))
dta = D_ta(59.5, 10.45, "canonical", 13.8)
out["known_answers"]["KA3"] = dict(Dta=dta, record=19.1535, ok=bool(abs(dta / 19.1535 - 1) < 1e-3))
cbk = json.load(open(os.path.join(C21, "SCR1_black_hole_bookkeeping_dwarf_checks", "cbk1.json")))
ch = np.loadtxt(os.path.join(ROOT, "fable_independent_2026", "data", "desi_dr2_w0wa_thinned", "pantheonplus.txt"))
w = ch[:, 0]; Y = ch[:, 1:3]
mu = np.average(Y, axis=0, weights=w); cov = np.cov(Y.T, aweights=w)
d = np.array([cbk["primary"]["w0"], cbk["primary"]["wa"]]) - mu
m2 = float(d @ np.linalg.solve(cov, d)); p = chi2.sf(m2, 2); sig = float(norm.isf(p / 2))
out["known_answers"]["KA4"] = dict(sigma_PP=sig, record=cbk["primary"]["sigma"]["pantheonplus"], ok=bool(abs(sig - 15.2226) < 1e-3))
rrg = json.load(open(os.path.join(C21, "RRG1_rearrangement_budget", "rrg1_budget.json")))["rows"]
cells = []; ka5 = 0.0
for fo in ("canonical", "alt"):
    for z in (0.0, 0.3):
        for k in (2, 3):
            for lM in KIDS:
                r = rrg["%s|z%.1f|k%d|%s" % (fo, z, k, lM)]
                Cl = Xlaw(r["x_k"]); Cc = cpf["bound"][fo]["%s|%s|%d" % (lM, z, k)]["C_law"]
                ka5 = max(ka5, abs(Cl / Cc - 1))
                cells.append(dict(footing=fo, z=z, k=k, logMb=lM, x_k=r["x_k"], R_k_kpc=r["R_k_kpc"], C_law=Cl, C_R=r["C_R_k"], s_k=r["s_k"]))
out["known_answers"]["KA5"] = dict(max_rel=ka5, ok=bool(ka5 < 1e-3))
KA_OK = all(v["ok"] for v in out["known_answers"].values())
out["all_known_answers_pass"] = KA_OK

# payer budgets (PAY1 pay1_payers.json, rows at Xs = 59.5), in eps0
pay = json.load(open(os.path.join(C20, "PAY1_conversion_energy_ledger", "pay1_payers.json")))["rows"]
SN = {(r["footing"], r["logMb"]): r["SN_J"] / r["eps0_J"] for r in pay if abs(r["Xs"] - 59.5) < 1e-9}
BIND10 = 0.10779835880639303 * 27.2731

MU_OUT, MU_IN_WIN = 8.89e6, {"canonical": 1.00, "alt": 0.765}

def screen(arm):
    res = {"arm": arm, "rows": {}}
    halve = (arm == "M2"); lawdom = (arm == "M3"); noswitch = (arm == "M1")
    per = {}
    for fo in ("canonical", "alt"):
        cs = [c for c in cells if c["footing"] == fo]
        tab = []
        for c in cs:
            Q = 1.727 if lawdom else c["C_R"]
            Dk = Q / c["C_law"]
            B = D_vir(Q) * (0.5 if halve else 1.0)
            Dt = D_ta(Q, c["logMb"], fo, 13.8) * (0.5 if halve else 1.0)
            Mb, rM, vf = scales(c["logMb"], fo)
            rk = c["x_k"] * rM
            rho = Mb / (4 * math.pi * rM * rk ** 2) * dXdx(c["x_k"])      # law's held density at R_k
            K = 4 * math.pi * G
            h_out = K * rho / (MU_OUT / MPC) ** 2 / vf ** 2                 # dust offset at mu_out, in v_f^2
            h_in = K * rho / (MU_IN_WIN[fo] / MPC) ** 2 / vf ** 2          # same charge kept as dust at mu_in (b2)
            tab.append(dict(logMb=c["logMb"], z=c["z"], k=c["k"], Q=Q, C_law=c["C_law"], D=Dk, log10D=math.log10(Dk),
                            amt_ok=abs(math.log10(Dk)) <= 0.10, bill=B, Dta13p8=Dt, T0=Dt <= 0, T1=B <= BIND10,
                            T2=B <= SN[(fo, c["logMb"])], SN_budget=SN[(fo, c["logMb"])], edge_ratio=xt(Q) / c["x_k"],
                            h_over_vf2_mu_out=h_out, h_over_vf2_mu_in=h_in, vf_kms=vf / 1e3))
        n_amt = sum(t["amt_ok"] for t in tab)
        amt = "AMOUNT MET (UPPER BOUND)" if n_amt >= 12 else ("AMOUNT PARTIAL" if n_amt >= 1 else "AMOUNT SHORT")
        tier = None
        for T in ("T0", "T1", "T2"):
            if all(t[T] for t in tab): tier = T; break
        bg = None
        if tier is None:
            Bmax = max(t["bill"] for t in tab); vmax = max(t["vf_kms"] for t in tab) * 1e3
            dOm = 0.006 * Bmax * (vmax / CL) ** 2; xi = dOm / 0.26
            bg = dict(Bmax=Bmax, vf_max_kms=vmax / 1e3, dOmega=dOm, xi_equiv=xi, ok=bool(dOm <= 0.03 and -0.0035 <= xi <= 0.0011))
            tier = "T3" if bg["ok"] else None
        w1g = not noswitch   # S2 empties the dust part and mu_in sits in R1.4's window; M1 keeps mu_out in the held region
        if noswitch:
            w1g_note = "mu_in = mu_out = 8.89e6 per Mpc > ceiling %.3g per Mpc" % MU_IN_WIN[fo]
        else:
            w1g_note = "dust part emptied by S2; mu_in in (0, %.3g] per Mpc" % MU_IN_WIN[fo]
        if not w1g: word = "FAILS AT W1"
        elif amt == "AMOUNT SHORT": word = "FAILS AT T*"
        elif tier is None: word = "NO CANDIDATE (ENERGY)"
        else: word = "CANDIDATE (tier %s)" % tier
        per[fo] = dict(word=word, W1e="met (structural: n = 0 on FRW, BBN, CMB, dark ages; mu_out = 8.89e6)", W1g=w1g,
                       W1g_note=w1g_note, AMT=amt, n_amt=n_amt, tier=tier, BG=bg,
                       counts=dict(T0=sum(t["T0"] for t in tab), T1=sum(t["T1"] for t in tab), T2=sum(t["T2"] for t in tab)),
                       bill_range=[min(t["bill"] for t in tab), max(t["bill"] for t in tab)],
                       Dta_range=[min(t["Dta13p8"] for t in tab), max(t["Dta13p8"] for t in tab)],
                       D_range=[min(t["D"] for t in tab), max(t["D"] for t in tab)],
                       edge_range=[min(t["edge_ratio"] for t in tab), max(t["edge_ratio"] for t in tab)],
                       h_mu_out_max=max(t["h_over_vf2_mu_out"] for t in tab),
                       h_mu_in_range=[min(t["h_over_vf2_mu_in"] for t in tab), max(t["h_over_vf2_mu_in"] for t in tab)],
                       cells=tab)
    res["per_footing"] = per
    return res

out["main"] = screen("main")
if MUTATE:
    out["mutate"] = {a: screen(a) for a in ("M1", "M2", "M3")}
    mw = out["main"]["per_footing"]
    out["mutate_bites"] = {a: {fo: out["mutate"][a]["per_footing"][fo]["word"] != mw[fo]["word"] for fo in mw} for a in out["mutate"]}
out["lane_word"] = ("NO VERDICT (known answer failed)" if not KA_OK else
                    {fo: out["main"]["per_footing"][fo]["word"] for fo in ("canonical", "alt")})
json.dump(out, open(sys.argv[1], "w"), indent=1, default=float)

# ---------------- print ----------------
print("MBS1 screen; criteria sha256", out["criteria_sha256"])
for k, v in out["known_answers"].items():
    print(k, "PASS" if v["ok"] else "FAIL", {a: b for a, b in v.items() if a != "ok"})
def show(res):
    print("== arm", res["arm"])
    for fo, P in res["per_footing"].items():
        print("[%s] WORD: %s | W1g %s (%s) | %s (%d/16) | tier %s | counts %s" % (fo, P["word"], P["W1g"], P["W1g_note"], P["AMT"], P["n_amt"], P["tier"], P["counts"]))
        print("   bill D_vir(Q) %.3f-%.3f M_b v_f^2; D_ta(13.8 Gyr) %.3f-%.3f; D %.3f-%.3f; edge x_t/x_k %.3f-%.3f" % (*P["bill_range"], *P["Dta_range"], *P["D_range"], *P["edge_range"]))
        print("   dust offset at R_k: h/v_f^2 <= %.3e at mu_out; %.3e-%.3e if kept as dust at mu_in (b2)" % (P["h_mu_out_max"], *P["h_mu_in_range"]))
        if P["BG"]: print("   BG", P["BG"])
        if res["arm"] == "main":
            for t in P["cells"]:
                print("   lM %5.2f z %.1f k %d  Q %7.3f C_law %7.3f D %.3f (%+.3f dex) bill %6.3f Dta %+7.3f SN %7.2f T0 %d T1 %d T2 %d edge %.3f" % (
                    t["logMb"], t["z"], t["k"], t["Q"], t["C_law"], t["D"], t["log10D"], t["bill"], t["Dta13p8"], t["SN_budget"], t["T0"], t["T1"], t["T2"], t["edge_ratio"]))
show(out["main"])
if MUTATE:
    for a in ("M1", "M2", "M3"): show(out["mutate"][a])
    print("MUTATE bites (word changed):", out["mutate_bites"])
print("LANE WORD:", out["lane_word"])
print(out["note"])
