#!/usr/bin/env python3
"""MUT2 core: the genome helpers, the extended screen, and the 17-row card.

Reused read-only from MUT1 (committed): the ASG1 slice (carriers, law test set, jet engine,
c_T, class words), CW1's Solver as TWR1 builds it (G1, G3), MASTER_SCREEN's ARA6 bins and
TWR1 S4/EXT pooled fits (G2), MASTER_CHARGE's G11a/G13a stacks, Pal 4 / SPARC class radii.
MUT2 adds: the 2-D screen (mut2_screen), the G10c like-for-like keys L1 and L2 with the
correct point-mass tide, SMR1 route P (information), the derived chameleon/symmetron ESD
(mut2_charge), G13a MID, the RAW13b cell, and the tolerance ladder.
kappa = 1/2 and 5.41 FITTED.  Footings never pooled.  Adopts nothing; changes no gate word.
"""
import os, sys, json, math, hashlib, contextlib, io
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
MUT1 = os.path.join(REPO, "closure_2026_12_09", "MUT1_lagrangian_mutation_search")
sys.path.insert(0, MUT1); sys.path.insert(0, HERE)
import mut1_core as M1
import mut2_screen as SC
import mut2_charge as CH

FOOT = ("canonical", "alt")
ROWS = ["G0", "G1", "G2", "G3", "G4", "G5", "G6", "G7", "G8", "G9", "G10", "G11", "G12", "G13",
        "G14", "G15", "G16"]
G, MSUN, AU, PC, KPC = M1.G, M1.MSUN, M1.AU, M1.PC, M1.KPC
A0 = M1.A0
LMAX = M1.LMAX
LINE_LAW, LINE_CT = 1e-3, 1e-15
PARK = M1.PARK
SHARE = M1.SHARE
GE_SUN, GE_WB = M1.GE_SUN, M1.GE_WB
L95 = M1.L95
LINE_G10C = -0.10
W3_G10C = 0.0344
CI_G10C = {"all": (-0.034, 0.031), "faint": (-0.235, 0.032), "gasrich": (-0.078, 0.084)}
MED_SIG_G10C = 0.161 / math.sqrt(105.0) * 1.2533
BAND = M1.BAND
TOLS = (1.0, 1.5, 2.0, 3.0)

# ---------------------------------------------------------------- the extended screen inside MUT1's graders
def S_member(scr, ctx, a0, ge=0.0):
    return SC.S_of({"scr": scr}, ctx, a0, ge)
M1.S_member = S_member
def S_branch(factors, ctx, a0):
    S = np.ones(np.broadcast(np.asarray(ctx["r"], float), np.asarray(ctx["M"], float)).shape)
    for f in factors:
        S = S * SC.factor_S(f, ctx, a0)
    return np.clip(S, 0.0, 1.0)
M1.S_branch = S_branch
_orig_h = M1.h_shape
def h_shape_ext(shape, x, fac):
    try:
        return SC.h1(shape, x, fac)
    except Exception:
        return _orig_h(shape, x, fac)
M1.h_shape = h_shape_ext

# ---------------------------------------------------------------- genome helpers
def n_fit(g):
    n = 0
    for f in SC.all_factors(g.get("scr")):
        if f["key"] == "V":
            n += 1; continue
        if f["key"] == "2D":
            n += len(SC.PARS2.get(f.get("fam"), []))
        else:
            n += 1                                    # the key's own scale
            n += len(SC.SPARS.get(f.get("shape"), []))
        if f["key"] == "B" and f.get("gamma", 0.0) != 0.0:
            n += 1
    if g.get("scr") and g["scr"]["mode"] == "switch":
        n += 1
    kin = g.get("kin", {"family": "lawF"})
    n += 0 if kin.get("family") == "lawF" else len([k for k in ("c1", "c2") if kin.get(k) not in (None, 0.0)])
    pot = g.get("pot", {"family": "none"})
    n += 0 if pot.get("family") == "none" else (1 if pot.get("family") == "quad" else 2)
    X = g["X"]
    n += {"none": -1, "rules": 0, "action": 0}.get(X, 0)
    ch = g.get("charge", {"sector": "one_modulus", "profile": "none"})
    n += CH.n_fit_charge(ch)
    if X in ("comp", "env"):
        n += 1 + len([k for k in ("p", "q", "rs", "rc", "w", "rc0") if k in (g.get("chg") or {})])
    return n

def canon(g):
    def r6(v):
        return float(f"{v:.6g}") if isinstance(v, float) else v
    def fz(o):
        if isinstance(o, dict):
            return {k: fz(v) for k, v in sorted(o.items()) if not k.startswith("_") and k != "fn"}
        if isinstance(o, (list, tuple)):
            return [fz(v) for v in o]
        return r6(o) if isinstance(o, float) else o
    return json.dumps(fz(g), sort_keys=True)

def member(C="Q", F="simple", E="na", W=(0.0, 0.0), s=1, X="rules", scr=None, chg=None,
           kin=None, pot=None, matter=None, charge=None):
    return dict(C=C, F=F, E=E, W=list(W) if W is not None else None, s=s, X=X, scr=scr, chg=chg,
                kin=kin or {"family": "lawF"}, pot=pot or {"family": "none"},
                matter=matter or {"conformal": 1.0, "disformal": 0.0},
                charge=charge or {"sector": "one_modulus", "profile": "none"})

def factor(key, shape="step", **k):
    f = dict(key=key, shape=shape); f.update(k)
    if key == "B":
        f.setdefault("gamma", 0.0)
    return f

def fac2(fam, vkey="qcos", **p):
    return dict(key="2D", fam=fam, vkey=vkey,
                p={k: (v if isinstance(v, str) else float(v)) for k, v in p.items()})

def single(*fs): return dict(mode="single", gstar=0.0, hi=list(fs), lo=[])
def switch(gs, hi, lo): return dict(mode="switch", gstar=float(gs), hi=list(hi), lo=list(lo))

FORM_B = member(scr=single(factor("B", "step", L=25 * PC)))
AQUAL = member(C="K", E="newton", W=None, X="none", scr=None)

# MUT1's winning member (checkpoint canonical run 1), re-expressed in MUT2's schema
MUT1_WIN = member(scr=switch(1e-10,
                             [factor("B", "gk", L=1894435624931685.0, gamma=0.0),
                              factor("B", "cedge", L=339380792723469.1, gamma=1.0 / 6, m=7.325684741955941)],
                             [factor("B", "step", L=2.744386647747942e18, gamma=0.0)]))

# ---------------------------------------------------------------- health
def health(g, foot, a0x):
    C = g["C"]; why = []; prov = False
    if C in ("K", "D"):
        h = M1.AS["kinetic_health"](g["F"], g["E"])
        if not h["H3"]:
            return False, False, f"kinetic H1 {h['H1']} H2 {h['H2']} (P_X min {h['PXmin']:.3g})"
        if C == "D":
            prov = True; why.append("vector sector NOT EVALUATED")
    elif C == "A":
        prov = True; why.append("AeST sector NOT EVALUATED")
    elif C == "N":
        ok = bool(np.all(np.diff(M1.nu_of(g["F"], M1.YG) * M1.YG) > 0)) and g["F"] != "flipped"
        if not ok:
            return False, False, "QUMOND nu y not increasing"
    elif C == "Q" and g["F"] != "simple":
        return False, False, "Q record graded for the law's F only"
    ok, msg = M1.switch_ok(g.get("scr"), a0x)
    if not ok:
        return False, False, msg
    ku = SC.keys_of(g.get("scr"))
    if SC.has_T(g.get("scr")):
        if C == "Q":
            return False, False, "T-axis screen in Q: GHOST (NOGO2 theorem 1 / GMA1)"
        prov = True; why.append("T-axis derivative key NOT EVALUATED outside Q")
    for f in SC.all_factors(g.get("scr")):
        k = f["key"]
        if k == "B" and C == "Q":
            ok, m = M1.bkey_kinetic_ok([f], a0x)
            if not ok:
                return False, False, m
        elif k in ("Qc", "Qe") and C == "Q":
            pass                                    # HSK1: a one-parameter value key is healthy
        elif k == "Rho":
            ok, N, where = M1.jet_member(f, a0x, foot)
            if not ok:
                return False, False, f"jet growth N T*^2 {N:.3g} in {where}"
        elif k == "Gf":
            if not M1.gf_wellposed(f, a0x):
                return False, False, "gradient key ill-posed"
            if C == "Q":
                prov = True; why.append("Gf khronon symbol NOT EVALUATED")
    okc, whyc = CH.health_charge(g.get("charge"), g, foot, a0x)
    if not okc:
        return False, False, whyc
    if CH.is_provisional(g.get("charge")):
        prov = True; why.append(CH.provisional_note(g.get("charge")))
    if (g.get("charge") or {}).get("profile") == "comp" and g.get("chg"):
        bm = M1.charge_bmax(g["chg"])
        if bm is not None and g["chg"]["A"] * bm > 1.0:
            return False, False, f"comp infeasible: A Bmax {g['chg']['A'] * bm:.3g} > 1"
    if g["X"] == "env":
        prov = True; why.append("charge source (non-conservation) NOT EVALUATED")
    return True, prov, "; ".join(why)

# ---------------------------------------------------------------- Pal 4 (max and min)
def pal4_both(scr, foot, a0x):
    out = []
    rlo = (2 * G * 3e4 * MSUN / 1.660e-28) ** (1 / 3)
    r = np.geomspace(min(rlo, L95[foot]) * 0.999, L95[foot], 200)
    for ge in M1.GE[foot]["P4"]:
        ctx = dict(r=r, M=3e4, T=2 * G * 3e4 * MSUN / r ** 3 + M1.T_HOST,
                   g=np.sqrt((G * 3e4 * MSUN / r ** 2) ** 2 + ge ** 2), rho=0.0 * r)
        S = S_member(scr, ctx, a0x, ge)
        out.append(S)
    S = np.concatenate(out)
    return float(np.max(S)), float(np.min(S))

# ---------------------------------------------------------------- G10c at L1 / L2 / P
def _g10c_rows():
    Q = M1.harness("g10c")
    rows = Q.hud + Q.sp
    for x in rows:
        if x["sample"] == "HUD105":
            x["R_HI"] = x["R"] / 3.0
            x["R_L1"] = 0.923 * x["R_HI"]
        else:
            x["R_HI"] = x["R"] / 0.92
            x["R_L1"] = x["R"]
        x["R_L2"] = 3.0 * x["R_HI"]
        x["R_P"] = 3.0 * x["R_HI"] if x["sample"] == "HUD105" else x["R"]
        for lev in ("L1", "L2", "P"):
            Rl = x["R_" + lev]
            x["g_" + lev] = x["gself"] * (x["R"] / Rl) ** 2
            x["T_" + lev] = 2.0 * x["gself"] * (x["R"] / Rl) ** 2 / Rl   # the correct point-mass tide
        x["Mstar"] = x["gself"] * x["R"] ** 2 / (G * MSUN)
    return Q.hud, Q.sp

def g10c_words(Sh, Ss, hud, sp, faint_idx, gas_idx, widen=1.0):
    def pred(rows, S):
        D = np.array([x["D"] for x in rows]); nu = np.array([x["nu"] for x in rows])
        return D + np.log10(nu / (1.0 + np.asarray(S) * (nu - 1.0)))
    def disp(rows, S):
        nu = np.array([x["nu"] for x in rows])
        return np.log10(nu / (1.0 + np.asarray(S) * (nu - 1.0)))
    med_hud = float(np.median(pred(hud, Sh)))
    med_all = float(np.median(pred(sp, Ss)))
    med_f = float(np.median(pred([sp[i] for i in faint_idx], [Ss[i] for i in faint_idx])))
    med_g = float(np.median(pred([sp[i] for i in gas_idx], [Ss[i] for i in gas_idx])))
    rms = float(np.sqrt(np.mean(disp(sp, Ss) ** 2)))
    w = 0.5 * (widen - 1.0)
    words = dict(line105=bool(med_hud >= LINE_G10C - widen * MED_SIG_G10C),
                 all=bool(CI_G10C["all"][0] - w <= med_all <= CI_G10C["all"][1] + w),
                 faint=bool(CI_G10C["faint"][0] - w <= med_f <= CI_G10C["faint"][1] + w),
                 gasrich=bool(CI_G10C["gasrich"][0] - w <= med_g <= CI_G10C["gasrich"][1] + w),
                 rms=bool(rms <= W3_G10C * widen))
    z = (med_hud - LINE_G10C) / MED_SIG_G10C
    return dict(hud_med=med_hud, all_med=med_all, faint_med=med_f, gasrich_med=med_g, rms=rms,
                words=words, n_words=int(sum(words.values())), pass_=bool(all(words.values())), z105=float(z))

_G10 = {}
def g10c_grade(g, foot, a0x, level, use_thost=True, widen=1.0):
    if "rows" not in _G10:
        _G10["rows"] = _g10c_rows()
    hud, sp = _G10["rows"]
    Q = M1.harness("g10c")
    faint_idx = [i for i, x in enumerate(sp) if x["name"] in set(y["name"] for y in Q.faint)]
    gas_idx = [i for i, x in enumerate(sp) if x["name"] in set(y["name"] for y in Q.gasrich)]
    def ctx_of(rows):
        r = np.array([x["R_" + level] for x in rows]); gself = np.array([x["gself"] for x in rows])
        T = np.array([x["T_" + level] for x in rows])
        if use_thost:
            T = T + M1.T_HOST
        return dict(r=r, M=np.array([x["Mstar"] for x in rows]), T=T, g=gself, rho=0.0 * r)
    Sh = S_member(g.get("scr"), ctx_of(hud), a0x, 0.0)
    Ss = S_member(g.get("scr"), ctx_of(sp), a0x, 0.0)
    w = g10c_words(Sh, Ss, hud, sp, faint_idx, gas_idx, widen)
    w["level"] = level; w["use_thost"] = use_thost
    w["S_hud_med"] = float(np.median(Sh)); w["S_sp_med"] = float(np.median(Ss))
    return w

# ---------------------------------------------------------------- G10a on the SPARC rows
def g10a_grade(g, foot, a0x):
    if "rows" not in _G10:
        _G10["rows"] = _g10c_rows()
    hud, sp = _G10["rows"]
    r = np.array([x["R"] for x in sp]); gself = np.array([x["gself"] for x in sp])
    ctx = dict(r=r, M=np.array([x["Mstar"] for x in sp]), T=2 * gself / r + M1.T_HOST, g=gself, rho=0.0 * r)
    S = S_member(g.get("scr"), ctx, a0x, 0.0)
    D = np.array([x["D"] for x in sp]); nu = np.array([x["nu"] for x in sp])
    d = D + np.log10(nu / (1.0 + S * (nu - 1.0)))
    disp = np.log10(nu / (1.0 + S * (nu - 1.0)))
    med = float(np.median(d)); rms = float(np.sqrt(np.mean(disp ** 2)))
    ok = (-0.034 <= med <= 0.031) and rms <= W3_G10C
    return dict(med=med, rms=rms, pass_=bool(ok), S_med=float(np.median(S)))

# ---------------------------------------------------------------- the card
def worst(ws):
    return "FAILS" if "FAILS" in ws else ("NOT GRADED" if "NOT GRADED" in ws else "PASSES")

def tally(row):
    return tuple(sum(1 for w in row if w == t) for t in ("PASSES", "FAILS", "NOT DECIDED", "NOT GRADED"))

def evaluate(g, foot, a0m=None, full=True, stop_iv=True, widen=1.0):
    a0 = A0[foot]; a0x = a0 if a0m is None else a0m
    res = dict(stage=None, why="", num={}, dist={}, carried=[])
    # (i)
    d = M1.law_dev(g, foot, a0m) if g.get("kin", {}).get("family", "lawF") == "lawF" else 1.0
    if g.get("kin", {}).get("family") != "lawF":
        d = kin_law_dev(g, foot, a0m)
    res["num"]["law_dev"] = d; res["dist"]["law"] = d / LINE_LAW
    if not d <= LINE_LAW:
        res.update(stage="i", why=f"law deviation {d:.3g}"); return res
    # (ii)
    ok, prov, why = health(g, foot, a0x); res["prov"] = prov; res["health_why"] = why
    if not ok:
        res.update(stage="ii", why=why); return res
    # (iii)
    gw = M1.AS["gw_dev"](g["C"], tuple(g["W"]) if g["W"] else None)
    res["num"]["cT"] = gw
    if gw is not None and gw > LINE_CT:
        res.update(stage="iii", why=f"|c_T/c - 1| {gw:.3g}"); res["dist"]["cT"] = gw / LINE_CT; return res
    # (iv)
    X = g["X"]; ch = g.get("charge", {"sector": "one_modulus", "profile": "none"})
    g14 = CH.g14_word(ch, g); g7 = CH.g7_word(ch)
    if stop_iv and (g14 == "FAILS" or g7 == "FAILS"):
        res.update(stage="iv", why=f"G14 {g14}, G7 {g7}"); return res
    # (v)
    r = {}; scr = g.get("scr"); C = g["C"]
    ku = SC.keys_of(scr)
    g0a = "PASSES" if (C in ("K", "D", "Q", "A") and (scr is None or not SC.has_T(scr))) else (
        "FAILS" if C in ("N", "NL") else "NOT GRADED")
    if g0a == "PASSES" and C == "Q" and ("B" in ku or "2D" in ku or "Qc" in ku or "Qe" in ku):
        res["carried"].append("G0a (the screen's covariant writing, labelled carried)")
    g0b = CH.g0b_word(ch, g)
    r["G0"] = worst([g0a, g0b])
    # G1 / G3
    su = M1.sun_grade(scr, foot, a0m)
    if SC.has_T(scr):
        tk = M1.tf_sprime(scr, foot, a0x); res["num"]["g1_kernel"] = tk; g1v = tk["total_park"]
    else:
        g1v = su["park"]
    res["num"]["G1_park"] = g1v; res["dist"]["G1"] = g1v
    r["G1"] = "PASSES" if g1v <= 1.0 else "FAILS"
    if g1v <= 1.0 and not CH.fifth_force_ok(ch, g):
        r["G1"] = "FAILS"; res["num"]["thin_shell"] = CH.thin_shell_note(ch, g)
    if "Gf" in ku and r["G1"] == "PASSES":
        r["G1"] = "NOT GRADED"
    res["num"]["planets"] = su["planets"]; res["num"]["ppn"] = su["ppn"]
    res["dist"]["G3"] = su["worst_planet"]; res["dist"]["ppn"] = su["ppn"] / 2.3e-5
    r["G3"] = "PASSES" if (su["worst_planet"] <= 1.0 and su["ppn"] <= 2.3e-5) else "FAILS"
    if r["G3"] == "PASSES" and not CH.fifth_force_ok(ch, g):
        r["G3"] = "FAILS"
    # G2
    g2 = M1.g2_grade(scr, foot, a0x, full=full) if full else dict(chi2=float("nan"), chi2_d=99.0, zmax=None, S4=None, EXT=None, S4_d=99.0, EXT_d=99.0)
    res["num"]["G2"] = {k: v for k, v in g2.items()}
    res["dist"]["bins"] = g2["chi2_d"]; res["dist"]["S4"] = g2["S4_d"]; res["dist"]["EXT"] = g2["EXT_d"]
    r["G2"] = "PASSES" if (g2["chi2_d"] <= widen and g2["S4_d"] <= widen and g2["EXT_d"] <= widen) else "FAILS"
    res["num"]["G2"]["carrier_row"] = "NOT COMPUTABLE (the 0.9000 floor; RGT1's carrier row is not on record)"
    # G4/G5/G9
    r["G4"] = "NOT GRADED" if gw is None else ("PASSES" if gw <= LINE_CT else "FAILS")
    r["G5"] = {"K": "FAILS", "D": "PASSES", "A": "PASSES", "Q": "PASSES", "N": "NOT GRADED",
               "NL": "NOT GRADED", "X": "NOT GRADED"}[C]
    r["G9"] = {"K": "PASSES", "A": "FAILS", "D": "NOT GRADED", "N": "NOT GRADED", "NL": "NOT GRADED",
               "X": "NOT GRADED"}.get(C) if C != "Q" else (
        "PASSES" if (g["W"][0] == 0 and 4 * g["W"][1] <= 1e-4) else "FAILS")
    # G6
    pmax, pmin = pal4_both(scr, foot, a0x)
    res["num"]["pal4_maxS"] = pmax; res["num"]["pal4_minS"] = pmin
    res["dist"]["G6"] = min(pmax / 0.02, (1.0 - pmin) / 0.02 + 1.0)
    r["G6"] = "PASSES" if (pmax <= 0.02 or pmin >= 0.98) else "FAILS"
    # G7/G8
    r["G7"] = g7
    r["G8"] = "PASSES" if not prov else "NOT GRADED"
    if SC.has_T(scr) and C == "Q":
        r["G8"] = "FAILS"
    # G10
    ga = g10a_grade(g, foot, a0x); res["num"]["G10a"] = ga
    res["dist"]["G10a"] = max(ga["rms"] / W3_G10C, abs(ga["med"] - 0.0) / 0.033)
    c1 = g10c_grade(g, foot, a0x, "L1", True, widen)
    c2 = g10c_grade(g, foot, a0x, "L2", True, widen)
    cP = g10c_grade(g, foot, a0x, "P", True, widen)
    cL1 = g10c_grade(g, foot, a0x, "L1", False, widen)
    cL2 = g10c_grade(g, foot, a0x, "L2", False, widen)
    res["num"]["G10c"] = dict(L1=c1, L2=c2, P=cP, L1_noThost=cL1, L2_noThost=cL2)
    res["dist"]["G10c_L1"] = max(1.0 - c1["z105"], 99.0 if not c1["words"]["rms"] else 1.0)
    oc = c1["pass_"] and c2["pass_"]
    r["G10"] = worst([("PASSES" if ga["pass_"] else "FAILS"), ("PASSES" if oc else "FAILS")])
    # G11 / G13
    if ch["profile"] in ("comp", "env"):
        gg = dict(g, X=("comp" if ch["profile"] == "comp" else "env"))
        cc = M1.charge_card(gg, foot); res["num"]["charge"] = cc
        if ch["profile"] == "comp" and not cc["feasible"]:
            res.update(stage="ii", why=f"comp infeasible: A Bmax {g['chg']['A'] * cc['bmax']:.3g} > 1"); return res
        r["G11"] = "PASSES" if cc["g11_pass"] else "FAILS"
        r["G13"] = "PASSES" if cc["g13_pass"] else "FAILS"
        res["dist"]["G11a"] = cc["g11_d"]; res["dist"]["G13a"] = cc["g13_d"]
    elif ch["profile"] in ("yukawa", "thinshell"):
        cc = CH.yukawa_card(g, foot, a0x)
        res["num"]["charge"] = cc
        if cc.get("error"):
            res.update(stage="ii", why=cc["error"]); return res
        r["G11"] = "PASSES" if cc["g11_pass"] else "FAILS"
        r["G13"] = "PASSES" if cc["g13_pass"] else "FAILS"
        res["dist"]["G11a"] = cc["g11_d"]; res["dist"]["G13a"] = cc["g13_d"]
    else:
        r["G11"] = "FAILS"; r["G13"] = "FAILS"
    # G12 / G14 / G15 / G16
    lens = {}
    for cl, M, ge in (("Sun", 1.0, GE_SUN), ("WB", 1.5, GE_WB)):
        lens[cl] = M1.r99(scr, M, ge, a0x)
    lens["P4"] = max(M1.r99(scr, 3e4, ge, a0x) for ge in M1.GE[foot]["P4"])
    lens["SP"] = max(M1.r99(scr, M, ge, a0x) for M in (1e7, 1e8, 1e9, 1e10, 1e11) for ge in M1.GE[foot]["SP"])
    res["num"]["lengths_pc"] = {k: v / PC for k, v in lens.items()}
    lmax = max(lens.values())
    mono = all((f["key"] != "2D" and f.get("shape") not in ("band", "notch", "notchedge")) or
               (f["key"] == "2D" and f.get("fam") in ("prod", "tiltband", "qedge", "qband", "uband"))
               for f in SC.all_factors(scr))
    r["G12"] = ("PASSES" if lmax <= LMAX * (1 + 1e-9) else ("FAILS" if C == "NL" else "NOT GRADED")) if mono else "NOT GRADED"
    r["G14"] = g14; r["G15"] = "NOT DECIDED"
    r["G16"] = "NOT DECIDED" if lmax <= LMAX * (1 + 1e-9) else "NOT GRADED"
    row = tuple(r[k] for k in ROWS)
    res.update(stage="card", row=dict(zip(ROWS, row)), tally=tally(row))
    res["ladder"] = ladder(res)
    return res

def kin_law_dev(g, foot, a0m=None):
    """A PySR F(X) = X + c1 X^2 + c2 X^3: its nu(y) from the algebraic mu; the law line."""
    kin = g.get("kin", {}); c1 = kin.get("c1", 0.0); c2 = kin.get("c2", 0.0)
    a0 = A0[foot]
    worst = 0.0
    for T in M1.AS["TEST"]:
        y = np.asarray(T["gN"]) / a0
        # mu(x) from F(X)=X+c1X^2+c2X^3 with X = x^2/2: mu = dF/dX at the solution
        # solve mu(x) x = y with mu = 1 + 2 c1 X + 3 c2 X^2, X = x^2/2
        x = np.maximum(y, 1e-12)
        for _ in range(60):
            X = x * x / 2.0
            mu = 1.0 + 2 * c1 * X + 3 * c2 * X * X
            x = np.where(mu > 1e-9, y / np.maximum(mu, 1e-9), x)
        glaw = M1.nu_law(y) * y * a0
        gm = x * a0
        d = float(np.max(np.abs(gm / glaw - 1)))
        worst = max(worst, d)
    return worst

# ---------------------------------------------------------------- ladder
LADDER_ROWS = {"G1": ["G1"], "G2": ["bins", "S4", "EXT"], "G3": ["G3", "ppn"], "G6": ["G6"],
               "G10": ["G10a", "G10c_L1"], "G11": ["G11a"], "G13": ["G13a"]}
def ladder(res, base_widen=1.0):
    out = {}
    for fac in (1.0, 1.5, 2.0, 3.0):
        row = dict(res["row"])
        for gate, ds in LADDER_ROWS.items():
            vals = [res["dist"].get(k) for k in ds]
            if any(v is None for v in vals):
                continue
            if gate in ("G1", "G3", "G6"):
                continue                              # bounds / words never loosen
            row[gate] = "PASSES" if all(v <= fac for v in vals) else "FAILS"
        out[f"{fac:g}x"] = tally(tuple(row[k] for k in ROWS))
    return out

def score(res):
    stage_rank = {"i": 0, "ii": 1, "iii": 2, "iv": 3, "card": 4}[res["stage"]]
    if res["stage"] != "card":
        return (stage_rank, 0, 0, 0, -math.log10(max(res["dist"].get("law", 1.0), 1.0)))
    t = res["tally"]; pen = 0.0
    for k, v in res["dist"].items():
        if v is not None and v > 1.0 and k != "law":
            pen += math.log10(min(v, 1e6))
    return (stage_rank, t[0], -t[1], -t[3], -pen)

# ---------------------------------------------------------------- the Lagrangian, written out
def lagrangian(g):
    C = g["C"]; kin = g.get("kin", {"family": "lawF"}); pot = g.get("pot", {"family": "none"})
    car = {
        "Q": "S = S_EH[g] + S_ae[u; c1=-c3, c13=%g, c14=%g] (khronon frame u) + S_law[Phi; S] + S_m[psi; g]" % tuple(g["W"] or (0, 0)),
        "A": "S = S_EH + S_AeST[A, phi; c13=%g, c14=%g] + S_law[Phi; S] + S_m[psi; g]" % tuple(g["W"] or (0, 0)),
        "K": "S = S_EH + int sqrt(-g) a0^2/(8 pi G) F(-2X/a0^2) + S_law[Phi; S] + S_m[psi; e^{2 s phi} g], extension %s" % g["E"],
        "D": "S = S_EH + S_vec[A] + int sqrt(-g) a0^2/(8 pi G) F(-2X/a0^2) + S_law[Phi; S] + S_m[psi; disformal g~], extension %s" % g["E"],
        "N": "E = int [ |grad Phi|^2 - 2 grad Phi . grad Phi_N ... ] (non-relativistic QUMOND)",
        "NL": "S = S_EH + S_NL[g] + S_law[Phi; S] + S_m (nonlocal completion; NLW1: the law is lost today)",
        "X": "S = S_EH + int sqrt(-g) [ (d chi)^2/2 + xi chi T_ab T^ab ] + S_law[Phi; S] + S_m (a new auxiliary chi coupled to the tidal tensor)"}[C]
    if kin.get("family") == "lawF":
        F = "F(X): mu = x/(1+x), nu(y) = 1/2 + sqrt(1/4 + 1/y) (the law's own F)"
    else:
        F = "F(X) = X + %.4g X^2 + %.4g X^3 (PySR proposal, %d fitted constants)" % (
            kin.get("c1", 0.0), kin.get("c2", 0.0), len([k for k in ("c1", "c2") if kin.get(k) not in (None, 0.0)]))
    V = {"none": "V(phi) = 0", "quad": "V(phi) = %.4g phi^2/2" % pot.get("m2", 1.0),
         "quartic": "V(phi) = %.4g phi^2/2 + %.4g phi^4/4" % (pot.get("m2", 1.0), pot.get("lam", 1.0))}[pot.get("family", "none")]
    def fstr(f):
        if f["key"] == "B":
            return "%s[x = r/(%.4g pc (M/Msun)^%.4g)%s]" % (f["shape"], f["L"] / PC, f["gamma"],
                                                             (", " + ", ".join("%s=%.4g" % (k, f[k]) for k in SC.SPARS[f["shape"]])) if SC.SPARS[f["shape"]] else "")
        if f["key"] in ("Tf", "T2"):
            return "%s[x = T*/T, T* = %.4g s^-2%s]" % (f["shape"], f["Ts"], ", " + ", ".join("%s=%.4g" % (k, f[k]) for k in SC.SPARS[f["shape"]]) if SC.SPARS[f["shape"]] else "")
        if f["key"] in ("Qc", "Qe"):
            return "%s[x = %s / %.4g%s]" % (f["shape"], "g_self/a0" if f["key"] == "Qc" else "g_self/(0.015 a0)", f["qs"],
                                            ", " + ", ".join("%s=%.4g" % (k, f[k]) for k in SC.SPARS[f["shape"]]) if SC.SPARS[f["shape"]] else "")
        if f["key"] == "Gf":
            return "Gf[x = %.4g m s^-2/|g|]" % f["gs"]
        if f["key"] == "Rho":
            return "Rho[x = %.4g s^-2/(4 pi G rho)]" % f["Ts"]
        if f["key"] == "V":
            return "V[step(r/(r_M sqrt(%.0e/2)))]" % f["alpha"]
        if f["key"] == "2D":
            return "%s[u = log10 T, v = log10 %s; %s]" % (f["fam"], "g_self/a0" if f["vkey"] == "qcos" else "g_self/(0.015 a0)",
                                                          ", ".join("%s=%.4g" % (k, v) for k, v in f["p"].items()))
        return str(f)
    scr = g.get("scr")
    if scr is None:
        ss = "S = 1 (no screen)"
    elif scr["mode"] == "switch":
        ss = "S = { %s  if g_e >= %.3g m s^-2 ;  %s  otherwise }" % (
            " x ".join(map(fstr, scr["hi"])) or "1", scr["gstar"], " x ".join(map(fstr, scr["lo"])) or "1")
    else:
        ss = "S = " + (" x ".join(map(fstr, scr["hi"])) or "1")
    ch = g.get("charge", {"sector": "one_modulus", "profile": "none"})
    chs = CH.lagrangian_charge(ch, g)
    return dict(carrier=car, kinetic=F, potential=V, matter="S_m[psi; e^{2 beta phi} g] (conformal beta = %.3g; disformal %.1e)" % (
        g.get("matter", {}).get("conformal", 1.0), g.get("matter", {}).get("disformal", 0.0)),
                screen="the law sector multiplied by " + ss, cold_sector=chs,
                n_fit=n_fit(g))
