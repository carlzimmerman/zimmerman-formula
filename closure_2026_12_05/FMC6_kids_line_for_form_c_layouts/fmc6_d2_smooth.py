#!/usr/bin/env python3
"""FMC6 D2 RERUN (POST HOC; shells smoothed over 0.02 in ln x because the harness projects thin shells with errors up to 11 %, fmc6_shell_check.out): FMC6 (FROZEN_CRITERIA.md, origin 095e11be33): which form C galaxy layouts survive KiDS lensing around host-free lenses?
ISO1's harness for HF230 (iso1_g11a.py exec'd read-only up to its OLD_NB line, as KSY1 / HFG1 do), with a layout hook on
M3_formB; HFG1's own data form (KSY1's staging sums and profile(), copied verbatim; kappa_b; B21 correlation x jackknife
variances); KRR1's grade.
  nice -n 17 python3 -I -B fmc6.py   -> fmc6.json / fmc6.out
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Form B stays adopted. Adopts nothing. No download."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.stats import chi2 as CHI2

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
ISOD = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection"); ISO = os.path.join(ISOD, "iso1_g11a.py")
KSYD = os.path.join(REPO, "closure_2026_12_03", "KSY1_kids_outer_systematics"); HFGJ = os.path.join(REPO, "closure_2026_12_04", "HFG1_host_free_g11a_own_errors", "hfg1.json")
NL = 181477; NP = 50; T0 = time.time(); OUT = []
def P(s=""): OUT.append(s); print(s, flush=True)
RES = dict(lane="FMC6", criteria="095e11be33", checks={}, layouts={}, words={})
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, "fmc6_d2_smooth.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
    open(os.path.join(HERE, "fmc6_d2_smooth.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)
ok_all = True

# ---------------- ISO1 harness for HF230, with the layout hook
src = open(ISO).read(); cut = src.index("OLD_NB = os.path.join(")
G = {"__file__": ISO, "__name__": "iso1_lib"}; _a = sys.argv; sys.argv = [ISO]
exec(compile(src[:cut], ISO, "exec"), G); sys.argv = _a
E = G["E"]
HF = np.load(os.path.join(REPO, "closure_2026_11_19", "LTP1_late_type_lensing_prediction", "evidence", "hostfree.npz"))["dmin"] >= 230.0
SLSNB = os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search", "sls1_nb.npz")
NS = G["build"](SLSNB, HF); P(f"FMC6. ISO1 build [HF230]: lenses {int(HF.sum()):,}; KRR1 KA1-KA5 {NS['KA_OK']}  [{time.time() - T0:.0f} s]"); ok_all &= bool(NS["KA_OK"])
FOOTS = NS["FOOTS"]; GROUPS = list(NS["GROUPS"]); GIDX = NS["GIDX"]; ALLIDX = NS["ALLIDX"]; RR = NS["RR"]
COV = NS["COV"]; dvec = NS["dvec"].copy(); sigB = np.sqrt(np.diag(COV)); CORR = COV / np.outer(sigB, sigB)
M3_iso = NS["M3_formB"]; LAYOUT = {"id": None}
def layout_C(p, x, lid):
    x = np.asarray(x, float)
    if lid == "ref": return E.M3(p, x)
    if lid == "zero": return np.zeros_like(x)
    xc_key, comp, xex_key, mode = lid
    xset, xta, X, xs, mt = p["xset"], p["xta"], p["X"], p["xs"], p["mt"]
    xc = {"set": xset, "ta": xta, "none": np.inf}[xc_key]
    WS = 0.02; sm = lambda xx, x0: 1.0 / (1.0 + np.exp(-np.log(np.maximum(xx, 1e-300) / x0) / WS)) if np.isfinite(x0) else np.zeros_like(xx)   # D2: smooth step
    ph = E.Mph(np.minimum(x, xc))
    if comp == "Cp": ph = ph * (1.0 - sm(x, xc))
    CR = lambda xx: X * E.m_nfw(np.minimum(xx, xta) / xs) / mt
    if xex_key == "none": cold = np.zeros_like(x)
    else:
        xex = {"set": xset, "ta": xta, "100": 100.0}[xex_key]
        cold = CR(x) * sm(x, xex) if mode == "piled" else np.where(x >= xex, CR(x) - CR(xex), 0.0)
    return ph + cold
def M3_hook(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    if LAYOUT["id"] is None or not str(sup).startswith("R6"): return M3_iso(f, Mb, z, k, sup, mult, t1)
    p = G["node"](f, sup[2], math.log10(Mb)); rM = NS["rM_Mpc"](Mb, NS["A0"][f]); lid = LAYOUT["id"]
    return lambda r: Mb * (1.0 + layout_C(p, np.asarray(r, float) / rM, lid))
NS["M3_formB"] = M3_hook
def set_layout(lid): LAYOUT["id"] = lid; NS["_cache"].clear()
def corners(f):
    outs, _ = NS["corner_set"]("B", f, 3, "R6cX"); return {nm: np.asarray(outs[nm], float) for nm in ("CENTRAL", "FAVOURABLE")} | {"fav": outs["_fav_choice"]}

# ---------------- grade (KRR1's, covariance as an argument)
def grade(model, d, C):
    out = {}; ok = True
    for g, ix in GIDX.items():
        Cg = C[np.ix_(ix, ix)]; m = model[ix]; Ci = np.linalg.inv(Cg); w = m @ Ci @ m; A = float(m @ Ci @ d[ix] / w); s = float(1 / math.sqrt(w))
        p_ = abs(A - 1) <= 2 * s; ok &= p_
        out[g] = dict(A=A, sigma=s, logA=float(math.log10(A)) if A > 0 else None, pass_=bool(p_), nsig=float((A - 1) / s))
    ix = ALLIDX; Cg = C[np.ix_(ix, ix)]; r = d[ix] - model[ix]; c2 = float(r @ np.linalg.solve(Cg, r)); pv = float(CHI2.sf(c2, len(ix)))
    out["chi2"] = c2; out["n"] = len(ix); out["p"] = pv; out["chi2_pass"] = bool(pv >= 0.01); out["pass_"] = bool(ok and pv >= 0.01)
    return out
def word_of(gc, gf): return "PASSES" if gc["pass_"] else ("NOT DECIDED" if gf["pass_"] else "FAILS")
def fz(v): return float("nan") if v is None else v

# ---------------- data: KSY1's staging sums and profile() (verbatim), HFG1's own form
_ST = np.load(os.path.join(DATA, "ksy1_perlens_R.npz")); ST = {k: _ST[k] for k in ("WGt", "WW")}; KG = float(_ST["KG2SUN"]); patch = _ST["patch"]; del _ST
lmS = np.load(os.path.join(DATA, "lr_lenses.npz"))["logM"]; EDG = [8.5, 10.3, 10.6, 10.8, 11.0]
BIN = np.full(NL, -1); [BIN.__setitem__((lmS >= EDG[i]) & (lmS < EDG[i + 1]), i) for i in range(4)]
def sums(mask, keyG, keyW, pa):
    tg = np.zeros((4, 15)); tw = np.zeros((4, 15)); pg = np.zeros((NP, 4, 15)); pw = np.zeros((NP, 4, 15))
    for b in range(4):
        ix = np.where(mask & (BIN == b))[0]
        tg[b] = ST[keyG][ix].sum(0); tw[b] = ST[keyW][ix].sum(0)
        np.add.at(pg[:, b], pa[ix], ST[keyG][ix]); np.add.at(pw[:, b], pa[ix], ST[keyW][ix])
    return tg, tw, pg, pw
def profile(mask):
    tg, tw, pg, pw = sums(mask, "WGt", "WW", patch)
    e = (tg / tw * KG).reshape(60); loo = ((tg[None] - pg) / (tw[None] - pw) * KG).reshape(NP, 60); return e, loo
def jkcov(loo):
    n = loo.shape[0]; d = loo - loo.mean(0); return (n - 1) / n * d.T @ d
PR = {"W10": profile(np.ones(NL, bool)), "HF230": profile(HF)}
II_ = np.array([b * 15 + i for b in range(4) for i in range(15) if 0.08 <= RR[i] <= 0.45])
KAP = np.repeat([np.mean((dvec / PR["W10"][0])[[i for i in II_ if i // 15 == b]]) for b in range(4)], 15)
eH, lH = PR["HF230"]; sjH = np.sqrt(np.diag(jkcov(lH))); DH = KAP * eH; CH = CORR * np.outer(KAP * sjH, KAP * sjH)
eW, lW = PR["W10"]; sK = np.sqrt(np.diag(jkcov(lH)) / np.diag(jkcov(lW))); DK = dvec + KAP * (eH - eW); CK = COV * np.outer(sK, sK)
P(f"data built: HF230 own form; kappa_b {[round(float(KAP[b * 15]), 4) for b in range(4)]}  [{time.time() - T0:.0f} s]")

# ---------------- KA-layout
p0 = G["node"]("canonical", "c", 10.5); lim = []
for lid, big in ((("none", "U", "none", "piled"), E.Mph(1e6)), (("ta", "Cp", "ta", "piled"), p0["X"]),
                 (("set", "U", "100", "removed"), E.Mph(p0["xset"]) + (0.0 if 100.0 >= p0["xta"] else p0["X"] - p0["X"] * E.m_nfw(100.0 / p0["xs"]) / p0["mt"]))):
    v0 = float(layout_C(p0, 1e-12, lid)); vL = float(layout_C(p0, 1e6, lid)); lim.append(abs(v0) <= 1e-12 and abs(vL - float(big)) <= 1e-12 * max(1.0, abs(float(big))))
okl = all(lim); RES["checks"]["KA_layout"] = dict(pass_=bool(okl)); ok_all &= okl
P(f"KA-layout: zero at x -> 0 and the stated large-x limits for 3 layouts: {lim} -> {'PASS' if okl else 'FAIL'}")

# ---------------- KA-ref and KA-HF (rule 6's layout through the hook)
HJ = json.load(open(HFGJ)); KJ = json.load(open(os.path.join(KSYD, "ksy1.json")))
set_layout("ref"); REF = {}
for f in FOOTS:
    cs = corners(f); g = grade(cs["CENTRAL"], DH, CH); REF[f] = cs
    r1 = abs(g["G1M"]["logA"] - HJ["WA"][f]["CENTRAL"]["G1M"]["logA"]); r3 = abs(g["G3M"]["logA"] - HJ["WA"][f]["CENTRAL"]["G3M"]["logA"]); okr = max(r1, r3) <= 1e-9
    gk = grade(cs["CENTRAL"], DK, CK); rk = abs(gk["chi2"] / KJ["T4"][f]["HF"]["additive_D2"]["grade"]["chi2"] - 1); okk = rk <= 1e-9
    RES["checks"][f"KA_ref|{f}"] = dict(diff_G1M=r1, diff_G3M=r3, pass_=bool(okr)); RES["checks"][f"KA_HF|{f}"] = dict(rel=rk, pass_=bool(okk)); ok_all &= okr and okk
    P(f"KA-ref [{f}]: rule 6 through the hook vs HFG1: G1M diff {r1:.1e}, G3M diff {r3:.1e} -> {'PASS' if okr else 'FAIL'}; KA-HF: KSY1-form chi2 rel {rk:.1e} -> {'PASS' if okk else 'FAIL'}")

# ---------------- the grid
PRIMARY = [(xc, cp, xe, "piled") for xc, cp in (("set", "U"), ("set", "Cp"), ("ta", "U"), ("ta", "Cp"), ("none", "U")) for xe in ("set", "ta", "100", "none")]
BRACKET = [(xc, cp, xe, "removed") for xc, cp in (("set", "U"), ("set", "Cp"), ("ta", "U"), ("ta", "Cp"), ("none", "U")) for xe in ("set", "ta", "100")]
def lname(lid): return lid if isinstance(lid, str) else f"law to {lid[0]} ({lid[1]}), cold out of {lid[2]} ({lid[3]})"
def run(lid):
    set_layout(lid); row = {}
    for f in FOOTS:
        cs = corners(f); gc = grade(cs["CENTRAL"], DH, CH); gf = grade(cs["FAVOURABLE"], DH, CH)
        outer = gc["G1M"]["pass_"] and gc["G3M"]["pass_"]
        w = "SURVIVES THE OUTER GROUPS" if outer else ("FAILS AT BOTH" if not gc["G1M"]["pass_"] and not gc["G3M"]["pass_"] else ("FAILS AT G1M" if not gc["G1M"]["pass_"] else "FAILS AT G3M"))
        row[f] = dict(word=w, G1M=dict(logA=gc["G1M"]["logA"], A=gc["G1M"]["A"], nsig=gc["G1M"]["nsig"]), G3M=dict(logA=gc["G3M"]["logA"], A=gc["G3M"]["A"], nsig=gc["G3M"]["nsig"]),
                      G100=gc["G100"]["nsig"], chi2=gc["chi2"], full=word_of(gc, gf))
    return row
for nm, lid in (("T-zero (baryons only)", "zero"), ("T-ref (rule 6)", "ref")):
    r = run(lid); RES["layouts"][nm] = r
    P(f"{nm}: " + " | ".join(f"[{f}] {r[f]['word']}; G1M A {r[f]['G1M']['A']:.3f} ({r[f]['G1M']['nsig']:+.1f}s) G3M A {r[f]['G3M']['A']:.3f} ({r[f]['G3M']['nsig']:+.1f}s); full {r[f]['full']}" for f in FOOTS))
okt = all(RES["layouts"]["T-zero (baryons only)"][f]["word"] == "FAILS AT BOTH" for f in FOOTS) and all(
    RES["layouts"]["T-ref (rule 6)"][f]["word"] == "SURVIVES THE OUTER GROUPS" and RES["layouts"]["T-ref (rule 6)"][f]["full"] == "FAILS" for f in FOOTS)
RES["checks"]["twins"] = dict(pass_=bool(okt)); ok_all &= okt; P(f"twins: {'PASS (both bite)' if okt else 'FAIL'}  [{time.time() - T0:.0f} s]")
P("\n================ primary grid (cold field piled at x_ex)")
surv = {f: [] for f in FOOTS}
for lid in PRIMARY:
    r = run(lid); RES["layouts"][lname(lid)] = r
    for f in FOOTS:
        if r[f]["word"] == "SURVIVES THE OUTER GROUPS": surv[f].append(lname(lid))
    P(f"{lname(lid):55s}: " + " | ".join(f"[{f[:3]}] G1M {fz(r[f]['G1M']['logA']):+.3f} ({r[f]['G1M']['nsig']:+.1f}s) G3M {fz(r[f]['G3M']['logA']):+.3f} ({r[f]['G3M']['nsig']:+.1f}s) -> {r[f]['word']}" for f in FOOTS)
      + f"  [{time.time() - T0:.0f} s]")
P("\n================ bracket (cold field removed from inside x_ex)")
for lid in BRACKET:
    r = run(lid); RES["layouts"][lname(lid)] = r
    P(f"{lname(lid):55s}: " + " | ".join(f"[{f[:3]}] G1M {fz(r[f]['G1M']['logA']):+.3f} G3M {fz(r[f]['G3M']['logA']):+.3f} -> {r[f]['word']}" for f in FOOTS) + f"  [{time.time() - T0:.0f} s]")
both = sorted(set(surv["canonical"]) & set(surv["alt"])); one = sorted((set(surv["canonical"]) | set(surv["alt"])) - set(both))
lane = (f"KiDS ADMITS THESE FORM C LAYOUTS: {both}" if both else (f"ONLY ON ONE FOOTING: {one}" if one else "NO FORM C LAYOUT IN THE GRID SURVIVES KiDS"))
RES["words"] = dict(lane=lane, survivors=surv); P(f"\nLANE WORD: {lane}")
RES["checks"]["all_pass"] = bool(ok_all)
if not ok_all:
    P("A check failed: NO VERDICT on the words above."); RES["words_if_checks_passed"] = dict(RES["words"]); RES["words"] = "NO VERDICT"; finish(1)
P(f"done [{time.time() - T0:.0f} s]. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
finish(0)
