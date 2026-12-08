#!/usr/bin/env python3
"""EHS1 addendum A2 (EHS1_ADDENDUM_A2.md, committed alone first): the one-edge scan on the host-free HF230 lenses,
through FMC6's harness (ISO1 for HF230, layout hook on M3_formB, HFG1's own data form, KRR1's grade, CENTRAL). g_ext 0.
  nice -n 15 python3 -I -B ehs1_hf230.py   -> ehs1_hf230.json / ehs1_hf230.out   (resumes from ehs1_hf230_partial.json)
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Information only; adopts nothing; changes no gate word."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.stats import chi2 as CHI2

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
ISOD = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection"); ISO = os.path.join(ISOD, "iso1_g11a.py")
HFGJ = os.path.join(REPO, "closure_2026_12_04", "HFG1_host_free_g11a_own_errors", "hfg1.json")
FMCJ = os.path.join(REPO, "closure_2026_12_05", "FMC6_kids_line_for_form_c_layouts", "fmc6.json")
EHJ = os.path.join(HERE, "ehs1.json"); PART = os.path.join(HERE, "ehs1_hf230_partial.json")
NL = 181477; NP = 50; T0 = time.time(); OUT = []
def P(s=""): OUT.append(s); print(s, flush=True)
RES = dict(lane="EHS1 A2 (HF230)", checks={}, runs={}, words={})
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, "ehs1_hf230.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
    open(os.path.join(HERE, "ehs1_hf230.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)
FGRID = [0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.75, 0.9, 1.1, 1.3, 1.5]

# ---------------- FMC6's harness (verbatim construction)
src = open(ISO).read(); cut = src.index("OLD_NB = os.path.join(")
G = {"__file__": ISO, "__name__": "iso1_lib"}; _a = sys.argv; sys.argv = [ISO]
exec(compile(src[:cut], ISO, "exec"), G); sys.argv = _a
E = G["E"]
HF = np.load(os.path.join(REPO, "closure_2026_11_19", "LTP1_late_type_lensing_prediction", "evidence", "hostfree.npz"))["dmin"] >= 230.0
SLSNB = os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search", "sls1_nb.npz")
NS = G["build"](SLSNB, HF); P(f"EHS1 A2. ISO1 build [HF230]: lenses {int(HF.sum()):,}; KRR1 KA1-KA5 {NS['KA_OK']}  [{time.time() - T0:.0f} s]")
FOOTS = NS["FOOTS"]; GROUPS = list(NS["GROUPS"]); GIDX = NS["GIDX"]; ALLIDX = NS["ALLIDX"]; RR = NS["RR"]
COV = NS["COV"]; dvec = NS["dvec"].copy(); sigB = np.sqrt(np.diag(COV)); CORR = COV / np.outer(sigB, sigB)
M3_iso = NS["M3_formB"]; LAY = {"id": None}
def layout(p, x, lid):
    x = np.asarray(x, float)
    if lid == "ref": return E.M3(p, x)
    if lid == "fmc6_ta_none": return E.Mph(np.minimum(x, p["xta"]))
    fe, var = lid; xta, xs, X = p["xta"], p["xs"], p["X"]; xe = fe * xta; Me = float(E.Mph(xe))
    inner = E.Mph(np.minimum(x, xe))
    if var == "N" or xe >= xta: return inner
    rem = max(X - Me, 0.0); Cf = lambda xx: E.m_nfw(np.minimum(xx, xta) / xs); Ce, Ct = float(Cf(xe)), float(Cf(xta))
    return inner + np.where(x > xe, rem * (Cf(x) - Ce) / (Ct - Ce), 0.0)
def M3_hook(f, Mb, z, k, sup="S1", mult=1.0, t1=False):
    if LAY["id"] is None or not str(sup).startswith("R6"): return M3_iso(f, Mb, z, k, sup, mult, t1)
    p = G["node"](f, sup[2], math.log10(Mb)); rM = NS["rM_Mpc"](Mb, NS["A0"][f]); lid = LAY["id"]
    return lambda r: Mb * (1.0 + layout(p, np.asarray(r, float) / rM, lid))
NS["M3_formB"] = M3_hook
def central(f):
    outs, _ = NS["corner_set"]("B", f, 3, "R6cX"); return np.asarray(outs["CENTRAL"], float)
def grade(model, d, C):
    out = {}
    for g, ix in GIDX.items():
        Cg = C[np.ix_(ix, ix)]; m = model[ix]; Ci = np.linalg.inv(Cg); w = m @ Ci @ m; A = float(m @ Ci @ d[ix] / w); s = float(1 / math.sqrt(w))
        out[g] = dict(A=A, sigma=s, logA=float(math.log10(A)) if A > 0 else None, inside=bool(abs(A - 1) <= 2 * s), nsig=float((A - 1) / s))
    ix = ALLIDX; Cg = C[np.ix_(ix, ix)]; r = d[ix] - model[ix]; c2 = float(r @ np.linalg.solve(Cg, r))
    return dict(groups=out, chi2=c2, n=len(ix), p=float(CHI2.sf(c2, len(ix))))

# ---------------- data: HFG1's own form, as FMC6 builds it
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

if os.path.exists(PART): RES["runs"] = json.load(open(PART)); P(f"resuming: {len(RES['runs'])} rows")
def show(tag, s):
    P(f"  {tag}: " + " ".join(f"{gg} {s['groups'][gg]['logA']:+.3f}({s['groups'][gg]['nsig']:+.1f}s){'' if s['groups'][gg]['inside'] else '*'}" for gg in GROUPS)
      + f" | chi2 {s['chi2']:.1f}/{s['n']} p {s['p']:.2g}")
def do(key, f, lid):
    if key not in RES["runs"]:
        LAY["id"] = lid; NS["_cache"].clear(); RES["runs"][key] = grade(central(f), DH, CH); json.dump(RES["runs"], open(PART, "w"))
    show(key, RES["runs"][key]); return RES["runs"][key]

# ---------------- K0
HJ = json.load(open(HFGJ)); FJ = json.load(open(FMCJ)); ok0 = True
for f in FOOTS:
    s = do(f"K0ref|{f}", f, "ref"); r1 = abs(s["groups"]["G1M"]["logA"] - HJ["WA"][f]["CENTRAL"]["G1M"]["logA"]); r3 = abs(s["groups"]["G3M"]["logA"] - HJ["WA"][f]["CENTRAL"]["G3M"]["logA"])
    t = do(f"K0fmc6|{f}", f, "fmc6_ta_none"); c = FJ["layouts"]["law to ta (U), cold out of none (piled)"][f]["chi2"]; rt = abs(t["chi2"] / c - 1)
    e = do(f"S|{f}|N|1", f, (1.0, "N")); re = abs(e["chi2"] / c - 1)
    okf = max(r1, r3) <= 1e-9 and rt <= 1e-6 and re <= 1e-6; ok0 &= okf
    RES["checks"][f"K0|{f}"] = dict(hfg1_dG1M=r1, hfg1_dG3M=r3, fmc6_rel=rt, edge_f1_vs_fmc6_rel=re, pass_=okf)
    P(f"K0 [{f}] rule 6 vs HFG1 G1M diff {r1:.1e} G3M diff {r3:.1e}; FMC6 law-to-r_ta rel {rt:.1e}; edge f=1 N vs FMC6 rel {re:.1e} -> {'PASS' if okf else 'FAIL'}")
RES["checks"]["all_pass"] = ok0

# ---------------- scan
for f in FOOTS:
    for var in ("N", "D"):
        P(f"[HF230 | {f} | variant {var}]")
        for fe in FGRID: do(f"S|{f}|{var}|{fe:g}", f, (fe, var))
    P(f"  [{time.time() - T0:.0f} s]")
EH = json.load(open(EHJ)) if os.path.exists(EHJ) else None
for f in FOOTS:
    for var in ("N", "D"):
        rows = {fe: RES["runs"][f"S|{f}|{var}|{fe:g}"] for fe in FGRID}
        five = [fe for fe in FGRID if all(rows[fe]["groups"][gg]["inside"] for gg in GROUPS)]
        four = [fe for fe in FGRID if all(rows[fe]["groups"][gg]["inside"] for gg in ("G100", "G200", "G300", "G1M"))]
        if five: w, pool = "ONE EDGE FITS ALL FIVE GROUPS", five
        elif four: w, pool = "FITS INSIDE 1.1 MPC ONLY", four
        else: w, pool = "NO EDGE FITS", FGRID
        best = min(pool, key=lambda fe: rows[fe]["chi2"])
        sup = None
        if EH is not None:
            qs = [r["q"][f"{best:g}"]["0"] for r in EH["charges"][f]]; sup = "WITHIN SUPPLY" if all(q <= EH["charges"][f][0]["X"] for q in qs) else "EXCEEDS SUPPLY"
        if not ok0: w = "NOT EVALUABLE"
        RES["words"][f"{f}|{var}"] = dict(word=w, best_f=best, supply=sup, f_five=five, f_four=four)
        r = rows[best]
        P(f"WORD [HF230 | {f} | {var}]: {w}, {sup}  (best f {best:g}; five inside {five}; four inner {four}; at best G1M {r['groups']['G1M']['logA']:+.3f} "
          f"({r['groups']['G1M']['nsig']:+.1f}s) G3M {r['groups']['G3M']['logA']:+.3f} ({r['groups']['G3M']['nsig']:+.1f}s) chi2 {r['chi2']:.1f}/48)")
P(f"controls all pass: {ok0}. done [{time.time() - T0:.0f} s]. Information only; adopts nothing. kappa = 1/2 and 5.41 FITTED.")
finish(0)
