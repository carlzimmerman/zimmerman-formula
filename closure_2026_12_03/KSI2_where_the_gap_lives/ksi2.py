#!/usr/bin/env python3
"""KSI2 (FROZEN_CRITERIA.md, origin 49a2af55cb): where in the KiDS sample does the G11a 0.5-1.1 Mpc gap live?
W10 split SKY (KiDS-N / S), BRIGHT (r < 19.5 / 19.5-20), ZED (photo-z < 0.25 / >= 0.25); per half, data = B21 x (KSY1 staged
ESD of the half / of W10), covariance scaled by the jackknife noise ratio, model = ISO1's build() with the half's mask and
its own recount (KSI1's wrapper of ISO1's counting code). Delta = log A_G1M(half 1) - log A_G1M(half 2), patch jackknife.
  nice -n 17 python3 -I -B ksi2.py   -> ksi2.json / ksi2.out
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import contextlib, io, json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.stats import chi2 as CHI2

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
ISOD = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection")
KSYD = os.path.join(REPO, "closure_2026_12_03", "KSY1_kids_outer_systematics")
T0 = time.time(); OUT = []
def P(s=""): s = str(s); OUT.append(s); print(s, flush=True)
RES = dict(lane="KSI2", criteria="49a2af55cb", checks={}, splits={}, words={})
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, "ksi2.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
    open(os.path.join(HERE, "ksi2.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)
ok_all = True
SJ = json.load(open(os.path.join(KSYD, "ksy1_stage.json")))
st = SJ["K1"]["pass_"] and SJ["K3"]["pass_"] and SJ["K2"]["exact_max_rel"] <= 1e-8
P(f"KSI2. KSY1 staging: K1 {SJ['K1']['pass_']}, K3 {SJ['K3']['pass_']}, K2 exact clause {SJ['K2']['exact_max_rel']:.1e} (tolerance clause read as KSI1 D1) -> {'PASS' if st else 'FAIL'}")
ok_all &= st; RES["checks"]["ksy1_stage"] = bool(st)

ln = np.load(os.path.join(DATA, "lr_lenses.npz")); NL = len(ln["ra"])
rmag = np.load(os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search", "sls1_lensprops.npz"))["rmag"]
SPLITS = {"SKY": (ln["dec"] > -15.0, "KiDS-N", "KiDS-S"), "BRIGHT": (rmag < 19.5, "r < 19.5", "19.5 <= r < 20"),
          "ZED": (ln["z"] < 0.25, "z < 0.25", "z >= 0.25")}
rng = np.random.default_rng(20261204); NULL1 = np.zeros(NL, bool); NULL1[rng.permutation(NL)[: NL // 2]] = True

# ---------------- recounts (ISO1's counting code, exec'd read-only, KSI1's wrapper)
NBF = os.path.join(ISOD, "iso1_nb.py"); src = open(NBF).read(); cut = src.index("# ---------------- (b) known answer: host-free set")
NBNS = {"__file__": os.path.join(HERE, "_iso1_nb_exec.py"), "__name__": "iso1_nb_lib"}; _a = sys.argv; sys.argv = [NBF]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], NBF, "exec"), NBNS)
sys.argv = _a
NB0 = np.load(os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search", "sls1_nb.npz"))
KEYS = ["grp", "Ng", "envh", "env", "RHO", "ME", "partners", "ex230", "ka4_230", "ex460", "ka4_460", "Pex230", "Pka4_230", "Pex460", "Pka4_460"]
o, _, _ = NBNS["count"](NBNS["lensset"](idx_lr=np.arange(NL))); REF = np.load(os.path.join(ISOD, "iso1_nb_iso.npz"))
okr = all(bool(np.array_equal(o[k], REF[k])) for k in KEYS); ok_all &= okr; del o
RES["checks"]["KA_recount"] = bool(okr); P(f"KA-recount on W10: {okr}  [{time.time() - T0:.0f} s]")
NBDIR = os.path.join(DATA, "ksi2_nb"); os.makedirs(NBDIR, exist_ok=True)   # recount files are git-ignored data products
NBP = {}; ZEDO = {}
for sp, (m1, _, _) in SPLITS.items():
    for hh, msk in (("1", m1), ("2", ~m1)):
        idx = np.where(msk)[0]
        if sp == "ZED":   # DEPARTURES D1: the count's own background partners (|dchi| > 500 Mpc inside the set) do not exist
            # inside a z slice; use W10's recount (partners drawn over W10) restricted to the half's z groups (gZ edges 0.25 exact)
            gz = (np.arange(len(REF["Ng"])) // 2) % 8; keepg = (gz < 3) if hh == "1" else (gz >= 3)
            o = {k: REF[k] for k in REF.files if k not in ("I", "zb", "mlim")}
            for k in o:
                if k in ("ex230", "ka4_230", "ex460", "ka4_460"): o[k] = np.where(keepg[:, None, None], REF[k], 0).astype(REF[k].dtype)
            o["Ng"] = np.where(keepg, REF["Ng"], 0); ZEDO[hh] = o
        else:
            o, _, _ = NBNS["count"](NBNS["lensset"](idx_lr=idx))
        NBP[sp + hh] = os.path.join(NBDIR, f"ksi2_nb_{sp}{hh}.npz"); np.savez_compressed(NBP[sp + hh], I=idx, zb=NB0["zb"], mlim=NB0["mlim"], **o); del o
        P(f"  recount {sp} half {hh}: {len(idx):,} lenses  [{time.time() - T0:.0f} s]")

okz = all(np.array_equal(ZEDO["1"][k].astype(np.float64) + ZEDO["2"][k].astype(np.float64), REF[k].astype(np.float64)) for k in ("ex230", "Ng"))
okz &= bool((ZEDO["1"]["Ng"] > 0).any() and (ZEDO["2"]["Ng"] > 0).any()); ok_all &= okz
RES["checks"]["KA_ZED_additive"] = bool(okz); P(f"KA-ZED (D1): the two z halves' counts sum to W10's exactly: {okz}")
# ---------------- models
src = open(os.path.join(ISOD, "iso1_g11a.py")).read(); cut = src.index("OLD_NB = os.path.join(")
GI = {"__file__": os.path.join(ISOD, "iso1_g11a.py"), "__name__": "iso1_lib"}; _a = sys.argv; sys.argv = [GI["__file__"]]
exec(compile(src[:cut], GI["__file__"], "exec"), GI); sys.argv = _a
NSW = GI["build"](os.path.join(ISOD, "iso1_nb_iso.npz"), np.ones(NL, bool))
FOOTS, GROUPS, GIDX, ALLIDX, COV, dvec, RR = NSW["FOOTS"], list(NSW["GROUPS"]), NSW["GIDX"], NSW["ALLIDX"], NSW["COV"], NSW["dvec"], NSW["RR"]
MODEL = {"W10": {f: NSW["corner_set"]("B", f, 3, "R6cX")[0]["CENTRAL"] for f in FOOTS}}
for sp, (m1, _, _) in SPLITS.items():
    for hh, msk in (("1", m1), ("2", ~m1)):
        NSx = GI["build"](NBP[sp + hh], msk); MODEL[sp + hh] = {f: NSx["corner_set"]("B", f, 3, "R6cX")[0]["CENTRAL"] for f in FOOTS}; del NSx
        P(f"  model {sp} half {hh}  [{time.time() - T0:.0f} s]")
def grade_cov(model, data, cov):                                  # KSI1's, verbatim
    out = {}; okg = True
    for g, ix in GIDX.items():
        Cg = cov[np.ix_(ix, ix)]; m = model[ix]; Ci = np.linalg.inv(Cg); w = m @ Ci @ m; A = float(m @ Ci @ data[ix] / w); s = float(1 / math.sqrt(w))
        p = abs(A - 1) <= 2 * s; okg &= p
        out[g] = dict(A=A, sigma=s, logA=float(math.log10(A)) if A > 0 else None, pass_=bool(p), nsig=float((A - 1) / s))
    ix = ALLIDX; Cg = cov[np.ix_(ix, ix)]; r = data[ix] - model[ix]; c2 = float(r @ np.linalg.solve(Cg, r)); pv = float(CHI2.sf(c2, len(ix)))
    out["chi2"] = c2; out["n"] = len(ix); out["p"] = pv; out["chi2_pass"] = bool(pv >= 0.01); out["pass_"] = bool(okg and pv >= 0.01)
    return out
okw = True
for f, ref in (("canonical", 199.1117588282), ("alt", 195.8266541520)):
    okw &= abs(grade_cov(MODEL["W10"][f], dvec, COV)["chi2"] / ref - 1) <= 1e-9
ok_all &= okw; RES["checks"]["KA_W10"] = bool(okw); P(f"KA-W10 ISO1 chi2 reproduced: {okw}")

# ---------------- data
SZ = np.load(os.path.join(DATA, "ksy1_perlens_R.npz")); WG, WW, PAT, K = SZ["WGt"], SZ["WW"], SZ["patch"], float(SZ["KG2SUN"])
EDG = [8.5, 10.3, 10.6, 10.8, 11.0]; lmS = ln["logM"]; BIN = np.full(NL, -1)
for b in range(4): BIN[(lmS >= EDG[b]) & (lmS < EDG[b + 1])] = b
def esd(mask):
    out = np.zeros((4, 15))
    for b in range(4):
        sel = mask & (BIN == b); out[b] = WG[sel].sum(0) / WW[sel].sum(0) * K
    return out.reshape(60)
ALL = np.ones(NL, bool); PATS = np.arange(50)
def jk_sigma(mask):
    reps = np.array([esd(mask & (PAT != p)) for p in PATS if (mask & (PAT != p)).any()]); n = len(reps)
    return np.sqrt((n - 1) / n * ((reps - reps.mean(0)) ** 2).sum(0))
sW = jk_sigma(ALL); EW = esd(ALL)
def data_cov(mask):
    E = esd(mask); s = jk_sigma(mask) / sW; return dvec * E / EW, COV * np.outer(s, s)
def la(gd, g):
    A = gd[g]["A"]; return math.log10(A) if A > 0 else float("nan")
def fa(gd, g):
    return f"{gd[g]['logA']:+.3f}" if gd[g]["logA"] is not None else f"A={gd[g]['A']:+.3f}"
def delta(m1, m2, mod1, mod2, c1, c2):
    vals = []
    for p in PATS:
        keep = PAT != p; ew = esd(ALL & keep); d1 = dvec * esd(m1 & keep) / ew; d2 = dvec * esd(m2 & keep) / ew
        g1, g2 = grade_cov(mod1, d1, c1), grade_cov(mod2, d2, c2)
        vals.append([la(g1, "G1M") - la(g2, "G1M"), g1["G1M"]["A"] - g2["G1M"]["A"], la(g1, "G3M") - la(g2, "G3M")])
    v = np.array(vals); n = len(v); return np.sqrt((n - 1) / n * ((v - v.mean(0)) ** 2).sum(0))
# ---------------- null split
dn1, cn1 = data_cov(NULL1); dn2, cn2 = data_cov(~NULL1)
for f in FOOTS:
    g1, g2 = grade_cov(MODEL["W10"][f], dn1, cn1), grade_cov(MODEL["W10"][f], dn2, cn2); dd = la(g1, "G1M") - la(g2, "G1M")
    s = delta(NULL1, ~NULL1, MODEL["W10"][f], MODEL["W10"][f], cn1, cn2); okn = abs(dd) <= 3 * s[0]; ok_all &= okn
    RES["checks"][f"null|{f}"] = dict(delta=dd, sigma=float(s[0]), pass_=bool(okn))
    P(f"null split [{f}]: G1M {fa(g1, 'G1M')} vs {fa(g2, 'G1M')}, Delta {dd:+.4f} +- {s[0]:.4f} -> {'PASS' if okn else 'FAIL'}")
# ---------------- the splits
for sp, (m1, l1, l2) in SPLITS.items():
    n1, n2 = int(m1.sum()), int((~m1).sum()); d1, c1 = data_cov(m1); d2, c2 = data_cov(~m1); RES["splits"][sp] = dict(half1=l1, half2=l2, n1=n1, n2=n2)
    for f in FOOTS:
        g1 = grade_cov(MODEL[sp + "1"][f], d1, c1); g2 = grade_cov(MODEL[sp + "2"][f], d2, c2)
        s = delta(m1, ~m1, MODEL[sp + "1"][f], MODEL[sp + "2"][f], c1, c2)
        dl = la(g1, "G1M") - la(g2, "G1M"); dlin = g1["G1M"]["A"] - g2["G1M"]["A"]
        dW, sW_ = (dl, s[0]) if math.isfinite(dl) and math.isfinite(s[0]) else (dlin, s[1])
        if min(n1, n2) < 20000: w = "NO POWER"
        elif abs(dW) > 2 * sW_ and g1["G1M"]["pass_"] != g2["G1M"]["pass_"]: w = f"THE GAP LIVES IN {l2 if g1['G1M']['pass_'] else l1}"
        elif abs(dW) > 2 * sW_: w = "THE GAP DIFFERS BETWEEN THE HALVES"
        else: w = "THE GAP IS THE SAME IN BOTH HALVES"
        RES["splits"][sp][f] = dict(half1={g: dict(logA=g1[g]["logA"], A=g1[g]["A"], nsig=g1[g]["nsig"], pass_=g1[g]["pass_"]) for g in GROUPS} | dict(chi2=g1["chi2"], p=g1["p"], pass_=g1["pass_"]),
                                    half2={g: dict(logA=g2[g]["logA"], A=g2[g]["A"], nsig=g2[g]["nsig"], pass_=g2[g]["pass_"]) for g in GROUPS} | dict(chi2=g2["chi2"], p=g2["p"], pass_=g2["pass_"]),
                                    Delta_G1M=dl, sigma_G1M=float(s[0]), Delta_lin_G1M=dlin, sigma_lin_G1M=float(s[1]), Delta_G3M=la(g1, "G3M") - la(g2, "G3M"), sigma_G3M=float(s[2]), word=w)
        RES["words"][f"{sp}|{f}"] = w
        for lab, g, n in ((l1, g1, n1), (l2, g2, n2)):
            P(f"[{f}] {sp} {lab} ({n:,}): " + " ".join(f"{gg} {fa(g, gg)}({g[gg]['nsig']:+.1f}s){'' if g[gg]['pass_'] else '*'}" for gg in GROUPS) + f" | chi2 {g['chi2']:.1f}/{g['n']} -> {'PASSES' if g['pass_'] else 'FAILS'}")
        P(f"[{f}] {sp}: Delta G1M {dl:+.4f} +- {s[0]:.4f} (linear {dlin:+.4f} +- {s[1]:.4f}); Delta G3M {RES['splits'][sp][f]['Delta_G3M']:+.4f} +- {s[2]:.4f} -> WORD {w}  [{time.time() - T0:.0f} s]")
RES["checks"]["all_pass"] = bool(ok_all)
if not ok_all:
    RES["words_if_checks_passed"] = dict(RES["words"]); RES["words"] = {k: "NO VERDICT" for k in RES["words"]}; P("A check failed: NO VERDICT."); finish(1)
P(f"done [{time.time() - T0:.0f} s]. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
finish(0)
