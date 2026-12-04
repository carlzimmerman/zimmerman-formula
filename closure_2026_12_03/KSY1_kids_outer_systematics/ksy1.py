#!/usr/bin/env python3
"""KSY1 analysis (FROZEN_CRITERIA.md, origin 2905432260): does a measurement systematic carry the KiDS 0.5-1.1 Mpc gap?
Reads ksy1_stage.py's R-binned per-lens sums (real_research/data/lensing_rar/ksy1_perlens_R.npz) and ISO1's form B harness
(iso1_g11a.py's definitions exec'd read-only, as CRL1 / TAE1 do).
  T4 (primary) isolation ladder f20 / f30 / HF on form B's harness; T2 randoms; T3 jackknife errors; T1 cross null;
  T0 reproduction; lane word per footing; twins KA-grade, KA-W10, KA-models, random-subset null.
  nice -n 17 python3 -I -B ksy1.py   -> ksy1.json / ksy1.out
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import json, math, os, sys, time
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[_v] = "1"
import numpy as np
from scipy.stats import chi2 as CHI2

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "lensing_rar")
ISOD = os.path.join(REPO, "closure_2026_12_03", "ISO1_g11a_isolation_selection"); ISO = os.path.join(ISOD, "iso1_g11a.py")
T0 = time.time(); OUT = []
def P(s=""): OUT.append(s); print(s, flush=True)
RES = dict(lane="KSY1", criteria="2905432260", checks={}, T0={}, T1={}, T2={}, T3={}, T4={}, words={})
def finish(code=0):
    RES["seconds"] = round(time.time() - T0, 1)
    json.dump(RES, open(os.path.join(HERE, "ksy1.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
    open(os.path.join(HERE, "ksy1.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(code)

# ---------------- staging checks
SJ0 = json.load(open(os.path.join(HERE, "ksy1_stage.json"))); SJ = json.load(open(os.path.join(HERE, "ksy1_stage_recheck.json")))   # DEPARTURES D1
stage_ok = all(SJ[k]["pass_"] for k in ("K1", "K2", "K3")); RES["checks"]["staging_K1_K3"] = dict(SJ, pass_=stage_ok, staging_run_as_frozen_code=SJ0)
P(f"KSY1. staging checks (D1: K2 on the stacked bin) K1 {SJ['K1']['pass_']} K2 {SJ['K2']['pass_']} K3 {SJ['K3']['pass_']} "
  f"(staging run's per-cell K2 read {SJ0['K2']['pass_']}); objects with pairs {SJ['counts']}")
_ST = np.load(os.path.join(DATA, "ksy1_perlens_R.npz")); ST = {k: _ST[k] for k in _ST.files}; KG = float(ST["KG2SUN"]); patch = ST["patch"]; rpatch = ST["rpatch"]; NP = 50

# ---------------- ISO1 harness builds (W10, f20, f30, HF)
src = open(ISO).read(); cut = src.index("OLD_NB = os.path.join(")
G = {"__file__": ISO, "__name__": "iso1_lib"}; _a = sys.argv; sys.argv = [ISO]
exec(compile(src[:cut], ISO, "exec"), G); sys.argv = _a
FL = np.load(os.path.join(DATA, "cfg96_isoflags.npz"))
HFM = np.load(os.path.join(REPO, "closure_2026_11_19", "LTP1_late_type_lensing_prediction", "evidence", "hostfree.npz"))["dmin"] >= 230.0
NL = 181477; assert HFM.sum() == 40667 and FL["f20"].sum() == 93020 and FL["f30"].sum() == 57265
MASK = {"W10": np.ones(NL, bool), "f20": FL["f20"].astype(bool), "f30": FL["f30"].astype(bool), "HF": HFM}
NBF = {"W10": os.path.join(ISOD, "iso1_nb_iso.npz"), "f20": os.path.join(ISOD, "iso1_nb_f20.npz"), "f30": os.path.join(ISOD, "iso1_nb_f30.npz"),
       "HF": os.path.join(REPO, "closure_2026_11_19", "SLS1_second_law_lensing_search", "sls1_nb.npz")}
NSS = {}
for S in ("W10", "f20", "f30", "HF"):
    NSS[S] = G["build"](NBF[S], MASK[S]); P(f"  ISO1 build [{S}]: lenses {int(MASK[S].sum()):,}, KRR1 KA1-KA5 {NSS[S]['KA_OK']}  [{time.time() - T0:.0f} s]")
KA_BUILDS = all(bool(NSS[S]["KA_OK"]) for S in NSS)                                                                     # DEPARTURES D4: gated
NS = NSS["W10"]; FOOTS = NS["FOOTS"]; GROUPS = list(NS["GROUPS"]); GIDX = NS["GIDX"]; ALLIDX = NS["ALLIDX"]; RR = NS["RR"]
COV = NS["COV"]; dvec = NS["dvec"].copy(); sigB = np.sqrt(np.diag(COV))
def modelS(S, f):
    comp = NSS[S]["components"]("B", f, 3, "central", "R6cX"); return np.concatenate([c["base"] + c["a1"] + 0.013 * c["host"] for c in comp])
def grade(model, d, C):
    out = {}; ok = True
    for g, ix in GIDX.items():
        Cg = C[np.ix_(ix, ix)]; m = model[ix]; Ci = np.linalg.inv(Cg); w = m @ Ci @ m; A = float(m @ Ci @ d[ix] / w); s = float(1 / math.sqrt(w))
        p = abs(A - 1) <= 2 * s; ok &= p
        out[g] = dict(A=A, sigma=s, logA=float(math.log10(A)) if A > 0 else None, pass_=bool(p), nsig=float((A - 1) / s))
    ix = ALLIDX; Cg = C[np.ix_(ix, ix)]; r = d[ix] - model[ix]; c2 = float(r @ np.linalg.solve(Cg, r)); pv = float(CHI2.sf(c2, len(ix)))
    out["chi2"] = c2; out["n"] = len(ix); out["p"] = pv; out["chi2_pass"] = bool(pv >= 0.01); out["pass_"] = bool(ok and pv >= 0.01)
    return out
def fz(v): return float("nan") if v is None else v                                                                   # DEPARTURES D3
def gshow(tag, g):
    return (f"{tag}: " + " ".join(f"{gg} {fz(g[gg]['logA']):+.3f}({g[gg]['nsig']:+.1f}s){'' if g[gg]['pass_'] else '*'}" for gg in GROUPS)
            + f" | chi2 {g['chi2']:.1f}/{g.get('n', 48)} p {g['p']:.2g} -> {'PASSES' if g['pass_'] else 'FAILS'}")
def gsum(g): return {gg: dict(logA=g[gg]["logA"], nsig=g[gg]["nsig"], A=g[gg]["A"], sigma=g[gg]["sigma"], pass_=g[gg]["pass_"]) for gg in GROUPS} | dict(chi2=g["chi2"], p=g["p"], pass_=g["pass_"])

# ---------------- twins KA-grade, KA-W10, KA-models
ok_all = stage_ok and KA_BUILDS; MOD = {S: {f: modelS(S, f) for f in FOOTS} for S in NSS}
IJ = json.load(open(os.path.join(ISOD, "iso1_g11a.json")))
for f in FOOTS:
    g0 = NS["grade"](MOD["W10"][f]); g1 = grade(MOD["W10"][f], dvec, COV)
    dk = max(max(abs(g0[gg]["A"] - g1[gg]["A"]), abs(g0[gg]["sigma"] - g1[gg]["sigma"])) for gg in GROUPS); dk = max(dk, abs(g0["chi2"] - g1["chi2"]) / g0["chi2"])
    okg = dk <= 1e-12; ref = IJ["regrade"][f"R6cX|{f}"]["CENTRAL"]["chi2"]; rel = abs(g1["chi2"] / ref - 1); okw = rel <= 1e-9
    RES["checks"][f"KA_grade|{f}"] = dict(max_diff=dk, pass_=okg); RES["checks"][f"KA_W10|{f}"] = dict(chi2=g1["chi2"], iso1=ref, rel=rel, pass_=okw)
    P(f"KA-grade [{f}]: re-implemented grade vs KRR1 grade() max diff {dk:.1e} -> {'PASS' if okg else 'FAIL'}; KA-W10: chi2 {g1['chi2']:.10f} vs ISO1 {ref:.10f} -> {'PASS' if okw else 'FAIL'}")
    ok_all &= okg and okw
    for S in ("f20", "f30"):
        J = json.load(open(os.path.join(ISOD, f"iso1_g11a_info_{S}.json"))); refA = J["regrade"][f"R6cX|{f}"]["CENTRAL"]["G1M"]["logA"]
        gS = grade(MOD[S][f], dvec, COV); d = abs(gS["G1M"]["logA"] - refA); okm = d <= 1e-9; ok_all &= okm
        RES["checks"][f"KA_models|{S}|{f}"] = dict(logA=gS["G1M"]["logA"], iso1_info=refA, diff=d, pass_=okm)
        P(f"  KA-models [{S}|{f}]: G1M log A on B21's data {gS['G1M']['logA']:+.10f} vs iso1_g11a_info_{S}.json {refA:+.10f} -> {'PASS' if okm else 'FAIL'}")

# ---------------- measured profiles per set, with patch jackknife
lmS = np.load(os.path.join(DATA, "lr_lenses.npz"))["logM"]; EDG = [8.5, 10.3, 10.6, 10.8, 11.0]
BIN = np.full(NL, -1); [BIN.__setitem__((lmS >= EDG[i]) & (lmS < EDG[i + 1]), i) for i in range(4)]
def sums(mask, keyG, keyW, pa):
    """total (4,15) and per-patch (50,4,15) sums of keyG and keyW over lenses (or randoms) in mask."""
    tg = np.zeros((4, 15)); tw = np.zeros((4, 15)); pg = np.zeros((NP, 4, 15)); pw = np.zeros((NP, 4, 15))
    for b in range(4):
        ix = np.where(mask & (BIN == b))[0]
        tg[b] = ST[keyG][ix].sum(0); tw[b] = ST[keyW][ix].sum(0)
        np.add.at(pg[:, b], pa[ix], ST[keyG][ix]); np.add.at(pw[:, b], pa[ix], ST[keyW][ix])
    return tg, tw, pg, pw
def profile(mask, kind="t"):
    """ESD (60,) and its 50 leave-one-out replicates (50, 60), Msun/pc^2. kind: t, x, rand, t_minus_rand."""
    if kind in ("t", "x"):
        tg, tw, pg, pw = sums(mask, "WGt" if kind == "t" else "WGx", "WW", patch)
        e = (tg / tw * KG).reshape(60); loo = ((tg[None] - pg) / (tw[None] - pw) * KG).reshape(NP, 60); return e, loo
    rg, rw, rpg, rpw = sums(mask, "RWGt", "RWW", rpatch)
    er = (rg / rw * KG).reshape(60); lr = ((rg[None] - rpg) / (rw[None] - rpw) * KG).reshape(NP, 60)
    if kind == "rand": return er, lr
    e, loo = profile(mask, "t"); return e - er, loo - lr
def jkcov(loo):
    n = loo.shape[0]; d = loo - loo.mean(0); return (n - 1) / n * d.T @ d
PR = {S: profile(MASK[S]) for S in MASK}
rng = np.random.default_rng(20261203); R40 = np.zeros(NL, bool); R40[rng.choice(NL, 40667, replace=False)] = True; PR["R40"] = profile(R40)
P(f"profiles built [{time.time() - T0:.0f} s]")

# ---------------- T4: the isolation ladder
gW = {f: grade(MOD["W10"][f], dvec, COV) for f in FOOTS}
II_ = np.array([b * 15 + i for b in range(4) for i in range(15) if 0.08 <= RR[i] <= 0.45])
def rung(S, f, model, kind="t", form="ratio"):
    """form 'ratio' = the frozen D_S = B21 x r_S; form 'additive' (DEPARTURES D2) = B21 + kappa_b (ESD_rec,S - ESD_rec,W10),
    kappa_b = B21 / ESD_rec,W10 averaged over the inner group I of mass bin b (defined where W10's ESD is near zero)."""
    eS, lS = (PR[S] if kind == "t" else profile(MASK[S] if S in MASK else R40, kind)); eW, lW = (PR["W10"] if kind == "t" else profile(MASK["W10"], kind))
    r = eS / eW; s = np.sqrt(np.diag(jkcov(lS)) / np.diag(jkcov(lW))); C = COV * np.outer(s, s)
    kap = np.repeat([np.mean((dvec / PR["W10"][0])[[i for i in II_ if i // 15 == b]]) for b in range(4)], 15)
    mk = (lambda a, b: dvec * (a / b)) if form == "ratio" else (lambda a, b: dvec + kap * (a - b))
    g = grade(model, mk(eS, eW), C); reps = []
    for k in range(NP):
        gk = grade(model, mk(lS[k], lW[k]), C); reps.append([fz(gk["G1M"]["logA"]), fz(gk["G3M"]["logA"])])
    reps = np.array(reps, float); nbad = int(np.isnan(reps).sum(0)[0]); sd = np.sqrt((NP - 1) / NP * np.nansum((reps - np.nanmean(reps, 0)) ** 2, 0))
    dG1 = fz(g["G1M"]["logA"]) - gW[f]["G1M"]["logA"]; dG3 = fz(g["G3M"]["logA"]) - gW[f]["G3M"]["logA"]
    return dict(form=form, grade=gsum(g), Delta_G1M=dG1, sigma_Delta_G1M=float(sd[0]), Delta_G3M=dG3, sigma_Delta_G3M=float(sd[1]), G1M_replicates_undefined=nbad,
                r_G1M_mean=float(r[GIDX["G1M"]].mean()), r_G3M_mean=float(r[GIDX["G3M"]].mean()), s_G1M_median=float(np.median(s[GIDX["G1M"]])),
                kappa_b=[float(kap[b * 15]) for b in range(4)], W10_rec_G3M_min_snr=float(np.min(eW[GIDX["G3M"]] / np.sqrt(np.diag(jkcov(lW)))[GIDX["G3M"]])))
for f in FOOTS:
    RES["T4"][f] = {"W10": dict(grade=gsum(gW[f]))}; P(f"\n================ [{f}] T4 isolation ladder"); P("  " + gshow("W10 (B21, ISO1)", gW[f]))
    for S in ("f20", "f30", "HF"):
        x = rung(S, f, MOD[S][f]); RES["T4"][f][S] = x
        xr = rung(S, f, MOD[S][f], "t_minus_rand"); x["random_subtracted"] = dict(Delta_G1M=xr["Delta_G1M"], sigma=xr["sigma_Delta_G1M"], G1M=xr["grade"]["G1M"], pass_=xr["grade"]["pass_"])
        xa = rung(S, f, MOD[S][f], form="additive"); x["additive_D2"] = xa
        P(f"  {S} [additive, D2]: " + gshow("", xa["grade"]) + f"; Delta G1M {xa['Delta_G1M']:+.3f} +- {xa['sigma_Delta_G1M']:.3f}, G3M {xa['Delta_G3M']:+.3f} +- {xa['sigma_Delta_G3M']:.3f}; kappa_b {[round(v, 3) for v in xa['kappa_b']]}")
        P(f"  {S} [ratio, frozen]: " + " ".join(f"{gg} {fz(x['grade'][gg]['logA']):+.3f}({x['grade'][gg]['nsig']:+.1f}s){'' if x['grade'][gg]['pass_'] else '*'}" for gg in GROUPS)
          + f" | chi2 {x['grade']['chi2']:.1f} p {x['grade']['p']:.2g} -> {'PASSES' if x['grade']['pass_'] else 'FAILS'}; Delta G1M {x['Delta_G1M']:+.3f} +- {x['sigma_Delta_G1M']:.3f}, "
          f"G3M {x['Delta_G3M']:+.3f} +- {x['sigma_Delta_G3M']:.3f}; mean r G1M {x['r_G1M_mean']:.3f} G3M {x['r_G3M_mean']:.3f}; random-subtracted Delta G1M {xr['Delta_G1M']:+.3f} +- {xr['sigma_Delta_G1M']:.3f}")
    tw = rung("R40", f, MOD["W10"][f]); okt = abs(tw["Delta_G1M"]) <= 3 * tw["sigma_Delta_G1M"]; ok_all &= okt
    RES["checks"][f"null_twin|{f}"] = dict(Delta=tw["Delta_G1M"], sigma=tw["sigma_Delta_G1M"], pass_=okt)
    P(f"  null twin (random 40,667 of W10, W10's model): Delta G1M {tw['Delta_G1M']:+.3f} +- {tw['sigma_Delta_G1M']:.3f} -> {'PASS' if okt else 'FAIL'}")
    def w4of(h):
        g1p = h["grade"]["G1M"]["pass_"]; sig = h["Delta_G1M"] < -2 * h["sigma_Delta_G1M"]
        return ("THE 0.5-1.1 Mpc GAP IS ISOLATION LEAKAGE" if (g1p and sig) else ("LEAKAGE CARRIES PART OF THE GAP" if sig else "THE GAP SURVIVES STRICTER ISOLATION"))
    w4 = w4of(RES["T4"][f]["HF"]); w4a = w4of(RES["T4"][f]["HF"]["additive_D2"])
    if w4a != w4: w4 += f" (FRAGILE: the additive form of D2 reads {w4a})"
    RES["T4"][f]["word"] = w4; RES["T4"][f]["word_additive_D2"] = w4a; P(f"  T4 WORD [{f}] (HF): {w4}")

# ---------------- T2: randoms
eR, lR = profile(MASK["W10"], "rand"); ixg = GIDX["G1M"]; Cr = jkcov(lR)[np.ix_(ixg, ixg)] / ((NP - len(ixg) - 2) / (NP - 1))
Ci = np.linalg.inv(Cr); one = np.ones(len(ixg)); wv = Ci @ one / (one @ Ci @ one); aR = float(wv @ eR[ixg]); sR = float(1 / math.sqrt(one @ Ci @ one))
ix3 = GIDX["G3M"]; Cr3 = jkcov(lR)[np.ix_(ix3, ix3)] / ((NP - len(ix3) - 2) / (NP - 1)); Ci3 = np.linalg.inv(Cr3); o3 = np.ones(len(ix3))
aR3 = float(o3 @ Ci3 @ eR[ix3] / (o3 @ Ci3 @ o3)); sR3 = float(1 / math.sqrt(o3 @ Ci3 @ o3))
P(f"\nT2 randoms (W10's): G1M weighted amplitude {aR:+.4f} +- {sR:.4f} Msun/pc^2 ({aR / sR:+.1f} sigma); G3M {aR3:+.4f} +- {sR3:.4f}")
for f in FOOTS:
    gap = float(wv @ (dvec - MOD["W10"][f])[ixg]); fr = aR / gap; m2 = abs(aR) >= 3 * sR and abs(fr) >= 0.2
    w2 = "RANDOM SIGNAL MATTERS" if m2 else "RANDOM SIGNAL NEGLIGIBLE"; RES["T2"][f] = dict(amp_G1M=aR, sigma=sR, amp_G3M=aR3, sigma_G3M=sR3, gap_G1M=gap, f_rand=fr, word=w2)
    if m2:
        gr = grade(MOD["W10"][f], dvec - eR, COV); RES["T2"][f]["regrade_minus_randoms"] = gsum(gr); P("  info " + gshow(f"B21 minus randoms [{f}]", gr))
    P(f"  [{f}] G1M gap (B21 - ISO1 CENTRAL, same weights) {gap:+.4f} Msun/pc^2; f_rand {fr:+.3f} -> {w2}")

# ---------------- T3: covariance
eW, lW = PR["W10"]; sj = np.sqrt(np.diag(jkcov(lW))); rat = sj / sigB
RES["T3"]["ratio_median"] = {g: float(np.median(rat[GIDX[g]])) for g in ("G1M", "G3M")}; RES["T3"]["ratio_per_point_G1M_G3M"] = {g: rat[GIDX[g]].tolist() for g in ("G1M", "G3M")}
P(f"\nT3 jackknife sigma (record, W10) / B21 sigma: median G1M {RES['T3']['ratio_median']['G1M']:.3f}, G3M {RES['T3']['ratio_median']['G3M']:.3f}")
for f in FOOTS:
    g3 = grade(MOD["W10"][f], dvec, COV * np.outer(rat, rat)); w3 = "G11a PASSES WITH JACKKNIFE ERRORS" if g3["pass_"] else "G11a FAILS WITH JACKKNIFE ERRORS"
    rg = np.ones(60); sel3 = np.concatenate([GIDX["G1M"], GIDX["G3M"]]); rg[sel3] = rat[sel3]; g3b = grade(MOD["W10"][f], dvec, COV * np.outer(rg, rg))
    RES["T3"][f] = dict(grade=gsum(g3), word=w3, info_scaled_G1M_G3M_only=gsum(g3b)); P("  " + gshow(f"[{f}] B21 data, jackknife-scaled errors", g3) + f" -> {w3}")
    P("  info " + gshow(f"[{f}] scaled at G1M and G3M only (D5)", g3b))

# ---------------- T1: cross null (footing-free)
eX, lX = profile(MASK["W10"], "x")                       # re-measured cross shear; B21's ESD_x below
B21 = os.path.join(DATA, "brouwer2021_rar"); BX = np.concatenate([np.loadtxt(os.path.join(B21, f"Fig-3_Lensing-rotation-curves_Massbin-{i}.txt"))[:, 2] / np.loadtxt(os.path.join(B21, f"Fig-3_Lensing-rotation-curves_Massbin-{i}.txt"))[:, 4] for i in (1, 2, 3, 4)])
for g in ("G1M", "G3M"):
    ix = GIDX[g]; n = len(ix); Cx = jkcov(lX)[np.ix_(ix, ix)] / ((NP - n - 2) / (NP - 1)); x = eX[ix]; t = eW[ix]
    c2 = float(x @ np.linalg.solve(Cx, x)); pv = float(CHI2.sf(c2, n)); Ci = np.linalg.inv(Cx); a = float(t @ Ci @ x / (t @ Ci @ t)); sa = float(1 / math.sqrt(t @ Ci @ t))
    okx = pv >= 0.01 and abs(a) <= 2 * sa
    Cb = COV[np.ix_(ix, ix)]; xb = BX[ix]; tb = dvec[ix]; c2b = float(xb @ np.linalg.solve(Cb, xb)); pb = float(CHI2.sf(c2b, n)); Cbi = np.linalg.inv(Cb)
    ab = float(tb @ Cbi @ xb / (tb @ Cbi @ tb)); sab = float(1 / math.sqrt(tb @ Cbi @ tb)); okb = pb >= 0.01 and abs(ab) <= 2 * sab
    RES["T1"][g] = dict(record=dict(chi2=c2, n=n, p=pv, amp=a, sigma=sa, word="CROSS NULL PASSES" if okx else "CROSS NULL FAILS"),
                        B21=dict(chi2=c2b, n=n, p=pb, amp=ab, sigma=sab, word="CROSS NULL PASSES" if okb else "CROSS NULL FAILS"))
    P(f"T1 cross {g}: record chi2 {c2:.1f}/{n} p {pv:.2g}, template amp {a:+.3f} +- {sa:.3f} -> {RES['T1'][g]['record']['word']}; "
      f"B21 chi2 {c2b:.1f}/{n} p {pb:.2g}, amp {ab:+.3f} +- {sab:.3f} -> {RES['T1'][g]['B21']['word']}")

# ---------------- T0: reproduction (information)
ratio = eW / dvec; II = np.array([b * 15 + i for b in range(4) for i in range(15) if 0.08 <= RR[i] <= 0.45])
def Qof(e, sel_b=None):
    rr = e / dvec; out = []
    for b in range(4):
        g1 = [b * 15 + i for i in range(15) if 0.50 <= RR[i] <= 1.10]; ii = [b * 15 + i for i in range(15) if 0.08 <= RR[i] <= 0.45]
        out.append(rr[g1].mean() / rr[ii].mean())
    pooled = rr[GIDX["G1M"]].mean() / rr[II].mean(); return out, pooled
qb, qp = Qof(eW); reps = np.array([Qof(lW[k])[1] for k in range(NP)]); sq = float(np.sqrt((NP - 1) / NP * ((reps - reps.mean()) ** 2).sum()))
RES["T0"] = dict(Q_per_bin=qb, Q_pooled=qp, sigma_Q_pooled=sq, ratio_per_point=ratio.tolist(), ratio_G1M_mean=float(ratio[GIDX["G1M"]].mean()), ratio_I_mean=float(ratio[II].mean()))
P(f"\nT0 re-measured W10 / B21: mean ratio I {ratio[II].mean():.3f}, G1M {ratio[GIDX['G1M']].mean():.3f}, G3M {ratio[GIDX['G3M']].mean():.3f}; "
  f"Q (G1M / I) per bin {[round(x, 3) for x in qb]}, pooled {qp:.3f} +- {sq:.3f} (record-side jackknife)")

# ---------------- lane word
for f in FOOTS:
    t4 = RES["T4"][f]["word"]; t3p = RES["T3"][f]["grade"]["pass_"]; t2m = RES["T2"][f]["word"] == "RANDOM SIGNAL MATTERS"
    t2close = t2m and RES["T2"][f].get("regrade_minus_randoms", {}).get("G1M", {}).get("pass_", False)
    if t4.startswith("THE 0.5-1.1 Mpc GAP IS ISOLATION LEAKAGE") or t3p or t2close: lw = "A MEASUREMENT SYSTEMATIC CLOSES THE 0.5-1.1 Mpc GAP"
    elif t4 == "LEAKAGE CARRIES PART OF THE GAP" or t2m: lw = "A MEASUREMENT SYSTEMATIC CARRIES PART OF IT"
    else: lw = "NO MEASUREMENT SYSTEMATIC OF THE NEEDED SIZE"
    cx = [g for g in ("G1M", "G3M") for side in ("record", "B21") if RES["T1"][g][side]["word"] == "CROSS NULL FAILS"]
    if cx: lw += f" (CAUTION: cross null fails at {', '.join(sorted(set(cx)))})"
    RES["words"][f] = dict(lane=lw, T4=t4, T3=RES["T3"][f]["word"], T2=RES["T2"][f]["word"])
    P(f"\nLANE WORD [{f}]: {lw} | T4 {t4} | T3 {RES['T3'][f]['word']} | T2 {RES['T2'][f]['word']}")
RES["checks"]["all_pass"] = bool(ok_all)
if not ok_all:
    P("A check failed: NO VERDICT on the words above."); RES["words_if_checks_passed"] = dict(RES["words"]); RES["words"] = {f: "NO VERDICT" for f in FOOTS}; finish(1)
P(f"done [{time.time() - T0:.0f} s]. Adopts nothing. kappa = 1/2 and 5.41 FITTED.")
finish(0)
