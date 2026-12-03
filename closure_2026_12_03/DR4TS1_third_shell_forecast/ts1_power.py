#!/usr/bin/env python3
"""DR4TS1 step 3: power of a third shell for the rise statistics (DR4CP1 ladder, DR4UX1 rise, DR4CP1 clean set) and for the
registered gamma-hat, alone and combined with the 250 pc sample (U) and the 250-500 pc shell (V).  POWER FORECAST ONLY.

U and V: DR4CP1's own machinery and skies (cp1_run.prep, lr_of, fit_line, word: imported, never edited; its main and twin skies
read from a copy of its scratch), so U and V enter exactly as DR4CP1 analysed them (data bootstrap errors, data weights).
Reproduction check RC: the U + V joint ladder on DR4CP1's twin skies must print DR4CP1's power (TWb 18 / 100, TWc 2 / 100).
T (synthetic third shell, ts1_model.py + ts1_skies.py): per-bin and per-cell errors cannot come from a data bootstrap (there are no
data); they are the sky-to-sky scatter of T's Newton twin skies times kappa, the ratio (data bootstrap variance) / (sky-to-sky
variance) measured on sample V's cells (PROVISIONAL), plus the mock-mean term.
Combination (stated before any third-shell data could exist): per footing, samples disjoint in distance, each against its own
conditioned Newton mocks; fixed-effect inverse variance (DR4UX1 / DR4CP1 form) and random effects with a between-sample scatter
tau in the rise (PROVISIONAL values: 0.018 = DR4UX1's U-versus-V rise difference, DerSimonian-Laird; DR4UG1's gamma scatter
0.107 / 0.073 carried into the rise through the TP6 template, 0.039 canonical / 0.026 alt).
  CP1_SCR=<copy of DR4CP1 work> TS1_CAT_V=<ux1_sample_V.csv> TS1_SCR=<scratch> caffeinate -i nice -n 10 python3 -I -B ts1_power.py
kappa = 1/2 FITTED; footings never pooled; adopts nothing.  No line here says data confirm, support or rule out a theory.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os, time
import numpy as np
from scipy.optimize import minimize
from scipy.stats import norm, chi2 as CHI2

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "closure_2026_12_03/DR4CP1_clean_pairs_rise_test"))
import cp1_run as CR  # noqa: E402  (read-only; reads CP1_SCR at import)
sys.path.pop(0)
K = CR.K
K.CAT["V"] = os.environ["TS1_CAT_V"]
SCR = os.environ["TS1_SCR"]
FOOTS = ("canonical", "alt")
N_TW, R_MAIN = 100, 64
WORDS3 = ("RISE SURVIVES IN CLEAN PAIRS", "NO RISE IN CLEAN PAIRS", "UNDECIDED")
TAU_UG1_GAMMA = {"canonical": 0.107, "alt": 0.073}
TAU_UX1 = 0.018
GHAT = dict(tp6={"canonical": 0.0725, "alt": 0.090}, reg250={"canonical": 0.140, "alt": 0.159},
            s1={"canonical": 0.0300 * math.sqrt(13111), "alt": 0.0287 * math.sqrt(13111)},
            sys_shell={"canonical": 0.0200, "alt": 0.0279},
            U_tot={"canonical": 0.0629, "alt": 0.0572}, V_tot={"canonical": 0.0365, "alt": 0.0405})
HDR = "kappa = 1/2 FITTED; footings never pooled; adopts nothing. No line here says data confirm, support or rule out a theory."
LINES = []


def P(s=""):
    print(s, flush=True); LINES.append(s)


def load_T(dout):
    def ld(p):
        z = np.load(p)
        d = {}
        for k in z.files:
            if "|" in k:
                sn, h = k.split("|"); d.setdefault(sn, {})[h] = z[k]
        return d, z
    M, zm = ld(os.path.join(SCR, f"ts1_main_{dout}.npz"))
    T, zt = ld(os.path.join(SCR, f"ts1_twins_{dout}.npz"))
    names = [str(x) for x in zt["_names"]]
    cnt = {sn: zt["_counts"][i] for i, sn in enumerate(names)}
    return M, T, cnt, [str(x) for x in zt["_cellnames"]], int(zt["_max_unresolved"]), int(zm["_max_unresolved"])


def kappa_from_V(SV, namesV):
    """ratio data-bootstrap variance / sky-to-sky variance of the cell rise R (and level L) on sample V, same fixed weights."""
    rows = []
    for i in range(len(namesV)):
        d = SV[f"cell{i}"]
        Lb, _, Rb = CR.lr_of(d["B"] - d["Nm"], d["w"])
        Ls, _, Rs = CR.lr_of(d["tw"]["H0"] - d["Nm"], d["w"])
        rows.append((np.var(Rb, ddof=1) / np.var(Rs, ddof=1), np.var(Lb, ddof=1) / np.var(Ls, ddof=1)))
    d = SV["all"]
    Lb, _, Rb = CR.lr_of(d["B"] - d["Nm"], d["w"]); Ls, _, Rs = CR.lr_of(d["tw"]["H0"] - d["Nm"], d["w"])
    sdb = np.nanstd(d["B"], 0, ddof=1); sds = np.nanstd(d["tw"]["H0"], 0, ddof=1)
    rows = np.array(rows)
    return dict(R_cells=rows[:, 0].tolist(), L_cells=rows[:, 1].tolist(), R_all=float(np.var(Rb, ddof=1) / np.var(Rs, ddof=1)),
                L_all=float(np.var(Lb, ddof=1) / np.var(Ls, ddof=1)), bin_all=((sdb / sds) ** 2).tolist(),
                median=float(np.median(np.concatenate([rows[:, 0], rows[:, 1]]))))


def prep_T(M, T, cnt, kap):
    """per subset: Nm, sig, w, and the (L, R) covariance from kappa x sky scatter + mock-mean term; the analogue of cp1_run.prep."""
    out = {}
    for sn in T:
        H0m = M[sn]["H0"]; Nm = np.nanmean(H0m, 0); Nsd = np.nanstd(H0m, 0, ddof=1)
        sds = np.nanstd(T[sn]["H0"], 0, ddof=1)
        sig = np.sqrt(kap * sds ** 2 + Nsd ** 2 / R_MAIN)
        c_ = cnt[sn]
        ok = (c_ >= CR.NMINBIN) & np.isfinite(sig) & (sig > 0) & np.isfinite(Nm)
        w = np.where(ok, 1.0 / np.where(ok, sig, 1) ** 2, 0.0)
        d = dict(n=int(c_.sum()), cnt=c_, Nm=Nm, Nsd=Nsd, sig=sig, ok=ok, w=w, main=M[sn], tw=T[sn])
        has_close = w[K.CLOSE].sum() > 0 and w[K.MID].sum() > 0
        d["formable"] = bool(has_close)
        if has_close:
            Ls, _, Rs = CR.lr_of(T[sn]["H0"] - Nm, w)
            Lm, _, Rm = CR.lr_of(H0m - Nm, w)
            d["V"] = kap * np.cov(np.vstack([Ls, Rs])) + np.cov(np.vstack([Lm, Rm])) / R_MAIN
            d["tpl"] = {h: [float(x) for x in CR.lr_of(np.nanmean(M[sn][h], 0) - Nm, w)] for h in ("TP6_canonical", "TP6_alt")}
        out[sn] = d
    return out


def cell_block(S, names, sample):
    cells = [(sample, f"cell{i}") for i in range(len(names))]
    Vs, tpl = [], []
    for _, cn in cells:
        d = S[cn]
        if "B" in d:
            V, t = CR.cell_stats(d)
        else:
            V, t = d["V"], d["tpl"]
        Vs.append(V); tpl.append(t)
    return cells, np.array(Vs), tpl


def sky_LR(S, cells, hyp, k):
    L, R = [], []
    for _, cn in cells:
        d = S[cn]
        l_, _, r_ = CR.lr_of(d["tw"][hyp][k] - d["Nm"], d["w"])
        L.append(float(l_)); R.append(float(r_))
    return np.array(L), np.array(R)


def fit_tau(L, R, V, grp, tau):
    """effective-variance line R = R0 + s L with a random per-sample offset of variance tau^2 in R (block covariance);
    errors from the Hessian, inflated by sqrt(chi2/dof) if > 1 (DR4CP1's rule)."""
    same = (grp[:, None] == grp[None, :]).astype(float)

    def f(p):
        R0, s = p
        e = R - R0 - s * L
        C = np.diag(V[:, 1, 1] - 2 * s * V[:, 0, 1] + s ** 2 * V[:, 0, 0]) + tau ** 2 * same
        return float(e @ np.linalg.solve(C, e))
    r = minimize(f, [0.0, 0.0], method="Nelder-Mead", options=dict(xatol=1e-8, fatol=1e-10, maxiter=20000, maxfev=40000))
    r = minimize(f, r.x, method="Nelder-Mead", options=dict(xatol=1e-9, fatol=1e-12, maxiter=20000, maxfev=40000))
    x = r.x; c2 = f(x)
    Cov = np.linalg.pinv(CR.hess(f, x, h=1e-3) / 2.0)
    err = np.sqrt(np.abs(np.diag(Cov)))
    dof = len(L) - 2
    infl = max(1.0, math.sqrt(c2 / dof)) if dof > 0 else 1.0
    return x, err * infl


def ladder_power(blocks, scen, tau=0.0, refs=None):
    """blocks: list of (S, cells, Varr, hypothesis-name-for-this-scenario); returns the word counts per footing and R0 stats."""
    Varr = np.concatenate([b[2] for b in blocks])
    grp = np.concatenate([np.full(len(b[1]), i) for i, b in enumerate(blocks)])
    rows = []
    for k in range(N_TW):
        L, R = [], []
        for S, cells, _, hyp in blocks:
            l_, r_ = sky_LR(S, cells, hyp, k); L.append(l_); R.append(r_)
        L, R = np.concatenate(L), np.concatenate(R)
        if tau == 0.0:
            ft = CR.fit_line(L, R, Varr)
            R0, sR0 = ft["par"][0], ft["err"][0]
        else:
            x, e = fit_tau(L, R, Varr, grp, tau)
            R0, sR0 = x[0], e[0]
        rows.append((R0, sR0, {f: CR.word(R0, sR0, refs[f]) for f in FOOTS}))
    R0s = np.array([r[0] for r in rows]); sR = np.array([r[1] for r in rows])
    ok = np.isfinite(R0s) & (np.abs(R0s) < 1.0)
    cnt = {f: {w: sum(r[2][f] == w for r in rows) for w in WORDS3} for f in FOOTS}
    return dict(words=cnt, median_R0=float(np.median(R0s)), median_sR0=float(np.median(sR)), n_runaway=int((~ok).sum()))


def ref_rise(blocks_tpl_V, foot):
    tp = "TP6_canonical" if foot == "canonical" else "TP6_alt"
    num = den = 0.0
    for tpl, Varr in blocks_tpl_V:
        for t, V in zip(tpl, Varr):
            num += t[tp][2] / V[1, 1]; den += 1 / V[1, 1]
    return num / den


def main():
    t0 = time.time()
    P("DR4TS1 power forecast for a third shell (POWER ONLY; no data beyond 500 pc exists here). " + HDR)
    SU, NU, _ = CR.prep("U")
    SV, NV, _ = CR.prep("V")
    cU, VU, tU = cell_block(SU, NU, "U")
    cV, VVv, tV = cell_block(SV, NV, "V")
    RES = {}
    # ------------------------------------------------------------ RC: reproduce DR4CP1's power on U + V
    refUV = {f: ref_rise([(tU, VU), (tV, VVv)], f) for f in FOOTS}
    rc_b = ladder_power([(SU, cU, VU, "BCMP"), (SV, cV, VVv, "BCMP")], "BCMP", refs=refUV)
    rc_c = ladder_power([(SU, cU, VU, "CMP"), (SV, cV, VVv, "CMP")], "CMP", refs=refUV)
    rc_t = ladder_power([(SU, cU, VU, "TP6_canonical"), (SV, cV, VVv, "TP6_canonical")], "TP6", refs=refUV)
    rc_pass = rc_b["words"]["canonical"][WORDS3[0]] == 18 and rc_c["words"]["canonical"][WORDS3[0]] == 2
    RES["RC"] = dict(BCMP=rc_b, CMP=rc_c, TP6=rc_t, refs=refUV, pass_=rc_pass)
    P(f"  RC reproduction of DR4CP1's power (U + V joint ladder, its skies): BCMP RISE SURVIVES {rc_b['words']['canonical'][WORDS3[0]]}/100, "
      f"CMP {rc_c['words']['canonical'][WORDS3[0]]}/100 (DR4CP1: 18 / 2) -> {'PASS' if rc_pass else 'FAIL'}; TP6 alone "
      f"{rc_t['words']['canonical'][WORDS3[0]]}/100 (DR4CP1: 54)")
    if not rc_pass:
        raise SystemExit("RC failed: stopping")
    kap = kappa_from_V(SV, NV)
    RES["kappa"] = kap
    P(f"  kappa (V: data-bootstrap variance / sky-to-sky variance): cell R {np.round(kap['R_cells'], 2).tolist()}, cell L "
      f"{np.round(kap['L_cells'], 2).tolist()}; whole sample R {kap['R_all']:.2f}, L {kap['L_all']:.2f}; median used {kap['median']:.2f}")
    k_use = kap["median"]
    # ------------------------------------------------------------ third shells
    UXrows = {}
    for dout in (700, 1000):
        M, T, cnt, names, mu1, mu2 = load_T(dout)
        ST = prep_T(M, T, cnt, k_use)
        cT, VT, tT = cell_block(ST, names, "T")
        refT = {f: ref_rise([(tT, VT)], f) for f in FOOTS}
        refAll = {f: ref_rise([(tU, VU), (tV, VVv), (tT, VT)], f) for f in FOOTS}
        P("")
        P(f"=== third shell 500-{dout} pc (synthetic, {int(cnt['all'].sum()):,d} pairs at 0.3-30 kAU; cells {names}; max unresolved redraws "
          f"{mu1} / {mu2})")
        P(f"  TP6-size rise in the ladder statistic: T alone {refT['canonical']:+.4f} / {refT['alt']:+.4f}; U+V+T {refAll['canonical']:+.4f} / "
          f"{refAll['alt']:+.4f} (U+V {refUV['canonical']:+.4f} / {refUV['alt']:+.4f})")
        P(f"  T cells: sigma(R) {np.round(np.sqrt(VT[:, 1, 1]), 4).tolist()}; sigma(L) {np.round(np.sqrt(VT[:, 0, 0]), 4).tolist()}")
        rr = {}
        scen = [("BCMP", "BCMP", "TP6 boost + companions (DR4CP1 model, T's own RUWE ranks)"),
                ("BCMPv", "BCMP", "TP6 boost + companions (T companions follow the template's V RUWE rank)"),
                ("CMP", "CMP", "companions alone (DR4CP1 model)"), ("CMPv", "CMP", "companions alone (V-rank companions in T)"),
                ("TP6_canonical", "TP6_canonical", "TP6 alone"), ("H0", "H0", "Newton")]
        for tau_name, tau in (("tau 0 (frozen DR4CP1 rule)", 0.0), ("tau 0.018 (U-V rise scatter)", TAU_UX1)):
            rr[tau_name] = {}
            for hT, hUV, lab in scen:
                al = ladder_power([(ST, cT, VT, hT)], hT, tau=0.0, refs=refT) if tau == 0.0 else None
                jo = ladder_power([(SU, cU, VU, hUV), (SV, cV, VVv, hUV), (ST, cT, VT, hT)], hT, tau=tau, refs=refAll)
                uv = ladder_power([(SU, cU, VU, hUV), (SV, cV, VVv, hUV)], hUV, tau=tau, refs=refUV) if tau > 0 else None
                rr[tau_name][hT] = dict(alone=al, joint=jo, UV=uv, label=lab)
                P(f"  [{tau_name}] {lab}: " + (f"T alone RISE SURVIVES {al['words']['canonical'][WORDS3[0]]}/100 (median R0 {al['median_R0']:+.4f} +- "
                                              f"{al['median_sR0']:.4f}); " if al else "") +
                  (f"U+V {uv['words']['canonical'][WORDS3[0]]}/100; " if uv else "") +
                  f"U+V+T RISE SURVIVES {jo['words']['canonical'][WORDS3[0]]}/100 can, {jo['words']['alt'][WORDS3[0]]}/100 alt; NO RISE "
                  f"{jo['words']['canonical'][WORDS3[1]]} / {jo['words']['alt'][WORDS3[1]]}; median R0 {jo['median_R0']:+.4f} +- {jo['median_sR0']:.4f}"
                  f"{'; runaway fits ' + str(jo['n_runaway']) if jo['n_runaway'] else ''}")
        # tau from DR4UG1 (footing-specific): joint only, the two headline scenarios
        for f in FOOTS:
            tau = TAU_UG1_GAMMA[f] * refAll[f] / GHAT["tp6"][f]
            for hT, hUV in (("BCMPv", "BCMP"), ("CMPv", "CMP")):
                jo = ladder_power([(SU, cU, VU, hUV), (SV, cV, VVv, hUV), (ST, cT, VT, hT)], hT, tau=tau, refs=refAll)
                rr.setdefault(f"tau UG1 {f}", {})[hT] = dict(tau=tau, joint=jo)
                P(f"  [tau {tau:.3f} = DR4UG1 {f} gamma scatter via TP6] {hT}: U+V+T RISE SURVIVES {jo['words'][f][WORDS3[0]]}/100 ({f}); "
                  f"median R0 {jo['median_R0']:+.4f} +- {jo['median_sR0']:.4f}")
        RES[f"ladder_{dout}"] = dict(refT=refT, refAll=refAll, sigmaR_cells=np.sqrt(VT[:, 1, 1]).tolist(), cells=names, results=rr)
        # ------------------------------------------------------------ DR4UX1-type rise on all pairs, fixed and random effects
        dA = ST["all"]
        VA = dA["V"]; sT = math.sqrt(VA[1, 1])
        UXrows[dout] = dict(sigma_T=sT)
        P(f"  DR4UX1-type rise (all pairs): T alone sigma {sT:.4f} (V {math.sqrt(CR.cell_stats(SV['all'])[0][1, 1]):.4f}, U "
          f"{math.sqrt(CR.cell_stats(SU['all'])[0][1, 1]):.4f})")
        VUa, tUa = CR.cell_stats(SU["all"]); VVa, tVa = CR.cell_stats(SV["all"])
        sig = {"U": math.sqrt(VUa[1, 1]), "V": math.sqrt(VVa[1, 1]), "T": sT}
        tp = {f: {"U": tUa["TP6_canonical" if f == "canonical" else "TP6_alt"][2], "V": tVa["TP6_canonical" if f == "canonical" else "TP6_alt"][2],
                  "T": dA["tpl"]["TP6_canonical" if f == "canonical" else "TP6_alt"][2]} for f in FOOTS}
        for tau_name, tauf in (("tau 0", lambda f: 0.0), ("tau 0.018", lambda f: TAU_UX1),
                               ("tau UG1", lambda f: TAU_UG1_GAMMA[f] * refAll[f] / GHAT["tp6"][f])):
            for hT, hUV in (("BCMPv", "BCMP"), ("CMPv", "CMP"), ("TP6_canonical", "TP6_canonical"), ("H0", "H0")):
                res = {}
                for f in FOOTS:
                    tau = tauf(f)
                    cntw = {"RISE PRESENT": 0, "NO RISE": 0, "UNDECIDED": 0, "SAMPLES DISAGREE": 0}
                    cntUV = dict(cntw)
                    for k in range(N_TW):
                        rho = {}
                        for smp, S_, h_ in (("U", SU, hUV), ("V", SV, hUV), ("T", ST, hT)):
                            d = S_["all"]
                            _, _, r_ = CR.lr_of(d["tw"][h_][k] - d["Nm"], d["w"])
                            rho[smp] = float(r_)
                        for keys, cw in ((("U", "V", "T"), cntw), (("U", "V"), cntUV)):
                            wts = np.array([1 / (sig[s_] ** 2 + tau ** 2) for s_ in keys])
                            x = np.array([rho[s_] for s_ in keys])
                            xc = float(np.sum(wts * x) / wts.sum()); sc = 1 / math.sqrt(wts.sum())
                            q = float(np.sum(wts * (x - xc) ** 2))
                            rt = float(np.sum(wts * np.array([tp[f][s_] for s_ in keys])) / wts.sum())
                            if CHI2.sf(q, len(keys) - 1) < 0.0124:
                                cw["SAMPLES DISAGREE"] += 1
                            elif xc >= 3 * sc:
                                cw["RISE PRESENT"] += 1
                            elif abs(xc) < 2 * sc and abs(xc - rt) >= 2 * sc:
                                cw["NO RISE"] += 1
                            else:
                                cw["UNDECIDED"] += 1
                    res[f] = dict(UVT=cntw, UV=cntUV)
                UXrows[dout].setdefault(tau_name, {})[hT] = res
                P(f"  [{tau_name}] DR4UX1 rise word, {hT}: U+V RISE PRESENT {res['canonical']['UV']['RISE PRESENT']}/100 -> U+V+T "
                  f"{res['canonical']['UVT']['RISE PRESENT']}/100 (canonical); alt {res['alt']['UV']['RISE PRESENT']} -> {res['alt']['UVT']['RISE PRESENT']}; "
                  f"DISAGREE {res['canonical']['UVT']['SAMPLES DISAGREE']}")
        # ------------------------------------------------------------ clean set (information in DR4CP1; no word)
        P(f"  clean set (DR4CP1 definition, > 4 arcsec): T close pairs {int(cnt['clean'][K.CLOSE].sum())}, mid {int(cnt['clean'][K.MID].sum())}: "
          f"{'rise FORMABLE' if ST['clean']['formable'] else 'rise NOT FORMABLE (no close pool beyond 500 pc at > 4 arcsec)'}")
        VUc, _ = CR.cell_stats(SU["clean"]); VVc, _ = CR.cell_stats(SV["clean"])
        sUV = 1 / math.sqrt(1 / VUc[1, 1] + 1 / VVc[1, 1])
        info = dict(clean_formable=ST["clean"]["formable"], sigma_clean_UV=sUV)
        if ST["clean2"]["formable"]:
            s2 = math.sqrt(ST["clean2"]["V"][1, 1])
            info.update(sigma_clean2_T=s2, sigma_clean_UV_plus_T2=1 / math.sqrt(1 / VUc[1, 1] + 1 / VVc[1, 1] + 1 / s2 ** 2),
                        clean2_close=int(cnt["clean2"][K.CLOSE].sum()), clean2_mid=int(cnt["clean2"][K.MID].sum()))
            P(f"  clean-set rise sigma: U+V {sUV:.4f}; information variant T at > 2 arcsec ({info['clean2_close']} close / {info['clean2_mid']} mid) "
              f"sigma {s2:.4f} -> U+V+T2 {info['sigma_clean_UV_plus_T2']:.4f}; TP6-size clean rise about +0.029 / +0.036")
        UXrows[dout]["clean"] = info
    RES["ux1_rise"] = UXrows
    # ------------------------------------------------------------ registered gamma-hat (analytic, PROVISIONAL)
    MOD = json.load(open(os.path.join(HERE, "ts1_model.json")))
    P("")
    P("REGISTERED GAMMA-HAT (analytic Gaussian, PROVISIONAL): sigma_fit = s1 / sqrt(N_R) with s1 from the shell (0.0300 / 0.0287 at 13,111), "
      "sigma_sys = the shell's (b), tau = DR4UG1's between-sub-sample scatter; ABOVE NEWTON needs >= 3 sigma; TP6 = 1.0725 / 1.090")
    GH = {}
    for wn in ("500-700", "500-1000"):
        NR = MOD["calibrated_counts"][wn]["registered_R"]
        GH[wn] = {}
        for f in FOOTS:
            sfit = GHAT["s1"][f] / math.sqrt(NR)
            row = {}
            for tn, tau in (("no tau", 0.0), ("tau", TAU_UG1_GAMMA[f])):
                sT_ = math.sqrt(sfit ** 2 + GHAT["sys_shell"][f] ** 2 + tau ** 2)
                sU_ = math.sqrt(GHAT["U_tot"][f] ** 2 + tau ** 2); sV_ = math.sqrt(GHAT["V_tot"][f] ** 2 + tau ** 2)
                sC = 1 / math.sqrt(1 / sT_ ** 2 + 1 / sU_ ** 2 + 1 / sV_ ** 2)
                sUV = 1 / math.sqrt(1 / sU_ ** 2 + 1 / sV_ ** 2)
                d_ = GHAT["tp6"][f]
                pw = lambda s: float(norm.sf(3 - d_ / s))
                # truth Newton: |x| < 2 sigma AND x <= (250 pc size) - 2 sigma (DR4UG1's CONSISTENT WITH NEWTON)
                cn = lambda s: max(0.0, float(norm.cdf(min(2.0, (GHAT["reg250"][f] - 2 * s) / s)) - norm.cdf(-2.0)))
                row[tn] = dict(sigma_T=sT_, sigma_UVT=sC, sigma_UV=sUV, P_above_newton_TP6_T=pw(sT_), P_above_newton_TP6_UVT=pw(sC),
                               P_above_newton_TP6_UV=pw(sUV), TP6_over_sigma_UVT=d_ / sC, sigma_needed=d_ / 3,
                               P_consistent_newton_if_newton_UVT=cn(sC))
            GH[wn][f] = dict(N_R=NR, sigma_fit=sfit, **row)
            P(f"  {wn} {f}: N_R {NR:.0f}, sigma_fit {sfit:.4f}; no tau: sigma_T {row['no tau']['sigma_T']:.4f}, U+V {row['no tau']['sigma_UV']:.4f} -> "
              f"U+V+T {row['no tau']['sigma_UVT']:.4f} (needed {d_ / 3:.4f}); P(ABOVE NEWTON | TP6) U+V {row['no tau']['P_above_newton_TP6_UV']:.2f} -> "
              f"U+V+T {row['no tau']['P_above_newton_TP6_UVT']:.2f}; with tau {TAU_UG1_GAMMA[f]}: sigma U+V+T {row['tau']['sigma_UVT']:.4f}, "
              f"P {row['tau']['P_above_newton_TP6_UVT']:.2f}")
    RES["gamma_hat"] = GH
    # floor: with tau per sample, sigma >= tau / sqrt(K) for K samples however many pairs
    P(f"  floor with tau: sigma >= tau / sqrt(3) = {TAU_UG1_GAMMA['canonical'] / math.sqrt(3):.3f} / {TAU_UG1_GAMMA['alt'] / math.sqrt(3):.3f} "
      f"against the needed {GHAT['tp6']['canonical'] / 3:.3f} / {GHAT['tp6']['alt'] / 3:.3f}; rise statistic floor with tau 0.018: "
      f"{TAU_UX1 / math.sqrt(3):.4f} against TP6 / 3 = {refUV['canonical'] / 3:.4f} / {refUV['alt'] / 3:.4f}")
    RES["wall_s"] = time.time() - t0
    P(f"  wall {time.time() - t0:.0f} s. " + HDR)
    json.dump(RES, open(os.path.join(HERE, "ts1_power.json"), "w"), indent=1, default=lambda o: o.tolist() if isinstance(o, np.ndarray) else
              (bool(o) if isinstance(o, np.bool_) else float(o)))
    open(os.path.join(HERE, "ts1_power.out"), "w").write("\n".join(LINES) + "\n")


if __name__ == "__main__":
    main()
