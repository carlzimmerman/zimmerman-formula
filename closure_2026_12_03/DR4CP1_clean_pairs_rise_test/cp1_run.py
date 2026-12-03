#!/usr/bin/env python3
"""DR4CP1 measurement, ladder fit, clean set, power, twins and words (criteria FROZEN_CRITERIA.md, committed alone first as
096d339c90).  POST HOC, information only.  Reads the skies written by cp1_skies.py from the scratch dir.
Order inside the script: power and twins are computed and printed FIRST (they need only the data's per-cell errors and
weights, never a data level or rise), then the data's cells, fit and clean set.
  CP1_SCR=<scratch> caffeinate -i nice -n 17 python3 -I -B cp1_run.py
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os, time
import numpy as np
from scipy.optimize import minimize
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import cp1_common as K  # noqa: E402
sys.path.pop(0)
SR, wbp = K.SR, K.wbp

SCR = os.environ["CP1_SCR"]
N_BOOT, SEED_BOOT, NMINBIN, R_MAIN, N_TW = 400, 20261223900, 10, 64, 100
FOOTS = ("canonical", "alt")
TP6 = {"canonical": "TP6_canonical", "alt": "TP6_alt"}
BL = {"canonical": "H2_canonical", "alt": "H2_alt"}
HDR = "kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing. No line here says data confirm, support or rule out anything."
LINES = []


def P(s=""):
    print(s, flush=True); LINES.append(s)


def load_sky(path):
    z = np.load(path)
    d = {}
    for k in z.files:
        if "|" in k:
            sn, h = k.split("|"); d.setdefault(sn, {})[h] = z[k]
    return d


# ---------------------------------------------------------------- pooling with fixed weights
def lr_of(D, w):
    """D (..., 12) Delta; w (12,) fixed weights (0 = excluded).  Returns L, M, R arrays."""
    wc, wm = w.copy(), w.copy(); wc[K.MID] = 0; wm[K.CLOSE] = 0
    Dz = np.where(np.isfinite(D), D, 0.0)
    L = (Dz * wc).sum(-1) / wc.sum(); M = (Dz * wm).sum(-1) / wm.sum()
    return L, M, M - L


# ---------------------------------------------------------------- effective-variance line fit
def chi2_fn(par, L, R, V, groups=None):
    R0 = par[0]
    s = par[1] if groups is None else np.asarray(par)[1:][groups]
    e = R - R0 - s * L
    ve = V[:, 1, 1] - 2 * s * V[:, 0, 1] + s ** 2 * V[:, 0, 0]
    return float(np.sum(e ** 2 / ve))


def hess(f, x, h=1e-4):
    x = np.asarray(x, float); n = len(x); Hm = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            ei = np.zeros(n); ej = np.zeros(n); ei[i] = h; ej[j] = h
            Hm[i, j] = (f(x + ei + ej) - f(x + ei - ej) - f(x - ei + ej) + f(x - ei - ej)) / (4 * h * h)
    return Hm


def fit_line(L, R, V, groups=None):
    npar = 2 if groups is None else 1 + int(groups.max()) + 1
    f = lambda p: chi2_fn(p, L, R, V, groups)
    x0 = np.zeros(npar)
    r = minimize(f, x0, method="Nelder-Mead", options=dict(xatol=1e-8, fatol=1e-10, maxiter=20000, maxfev=40000))
    r = minimize(f, r.x, method="Nelder-Mead", options=dict(xatol=1e-9, fatol=1e-12, maxiter=20000, maxfev=40000))
    x = r.x; c2 = f(x)
    Cov = np.linalg.pinv(hess(f, x, h=1e-3) / 2.0)
    err = np.sqrt(np.diag(Cov))
    dof = len(L) - npar
    infl = max(1.0, math.sqrt(c2 / dof)) if dof > 0 else 1.0
    s = x[1] if groups is None else x[1:][groups]
    ve = V[:, 1, 1] - 2 * s * V[:, 0, 1] + s ** 2 * V[:, 0, 0]
    res = (R - x[0] - s * L) / np.sqrt(ve)
    return dict(par=x.tolist(), err_raw=err.tolist(), err=(err * infl).tolist(), chi2=c2, dof=dof, infl=infl, resid=res.tolist(),
                corr=float(Cov[0, 1] / math.sqrt(Cov[0, 0] * Cov[1, 1])))


def word(R0, sR0, rtp6):
    if R0 >= 3 * sR0:
        return "RISE SURVIVES IN CLEAN PAIRS"
    if abs(R0) < 2 * sR0 and abs(R0 - rtp6) >= 2 * sR0:
        return "NO RISE IN CLEAN PAIRS"
    return "UNDECIDED"


def gls(y, X, C):
    Ci = np.linalg.inv(C); F = X.T @ Ci @ X; Cov = np.linalg.inv(F); p = Cov @ X.T @ Ci @ y
    r = y - X @ p
    return float(r @ Ci @ r), p, np.sqrt(np.diag(Cov))


# ---------------------------------------------------------------- per sample: data, bootstrap, skies
def prep(sample):
    c, star, ex = K.load_nonvel(sample)
    del star
    s = c["sep_kAU"]
    lab, names, edges, cnts = K.cells_of(ex, s)
    subsets = {f"cell{i}": lab == i for i in range(len(names))}
    subsets["clean"] = K.clean_mask(ex, s)
    subsets["all"] = np.ones(len(s), bool)
    _, vt, _ = wbp.ingest_csv(K.CAT[sample])
    skX, vtX, _ = SR.SM.extended_model("thermal")
    modmed = np.array([np.median(vtX[(skX >= lo) & (skX < hi) & (vtX < wbp.VTCAP)]) for lo, hi in zip(K.EDGES[:-1], K.EDGES[1:])])
    M = load_sky(os.path.join(SCR, f"cp1_main_{sample}.npz"))
    T = load_sky(os.path.join(SCR, f"cp1_twins_{sample}.npz"))
    rng = np.random.default_rng(SEED_BOOT + (0 if sample == "U" else 1))
    out = {}
    for sn, m in subsets.items():
        idx = np.flatnonzero(m)
        cnt = np.array([int(((s[idx] >= lo) & (s[idx] < hi)).sum()) for lo, hi in zip(K.EDGES[:-1], K.EDGES[1:])])
        rb = SR.rb_fast(s, vt, m, modmed, K.EDGES)
        B = np.empty((N_BOOT, 12))
        for b in range(N_BOOT):
            j = idx[rng.integers(0, len(idx), len(idx))]
            B[b] = SR.rb_fast(s[j], vt[j], np.ones(len(j), bool), modmed, K.EDGES)
        H0 = M[sn]["H0"]; Nm = np.nanmean(H0, 0); Nsd = np.nanstd(H0, 0, ddof=1)
        sig = np.sqrt(np.nanstd(B, 0, ddof=1) ** 2 + Nsd ** 2 / R_MAIN)
        ok = (cnt >= NMINBIN) & np.isfinite(sig) & (sig > 0) & np.isfinite(Nm)
        w = np.where(ok, 1.0 / np.where(ok, sig, 1) ** 2, 0.0)
        out[sn] = dict(n=int(m.sum()), cnt=cnt, rb=rb, B=B, Nm=Nm, Nsd=Nsd, sig=sig, ok=ok, w=w, main=M[sn], tw=T[sn])
    return out, names, edges


def cell_stats(d):
    """data-independent parts first: errors (bootstrap + mock), template rises.  The data L, R only when asked."""
    w, Nm = d["w"], d["Nm"]
    Lb, Mb, Rb = lr_of(d["B"] - Nm, w)
    Lm, Mm, Rm = lr_of(d["main"]["H0"] - Nm, w)
    Vb = np.cov(np.vstack([Lb, Rb])); Vm = np.cov(np.vstack([Lm, Rm])) / R_MAIN
    V = Vb + Vm
    tpl = {}
    for h in ("TP6_canonical", "TP6_alt", "H2_canonical", "H2_alt"):
        Sx = np.nanmean(d["main"][h], 0) - Nm
        tpl[h] = [float(x) for x in lr_of(Sx, w)]
    return V, tpl


def main():
    t0 = time.time()
    P("DR4CP1: contamination ladder and clean set (POST HOC, information only). " + HDR)
    S, NAMES = {}, {}
    for smp in ("U", "V"):
        S[smp], NAMES[smp], edges = prep(smp)
        P(f"  sample {smp}: cells {NAMES[smp]}; edges RUWE {edges['ruwe']} G {edges['gfaint']}; clean set {S[smp]['clean']['n']} pairs "
          f"({time.time() - t0:.0f} s)")
    cells = [(smp, f"cell{i}") for smp in ("U", "V") for i in range(len(NAMES[smp]))]
    grp = np.array([0 if smp == "U" else 1 for smp, _ in cells])
    Vs, TPLs = [], []
    for smp, cn in cells:
        V, tpl = cell_stats(S[smp][cn]); Vs.append(V); TPLs.append(tpl)
    Varr = np.array(Vs)
    wR = 1 / Varr[:, 1, 1]

    def ref(h, mask=None):
        m = np.ones(len(cells), bool) if mask is None else mask
        return float(np.sum(wR[m] * np.array([t[h][2] for t in TPLs])[m]) / np.sum(wR[m]))
    REF = {f: dict(tp6=ref(TP6[f]), bl=ref(BL[f]), tp6_U=ref(TP6[f], grp == 0), tp6_V=ref(TP6[f], grp == 1),
                   bl_U=ref(BL[f], grp == 0), bl_V=ref(BL[f], grp == 1)) for f in FOOTS}
    P("")
    P("Template-size rises in this statistic (cells weighted by 1 / Var R): " + "; ".join(
        f"{f}: TP6 joint {REF[f]['tp6']:+.4f} (U {REF[f]['tp6_U']:+.4f}, V {REF[f]['tp6_V']:+.4f}), bare law joint {REF[f]['bl']:+.4f} "
        f"(U {REF[f]['bl_U']:+.4f}, V {REF[f]['bl_V']:+.4f})" for f in FOOTS))
    P("Per-cell template close level / rise (TP6 canonical; H2 canonical): " + "; ".join(
        f"{smp}{cn[4:]} {t['TP6_canonical'][0]:+.3f}/{t['TP6_canonical'][2]:+.3f}, {t['H2_canonical'][0]:+.3f}/{t['H2_canonical'][2]:+.3f}"
        for (smp, cn), t in zip(cells, TPLs)))

    # ------------------------------------------------------------ POWER AND TWINS FIRST (no data level or rise used)
    def sky_LR(hyp, k):
        L, R = [], []
        for smp, cn in cells:
            d = S[smp][cn]
            l_, _, r_ = lr_of(d["tw"][hyp][k] - d["Nm"], d["w"])
            L.append(float(l_)); R.append(float(r_))
        return np.array(L), np.array(R)
    TW = {}
    for hyp, nm in (("BCMP", "TWb"), ("CMP", "TWc"), ("H0", "TWn"), ("TP6_canonical", "TWt")):
        rows = []
        for k in range(N_TW):
            L, R = sky_LR(hyp, k)
            ft = fit_line(L, R, Varr)
            rows.append(dict(R0=ft["par"][0], sR0=ft["err"][0], s=ft["par"][1], ss=ft["err"][1], chi2=ft["chi2"],
                             words={f: word(ft["par"][0], ft["err"][0], REF[f]["tp6"]) for f in FOOTS}, L=L, R=R))
        TW[nm] = rows
    # TWm: TWn skies with V's cell r1g1 rise raised by 5 sqrt(Var R)
    jm = [i for i, (smp, cn) in enumerate(cells) if smp == "V" and NAMES["V"][int(cn[4:])] == "r1g1"][0]
    caught = 0
    for r in TW["TWn"]:
        R = r["R"].copy(); R[jm] += 5 * math.sqrt(Varr[jm, 1, 1])
        ft = fit_line(r["L"], R, Varr)
        caught += int(ft["resid"][jm] >= 3)
    summ = {}
    for nm, rows in TW.items():
        R0s = np.array([x["R0"] for x in rows]); sR0 = np.array([x["sR0"] for x in rows])
        ss_ = np.array([x["s"] for x in rows]); sss = np.array([x["ss"] for x in rows])
        cnt = {f: {wd: sum(x["words"][f] == wd for x in rows) for wd in ("RISE SURVIVES IN CLEAN PAIRS", "NO RISE IN CLEAN PAIRS", "UNDECIDED")} for f in FOOTS}
        first20 = {f: sum(x["words"][f] == "RISE SURVIVES IN CLEAN PAIRS" for x in rows[:20]) for f in FOOTS}
        summ[nm] = dict(mean_R0=float(R0s.mean()), sd_R0=float(R0s.std(ddof=1)), mean_sR0=float(sR0.mean()), mean_s=float(ss_.mean()),
                        sd_s=float(ss_.std(ddof=1)), mean_ss=float(sss.mean()), words=cnt, rise_survives_first20=first20,
                        mean_L=float(np.mean([x["L"].mean() for x in rows])))
    planted = REF["canonical"]["tp6"]
    b, c_, n_ = summ["TWb"], summ["TWc"], summ["TWn"]
    TWb_pass = abs(b["mean_R0"] - planted) < b["mean_sR0"]
    TWc_pass = (all(c_["words"][f]["RISE SURVIVES IN CLEAN PAIRS"] <= 5 and c_["rise_survives_first20"][f] <= 1 for f in FOOTS)
                and abs(c_["mean_R0"]) < c_["mean_sR0"] and c_["mean_s"] >= 3 * c_["sd_s"] / math.sqrt(N_TW))
    TWn_pass = abs(n_["mean_R0"]) < 0.5 * n_["mean_sR0"] and abs(n_["mean_s"]) < 0.5 * n_["mean_ss"]
    TWm_pass = caught >= 90
    power = b["words"]["canonical"]["RISE SURVIVES IN CLEAN PAIRS"]
    P("")
    P("POWER AND TWINS (100 mock skies per scenario, both samples, joint fit; computed before any data level or rise):")
    for nm, lab_ in (("TWb", "TP6 canonical boost + RUWE-linked companions"), ("TWc", "companions alone"), ("TWn", "Newton"), ("TWt", "TP6 canonical alone")):
        x = summ[nm]
        P(f"  {nm} {lab_}: mean R0 {x['mean_R0']:+.4f} (SD {x['sd_R0']:.4f}, mean sigma {x['mean_sR0']:.4f}); mean s {x['mean_s']:+.3f} "
          f"(SD {x['sd_s']:.3f}, mean sigma {x['mean_ss']:.3f}); mean L {x['mean_L']:+.4f}")
        for f in FOOTS:
            w_ = x["words"][f]
            P(f"      {f}: RISE SURVIVES {w_['RISE SURVIVES IN CLEAN PAIRS']}/100, NO RISE {w_['NO RISE IN CLEAN PAIRS']}/100, "
              f"UNDECIDED {w_['UNDECIDED']}/100 (RISE SURVIVES in first 20: {x['rise_survives_first20'][f]})")
    P(f"  planted TP6 canonical rise (joint reference) {planted:+.4f}")
    P(f"  TWb {'PASS' if TWb_pass else 'FAIL'}; TWc {'PASS' if TWc_pass else 'FAIL'}; TWn {'PASS' if TWn_pass else 'FAIL'}; "
      f"TWm caught {caught}/100 -> {'PASS' if TWm_pass else 'FAIL'}")
    cannot = power < 50
    P(f"  POWER: a TP6-size boost with companions prints RISE SURVIVES in {power}/100 skies"
      + (" -> THIS TEST CANNOT DECIDE whether a TP6-size boost is present (fewer than half)." if cannot else "."))

    # ------------------------------------------------------------ DATA
    P("")
    P("DATA cells (Delta vs each cell's own 64 conditioned Newton skies): sample cell | n close/mid | L | M | R | template rise TP6 can")
    Ld, Rd, Md = [], [], []
    for (smp, cn), V, t in zip(cells, Vs, TPLs):
        d = S[smp][cn]
        L, M, R = lr_of(d["rb"] - d["Nm"], d["w"])
        Ld.append(float(L)); Md.append(float(M)); Rd.append(float(R))
        nc = int(d["cnt"][K.CLOSE].sum()); nmid = int(d["cnt"][K.MID].sum())
        P(f"  {smp} {NAMES[smp][int(cn[4:])]:5s} | {nc:5d}/{nmid:5d} | {L:+.4f} +- {math.sqrt(V[0, 0]):.4f} | {M:+.4f} | {R:+.4f} +- {math.sqrt(V[1, 1]):.4f} "
          f"(corr LR {V[0, 1] / math.sqrt(V[0, 0] * V[1, 1]):+.2f}) | {t['TP6_canonical'][2]:+.4f}")
    Ld, Rd = np.array(Ld), np.array(Rd)
    FJ = fit_line(Ld, Rd, Varr)
    FU = fit_line(Ld[grp == 0], Rd[grp == 0], Varr[grp == 0])
    FV = fit_line(Ld[grp == 1], Rd[grp == 1], Varr[grp == 1])
    FG = fit_line(Ld, Rd, Varr, groups=grp)
    P("")
    P("LADDER FIT R = R0 + s L (effective variance; errors x sqrt(chi2/dof) if > 1):")
    for nm, ft in (("joint (headline)", FJ), ("U alone", FU), ("V alone", FV)):
        P(f"  {nm:16s}: R0 {ft['par'][0]:+.4f} +- {ft['err'][0]:.4f} (raw {ft['err_raw'][0]:.4f}); s {ft['par'][1]:+.3f} +- {ft['err'][1]:.3f}; "
          f"chi2 {ft['chi2']:.2f} / {ft['dof']} (inflation {ft['infl']:.2f}); corr(R0, s) {ft['corr']:+.2f}")
    P(f"  joint, slope per sample: R0 {FG['par'][0]:+.4f} +- {FG['err'][0]:.4f}; s_U {FG['par'][1]:+.3f} +- {FG['err'][1]:.3f}; s_V {FG['par'][2]:+.3f} "
      f"+- {FG['err'][2]:.3f}; chi2 {FG['chi2']:.2f} / {FG['dof']}")
    out3 = [f"{cells[i][0]}{NAMES[cells[i][0]][int(cells[i][1][4:])]} {FJ['resid'][i]:+.2f}" for i in range(len(cells)) if abs(FJ["resid"][i]) >= 3]
    P(f"  cells with |standardized residual| >= 3 (information): {out3 if out3 else 'none'}")
    twins_ok = TWb_pass and TWc_pass and TWn_pass
    R0, sR0 = FJ["par"][0], FJ["err"][0]
    WORDS, DIST = {}, {}
    for f in FOOTS:
        wd = word(R0, sR0, REF[f]["tp6"])
        WORDS[f] = wd if twins_ok else f"NO WORD (twin failed); the rule alone gives {wd}"
        DIST[f] = dict(zero=R0 / sR0, tp6=(R0 - REF[f]["tp6"]) / sR0, bl=(R0 - REF[f]["bl"]) / sR0)
    P("")
    for f in FOOTS:
        P(f"WORD ({f}): {WORDS[f]}.  R0 {R0:+.4f} +- {sR0:.4f}: {DIST[f]['zero']:+.2f} sigma from zero, {DIST[f]['tp6']:+.2f} from the TP6-size "
          f"rise {REF[f]['tp6']:+.4f}, {DIST[f]['bl']:+.2f} from the bare law's {REF[f]['bl']:+.4f}")

    # ------------------------------------------------------------ CLEAN SET
    P("")
    P("CLEAN SET (cleanest RUWE third AND brightest G third AND > 4 arcsec AND Q2 pass; information, no word):")
    CS = {}
    for smp in ("U", "V"):
        d = S[smp]["clean"]
        V, tpl = cell_stats(d)
        L, M, R = lr_of(d["rb"] - d["Nm"], d["w"])
        ok = d["ok"]
        Dd = (d["rb"] - d["Nm"])[ok]
        Cb = np.cov((d["B"] - d["Nm"])[:, ok].T) if ok.sum() > 1 else None
        CN = np.cov(d["main"]["H0"][:, ok].T) / R_MAIN
        fits = {}
        for f in FOOTS:
            Sx = (np.nanmean(d["main"][TP6[f]], 0) - d["Nm"])[ok]
            CSx = np.cov((d["main"][TP6[f]] - d["main"]["H0"])[:, ok].T) / R_MAIN
            C = Cb + CN + CSx
            X = np.array([np.ones(ok.sum()), Sx]).T
            c2, p, e = gls(Dd, X, C)
            fits[f] = dict(A=float(p[1]), sA=float(e[1]), b=float(p[0]), chi2=c2, dof=int(ok.sum()) - 2, S=Sx, D=Dd, C=C)
        CS[smp] = dict(n=d["n"], cnt=d["cnt"].tolist(), L=(float(L), math.sqrt(V[0, 0])), M=float(M), R=(float(R), math.sqrt(V[1, 1])),
                       tpl=tpl, fits=fits, nbins=int(ok.sum()))
        P(f"  {smp}: {d['n']} pairs, bins used {int(ok.sum())} (counts {d['cnt'].tolist()}); L {L:+.4f} +- {math.sqrt(V[0, 0]):.4f}, M {M:+.4f}, "
          f"rise {R:+.4f} +- {math.sqrt(V[1, 1]):.4f}; TP6 rise can/alt {tpl['TP6_canonical'][2]:+.4f}/{tpl['TP6_alt'][2]:+.4f}, bare law "
          f"{tpl['H2_canonical'][2]:+.4f}/{tpl['H2_alt'][2]:+.4f}")
        for f in FOOTS:
            x = fits[f]
            P(f"      TP6 {f} amplitude (free flat offset): A {x['A']:+.2f} +- {x['sA']:.2f}, offset {x['b']:+.4f}, chi2 {x['chi2']:.1f} / {x['dof']}")
    wU, wV = 1 / CS["U"]["R"][1] ** 2, 1 / CS["V"]["R"][1] ** 2
    Rc = (wU * CS["U"]["R"][0] + wV * CS["V"]["R"][0]) / (wU + wV); sRc = 1 / math.sqrt(wU + wV)
    zUV = (CS["V"]["R"][0] - CS["U"]["R"][0]) / math.hypot(CS["U"]["R"][1], CS["V"]["R"][1])
    CSJ = {}
    for f in FOOTS:
        rt = (wU * CS["U"]["tpl"][TP6[f]][2] + wV * CS["V"]["tpl"][TP6[f]][2]) / (wU + wV)
        rb_ = (wU * CS["U"]["tpl"][BL[f]][2] + wV * CS["V"]["tpl"][BL[f]][2]) / (wU + wV)
        fu, fv = CS["U"]["fits"][f], CS["V"]["fits"][f]
        nU, nV = len(fu["D"]), len(fv["D"])
        y = np.concatenate([fu["D"], fv["D"]]); C = np.zeros((nU + nV, nU + nV)); C[:nU, :nU] = fu["C"]; C[nU:, nU:] = fv["C"]
        X = np.array([np.r_[np.ones(nU), np.zeros(nV)], np.r_[np.zeros(nU), np.ones(nV)], np.r_[fu["S"], fv["S"]]]).T
        c2, p, e = gls(y, X, C)
        CSJ[f] = dict(rise=Rc, s_rise=sRc, tp6=rt, bl=rb_, A=float(p[2]), sA=float(e[2]), chi2=c2, dof=nU + nV - 3,
                      z_zero=Rc / sRc, z_tp6=(Rc - rt) / sRc, z_bl=(Rc - rb_) / sRc)
        P(f"  combined ({f}): rise {Rc:+.4f} +- {sRc:.4f} (z V-U {zUV:+.2f}): {Rc / sRc:+.2f} sigma from zero, {(Rc - rt) / sRc:+.2f} from TP6 {rt:+.4f}, "
          f"{(Rc - rb_) / sRc:+.2f} from the bare law {rb_:+.4f}; joint TP6 amplitude A {p[2]:+.2f} +- {e[2]:.2f} (chi2 {c2:.1f} / {nU + nV - 3})")

    def dflt(o):
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.bool_,)):
            return bool(o)
        if isinstance(o, (np.integer,)):
            return int(o)
        return float(o)
    for smp in CS:
        for f in FOOTS:
            for k in ("S", "D", "C"):
                CS[smp]["fits"][f].pop(k)
    RES = dict(criteria_commit="096d339c90", cells=[f"{a}:{NAMES[a][int(b[4:])]}" for a, b in cells], refs=REF,
               twins=dict(summary=summ, TWb_pass=TWb_pass, TWc_pass=TWc_pass, TWn_pass=TWn_pass, TWm_caught=caught, TWm_pass=TWm_pass,
                          power_canonical=power, cannot_decide=cannot),
               data=dict(L=Ld.tolist(), R=Rd.tolist(), M=Md, V=Varr.tolist()), fit_joint=FJ, fit_U=FU, fit_V=FV, fit_joint_slopes=FG,
               words=WORDS, distances=DIST, clean=CS, clean_joint=CSJ, wall_s=time.time() - t0)
    P(f"wall {time.time() - t0:.0f} s. " + HDR)
    json.dump(RES, open(os.path.join(K.HERE, "cp1_results.json"), "w"), indent=1, default=dflt)
    open(os.path.join(K.HERE, "cp1_results.out"), "w").write("\n".join(LINES) + "\n")


if __name__ == "__main__":
    main()
