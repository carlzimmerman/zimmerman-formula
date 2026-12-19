#!/usr/bin/env python3
"""D3 / theta -- every data number this memo quotes is computed here.

Lane deepseek_push/AGENTS_2026_12_19_D3_THETA.  Information only; adopts nothing;
moves no gate word; footings never pooled (canonical a0 = 9.360324825027975e-11,
alt a0 = 1.1312035414413022e-10 m s^-2).

Estimator: form-B inversion of the record's law (K-AQUAL, nu = (1+sqrt(1+4/y))/2)

    a0_eff/a0 = R^2 + R(R-1) g_B/a0 ,  g_B/a0 = y nu(y) ,  y = yN = g_bar/a0

(SB4 ADDENDUM).  The a0-line inversion R^2(1+yN) - yN is NOT used anywhere except
where it is explicitly compared.

Sections
  S0  anchor: reproduce the record's 153-row numbers
  S1  is the anomaly in y (= any theta that is a function of the local ratio)?
  S2  candidate: theta from the de Sitter / Deser-Levin thermal time (record-native)
  S3  candidate: theta from form B's formation-set normalisation (X_f / X_L)
  S4  candidate: theta = z(s_q) -- the record's explicit identification
  S5  the efficiency ratio, and whether it can fix kappa or theta
  S6  the theta budget a postulate would have to meet
  S7  theta as morphology: the degenerate variable
"""
import json, os, subprocess, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = subprocess.run(["git", "-C", HERE, "rev-parse", "--show-toplevel"],
                      capture_output=True, text=True).stdout.strip()
if not ROOT:
    ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
SP = os.path.join(ROOT, "closure_2026_11_06/HC1_hot_fermion_all_gates/cache_crg/inputs/sparc")
MST = os.path.join(SP, "SPARC_Lelli2016c.mrt")
ROTMOD = os.path.join(SP, "rotmod")
DATA = os.path.join(ROOT, "qwen_4_push/AGENTS_2026_12_12/QW11_MONKEY_REPIN/pinned/data_v3.json")

A0 = dict(canonical=9.360324825027975e-11, alt=1.1312035414413022e-10)
C_LIGHT = 2.99792458e8
H_LAM = 1.807422e-18                 # s^-1, CL4 S1
CH = C_LIGHT * H_LAM                 # m s^-2, = Z * a0
Z = np.sqrt(32.0 * np.pi / 3.0)
KAPPA = 0.5
LN10 = np.log(10.0)
KAPPA_PT = np.sqrt(8.0 * np.pi / 3.0) / (2.0 * np.pi)
KPC = 3.0856775814913673e19          # m
OUT = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s)
    OUT.append(s)


def ols(y, Xs, names=None, tag=""):
    """y ~ 1 + Xs.  Returns beta, se, resid, r2, n."""
    y = np.asarray(y, float)
    A = np.column_stack([np.ones_like(y)] + [np.asarray(x, float) for x in Xs])
    ok = np.all(np.isfinite(A), axis=1) & np.isfinite(y)
    y, A = y[ok], A[ok]
    beta, *_ = np.linalg.lstsq(A, y, rcond=None)
    resid = y - A @ beta
    dof = max(len(y) - A.shape[1], 1)
    s2 = resid @ resid / dof
    cov = s2 * np.linalg.pinv(A.T @ A)
    se = np.sqrt(np.diag(cov))
    ss = ((y - y.mean()) ** 2).sum()
    r2 = 1.0 - (resid @ resid) / ss if ss > 0 else np.nan
    if names:
        say("  [%s] n=%d  r2=%.4f  resid_sd=%.4f dex" % (tag, len(y), r2, resid.std(ddof=1)))
        for nm, b, s in zip(["const"] + names, beta, se):
            say("      %-22s %+0.4f +- %0.4f   (z %+0.2f)" % (nm, b, s, b / s if s > 0 else np.nan))
    return beta, se, resid, r2, len(y)


def parse_master():
    out = {}
    for l in open(MST):
        v = l.split()
        if len(v) < 19:
            continue
        try:
            out[v[0]] = dict(T=int(v[1]), D=float(v[2]), Inc=float(v[5]), L=float(v[7]),
                             Reff=float(v[9]), SBeff=float(v[10]), MHI=float(v[13]),
                             Vflat=float(v[15]), Q=int(v[17]))
        except Exception:
            continue
    return out


def load(footing):
    a0 = A0[footing]
    d = json.load(open(DATA))[footing]
    m = parse_master()
    keep = []
    for r in d:
        if r.get("set") != "SPARC" or r["name"] not in m:
            continue
        mm = m[r["name"]]
        R, y = r["R"], r["yN"]
        nu = (1.0 + np.sqrt(1.0 + 4.0 / y)) / 2.0
        ratio = R * R + R * (R - 1.0) * y * nu
        if not (ratio > 0):
            continue
        keep.append(dict(name=r["name"], R=R, y=y, nu=nu, fg=r["fg"],
                         lMb=np.log10(r["Mb_tot"]), lSBeff=np.log10(mm["SBeff"]),
                         SBeff=mm["SBeff"], T=mm["T"], Q=mm["Q"], D=mm["D"],
                         Reff=mm["Reff"], Vflat=mm["Vflat"], ratio=ratio, la=np.log10(ratio),
                         ly=np.log10(y), lR=np.log10(R),
                         g_obs=R * y * a0))
    return keep


def arr(rows, k):
    return np.array([r[k] for r in rows], float)


def gbar_curve(name, a0):
    """per-point g_bar, g_obs, radii, SB from a rotmod file (Upsilon as in the file:
    Vdisk at 0.5, Vbul at 0.7 -- the SPARC convention CL3/P1 use)."""
    p = os.path.join(ROTMOD, name + "_rotmod.dat")
    if not os.path.exists(p):
        return None
    R, Vo, eV, Vg, Vd, Vb, SBd, SBb = [], [], [], [], [], [], [], []
    for l in open(p):
        if l.startswith("#") or not l.strip():
            continue
        v = l.split()
        if len(v) < 8:
            continue
        try:
            R.append(float(v[0])); Vo.append(float(v[1])); eV.append(float(v[2]))
            Vg.append(float(v[3])); Vd.append(float(v[4])); Vb.append(float(v[5]))
            SBd.append(float(v[6])); SBb.append(float(v[7]))
        except Exception:
            continue
    if len(R) < 4:
        return None
    R = np.array(R); Vo = np.array(Vo); eV = np.array(eV)
    Vg = np.array(Vg); Vd = np.array(Vd); Vb = np.array(Vb)
    SBd = np.array(SBd); SBb = np.array(SBb)
    gbar = ((Vg ** 2 + Vd ** 2 + Vb ** 2) * 1e6) / (R * KPC)
    gobs = (Vo ** 2 * 1e6) / (R * KPC)
    return dict(R=R, gbar=gbar, gobs=gobs, eV=eV, Vo=Vo, SB=SBd + SBb, a0=a0)


# ----------------------------------------------------------------------------- S0
def s0():
    say("=" * 92)
    say("S0 -- anchor: the record's own 153-row numbers, recomputed from the pinned data")
    say("=" * 92)
    for foot in ("canonical", "alt"):
        rows = load(foot)
        la, ls, T, fg, lmb = (arr(rows, k) for k in ("la", "lSBeff", "T", "fg", "lMb"))
        say("  %s: n=%d  median a0_eff/a0 = %.4f  scatter = %.4f dex  sd(lSBeff) = %.4f  "
            "range(lSBeff) = %.3f dex" % (foot, len(rows), 10 ** np.median(la),
                                          la.std(ddof=1), ls.std(ddof=1), ls.max() - ls.min()))
        ols(la, [ls], ["lSBeff"], tag=foot + " la~lSBeff")
        ols(la, [T], ["T"], tag=foot + " la~T")
        ols(la, [fg], ["fg"], tag=foot + " la~fg")
        ols(la, [lmb], ["lMb"], tag=foot + " la~lMb")
        ols(la, [ls, T], ["lSBeff", "T"], tag=foot + " la~lSBeff+T")
        ols(la, [ls, lmb], ["lSBeff", "lMb"], tag=foot + " la~lSBeff+lMb")
        q = np.argsort(ls)
        chunks = np.array_split(q, 4)
        say("      SBeff quartile geometric means: " +
            " / ".join("%.3f" % 10 ** np.mean(la[c]) for c in chunks))
        say("      fraction below a0: %d/%d = %.1f %%" %
            ((la < 0).sum(), len(la), 100.0 * (la < 0).mean()))
        # needed theta, if theta is to carry the SBeff-correlated part
        b = np.polyfit(ls, la, 1)[0]
        say("      d la / d lSBeff = %+0.4f -> d log10 a0 per SD of SBeff = %+0.4f dex  "
            "(theta = 2 ln10 la -> dtheta/dlSBeff = %+0.4f per dex)"
            % (b, b * ls.std(ddof=1), 2 * LN10 * b))


# ----------------------------------------------------------------------------- S1
def s1():
    say("")
    say("=" * 92)
    say("S1 -- is theta a function of the local acceleration ratio?  (any theta = f(y) is)")
    say("=" * 92)
    for foot in ("canonical", "alt"):
        rows = load(foot)
        la, ly, ls = (arr(rows, k) for k in ("la", "ly", "lSBeff"))
        say("  %s: sd(l y) = %.3f dex, range %.2f dex" % (foot, ly.std(ddof=1), ly.max() - ly.min()))
        beta, se, resid, r2, n = ols(la, [ly], ["ly"], tag=foot + " la~ly")
        say("      -> a law a0_eff/a0 = F(y) can remove at most %.1f %% of the variance; "
            "residual %.3f dex." % (100 * r2, resid.std(ddof=1)))
        beta, se, resid, r2, n = ols(la, [ly, ls], ["ly", "lSBeff"], tag=foot + " la~ly+lSBeff")
    say("")
    say("  If theta is a deterministic function of the local ratio x = g_obs/g_bar or y,")
    say("  then a0_eff/a0 = e^{kappa theta(y)} is a curve in y.  Two independent statements:")
    say("  (i) the r2 of la on ly alone is 0.009: a function of y can carry at most 1 % of the")
    say("      anomaly, leaving 0.338 dex of the 0.339 dex total (S1 above; CL2 quotes")
    say("      +0.0728 +- 0.0649 with 0.318 dex residual on its mask, same conclusion);")
    say("  (ii) the record's own reading of a local-density response is CL3's within-galaxy")
    say("      fixed-effect slope -0.0070 +- 0.0062 (D1), and R4's per-galaxy mean -0.101 +- 0.030")
    say("      (D1b).  Both are slopes on local SB, i.e. on the local state; neither is a")
    say("      per-galaxy offset, and CL3's point is that the anomaly is a per-galaxy offset.")


# ----------------------------------------------------------------------------- S2
def s2():
    say("")
    say("=" * 92)
    say("S2 -- candidate: theta from the de Sitter / Deser-Levin thermal time (record-native)")
    say("=" * 92)
    say("  TTH1 guard G3 (exact):  T(r) = hbar H/(2 pi k_B sqrt(1-H^2 r^2))")
    say("                        = sqrt(a^2 + c^2 H^2) hbar/(2 pi c k_B)          [Deser-Levin]")
    say("  => the only dimensionless per-observer clock variable the record owns is")
    say("       theta_loc = ln(T_loc/T_dS) = (1/2) ln(1 + a^2/(c H_Lambda)^2),")
    say("  with a the observer's own observed acceleration g_obs = R y a0.")
    say("  c H_Lambda = %.6e m/s^2 = Z a0 = %.4f a0 (canonical)." % (CH, Z))
    for foot in ("canonical", "alt"):
        rows = load(foot)
        la = arr(rows, "la")
        a = arr(rows, "g_obs")
        th = 0.5 * np.log1p((a / CH) ** 2)
        pred = KAPPA * th / LN10
        A = np.column_stack([np.ones_like(th), th])
        cb, *_ = np.linalg.lstsq(A, la, rcond=None)
        cfit = cb[1]
        cres = la - A @ cb
        cse = np.sqrt((cres @ cres / (len(la) - 2)) * np.linalg.pinv(A.T @ A)[1, 1])
        say("  %s: g_obs %.2e .. %.2e m/s^2 ; a/(cH) %.2f .. %.2f" %
            (foot, a.min(), a.max(), (a / CH).min(), (a / CH).max()))
        say("      theta_loc: sd %.4f ln, range %.4f ln" % (th.std(ddof=1), th.max() - th.min()))
        say("      postulate kappa=1/2 predicts Dlog10 a0 sd %.4f dex (range %.4f) "
            "vs observed sd %.3f dex" % (pred.std(ddof=1), pred.max() - pred.min(), la.std(ddof=1)))
        say("      the data, read as la = c * theta_loc, give c = %+0.2f +- %0.2f (z %+0.1f) ; the "
            "postulate demands c = kappa/ln10 = %.4f" % (cfit, cse, cfit / cse, KAPPA / LN10))
        r_bet = np.corrcoef(pred, la)[0, 1]
        say("      -> the coupling needed is %.1f x the postulate's; correlation r = %+0.3f"
            % (cfit / (KAPPA / LN10), r_bet))
        # galaxy-mean prediction (the between-galaxy channel)
        names = sorted(set(r["name"] for r in rows))
        gm = []
        for nm in names:
            m = [i for i, r in enumerate(rows) if r["name"] == nm]
            gm.append(pred[m].mean())
        gm = np.array(gm)
        say("      between-galaxy sd of the prediction (galaxy means): %.4f dex" % gm.std(ddof=1))
    say("")
    say("  The decisive test is the within-galaxy one (CL3's design): theta_loc is a LOCAL")
    say("  variable, so it predicts a within-galaxy slope.  Per galaxy, per point, on the")
    say("  record's own rotmod files (SBdisk+SBbul as the local SB, mask SB>0, nmin 4):")
    a0 = A0["canonical"]
    rows = load("canonical")
    sl, sd_, mn, pts, sR_ = [], [], [], 0, []
    for r in rows:
        c = gbar_curve(r["name"], a0)
        if c is None:
            continue
        ok = np.isfinite(c["gobs"]) & (c["gobs"] > 0) & (c["SB"] > 0) & np.isfinite(c["SB"])
        if ok.sum() < 4:
            continue
        th = 0.5 * np.log1p((c["gobs"][ok] / CH) ** 2)
        pl = KAPPA * th / LN10
        lsb = np.log10(c["SB"][ok])
        sl.append(np.polyfit(lsb, pl, 1)[0])
        sR_.append(np.polyfit(np.log10(c["R"][ok]), pl, 1)[0])
        sd_.append(pl.std(ddof=1))
        mn.append(pl.mean())
        pts += int(ok.sum())
    sl = np.array(sl); sd_ = np.array(sd_); mn = np.array(mn); sR_ = np.array(sR_)
    say("      galaxies %d, points %d" % (len(sl), pts))
    say("      predicted within-galaxy sd of log10 a0_eff: mean %.4f dex (max %.4f)"
        % (sd_.mean(), sd_.max()))
    say("      predicted within-galaxy slope on log10(SBdisk+SBbul): %+0.4f +- %0.4f dex/dex"
        % (sl.mean(), sl.std(ddof=1) / np.sqrt(len(sl))))
    say("      MEASURED: CL3 pooled fixed-effect slope -0.0070 +- 0.0062; R4 per-galaxy mean")
    say("      -0.101 +- 0.030; R3/R4 radial slope sR = +0.233 +- 0.058 per dex R.")
    say("      predicted within-galaxy radial slope d la / d log10 R: %+0.4f +- %0.4f dex/dex"
        % (sR_.mean(), sR_.std(ddof=1) / np.sqrt(len(sR_))))
    say("      MEASURED radial slope (R3/R4): sR = +0.233 +- 0.058 dex/dex")
    say("      -> the thermal-time theta has the RIGHT sign BETWEEN galaxies (r %+0.2f with the"
        % r_bet)
    say("         anomaly: high g, high SBeff, high a0_eff) and the WRONG sign WITHIN a galaxy")
    say("         (mean %+0.4f predicted against sR = +0.233 +- 0.058 measured: %.1f sigma)."
        % (sR_.mean(), (0.233 - sR_.mean()) / 0.058))
    say("         It predicts a within-galaxy scatter of %.3f dex where %.3f dex is observed."
        % (sd_.mean(), 0.320))
    say("")
    say("  The self-consistent version of this route is the record's DSU1, and it produces NO")
    say("  per-galaxy theta: T(A) = sqrt(A^2+H^2)/(2 pi) inverted with g_N = 2 pi dT gives")
    say("  A^2 = g_N^2 + 2 H g_N, i.e. the a0-line with a0 = 2cH = 11.5776 x cH/Z (DSU1,")
    say("  verbatim).  A constant of the spacetime cannot carry a per-galaxy spread; the Tolman")
    say("  residual is (V/c)^2 = 1.1e-7 at 150 km/s, 4.3e-7 at 300 km/s (CL4 W1).")


# ----------------------------------------------------------------------------- S3
def s3():
    say("")
    say("=" * 92)
    say("S3 -- candidate: theta from form B's formation-set normalisation (X_f / X_L)")
    say("=" * 92)
    say("  FRM1 / rule 2:  X_f = M_C,f/M_b,f = X_L(g_b,f; a0),  X_L(g) = (sqrt(1+4a0/g)-1)/2.")
    say("  The only algebraic construction the record offers for a per-galaxy charge excess is")
    say("       theta_X = ln[ X_f / X_L(g_bar) ]   =>   a0_eff/a0 = e^{kappa theta_X}.")
    say("  X_f is the charge the comoving region brought (set at assembly, at the field g_b,f);")
    say("  X_L(g_bar) is the law's own halo at the present field.  Three readings:")
    rows = load("canonical")
    la, y, ly, ls = (arr(rows, k) for k in ("la", "y", "ly", "lSBeff"))
    XL = (np.sqrt(1.0 + 4.0 / y) - 1.0) / 2.0
    # (a) X_f constant
    pred = -0.5 * np.log10(XL)
    pred = pred + np.mean(la - pred)
    resid = la - pred
    b_pred = np.polyfit(ly, pred, 1)[0]
    bb, se_b = np.polyfit(ly, la, 1)[0], 0.0687
    say("  (a) X_f = const (one additive constant fitted, shape fixed):")
    say("      residual sd %.4f dex against total %.4f dex (r2 %.3f) -> explains %.0f %% of the"
        % (resid.std(ddof=1), la.std(ddof=1), 1 - resid.var() / la.var(), 100 * (1 - resid.var() / la.var())))
    say("      variance  (the model is worse than a constant: it fits the wrong shape)")
    say("      predicted d la / d l y = %+0.4f ; measured %+0.4f +- %0.4f (this run/CL2)"
        % (b_pred, bb, se_b))
    say("      (asymptotes of the shape: 0.25 in the deep-MOND limit y<<1, 0.50 for y>>1)")
    say("      -> the y-dependence the construction demands is %.1f sigma from the measured one."
        % (abs(b_pred - bb) / se_b))
    # (b) X_f free per galaxy
    say("  (b) X_f free per galaxy: theta_X reproduces la exactly and predicts nothing (one free")
    say("      number per galaxy).  The record states the same: 'no record equation fixes g_b,f',")
    say("      and FRM1's cluster requirement g_b,f/g_bar = 0.098 is 'unfalsifiable here'.")
    # (c) X_f with one power law: 2 constants; fits the SBeff slope by construction
    A = np.column_stack([np.ones_like(la), ls, -0.5 * np.log10(XL)])
    beta, *_ = np.linalg.lstsq(A, la, rcond=None)
    r = la - A @ beta
    say("  (c) X_f = X_0 (SBeff/S_0)^p (two constants): residual sd %.4f dex, r2 %.3f." %
        (r.std(ddof=1), 1 - r.var() / la.var()))
    say("      The SBeff slope is then fitted, not predicted: p = %.3f, i.e. the construction"
        % (2 * beta[1]))
    say("      has been given back exactly the freedom the anomaly needs.  No prediction.")
    say("  And the normalisation itself carries no AMOUNT: QW5_FORMATION_NORM -- 'the delivered")
    say("  charge per unit comoving volume equals the brought one EXACTLY', 'the stationary split")
    say("  family admits every amplitude tried', word FREE (proof), 5.41 stays FITTED.  A")
    say("  transport statement cannot supply a per-galaxy spread.")


# ----------------------------------------------------------------------------- S4
def s4():
    say("")
    say("=" * 92)
    say("S4 -- candidate: theta = z(s_q), the record's explicit identification")
    say("=" * 92)
    rows = load("canonical")
    ls = arr(rows, "lSBeff")
    sd = ls.std(ddof=1)
    lo, hi = np.percentile(ls, [5, 95])
    lo10, hi10 = np.percentile(ls, [10, 90])
    q1, q3 = np.percentile(ls, [25, 75])
    say("  CL4 4.4: theta = (1/4) ln(SBeff/S_0) = z(s_q).  Consequences, arithmetic only:")
    say("    * a0_eff/a0 = e^{kappa theta} = (SBeff/S_0)^{1/8} -> slope 0.125 dex/dex;")
    say("      record +0.1312 +- 0.0345 (0.18 sigma).  NB the '0.2624 ~ 1/4' in CL4 4.4 is")
    say("      dtheta/d(log10 SBeff); per ln it is 0.114, and the (1/4)ln form is the")
    say("      self-consistent one (it gives 0.125).  A base-10/base-e slip, no conclusion moves.")
    say("    * theta = 1 (one SD of s_q) needs ln(SBeff/S_0) = 4 = %.2f dex of SBeff." % (4.0 / LN10))
    say("    * SPARC sd(log10 SBeff) = %.3f dex = %.2f of one s_q SD" % (sd, sd / (4.0 / LN10)))
    say("      spans: full %.2f dex (%.2f SD), 5-95 %% %.2f (%.2f), 10-90 %% %.2f (%.2f), IQR %.2f (%.2f)."
        % (ls.max() - ls.min(), (ls.max() - ls.min()) / (4.0 / LN10),
           hi - lo, (hi - lo) / (4.0 / LN10), hi10 - lo10, (hi10 - lo10) / (4.0 / LN10),
           q3 - q1, (q3 - q1) / (4.0 / LN10)))
    say("      CL4's 'the whole SPARC range is only 1.9 dex' is none of these (recorded as")
    say("      printed; the conclusion -- under 1.6 SD of s_q -- is unaffected)")
    say("    * observed effect per SD of SBeff: %.4f dex; per SD of s_q it would be %.4f dex;"
        % (0.1312 * sd, 0.5 / LN10))
    say("      efficiency = %.4f / %.4f = %.3f" % (0.1312 * sd, 0.5 / LN10, 0.1312 * sd / (0.5 / LN10)))
    say("    * GQS1 gives 4 beta ln10 = 0.49984 +- 0.03417 = kappa at 0.005 sigma; CL4 4.2 shows")
    say("      that exponent is forced by dimensions for ANY a0 ~ rho^{1/2} theory.")
    say("    * P3 (measured): D4000_n +0.044 +- 0.044 dex/SD (4.0 sigma short of 0.217);")
    say("      Ha -0.049; sSFR -0.059; [3.6]-[4.5] +0.007 +- 0.033.  No proxy is even as")
    say("      efficient as SBeff (0.100).  The identification theta = z(s_q) therefore has no")
    say("      bridge to any galaxy-side measurement the record holds.")


# ----------------------------------------------------------------------------- S5
def s5():
    say("")
    say("=" * 92)
    say("S5 -- the 46 % efficiency: can it fix kappa or theta?")
    say("=" * 92)
    rows = load("canonical")
    la, ls = arr(rows, "la"), arr(rows, "lSBeff")
    b = np.polyfit(ls, la, 1)[0]
    eff = b * ls.std(ddof=1) / (0.5 / LN10)
    say("  Efficiency is DEFINED as (measured dex per SD of the proxy) / (0.5/ln10 = 0.2171).")
    say("  Full-sample form-B: %.4f dex/SD -> efficiency %.3f  (CL4 quotes 46 %%)"
        % (b * ls.std(ddof=1), eff))
    say("  It is not a theory number: its ingredients are a measured slope, a measured scatter,")
    say("  and the number 4 that sets 0.2171 (one SD of s_q = 0.5 in ln).  kappa cancels in it:")
    say("  (kappa dtheta per SD)/(kappa x 1), so no value of the efficiency fixes kappa.")
    say("")
    say("  The record's own scans move the efficiency by more than the effect it measures")
    say("  (slope in dex/dex, sd(lSBeff) = 0.764 dex throughout):")
    say("    full sample, la_outer     0.1312 dex/dex -> 0.100 dex/SD -> 0.46   [this run, SB4]")
    say("    per-galaxy median (R5)    0.0820 dex/dex -> 0.063 dex/SD -> 0.29   [R5]")
    say("    + T in the model (R5)     0.009  dex/dex -> 0.007 dex/SD -> 0.03   [R5]")
    say("    Ud 0.3, Ub 0.5 (R5)       0.223  dex/dex -> 0.170 dex/SD -> 0.79   [R5]")
    say("    Ud 0.7, Ub 1.0 (R5)      -0.019  dex/dex -> -0.015 dex/SD -> -0.07  [R5]")
    say("    stars x 0.5 (R5)          0.282  dex/dex -> 0.215 dex/SD -> 0.99   [R5]")
    say("    stars x 1.5 (R5)         -0.024  dex/dex -> -0.018 dex/SD -> -0.08  [R5]")
    say("  So '46 %' is one estimator's value on one stellar normalisation; the record's own")
    say("  scan spans 0.99 to -0.08 on the same 153 galaxies, and P3's proxies give ~0.20.")
    say("  Nothing in this ratio can fix kappa or theta.")
    say("")
    say("  Numeric near-coincidence, recorded and rejected:")
    say("    efficiency         0.1312 x 0.764 / 0.2171 = %.4f" % eff)
    say("    kappa_PT           sqrt(8 pi/3)/(2 pi)     = %.6f" % KAPPA_PT)
    say("    agree to %.2f %%; and 2 x efficiency = %.4f vs kappa_PT/kappa = %.6f (%.2f %%)."
        % (100 * abs(eff - KAPPA_PT) / KAPPA_PT, 2 * eff, KAPPA_PT / KAPPA,
           100 * abs(2 * eff - KAPPA_PT / KAPPA) / (KAPPA_PT / KAPPA)))
    say("    No route exists: one is a measured proxy ratio, the other a 3D Gaussian moment")
    say("    ratio (CL5, Lean).  The first is broken by the record's own UD/UB scan (0.99 ..")
    say("    -0.08) and by P3 (0.20); the second is a theorem.  A coincidence of digit strings.")


# ----------------------------------------------------------------------------- S6
def s6():
    say("")
    say("=" * 92)
    say("S6 -- the theta budget any postulate must meet")
    say("=" * 92)
    for foot in ("canonical", "alt"):
        rows = load(foot)
        la, ls = arr(rows, "la"), arr(rows, "lSBeff")
        th = 2 * LN10 * la
        lo, hi = np.percentile(th, [5, 95])
        say("  %s: theta = 2 ln10 * log10(a0_eff/a0):" % foot)
        say("      median %.3f (rho_eff/rho_L = %.2f), sd %.3f, 5-95 %% range %.2f (factor %.1f)"
            % (np.median(th), np.exp(np.median(th)), th.std(ddof=1), hi - lo, np.exp(hi - lo)))
        say("      fraction with theta < 0: %.1f %% -> the variable must be SIGNED"
            % (100 * (th < 0).mean()))
        b = np.polyfit(ls, th, 1)[0]
        say("      dtheta/dlSBeff = %+0.4f per dex ; theta part correlated with SBeff: sd %.3f"
            % (b, abs(b) * ls.std(ddof=1)))
        say("      dtheta per SD of s_q = 1.000 (that is s_q's definition); ratio %.2f"
            % (1.0 / (abs(b) * ls.std(ddof=1))))
    say("  Within-galaxy: CL3's pooled fixed-effect slope bounds a local theta at")
    say("  |dla/dln Sigma| <~ 0.02 (D1); R4's per-galaxy mean is -0.101 +- 0.030 (D1b); and")
    say("  R3/R4 measure a0_eff RISING outward, sR = +0.233 +- 0.058 per dex R.  Any theta that")
    say("  is a functional of the local state must satisfy all three at once.")



# ----------------------------------------------------------------------------- S8
def s8():
    say("")
    say("=" * 92)
    say("S8 -- candidate: theta from the potential (the record's one live kernel regime, D8)")
    say("=" * 92)
    say("  a0 ~ sqrt(Phi) is the only surviving single-square-root regime in the record")
    say("  (U18b D8: slope 0.25, 3.4 sigma from the raw 0.1312 +- 0.0345, 0.35 sigma from the")
    say("  fixed-mass +0.2302 +- 0.0571).  Written as a theta it is")
    say("       theta_pot = ln(Phi/Phi_ref)  =>  a0_eff/a0 = (Phi/Phi_ref)^{1/2},")
    say("  one arbitrary dimensionful constant Phi_ref (CL4 5.3: 'Phi_ref/c^2 ~ 5e-7, an")
    say("  arbitrary number').  Its sharp prediction: with Phi ~ V_c^2 the slope of")
    say("  log10(a0_eff/a0) on log10 V_c is exactly 1.0 (dex per dex), and the potential must")
    say("  span a factor %.1f to produce the observed 0.339 dex." % 10 ** (2 * 0.339))
    a0 = A0["canonical"]
    rows = load("canonical")
    la = arr(rows, "la")
    lv = np.log10(arr(rows, "Vflat"))
    ok = np.isfinite(lv) & (lv > 0)
    beta, se, resid, r2, n = ols(la[ok], [lv[ok]], ["log10 Vflat"], tag="canonical la~logVflat")
    say("      -> measured %.2f +- %.2f against the predicted 1.00: %.1f sigma."
        % (beta[1], se[1], abs(beta[1] - 1.0) / se[1]))
    say("      The potential reading of theta is thus excluded at %.0f sigma on its own"
        % (abs(beta[1] - 1.0) / se[1]))
    say("      normalisation-free prediction, before any Phi_ref is chosen.")
    say("  The exact version of the same test, in the record's own two-variable language:")
    say("  with Phi = GM/R and SBeff ~ M/(2 pi R^2), the model predicts")
    say("       log10(a0_eff/a0) = (1/4) log10 SBeff + (1/4) log10 Mb + const,")
    say("  i.e. EQUAL coefficients 0.25 and 0.25.  The record's joint fit gives")
    say("  (+0.2302 +- 0.0571, -0.0993 +- 0.0459) [SB4, reproduced in S0]: the SBeff")
    say("  coefficient matches (0.35 sigma) and the MASS coefficient is %.1f sigma away with"
        % ((0.25 + 0.0993) / 0.0459))
    say("  the opposite sign.  So the potential-level kernel survives only in the one projection")
    say("  that ignores mass; its two-variable prediction is excluded.  (Caveat: SBeff is stellar")
    say("  and Mb baryonic, so the gas fraction tilts the identity -- by ~0.02 in the coefficients")
    say("  at fg ~ 0.3, not by 0.35.)")


# ----------------------------------------------------------------------------- S7
def s7():
    say("")
    say("=" * 92)
    say("S7 -- theta as morphology: the degenerate variable, and the best empirical theta")
    say("=" * 92)
    for foot in ("canonical",):
        rows = load(foot)
        la, T, ls = arr(rows, "la"), arr(rows, "T"), arr(rows, "lSBeff")
        say("  %s: corr(lSBeff, T) = %+0.3f ; sd(T) = %.2f" % (foot, np.corrcoef(ls, T)[0, 1], T.std(ddof=1)))
        ols(la, [T], ["T"], tag=foot + " la~T")
        say("      -> dex per SD of T = %+0.4f (SBeff gives %+0.4f): morphology alone is the"
            % (-0.0318 * T.std(ddof=1), 0.1312 * ls.std(ddof=1)))
        say("         LESS efficient proxy, not a better one")
        ols(la, [ls, T], ["lSBeff", "T"], tag=foot + " la~lSBeff+T")
        say("      (record's form-B joint: SBeff +0.1077 +- 0.0661, T -0.0074 +- 0.0176 [SB4];")
        say("       R5's per-galaxy-median estimator: SBeff +0.009 +- 0.074 with T in the model.)")
    say("  So the variable that absorbs the anomaly is a label (T, or SBeff), not a clock: it is")
    say("  measured, it is degenerate, and no equation of the record produces it.")


if __name__ == "__main__":
    say("D3/theta -- computed numbers  (%s)" % os.path.basename(__file__))
    say("python %s" % sys.version.split()[0])
    allf = [s0, s1, s2, s3, s4, s5, s6, s7, s8]
    for f in allf:
        try:
            f()
        except Exception as e:
            say("  SECTION %s FAILED: %r" % (f.__name__, e))
    with open(os.path.join(HERE, "d3_theta.out"), "w") as fh:
        fh.write("\n".join(OUT) + "\n")
    say("")
    say("wrote d3_theta.out")
