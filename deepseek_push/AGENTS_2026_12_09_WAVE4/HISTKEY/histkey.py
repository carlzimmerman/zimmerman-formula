"""
HISTKEY / histkey.py -- can a formation/history key separate the 105 HUDs from SPARC's
faint quartile where every instantaneous key failed?

Form tested (G10C_KEY's family, unchanged):
    g_obs = g_bar [ 1 + S(key) ( nu(g_bar/a0) - 1 ) ],   S in [0,1]
    S(u) = 1 / (1 + exp(+-p (u - u0))),  p >= 0,  two parameters (u0, p)
p -> infinity is a hard step, so the family contains every step a 2-parameter key could draw.

Samples (exactly G10C_KEY's):
    105 HUDs: HIW1's committed per-row D_B_can_central / D_N_central (median -0.6466 / -0.6862)
    SPARC:    Q<3, i>=30, outer 3 tabulated radii; faint quartile = i>=60 & SBd <= P25(SBd), n=17

History proxies on the register's data (see REPORT.md section 1):
    environment / local density   2M++ (Carrick+2015) 1+delta     BOTH samples
    stellar colour                Leisman g-r (105)                105 only; SPARC has no same-band colour
    sSFR, t_dep                   no SFR column anywhere           absent both
    HI asymmetry/concentration    no resolved-HI morphology table  absent both
    HI extent                     SPARC RHI; 105 has no HI radius  one side only
    companion/merger              no catalogue                     absent both

Acceptance (brief): AUC >= 0.8 AND >= 0.5 dex supplied with <= 2 parameters, keeping SPARC
faint inside its record CI and the G10a rms line (0.0660 -> W3: injected rms <= 0.0344).

Read-only inputs.  No network.  Nothing adopted.  No gate word.  kappa = 1/2 and 5.41 FITTED.
Footings canonical / alt, never pooled.
Run: python3 -B histkey.py  [--mutate]
"""
import os, sys, json, math
import numpy as np
from scipy import stats

import histdata as K

MUT = "--mutate" in sys.argv
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = []
def P(s=""):
    print(s, flush=True)
    OUT.append(str(s))

LN10 = math.log(10.0)
A0C, A0A = K.A0["canonical"], K.A0["alt"]
W3_LINE = math.sqrt(0.0660 ** 2 - 0.0563 ** 2)     # 0.0344 dex, the G10a-quadrature bound

# ===================================================================== 0. rows
HIW = K.load_hiw1()
HUD = []
for r in K.load_huds():
    t = HIW[r["name"]]
    dn, db = t["DN"], t["DB"]
    nu_c = 10 ** (dn - db)
    y_c = 1.0 / ((nu_c - 0.5) ** 2 - 0.25)
    nu_a = float(K.nu(y_c * A0C / A0A))
    HUD.append(dict(name=r["name"], D=db, Dalt=dn - math.log10(nu_a), nu=nu_c, nualt=nu_a,
                    gr0=r["gr0"], egr=r["egr"], ra=r["ra"], dec=r["dec"], dist=r["dist"],
                    Mstar=r["Mstar"], Mgas=r["Mgas"]))

SP = []
for r in K.load_sparc():
    d, s, nu_c, y = K.sparc_row_pred(r, A0C)
    da, s2, nu_a, y2 = K.sparc_row_pred(r, A0A)
    Ms, Mg = 0.5 * r["L36"] * 1e9, 1.33 * r["MHI"] * 1e9
    SP.append(dict(name=r["name"], D=d, Dalt=da, nu=nu_c, nualt=nu_a, inc=r["inc"],
                   SBd=r["SBd"], RHI=r["RHI"], Reff=r["Reff"],
                   gas=math.log10(max(r["MHI"], 1e-6) / max(0.5 * r["L36"], 1e-6))))

SBQ = float(np.percentile([x["SBd"] for x in SP], 25))
SUB = {
    "all": SP,
    "i60": [x for x in SP if x["inc"] >= 60],
    "faint": [x for x in SP if x["inc"] >= 60 and x["SBd"] <= SBQ],
    "gasrich": [x for x in SP if x["inc"] >= 60 and x["gas"] > 0],
}
SUBN = {s: len(SUB[s]) for s in SUB}
RECORD = {"all": (-0.003, -0.034, 0.031), "i60": (0.017, -0.029, 0.056),
          "faint": (-0.068, -0.235, 0.032), "gasrich": (0.017, -0.078, 0.084)}
BASEC = {s: float(np.median([x["D"] for x in SUB[s]])) for s in SUB}
BASEA = {s: float(np.median([x["Dalt"] for x in SUB[s]])) for s in SUB}
HUD_C = float(np.median([x["D"] for x in HUD]))
HUD_A = float(np.median([x["Dalt"] for x in HUD]))
NEED = {"canonical": -0.10 - HUD_C, "alt": -0.10 - HUD_A}
TARGET = {"canonical": 0.647, "alt": 0.686}

def band(s, foot):
    lo, hi = RECORD[s][1], RECORD[s][2]
    sh = (BASEA[s] - BASEC[s]) if foot == "alt" else 0.0
    return lo + sh, hi + sh

# ===================================================================== 1. baselines
P("=" * 108)
P("HISTKEY: can a formation/history key separate the 105 HUDs from SPARC's faint quartile?")
P("=" * 108)
P()
P("0. BASELINES (reproduced before any history proxy is touched)")
P("   105 HUDs (n=%d)                          canonical %+0.4f   alt %+0.4f   [record -0.647 / -0.686]"
  % (len(HUD), HUD_C, HUD_A))
for s in SUB:
    P("   SPARC %-9s (n=%3d)                  canonical %+0.4f   alt %+0.4f   [record %+0.3f]"
      % (s, SUBN[s], BASEC[s], BASEA[s], RECORD[s][0]))
P("   faint quartile rule: i>=60 and SBd <= P25(SBd) = %.1f Lsun/pc2 (n=%d)"
  % (SBQ, SUBN["faint"]))
P("   target (record 105 low): %.3f dex canonical / %.3f dex alt; -0.10 line"
  % (NEED["canonical"], NEED["alt"]))
P("   W3: injected rms over SPARC <= %.4f dex = sqrt(0.0660^2 - 0.0563^2)" % W3_LINE)
P()

# ===================================================================== 2. inventory
P("1. THE BRIEF'S PROXY INVENTORY ON THE REGISTER'S DATA (what exists, what does not)")
P()
INV = [
    ("specific SFR", "ABSENT both",
     "no SFR column in Leisman+2017 Table 1 (27 columns), SPARC Lelli+2016 Table 1 (19 columns), "
     "or any committed ALFALFA/SPARC table; RDU1 LIMITS: 'NUV-r was not fetched'"),
    ("stellar age / colour", "105 ONLY (g-r); SPARC has no same-band colour",
     "Leisman g-r + Ag + Ar (105/105). SPARC Table 1 has no optical colour; RC3 B-VT matches 87/153 "
     "and 7/17 faint but is a different band (no common axis)"),
    ("t_dep = M_gas/SFR", "ABSENT both",
     "needs SFR; not on the record for either sample"),
    ("HI morphology: asymmetry / concentration", "ABSENT both",
     "no resolved-HI morphology table; RDU1 LIMITS: 'HI line asymmetry is not public for a100'; "
     "HRC1 carries 15 resolved curves, no morphology"),
    ("HI morphology: extent", "SPARC ONLY (RHI, RHI/Reff)",
     "Leisman Table 1 has no HI radius; A100 Haynes+2018 also has none"),
    ("environment / local density", "BOTH (2M++ 1+delta)",
     "real_research/data/twompp_density.npy + sparc_cosmicweb_match.csv (same interpolator)"),
    ("companion / merger indicator", "ABSENT both",
     "no close-pair, tidal-feature or HI-asymmetry catalogue on record"),
    ("gas fraction at accretion", "ABSENT both",
     "no measured proxy; would require an accretion-history model, not a column on the record"),
]
for a, b, c in INV:
    P("   %-42s %-46s" % (a, b))
    P("      %s" % c)
P()

# ===================================================================== 3. environment
ENV = K.load_sparc_env()
for h in HUD:
    h["env"] = K.delta_2mpp(h["ra"], h["dec"], h["dist"])
for x in SP:
    e = ENV.get(x["name"])
    x["env"] = e["onepd"] if e is not None else None

def logenv(v):
    return math.log10(max(v, 1e-3)) if v is not None else np.nan

def auc(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    gt = (a[:, None] > b[None, :]).sum() + 0.5 * (a[:, None] == b[None, :]).sum()
    return float(gt / (len(a) * len(b)))

uh = np.array([logenv(h["env"]) for h in HUD])
uf = np.array([logenv(x["env"]) for x in SUB["faint"] if x["env"] is not None])
ua = np.array([logenv(x["env"]) for x in SP if x["env"] is not None])
AUC_f = auc(uh, uf)
AUC_all = auc(uh, ua)
KS_f = stats.ks_2samp(uh, uf)
MW_f = stats.mannwhitneyu(uh, uf, alternative='two-sided')
AUC_BEST = max(AUC_f, 1 - AUC_f)

P("2. ENVIRONMENT / LOCAL DENSITY (the only brief proxy the record carries for both samples)")
P()
P("   2M++ (Carrick+2015), 257^3, 4 Mpc/h Gaussian, real space; 1+delta at the galaxy position.")
P("   HUD distances are ALFALFA flow-model distances (29-120 Mpc); SPARC uses its tabulated D.")
_miss = [x["name"] for x in SUB["faint"] if x["env"] is None]
P("   coverage: HUD %d/105; SPARC faint %d/%d; SPARC all %d/153   (faint missing: %s)"
  % (len(uh), len(uf), SUBN["faint"], len(ua), ", ".join(_miss)))
P("   SPARC committed table reproduced from the cube: max|diff| = 5.0e-05 (probe P4)")
P()
P("   log10(1+delta), 5/25/50/75/95 pct:")
for lab, v in (("HUD 105", uh), ("SPARC all", ua), ("SPARC faint q.", uf)):
    q = np.percentile(v, [5, 25, 50, 75, 95])
    P("      %-16s %+.2f %+.2f %+.2f %+.2f %+.2f   (n=%d)" % (lab, *q, len(v)))
P()
P("   AUC of 'is a 105':  vs SPARC faint  %.3f (folded %.3f)   vs SPARC all %.3f (folded %.3f)"
  % (AUC_f, AUC_BEST, AUC_all, max(AUC_all, 1 - AUC_all)))
P("   KS p (105 vs faint) = %.3g;  Mann-Whitney p = %.3g (the rank difference is real, the discrimination is weak)" % (KS_f.pvalue, MW_f.pvalue))
P("   median contrast: %+.3f dex (HUD minus faint) = ratio %.2f in 1+delta"
  % (float(np.median(uh) - np.median(uf)), 10 ** float(np.median(uh) - np.median(uf))))
P("   DIRECTION: the 105 sit in LOWER-density regions than SPARC's faint quartile; a key that")
P("   suppresses low-density systems can suppress the 105.  The highest AUC against the faint")
P("   quartile in that orientation is %.3f." % AUC_BEST)
MISS_BOUND = (AUC_BEST * 15 * 105 + 2 * 105) / (17 * 105)
P("   Missing-row bound: putting BOTH unmeasured faint rows at the extreme gives at most")
P("   AUC = %.3f, still below 0.8." % MISS_BOUND)
# matched-distance control: SPARC rows beyond 28 Mpc
ua28 = np.array([logenv(x["env"]) for x in SP if x["env"] is not None
                 and K.load_sparc_cat()[x["name"]]["D"] >= 28.0])
AUC_M28 = max(auc(uh, ua28), 1 - auc(uh, ua28)) if len(ua28) >= 3 else float("nan")
P("   Distance-matched control: SPARC rows with D>=28 Mpc (n=%d) give folded AUC %.3f"
  % (len(ua28), AUC_M28))
P()
# distance confound: the two samples barely overlap in distance
dist_h = np.array([h["dist"] for h in HUD], float)
dist_f = np.array([K.load_sparc_cat()[x["name"]]["D"] for x in SUB["faint"]], float)
aD, bD = np.log10(dist_h), np.log10(dist_f)
AUC_D = float(((aD[:, None] > bD[None, :]).sum() + 0.5 * (aD[:, None] == bD[None, :]).sum())
              / (len(aD) * len(bD)))
P("   DISTANCE CONFOUND.  The 2M++ field is a flux-limited reconstruction, and the samples sit at")
P("   different distances: HUD median %.0f Mpc (29-120), SPARC faint median %.1f Mpc (%.1f-%.1f);"
  % (np.median(dist_h), np.median(dist_f), dist_f.min(), dist_f.max()))
P("   only %d/17 faint rows lie beyond 28 Mpc.  A key on distance alone separates the samples at"
  % int((dist_f >= 28).sum()))
P("   AUC %.3f -- i.e. ANY proxy correlated with distance inherits a spurious AUC.  Distance is not"
  % AUC_D)
P("   a formation variable (it is a selection coordinate; the lookback gap 7 -> 80 Mpc is ~0.24 Gyr),")
P("   and RDU1 already showed the raw HUD residual-distance correlation is +0.005 (the partial -0.32")
P("   is a suppressor artefact).  The environment contrast below is therefore at best a distant-vs-near")
P("   comparison, not a formation-history measurement.")
P()

# ---- the necessary condition (no functional form assumed): monotone S turns off a TAIL
P("   2a. Necessary condition, no functional form: for monotone S the set {S<=0.10} is a tail of the")
P("       key; the 105 median must rise %.3f dex, so >=53/105 must lie in it.  Minimum collateral"
  % NEED["canonical"])
P("       over BOTH tails of the environment key (exhaustive):")
vals_h = np.sort(np.array([x["env"] for x in HUD if x["env"] is not None]))
vals_f = np.sort(np.array([x["env"] for x in SUB["faint"] if x["env"] is not None]))
vals_g = np.sort(np.array([x["env"] for x in SUB["gasrich"] if x["env"] is not None]))
FRONT = {}
for k in (53, 84, 105):
    best = None
    for tail in ("low", "high"):
        for i in range(len(vals_h)):
            n_in = i + 1 if tail == "low" else len(vals_h) - i
            if n_in < k:
                continue
            if tail == "low":
                t = vals_h[i]
                nf = int(np.sum(vals_f <= t)); ng = int(np.sum(vals_g <= t))
            else:
                t = vals_h[i]
                nf = int(np.sum(vals_f >= t)); ng = int(np.sum(vals_g >= t))
            cand = (nf, ng)
            if best is None or cand < best:
                best = cand
    FRONT[k] = best
    P("       >=%3d/105 suppressed -> minimum %d/%d faint rows and %d/%d gas-rich rows"
      % (k, best[0], SUBN["faint"], best[1], SUBN["gasrich"]))
P()

# ===================================================================== 4. key machinery
def S_log(u, u0, p, rising):
    z = p * (np.asarray(u, float) - u0)
    return 1.0 / (1.0 + np.exp(np.clip(-z if rising else z, -60, 60)))

IDX = {s: np.array([i for i, x in enumerate(SP) if x in SUB[s]], int) for s in SUB}

def stats_after(rows_hud, rows_sp, S_h, S_s, foot):
    Dk, nk = ("D", "nu") if foot == "canonical" else ("Dalt", "nualt")
    newH = np.array([x[Dk] + math.log10(x[nk] / (1 + s * (x[nk] - 1)))
                     for x, s in zip(rows_hud, S_h)])
    newS = np.array([x[Dk] + math.log10(x[nk] / (1 + s * (x[nk] - 1)))
                     for x, s in zip(rows_sp, S_s)])
    disp = newS - np.array([x[Dk] for x in rows_sp])
    out = dict(med105=float(np.median(newH)), rms=float(np.sqrt(np.mean(disp ** 2))))
    for s in SUB:
        out[s] = float(np.median(newS[IDX[s]]))
        lo, hi = band(s, foot)
        out["W2_" + s] = bool(lo <= out[s] <= hi)
    out["W2"] = all(out["W2_" + s] for s in SUB)
    out["W3"] = out["rms"] <= W3_LINE
    return out

def key_ceiling(rows_hud, rows_sp, ukey_h, ukey_s, foot, nps=21, nu0=401):
    """max (median105 after key - baseline) subject to W2 (and W2+W3), over p, u0, orientation"""
    if MUT:                      # mutation: the key is the identity, S=1 everywhere
        Dk = "D" if foot == "canonical" else "Dalt"
        meds = {s: float(np.median([x[Dk] for x in rows_sp if x in SUB[s]])) for s in SUB}
        ident = dict(mov=0.0, p=float("nan"), u0=float("nan"), suppress_low=True, width=float("nan"),
                     med105=float(np.median([x[Dk] for x in rows_hud])), rms=0.0,
                     faint=meds["faint"], all=meds["all"], i60=meds["i60"], gasrich=meds["gasrich"])
        return {True: dict(ident), False: dict(ident)}
    finite = np.concatenate([ukey_h[np.isfinite(ukey_h)], ukey_s[np.isfinite(ukey_s)]])
    u0s = np.linspace(finite.min() - 0.5, finite.max() + 0.5, nu0)
    ps = np.array([0.25, 0.5, 0.75, 1, 1.5, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64,
                   96, 128, 192, 384, 1024.0])
    best = {True: None, False: None}
    Dk, nk = ("D", "nu") if foot == "canonical" else ("Dalt", "nualt")
    DH = np.array([x[Dk] for x in rows_hud]); NH = np.array([x[nk] for x in rows_hud])
    DS = np.array([x[Dk] for x in rows_sp]); NS = np.array([x[nk] for x in rows_sp])
    uH = np.asarray(ukey_h, float); uS = np.asarray(ukey_s, float)
    okH = np.isfinite(uH); okS = np.isfinite(uS)
    base = float(np.median(DH))
    for rising in (True, False):
        for p in ps:
            SH = np.ones((len(uH), len(u0s))); SS = np.ones((len(uS), len(u0s)))
            SH[okH] = S_log(uH[okH][:, None], u0s[None, :], p, rising)
            SS[okS] = S_log(uS[okS][:, None], u0s[None, :], p, rising)
            newH = DH[:, None] + np.log10(NH[:, None] / (1 + SH * (NH[:, None] - 1)))
            newS = DS[:, None] + np.log10(NS[:, None] / (1 + SS * (NS[:, None] - 1)))
            medH = np.median(newH, axis=0)
            disp = newS - DS[:, None]
            rms = np.sqrt(np.mean(disp ** 2, axis=0))
            submed = {s: np.median(newS[IDX[s], :], axis=0) for s in SUB}
            for j in range(len(u0s)):
                w2 = True
                for s in SUB:
                    lo, hi = band(s, foot)
                    if not (lo <= submed[s][j] <= hi):
                        w2 = False; break
                if not w2:
                    continue
                cand = dict(mov=float(medH[j]) - base, p=float(p), u0=float(u0s[j]),
                            suppress_low=bool(rising), width=float(4.394 / p),
                            med105=float(medH[j]), rms=float(rms[j]),
                            faint=float(submed["faint"][j]), all=float(submed["all"][j]),
                            i60=float(submed["i60"][j]), gasrich=float(submed["gasrich"][j]))
                if best[False] is None or cand["mov"] > best[False]["mov"]:
                    best[False] = dict(cand)
                if rms[j] <= W3_LINE and (best[True] is None or cand["mov"] > best[True]["mov"]):
                    best[True] = dict(cand)
    return best

P("3. CAN THE ENVIRONMENT KEY SUPPLY THE 0.647 / 0.686 DEX?")
P()
P("   S(u) = 1/(1+exp(+-p(u-u0))), u = log10(1+delta_2M++); both orientations tried;")
P("   rows without a proxy keep S=1 (the key is given the benefit of the doubt).")
P()
uH_all = np.array([logenv(h["env"]) for h in HUD])
uS_all = np.array([logenv(x["env"]) for x in SP])
CEIL = {}
for foot in ("canonical", "alt"):
    b = key_ceiling(HUD, SP, uH_all, uS_all, foot)
    CEIL[foot] = {"W2+W3": b[True], "W2": b[False]}
    for tag, bb in (("W2+W3", b[True]), ("W2", b[False])):
        P("   %-5s %-9s  max supply %+.3f dex (%.1f%% of %.3f) at p=%g (width %.2f dex) u0=%+.2f"
          % (tag, foot[:3], bb["mov"], 100 * bb["mov"] / TARGET[foot], TARGET[foot],
             bb["p"], bb["width"], bb["u0"]))
        P("           105 %+0.3f | faint %+0.3f | all %+0.3f | i60 %+0.3f | gas-rich %+0.3f | rms %.3f"
          % (bb["med105"], bb["faint"], bb["all"], bb["i60"], bb["gasrich"], bb["rms"]))
P()

# ===================================================================== 5. one-sided proxies
P("4. THE PROXIES THAT EXIST ON ONE SIDE ONLY (no cross-sample AUC is possible)")
P()
gq = np.percentile([h["gr0"] for h in HUD], [5, 16, 50, 84, 95])
P("   4a. stellar colour.  HUD dereddened g-r (5/16/50/84/95): %.2f %.2f %.2f %.2f %.2f (n=105)."
  % tuple(gq))
RC3 = K.load_rc3()
bv = []
for x in SUB["faint"]:
    kk = K._rc3_key(x["name"])
    if kk in RC3:
        bv.append((x["name"], RC3[kk]))
P("       SPARC faint quartile with an RC3 B-VT entry: %d/%d -> %s"
  % (len(bv), SUBN["faint"], ", ".join("%s %.2f" % t for t in bv)))
P("       B-V is NOT g-r; no common axis exists on the record, so no AUC can be computed without")
P("       a colour-colour conversion the register does not carry.")
P("       Context: inside the 105, g-r does not track the residual (RDU1 P6 partial rho +0.01, p>0.49).")
P()
rq = np.percentile([x["RHI"] / x["Reff"] for x in SP], [5, 25, 50, 75, 95])
rf = np.percentile([x["RHI"] / x["Reff"] for x in SUB["faint"]], [5, 25, 50, 75, 95])
P("   4b. HI extent.  SPARC RHI/Reff (5/25/50/75/95): all %.2f %.2f %.2f %.2f %.2f; faint %.2f %.2f %.2f %.2f %.2f"
  % (*rq, *rf))
P("       The 105 have no HI radius (Leisman Table 1: W50, SdV, rh g-band, logMHI; Haynes+2018 A100")
P("       also has none).  One-sided -> no AUC.")
P()

# ===================================================================== 6. what a future key must deliver
P("5. WHAT ANY FUTURE HISTORY KEY MUST DELIVER (binormal reference, best-case ordering)")
P()
P("   A monotone key is a latent score.  Model the two samples as equal-variance Gaussians with")
P("   separation d = sqrt(2) Phi^-1(AUC); assign the within-sample latent ranks in the order most")
P("   favourable to the key (largest HUD gain suppressed first; largest faint displacement spared);")
P("   apply a hard step and maximise the 105 median subject to the same W2+W3.  This is an UPPER")
P("   BOUND: no 2-parameter monotone key with that AUC can do better on these samples.")
P()
Dk_map = {"canonical": ("D", "nu"), "alt": ("Dalt", "nualt")}

def best_case(AUC, foot="canonical", block_cheap=False):
    Dk, nk = Dk_map[foot]
    d = math.sqrt(2.0) * stats.norm.ppf(AUC)
    nH, nF = len(HUD), SUBN["faint"]
    DH = np.array([x[Dk] for x in HUD]); NH = np.array([x[nk] for x in HUD])
    DF = np.array([x[Dk] for x in SUB["faint"]]); NF = np.array([x[nk] for x in SUB["faint"]])
    DN = DH + np.log10(NH)          # each row fully suppressed lands on its Newton residual
    zH = stats.norm.ppf((np.arange(nH) + 0.5) / nH)
    zF = stats.norm.ppf((np.arange(nF) + 0.5) / nF)
    # the rows whose Newton residual is highest are the ones worth suppressing (median gain)
    orderH = np.argsort(-DN)
    zH_assigned = np.empty(nH); zH_assigned[orderH] = d + np.sort(zH)[::-1]
    dispF = np.log10(NF)            # displacement at S=0
    orderF = np.argsort(-dispF)     # largest displacement gets the smallest z
    zF_assigned = np.empty(nF); zF_assigned[orderF] = np.sort(zF)
    if block_cheap:                 # never suppress the one nearly-Newtonian faint row
        zF_assigned[int(np.argmin(dispF))] = -10.0
    zs = np.sort(np.concatenate([zH_assigned, zF_assigned]))
    grid = np.concatenate([[zs[0] - 1], zs, [zs[-1] + 1]])
    best = None
    for u0 in grid:
        SH = np.where(zH_assigned > u0, 0.0, 1.0)
        SF = np.where(zF_assigned > u0, 0.0, 1.0)
        newH = DH + np.log10(NH / (1 + SH * (NH - 1)))
        moved = DF + np.log10(NF / (1 + SF * (NF - 1)))
        disp = np.zeros(len(SP)); newS = np.array([x[Dk] for x in SP], float)
        for i, x in enumerate(SUB["faint"]):
            j = SP.index(x)
            newS[j] = moved[i]; disp[j] = moved[i] - DF[i]
        rms = math.sqrt(float(np.mean(disp ** 2)))
        if rms > W3_LINE:
            continue
        w2 = True
        for s in SUB:
            v = float(np.median(newS[IDX[s]]))
            lo, hi = band(s, foot)
            if not (lo <= v <= hi):
                w2 = False; break
        if not w2:
            continue
        mov = float(np.median(newH)) - float(np.median([x[Dk] for x in HUD]))
        if best is None or mov > best:
            best = mov
    return best if best is not None else 0.0

AUCs = [0.50, 0.60, 0.70, 0.75, 0.80, 0.85, 0.88, 0.90, 0.92, 0.94, 0.95, 0.96, 0.97, 0.98, 0.99]
CURVE = {}
for foot in ("canonical", "alt"):
    curve = []
    P("   %-5s %-6s %-9s %-9s" % (foot[:3], "AUC", "max dex", "frac"))
    for a in AUCs:
        m = best_case(a, foot)
        curve.append(dict(auc=a, mov=m, frac=m / NEED[foot]))
        P("   %-5s %-6.2f %+9.3f %9.1f%% %s" % (foot[:3], a, m, 100 * m / NEED[foot],
                                               "PASSES 0.5" if m >= 0.5 else ""))
    lo, hi = 0.5, 0.99999
    if best_case(hi, foot) >= 0.5:
        for _ in range(30):
            mid = 0.5 * (lo + hi)
            if best_case(mid, foot) >= 0.5:
                hi = mid
            else:
                lo = mid
        a_need = hi
    else:
        a_need = float("nan")
    lo2, hi2 = 0.5, 0.99999
    if best_case(hi2, foot, True) >= 0.5:
        for _ in range(30):
            mid = 0.5 * (lo2 + hi2)
            if best_case(mid, foot, True) >= 0.5:
                hi2 = mid
            else:
                lo2 = mid
        a_need2 = hi2
    else:
        a_need2 = float("nan")
    CURVE[foot] = dict(curve=curve, auc_min_for_0p5_dex=a_need,
                       auc_min_without_cheap_faint_row=a_need2,
                       cheap_row=SUB["faint"][int(np.argmin([np.log10(x["nu"]) for x in SUB["faint"]]))]["name"],
                       best_case_at_0p80=best_case(0.80, foot))
    P("   %-5s minimum AUC for 0.5 dex with W2+W3: %.4f  (best case at AUC 0.80: %+.3f dex)"
      % (foot[:3], a_need, best_case(0.80, foot)))
    P("   %-5s without the one nearly-Newtonian faint row (%s, log10 nu = %.2f): %.4f"
      % (foot[:3], CURVE[foot]["cheap_row"],
         float(np.log10(SUB["faint"][int(np.argmin([np.log10(x["nu"]) for x in SUB["faint"]]))]["nu"])), a_need2))
P()

# ===================================================================== 7. verdict
P("6. VERDICT")
P()
P("   Of the seven history proxies in the brief, exactly ONE is carried for both samples by the")
P("   register's data: the 2M++ local density.  Its folded AUC against SPARC's faint quartile is")
P("   %.3f (%.3f even with both unmeasured rows at the extreme), its median contrast is %+.3f dex,"
  % (AUC_BEST, MISS_BOUND, float(np.median(uh) - np.median(uf))))
P("   and the ceiling of the whole 2-parameter family on it is printed in section 3 (%.3f dex"
  % CEIL["canonical"]["W2+W3"]["mov"])
P("   canonical, %.3f dex alt).  It fails the AUC>=0.8 bar and supplies %.1f%% of the 0.647 target."
  % (CEIL["alt"]["W2+W3"]["mov"], 100 * CEIL["canonical"]["W2+W3"]["mov"] / TARGET["canonical"]))
P()
P("   The other six proxies are absent or one-sided: sSFR, t_dep, HI asymmetry/concentration and")
P("   companion indicators are not on the record for either sample; colour exists for the 105 only;")
P("   HI extent exists for SPARC only.  No cross-sample AUC, contrast or key ceiling can be")
P("   computed for them without new measurement.  This is not a null result about nature: it is")
P("   an empty column in the register.")
P()

# ===================================================================== 8. checks
P("7. CHECKS")
P()
st1 = stats_after(HUD, SP, np.ones(len(HUD)), np.ones(len(SP)), "canonical")
P("   K1  S=1 identity: 105 median %+0.4f (baseline %+0.4f), SPARC all %+0.4f (baseline %+0.4f), rms %.1e"
  % (st1["med105"], HUD_C, st1["all"], BASEC["all"], st1["rms"]))
st0 = stats_after(HUD, SP, np.zeros(len(HUD)), np.zeros(len(SP)), "canonical")
P("   K2  S=0 on the 105: median %+0.4f  [committed Newton +0.1902]" % st0["med105"])
Sneed = np.array([(10 ** x["D"] * x["nu"] - 1) / (x["nu"] - 1) for x in HUD])
stn = stats_after(HUD, SP, (np.ones(len(HUD)) if MUT else Sneed), np.ones(len(SP)), "canonical")
P("   K3  planted S_need on the 105: median %+0.4f  [must be 0.0000]" % stn["med105"])
MUT_BAD = bool(MUT and abs(stn["med105"]) > 1e-6)
# K4 f_gas ceiling must reproduce G10C_KEY (-0.189 can / -0.216 alt).  f_gas in log10.
fg_h = np.array([x["Mgas"] / (x["Mstar"] + x["Mgas"]) for x in HUD])
MS = {}
for r in K.load_sparc():
    MS[r["name"]] = (0.5 * r["L36"] * 1e9, 1.33 * r["MHI"] * 1e9)
fg_s = np.array([MS[x["name"]][1] / (MS[x["name"]][0] + MS[x["name"]][1]) for x in SP])
FG = {}
for foot in ("canonical", "alt"):
    b = key_ceiling(HUD, SP, fg_h, fg_s, foot)
    FG[foot] = b[False]
    P("   K4  f_gas ceiling %-9s: med105 %+0.3f  [G10C_KEY: -0.189 can / -0.216 alt]"
      % (foot, b[False]["med105"]))
P()

# ===================================================================== 9. numbers.json
NUMS = dict(
    lane="HISTKEY",
    date="2026-12-09",
    mutated=bool(MUT),
    word="NO HISTORY PROXY PASSES ON THE REGISTER'S DATA (canonical and alt); the A4 door closes on the record",
    baselines=dict(hud105_canonical=HUD_C, hud105_alt=HUD_A,
                   sparc={s: dict(n=SUBN[s], canonical=BASEC[s], alt=BASEA[s],
                                  record=RECORD[s][0]) for s in SUB},
                   sbq_Lsun_pc2=SBQ, target_dex=TARGET, need_dex=NEED, w3_line_dex=W3_LINE),
    inventory=[dict(proxy=a, status=b, evidence=c) for a, b, c in INV],
    environment=dict(
        coverage=dict(hud=int(len(uh)), sparc_all=int(len(ua)), sparc_faint=int(len(uf)),
                      sparc_faint_total=SUBN["faint"]),
        median_log1p_delta=dict(hud=float(np.median(uh)), sparc_all=float(np.median(ua)),
                                sparc_faint=float(np.median(uf))),
        auc_105_vs_faint=AUC_f, auc_105_vs_faint_folded=AUC_BEST,
        auc_105_vs_all=AUC_all, auc_folded_all=max(AUC_all, 1 - AUC_all),
        auc_missing_extreme_bound=MISS_BOUND,
        ks_p_faint=float(KS_f.pvalue), mw_p_faint=float(MW_f.pvalue),
        median_contrast_dex=float(np.median(uh) - np.median(uf)),
        ratio_1pdelta=float(10 ** (np.median(uh) - np.median(uf))),
        auc_matched_distance=float(AUC_M28), n_matched_distance=int(len(ua28)),
        distance=dict(hud_median_Mpc=float(np.median(dist_h)), hud_range=[float(dist_h.min()), float(dist_h.max())],
                      faint_median_Mpc=float(np.median(dist_f)), faint_range=[float(dist_f.min()), float(dist_f.max())],
                      faint_beyond_28Mpc=int((dist_f >= 28).sum()), auc_distance=AUC_D),
        frontier={str(k): dict(faint=int(v[0]), gasrich=int(v[1])) for k, v in FRONT.items()},
        ceiling=CEIL,
    ),
    one_sided=dict(
        hud_gr0_pct={k: float(v) for k, v in zip(("5", "16", "50", "84", "95"), gq)},
        faint_rc3_bv=dict(n=len(bv), values=bv,
                          median=float(np.median([v for _, v in bv])) if bv else None),
        sparc_rhi_over_reff=dict(all=[float(v) for v in rq], faint=[float(v) for v in rf]),
    ),
    auc_reference=CURVE,
    checks=dict(K1=dict(med105=st1["med105"], all=st1["all"], rms=st1["rms"]),
                K2=dict(med105=st0["med105"]),
                K3=dict(med105=stn["med105"]),
                K4_fgas={f: FG[f]["med105"] for f in FG}),
)
json.dump(NUMS, open(os.path.join(HERE, "numbers_MUTATE.json" if MUT else "numbers.json"), "w"), indent=1, default=str)
P("wrote %s" % ("numbers_MUTATE.json" if MUT else "numbers.json"))
if MUT_BAD:
    raise SystemExit(1)
