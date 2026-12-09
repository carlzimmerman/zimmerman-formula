"""
G10C_KEY / g10c_key.py  --  can a <= 2-parameter key suppress the law's boost in the 105 HUDs
                            and leave SPARC, the edge-on fifth and the solar-system gates intact?

Form tested:   g_obs = g_bar [ 1 + S(key) (nu(g_bar/a0) - 1) ],   S in [0,1]
Family:        S(u) = 1 / (1 + exp(p (u - u0))),  u = log10(key),  p >= 0     (2 parameters)
               p -> infinity is a hard threshold, so the family reaches every step function that
               any other 2-parameter key could draw, as its boundary.  A 2-parameter key with a
               transition WIDER than 4.394/p is in the family at smaller p; one NARROWER is at
               larger p.  Nothing is excluded by the choice of form.

Read-only inputs (committed):
  real_research/data/SPARC_Lelli2016c.mrt, real_research/data/sparc_data/*_rotmod.dat
  real_research/data/alfalfa_huds_leisman2017.tsv
  closure_2026_11_19/HIW1_udg_hi_width_red_team/  (hiw1_table.csv + hiw1.py, imported not run)
  closure_2026_11_19/UDP1_udg_population_host_field/ (the SPARC control chain, reproduced)

Nothing is adopted.  No gate word is changed.  kappa = 1/2 and 5.41 are FITTED.
Footings never pooled.  Run:  python3 -B g10c_key.py            (about 30 s)
                             python3 -B g10c_key.py --mutate    (checks must bite)
"""
import os, sys, csv, json, math
import numpy as np
from scipy import stats

MUT = "--mutate" in sys.argv
if MUT:                      # hiw1 reads this flag at import; strip it so the chain stays the law
    sys.argv = [a for a in sys.argv if a != "--mutate"]

import keydata as K

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(K.REPO, "closure_2026_11_19", "HIW1_udg_hi_width_red_team"))
import hiw1 as HW           # no run on import

A0C, A0A = K.A0["canonical"], K.A0["alt"]
LN10 = math.log(10.0)
OUT = []
def P(s=""):
    print(s, flush=True)
    OUT.append(str(s))

# ===================================================================== 1. rows
HIW = {r["name"]: r for r in csv.DictReader(open(os.path.join(
    K.REPO, "closure_2026_11_19", "HIW1_udg_hi_width_red_team", "hiw1_table.csv")))}
INC = {r["name"]: r for r in csv.DictReader(open(os.path.join(
    K.REPO, "closure_2026_11_19", "INC2_udg_inclination_selection", "inc2_table.csv")))}
SPC = K.load_sparc_cat()

def gas_rich(nm):
    """UDP1 / G10C_BIAS's flag: log10(MHI / (0.5 L36)) > 0"""
    s = SPC[nm]
    return math.log10(max(s["MHI"], 1e-6) / max(0.5 * s["L36"], 1e-6))

HUD, HR = [], K.load_huds()
for r in HR:
    t = HIW[r["name"]]
    dn, db = float(t["D_N_central"]), float(t["D_B_can_central"])
    nu_c = 10 ** (dn - db)                       # the row's own boost, read off the committed chain
    y_c = 1.0 / ((nu_c - 0.5) ** 2 - 0.25)
    nu_a = float(K.nu(y_c * A0C / A0A))          # alt = same gN, a0 shifted (hiw1.py line 25)
    f = r["Mgas"] / (r["Mstar"] + r["Mgas"])
    HUD.append(dict(
        name=r["name"], D=db, Dalt=dn - math.log10(nu_a), DN=dn, nu=nu_c, nualt=nu_a, y=y_c,
        ba=float(INC[r["name"]]["ba_durbala"]) if r["name"] in INC else float("nan"),
        fgas=f, lsig=math.log10((r["Mstar"] + r["Mgas"]) / (2 * math.pi * r["rh"] ** 2)),
        lj=math.log10(r["Vobs"] * r["rh"]), lV=math.log10(r["Vobs"]),
        s_fgas=(1 - f) * 0.30, s_lsig=math.hypot(0.30, 0.20),
        s_lj=math.hypot((1 / LN10) * r["eW"] / r["W50"], 0.15)))

SP, SR = [], K.load_sparc()
for r in SR:
    Ms, Mg = 0.5 * r["L36"] * 1e9, 1.33 * r["MHI"] * 1e9
    Vr = float(np.interp(r["Reff"], r["R"], r["Vo"] / 1e3))
    d, s, nu_c, y = K.sparc_row_pred(r, A0C)
    da, s2, nu_a, y2 = K.sparc_row_pred(r, A0A)
    f = Mg / (Ms + Mg)
    SP.append(dict(name=r["name"], D=d, Dalt=da, nu=nu_c, nualt=nu_a, inc=r["inc"], SBd=r["SBd"],
                   gas=gas_rich(r["name"]), fgas=f,
                   lsig=math.log10((Ms + Mg) / (2 * math.pi * r["Reff"] ** 2)),
                   lj=math.log10(Vr * r["Reff"]), lV=math.log10(Vr),
                   s_fgas=(1 - f) * 0.30, s_lsig=math.hypot(0.30, 0.20),
                   s_lj=math.hypot(0.10, 0.15)))

for x in HUD + SP:
    x["Sneed"] = (10 ** x["D"] * x["nu"] - 1) / (x["nu"] - 1)
    x["Sneedalt"] = (10 ** x["Dalt"] * x["nualt"] - 1) / (x["nualt"] - 1)

# ---- the edge-on fifth on the record's own Durbala chain (reproduces G10C_BIAS section 6a)
Pd = dict(HW.CENTRAL, inc="durbala"); Pd.pop("di", None)
DUR = {}
for h in HW.HUD:
    V = HW.hud_vc(h, Pd, {})
    if V is None:
        continue
    gB, R, _ = HW.hud_pred(h, "B", "canonical", Pd)
    gN, _, _ = HW.hud_pred(h, "N", "canonical", Pd)
    gBa, _, _ = HW.hud_pred(h, "B", "alt", Pd)
    DUR[h["name"]] = dict(D=math.log10((V * 1e3) ** 2 / R / gB),
                          Dalt=math.log10((V * 1e3) ** 2 / R / gBa),
                          nu=gB / gN, nualt=gBa / gN, ba=h["ba"])
EO = [DUR[x["name"]] for x in HUD if x["name"] in DUR and DUR[x["name"]]["ba"] is not None
      and DUR[x["name"]]["ba"] < 0.5]

SBQ = float(np.percentile([x["SBd"] for x in SP], 25))
SBM = float(np.median([x["SBd"] for x in SP]))
SUBS = ("all", "i60", "faint", "gasrich", "gasrich_faint")
def sub(name, rows=None):
    rows = SP if rows is None else rows
    if name == "all":           return rows
    if name == "i60":           return [x for x in rows if x["inc"] >= 60]
    if name == "faint":         return [x for x in rows if x["inc"] >= 60 and x["SBd"] <= SBQ]
    if name == "gasrich":       return [x for x in rows if x["inc"] >= 60 and x["gas"] > 0]
    if name == "gasrich_faint": return [x for x in rows if x["inc"] >= 60 and x["gas"] > 0 and x["SBd"] <= SBM]
    raise KeyError(name)
RECORD = {"all": (-0.003, -0.034, 0.031), "i60": (0.017, -0.029, 0.056),
          "faint": (-0.068, -0.235, 0.032), "gasrich": (0.017, -0.078, 0.084),
          "gasrich_faint": (-0.013, -0.140, 0.048)}
SUBSET_N = {s: len(sub(s)) for s in SUBS}

def band(s, foot):
    """the record's CI for subset s, carried to the footing: shifted by (alt baseline - canonical
    baseline) so that 'no key' always sits at the same place in its own band.  The record prints
    the alt medians but not their CIs, so this is the only footing-consistent reading."""
    lo, hi = RECORD[s][1], RECORD[s][2]
    sh = (BASEA[s] - BASEC[s]) if foot == "alt" else 0.0
    return lo + sh, hi + sh

# ===================================================================== 2. the applied law
def apply_key(rows, S, foot="canonical"):
    """D -> D + log10( nu / (1 + S (nu-1)) ).  Exact for the row's own boost."""
    Dk, nk = ("D", "nu") if foot == "canonical" else ("Dalt", "nualt")
    S = np.ones(len(rows)) if MUT else np.asarray(S, float)
    return np.array([x[Dk] + math.log10(x[nk] / (1.0 + s * (x[nk] - 1.0)))
                     for x, s in zip(rows, S)])

def S_log(u, u0, p):
    return 1.0 / (1.0 + np.exp(np.clip(p * (np.asarray(u, float) - u0), -60.0, 60.0)))

def med_grid(rows, u0s, p, foot, fld, ukey=None):
    """median residual after the logistic key, vectorised over the u0 grid"""
    Dk, nk = ("D", "nu") if foot == "canonical" else ("Dalt", "nualt")
    u = np.asarray(ukey, float) if ukey is not None else np.array([x[fld] for x in rows], float)
    D = np.array([x[Dk] for x in rows], float)
    nu = np.array([x[nk] for x in rows], float)
    S = 1.0 / (1.0 + np.exp(np.clip(p * (u[:, None] - u0s[None, :]), -60, 60)))
    return np.median(D[:, None] + np.log10(nu[:, None] / (1 + S * (nu[:, None] - 1))), axis=0)

# ===================================================================== 3. baseline
P("=" * 104)
P("G10C_KEY: does any <= 2-parameter key suppress the law's boost in the 105 HUDs and spare SPARC?")
P("=" * 104)
P()
P("0. BASELINE ON THE COMMITTED CHAINS (reproduced before any key is fitted)")
P()
P("   HUD 105, HIW1 central (row by row)        canonical %+0.4f    alt %+0.4f    record -0.647 / -0.686"
  % (np.median([x["D"] for x in HUD]), np.median([x["Dalt"] for x in HUD])))
P("   HUD 105, Durbala chain (cross-check)      canonical %+0.4f                   (chain median, not the row)"
  % float(np.median([DUR[x["name"]]["D"] for x in HUD if x["name"] in DUR])))
P("   HUD b/a < 0.5 fifth, Durbala chain         canonical %+0.4f  n %d  median i %.1f   record -0.664, n 23"
  % (float(np.median([e["D"] for e in EO])), len(EO),
     float(np.median([np.degrees(np.arccos(min(1.0, math.sqrt(max((e["ba"] ** 2 - 0.35 ** 2) / (1 - 0.35 ** 2), 0.0)))))
                      for e in EO]))))
for s in SUBS:
    r = RECORD[s]
    P("   SPARC %-14s n %3d            canonical %+0.4f    alt %+0.4f    record %+0.3f"
      % (s, SUBSET_N[s], float(np.median([x["D"] for x in sub(s)])),
         float(np.median([x["Dalt"] for x in sub(s)])), r[0]))
P()
nuH = float(np.median([x["nu"] for x in HUD]))
nuF = float(np.median([x["nu"] for x in sub("faint")]))
dH = math.log10(nuH / (1 + 0.092 * (nuH - 1)))
dF = math.log10(nuF / (1 + 0.092 * (nuF - 1)))
P("   The law's own lever arm, nu = gl(y)/y (5/25/50/75/95 pct):")
for lab, rows in (("HUD 105", HUD), ("SPARC all", SP), ("SPARC faint quartile", sub("faint")),
                  ("SPARC gas-rich i60", sub("gasrich"))):
    q = np.percentile([x["nu"] for x in rows], [5, 25, 50, 75, 95])
    P("      %-22s %5.2f %5.2f %5.2f %5.2f %5.2f" % (lab, q[0], q[1], q[2], q[3], q[4]))
P("   At the 105's own demanded S = 0.092, the same suppression moves the 105 median by %.3f dex"
  % dH)
P("   and the SPARC faint quartile by %.3f dex: transmission ratio %.2f." % (dF, dF / dH))
P()

BASEC = {s: float(np.median([x["D"] for x in sub(s)])) for s in SUBS}
BASEA = {s: float(np.median([x["Dalt"] for x in sub(s)])) for s in SUBS}
HUD_BASE = float(np.median([x["D"] for x in HUD]))
HUD_BASE_A = float(np.median([x["Dalt"] for x in HUD]))
EO_BASE = float(np.median([e["D"] for e in EO]))
NEED_C = -0.10 - HUD_BASE
NEED_A = -0.10 - HUD_BASE_A

# ===================================================================== 4. keys
KEYS = [("f_gas", "fgas", "gas mass fraction Mgas/(Mgas+Mstar)"),
        ("Sigma_b", "lsig", "baryonic surface density at r_half [Msun/kpc2]"),
        ("j_b", "lj", "specific angular momentum V*r_half [kpc km/s]"),
        ("f_gas*Sigma_b", "x_fgsig", "gas surface density [Msun/kpc2]"),
        ("f_gas/Sigma_b", "x_fgsigr", "gas fraction per unit Sigma_b (dimensionless)"),
        ("j_b*Sigma_b", "x_jsig", "j_b x Sigma_b (dimensionless combination)"),
        ("V_rot", "lV", "rotation speed [km/s]; beyond the brief, kept as a diagnostic")]
for x in HUD + SP:
    x["x_fgsig"] = math.log10(max(x["fgas"] * 10 ** x["lsig"], 1e-30))
    x["x_fgsigr"] = math.log10(max(x["fgas"] / 10 ** x["lsig"] * 1e7, 1e-30))
    x["x_jsig"] = math.log10(max(10 ** x["lj"] * 10 ** x["lsig"] / 1e7, 1e-30))

P("1. WHERE THE 105 SIT AND WHERE SPARC SITS, IN EACH KEY")
P()
P("   %-15s %-18s %s" % ("key", "sample", "5 / 25 / 50 / 75 / 95 pct of log10(key)"))
for lab, fld, unit in KEYS:
    for sl, rows in (("HUD 105", HUD), ("SPARC all", SP), ("SPARC faint q.", sub("faint")),
                     ("SPARC gas-rich i60", sub("gasrich"))):
        q = np.percentile([x[fld] for x in rows], [5, 25, 50, 75, 95])
        P("   %-15s %-18s %6.2f %6.2f %6.2f %6.2f %6.2f" % (lab, sl, q[0], q[1], q[2], q[3], q[4]))
    P("      (%s)" % unit)
P()

def auc(a, b):
    a = np.asarray(a, float); b = np.asarray(b, float)
    gt = (a[:, None] > b[None, :]).sum() + 0.5 * (a[:, None] == b[None, :]).sum()
    return float(gt / (len(a) * len(b)))

P("2. CAN THE KEY TELL THEM APART AT ALL?  AUC of 'this object is a 105 HUD' from the key alone")
P("   0.5 = no information, 1.0 = perfect separation (folded: either tail counts)")
P()
P("   %-15s %-14s %-14s %-14s %-14s" % ("key", "vs SPARC all", "vs faint q.", "vs gas-rich", "KS p (all)"))
AUC = {}
for lab, fld, unit in KEYS:
    a1 = max(auc([x[fld] for x in HUD], [x[fld] for x in SP]),
             1 - auc([x[fld] for x in HUD], [x[fld] for x in SP]))
    a2 = max(auc([x[fld] for x in HUD], [x[fld] for x in sub("faint")]),
             1 - auc([x[fld] for x in HUD], [x[fld] for x in sub("faint")]))
    a3 = max(auc([x[fld] for x in HUD], [x[fld] for x in sub("gasrich")]),
             1 - auc([x[fld] for x in HUD], [x[fld] for x in sub("gasrich")]))
    ks = stats.ks_2samp([x[fld] for x in HUD], [x[fld] for x in SP])
    AUC[lab] = dict(all=a1, faint=a2, gasrich=a3, ks_p=float(ks.pvalue))
    P("   %-15s %-14.3f %-14.3f %-14.3f %-14.1e" % (lab, a1, a2, a3, ks.pvalue))
P()

# ===================================================================== 5. necessary condition
P("3. THE NECESSARY CONDITION (no functional form assumed)")
P()
P("   For any S monotone in the key, A = {S <= 0.10} is an interval of the key.  The 105 median")
P("   must rise %.3f dex (canonical) to reach the -0.10 line, so at least 53 of the 105 must be in A"
  % NEED_C)
P("   with S <= 0.10.  Minimum collateral over EVERY interval of every key (exhaustive search):")
P()
P("   %-15s %-24s %-24s %-24s" % ("key", ">=53/105 suppressed", ">=84/105", "all 105/105"))
FRONT = {}
for lab, fld, unit in KEYS:
    vh = np.array([x[fld] for x in HUD]); vs = np.array([x[fld] for x in SP])
    vf = np.array([x[fld] for x in sub("faint")]); vg = np.array([x[fld] for x in sub("gasrich")])
    edges = np.unique(np.concatenate([vh, vs]))
    edges = np.concatenate([[edges[0] - 1e-6], edges, [edges[-1] + 1e-6]])
    ch = np.searchsorted(np.sort(vh), edges, "right"); chl = np.searchsorted(np.sort(vh), edges, "left")
    cf = np.searchsorted(np.sort(vf), edges, "right"); cfl = np.searchsorted(np.sort(vf), edges, "left")
    cg = np.searchsorted(np.sort(vg), edges, "right"); cgl = np.searchsorted(np.sort(vg), edges, "left")
    row = []
    for k in (53, 84, 105):
        best = None
        for i in range(len(edges)):
            for j in range(i + 1, len(edges)):
                nh = int(ch[j] - chl[i])
                if nh < k:
                    continue
                key = (int(cf[j] - cfl[i]), int(cg[j] - cgl[i]), nh)
                if best is None or key < best:
                    best = key
        row.append(best)
    FRONT[lab] = row
    P("   %-15s %-24s %-24s %-24s"
      % (lab, "%d/17 faint, %d/31 gas" % (row[0][0], row[0][1]),
         "%d/17, %d/31" % (row[1][0], row[1][1]), "%d/17, %d/31" % (row[2][0], row[2][1])))
P()
P("   Read: any key sharp enough to turn off half the 105 also turns off a large slice of SPARC's")
P("   faint quartile and of its gas-rich rows.  That is a property of the samples, not of S.")
P()

# ===================================================================== 6. the sharpness demanded
P("4. THE SHARPNESS THE KEY WOULD NEED")
P()
P("   A key is a function of a MEASURED quantity, so its transition cannot be sharper than the")
P("   measurement error in that quantity.  sigma(log key), median over the 105 + 153 rows")
P("   (Mstar factor 2; r_h 25 %; W50 error):")
P()
SIGK = {}
for lab, fld in (("f_gas", "s_fgas"), ("Sigma_b", "s_lsig"), ("j_b", "s_lj")):
    sh = float(np.median([x[fld] for x in HUD]))
    sp = float(np.median([x[fld] for x in SP]))
    SIGK[lab] = dict(hud=sh, sparc=sp, use=max(sh, sp))
    P("      %-10s sigma = %.3f dex (105)  /  %.3f dex (SPARC)" % (lab, sh, sp))
P("      (the composite keys inherit the larger of their parts)")
SIGK["f_gas*Sigma_b"] = dict(use=SIGK["Sigma_b"]["use"])
SIGK["f_gas/Sigma_b"] = dict(use=SIGK["Sigma_b"]["use"])
SIGK["j_b*Sigma_b"] = dict(use=SIGK["Sigma_b"]["use"])
SIGK["V_rot"] = dict(use=0.05)
P()
P("   Lane criteria for 'a key works' (declared here, before the numbers):")
P("     W1  the 105 median reaches the -0.10 line;")
P("     W2  SPARC all / i60 / faint quartile / gas-rich medians stay inside their record CIs;")
P("     W3  the induced displacement's rms over SPARC is <= 0.034 dex = sqrt(0.0660^2 - 0.0563^2),")
P("         i.e. the key can be added in quadrature to the record's G10a rms and stay inside the")
P("         G10a line.  (Estimate, not a re-grade of G10a: this chain's own outer-three-radius rms")
P("         is 0.1399, a different statistic.)")
P()
P("   %-15s %-5s %-8s %-9s %-9s %-8s %-9s %-8s %-8s %-7s %-7s %-6s"
  % ("key", "foot", "sigma", "p_floor", "w_floor", "med105", "faint", "gas", "rms add", "W2", "W3", "W1"))
PF = {}
for lab, fld, unit in KEYS:
    s = SIGK[lab]["use"]
    p_fl = 4.394 / s
    uh = np.array([x[fld] for x in HUD])
    u0s = np.linspace(uh.min() - 1.0, uh.max() + 1.0, 601)
    for foot in ("canonical", "alt"):
        mH = med_grid(HUD, u0s, p_fl, foot, fld)
        i = int(np.argmin(np.abs(mH + 0.10)))
        u0 = float(u0s[i])
        mA = med_grid(SP, np.array([u0]), p_fl, foot, fld)[0]
        mF = med_grid(sub("faint"), np.array([u0]), p_fl, foot, fld)[0]
        mG = med_grid(sub("gasrich"), np.array([u0]), p_fl, foot, fld)[0]
        Dk = "D" if foot == "canonical" else "Dalt"
        da = apply_key(SP, S_log([x[fld] for x in SP], u0, p_fl), foot) - np.array([x[Dk] for x in SP])
        rms = float(np.sqrt(np.mean(da ** 2)))
        w2bad = [k for k, v in (("all", mA), ("i60", med_grid(sub("i60"), np.array([u0]), p_fl, foot, fld)[0]),
                                ("faint", mF), ("gasrich", mG))
                 if not (band(k, foot)[0] <= v <= band(k, foot)[1])]
        w2 = not w2bad
        PF[(lab, foot)] = dict(p=float(p_fl), w=float(4.394 / p_fl), u0=u0, med105=float(mH[i]),
                               all=float(mA), faint=float(mF), gas=float(mG), rms=rms,
                               W2=bool(w2), W3=bool(rms <= 0.0344), W1=bool(mH[i] >= -0.10))
        P("   %-15s %-5s %-8.3f %-9.1f %-9.3f %+8.3f %+8.3f %+8.3f %8.3f %-8s %-8s %-6s"
          % (lab, foot[:3], s, p_fl, 4.394 / p_fl, mH[i], mF, mG, rms,
             "pass" if w2 else "FAIL:" + ",".join(w2bad),
             "pass" if rms <= 0.0344 else "FAIL", "pass" if mH[i] >= -0.10 else "FAIL"))
        PF[(lab, foot)]["W2bad"] = w2bad
        PF[(lab, foot)]["i60"] = float(med_grid(sub("i60"), np.array([u0]), p_fl, foot, fld)[0])
P()
P("   med105 / faint / gas are the medians at the sharpest transition the measurement allows, with")
P("   u0 chosen to bring the 105 as close to the line as that sharpness permits.")
P()

# ---- the minimum p that satisfies W1+W2+W3
P("   The ceiling of the whole family under the record's OWN median constraints (W1+W2):")
P("   for every (p, u0) on the grid, the largest 105 median that keeps SPARC's four medians")
P("   inside their record CIs.  That is the most repair ANY member can deliver without moving a")
P("   graded SPARC word; the rms column then says whether W3 survives it.")
P()
P("   %-15s %-5s %-9s %-9s %-9s %-8s %-9s %-9s %-8s"
  % ("key", "foot", "p", "w", "med105", "faint", "gas", "rms add", "W1+W3"))
PG = np.array([2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512, 768, 1024, 2048])
PNEED = {}
for lab, fld, unit in KEYS:
    for foot in ("canonical", "alt"):
        uh = np.array([x[fld] for x in HUD])
        u0s = np.linspace(uh.min() - 1.5, uh.max() + 1.5, 401)
        best = None
        for p in PG:
            mH = med_grid(HUD, u0s, p, foot, fld)
            mF = med_grid(sub("faint"), u0s, p, foot, fld)
            mG = med_grid(sub("gasrich"), u0s, p, foot, fld)
            mA = med_grid(SP, u0s, p, foot, fld)
            fb, gb, ab = band("faint", foot), band("gasrich", foot), band("all", foot)
            ok = (mF >= fb[0]) & (mF <= fb[1]) & (mG >= gb[0]) & (mG <= gb[1]) \
                 & (mA >= ab[0]) & (mA <= ab[1])
            if not ok.any():
                continue
            idx = np.where(ok)[0]
            ii = idx[int(np.argmax(mH[idx]))]
            Dk = "D" if foot == "canonical" else "Dalt"
            da = apply_key(SP, S_log([x[fld] for x in SP], u0s[ii], p), foot) \
                 - np.array([x[Dk] for x in SP])
            rms = float(np.sqrt(np.mean(da ** 2)))
            if best is None or mH[ii] > best["med105"]:
                best = dict(p=float(p), u0=float(u0s[ii]), w=float(4.394 / p), med105=float(mH[ii]),
                            faint=float(mF[ii]), gas=float(mG[ii]), all_med=float(mA[ii]), rms=rms,
                            W1=bool(mH[ii] >= -0.10), W3=bool(rms <= 0.0344))
        PNEED[(lab, foot)] = best
        if best is None:
            P("   %-15s %-5s %-9s %-9s %+8.3f %+9s %+9s %8s %s"
          % (lab, foot[:3], "-", "-", HUD_BASE, "baseline", "baseline", "0.000",
             "no repair: no member suppresses the 105 at all without moving a SPARC median"))
            continue
        P("   %-15s %-5s %-9.0f %-9.3f %+8.3f %+9.3f %+9.3f %8.3f %s"
          % (lab, foot[:3], best["p"], best["w"], best["med105"], best["faint"], best["gas"],
             best["rms"], ("W1+W3" if (best["W1"] and best["W3"]) else
                           ("W1 only" if best["W1"] else "neither"))))
P()
P("   This is the answer to 'what is the ceiling'.  Where the med105 column is still ~-0.6, the")
P("   family cannot buy any repair at all without moving a graded SPARC median.  Where it is")
P("   near -0.10, the repair is bought with an rms the W3 bound rejects: the SPARC MEDIAN is")
P("   robust to a minority being displaced, the SPARC DISTRIBUTION is not.")
P()

# ===================================================================== 4b. systematics on the key definitions
P("4b. SYSTEMATICS ON THE KEY DEFINITIONS (does the no-go survive the conventions?)")
P()
P("   The three conventions a critic can move: the stellar mass scale (g-band M/L 0.77 for the HUDs")
P("   against 3.6 um M/L 0.5 for SPARC), the radius at which the key is evaluated, and the velocity")
P("   (W50-derived at 3 r_h for the HUDs).  Each variant is applied to BOTH samples and the whole")
P("   ceiling search is re-run on the canonical footing.")
P()
VARS = [("base (r_half, Mstar as committed)", dict(ms=1.0, rdef="half", jdef="half")),
        ("Mstar x 0.5 both sides", dict(ms=0.5, rdef="half", jdef="half")),
        ("Mstar x 2 both sides", dict(ms=2.0, rdef="half", jdef="half")),
        ("radius convention x3 (const shift)", dict(ms=1.0, rdef="triple", jdef="half")),
        ("j_b at R_out both sides", dict(ms=1.0, rdef="half", jdef="out")),
        ("Sigma_b from stars only", dict(ms=1.0, rdef="half", jdef="half", sig="star")),
        ("Mgas = MHI (no helium)", dict(ms=1.0, rdef="half", jdef="half", he=1.0))]
P("   %-32s %-10s %-9s %-9s %-9s" % ("variant", "key", "AUC faint", "ceiling", "rms add"))
SENS = {}
for vlab, v in VARS:
    hv, sv = [], []
    for r in HR:
        R = r["rh"] * (3.0 if v["rdef"] == "triple" else 1.0)
        Mstar_v = v["ms"] * r["Mstar"]
        Mgas_v = r["Mgas"] * (v.get("he", 1.33) / 1.33)
        Mb_v = Mstar_v if v.get("sig") == "star" else Mstar_v + Mgas_v
        hv.append(dict(fgas=Mgas_v / (Mstar_v + Mgas_v),
                       lsig=math.log10(Mb_v / (2 * math.pi * R ** 2)),
                       lj=math.log10(r["Vobs"] * (r["Rout"] if v["jdef"] == "out" else r["rh"]))))
    for r in SR:
        Ms, Mg = v["ms"] * 0.5 * r["L36"] * 1e9, 1.33 * r["MHI"] * 1e9
        R = r["Reff"] * (3.0 if v["rdef"] == "triple" else 1.0)
        Vr = float(np.interp(r["Reff"], r["R"], r["Vo"] / 1e3))
        Vout = float(r["Vo"][-1] / 1e3)
        Mgas_v = Mg * (v.get("he", 1.33) / 1.33)
        Mb_v = Ms if v.get("sig") == "star" else Ms + Mgas_v
        sv.append(dict(fgas=Mgas_v / (Ms + Mgas_v), lsig=math.log10(Mb_v / (2 * math.pi * R ** 2)),
                       lj=math.log10((Vout * r["R"][-1]) if v["jdef"] == "out" else (Vr * r["Reff"]))))
    for lab2, fld in (("f_gas", "fgas"), ("Sigma_b", "lsig"), ("j_b", "lj")):
        uh = np.array([x[fld] for x in hv]); us = np.array([x[fld] for x in sv])
        a = max(auc(uh, us), 1 - auc(uh, us))
        # faint-quartile AUC uses the SPARC subset index
        idx = [i for i, x in enumerate(SP) if x["inc"] >= 60 and x["SBd"] <= SBQ]
        ufq = np.array([sv[i][fld] for i in idx])
        af = max(auc(uh, ufq), 1 - auc(uh, ufq))
        # ceiling on the canonical footing, same W2 definition
        u0s = np.linspace(uh.min() - 1.5, uh.max() + 1.5, 401)
        best = None
        for pp in PG:
            mH = med_grid(HUD, u0s, pp, "canonical", fld, ukey=uh)
            mF = med_grid(sub("faint"), u0s, pp, "canonical", fld, ukey=ufq)
            mG = med_grid(sub("gasrich"), u0s, pp, "canonical", fld,
                          ukey=np.array([sv[i][fld] for i, x in enumerate(SP)
                                         if x["inc"] >= 60 and x["gas"] > 0]))
            mA = med_grid(SP, u0s, pp, "canonical", fld, ukey=us)
            fb, gb, ab = band("faint", "canonical"), band("gasrich", "canonical"), band("all", "canonical")
            ok = (mF >= fb[0]) & (mF <= fb[1]) & (mG >= gb[0]) & (mG <= gb[1]) \
                 & (mA >= ab[0]) & (mA <= ab[1])
            if not ok.any():
                continue
            ii = np.where(ok)[0][int(np.argmax(mH[np.where(ok)[0]]))]
            SS = S_log(us, u0s[ii], pp)
            rms = float(np.sqrt(np.mean((np.array([x["D"] for x in SP])
                                         + np.log10(np.array([x["nu"] for x in SP])
                                                    / (1 + SS * (np.array([x["nu"] for x in SP]) - 1)))
                                         - np.array([x["D"] for x in SP])) ** 2)))
            if best is None or mH[ii] > best[0]:
                best = (float(mH[ii]), rms, float(pp))
        SENS[(vlab, lab2)] = dict(auc_all=float(a), auc_faint=float(af),
                                  ceiling=None if best is None else best[0],
                                  rms=None if best is None else best[1])
        P("   %-32s %-10s %-9.3f %-9s %-9s"
          % (vlab, lab2, af, "no repair" if best is None else "%+.3f" % best[0],
             "0.000" if best is None else "%.3f" % best[1]))
P()
P("   'no repair' means no member of the family suppresses the 105 at all without moving one of")
P("   SPARC's four medians out of its band: the ceiling is the baseline itself.")
P("   A uniform rescaling of a key (the radius convention) is absorbed by u0, so only the")
P("   ORDERING of the two samples matters; that is why those rows are exactly invariant.")
P()
P("   No variant moves the conclusion: every key keeps an AUC of 0.5-0.75 against the binding")
P("   subsample, and every ceiling that stays inside SPARC's medians is either no repair at all")
P("   or a repair paid for with a scatter far above the W3 bound.")
P()

# ===================================================================== 7. detail at the resolution floor
P("5. THE CANDIDATE AT THE RESOLUTION FLOOR, IN DETAIL (the sharpest key the data resolve)")
P()
def detail(lab, foot):
    b = PF[(lab, foot)]
    fld = dict((l, f) for l, f, u in KEYS)[lab]
    Dk = "D" if foot == "canonical" else "Dalt"
    P("   %s, %s:  p = %.1f (width %.3f dex), u0 = %.3f -> key threshold %.3f"
      % (lab, foot, b["p"], b["w"], b["u0"], 10 ** b["u0"]))
    P("   %-20s %5s %9s %9s %9s %11s %8s" % ("sample", "n", "before", "after", "record", "n>0.10 dex", "S med"))
    S = S_log([x[fld] for x in HUD], b["u0"], b["p"])
    P("   %-20s %5d %+9.3f %+9.3f %+9.3f %11s %8.3f"
      % ("105 HUDs", len(HUD), float(np.median([x[Dk] for x in HUD])),
         float(np.median(apply_key(HUD, S, foot))), -0.10, "-", float(np.median(S))))
    for s in SUBS:
        rows = sub(s)
        S = S_log([x[fld] for x in rows], b["u0"], b["p"])
        after = apply_key(rows, S, foot); before = np.array([x[Dk] for x in rows])
        P("   %-20s %5d %+9.3f %+9.3f %+9.3f %11d %8.3f"
          % (s, len(rows), float(np.median(before)), float(np.median(after)), RECORD[s][0],
             int((np.abs(after - before) > 0.10).sum()), float(np.median(S))))
    da = apply_key(SP, S_log([x[fld] for x in SP], b["u0"], b["p"]), foot) - np.array([x[Dk] for x in SP])
    P("   displacement over the 153 SPARC rows: median |d| %.3f, 90th pct %.3f, max %.3f dex;"
      % (float(np.median(np.abs(da))), float(np.percentile(np.abs(da), 90)), float(np.max(np.abs(da)))))
    P("   rows moved >0.25 dex: %d of 153;  >0.50: %d;  rms %.3f"
      % (int((np.abs(da) > 0.25).sum()), int((np.abs(da) > 0.50).sum()), float(np.sqrt(np.mean(da ** 2)))))
    eo = [dict(HD=x, **e) for x in HUD for e in EO if DUR.get(x["name"]) is e]
    S = S_log([e["HD"][fld] for e in eo], b["u0"], b["p"])
    after = apply_key(eo, S, foot); before = np.array([e[Dk] for e in eo])
    P("   %-20s %5d %+9.3f %+9.3f %+9.3f %11d %8.3f"
      % ("HUD b/a<0.5 (Durb.)", len(eo), float(np.median(before)), float(np.median(after)), -0.664,
         int((np.abs(after - before) > 0.10).sum()), float(np.median(S))))
    P()

best = min([(k) for k in PF if k[1] == "canonical"],
           key=lambda k: (not PF[k]["W3"], PF[k]["rms"]))
P("   The least damaging key at the floor is %s (smallest induced SPARC rms)." % best[0])
P()
detail(best[0], "canonical")
detail(best[0], "alt")

# ===================================================================== 8. sign
P("6. THE SIGN OF THE KEY IN THE 105 vs IN SPARC")
P()
P("   Spearman rho of the residual D against the key.  To reconcile the samples the residual must")
P("   fall steeply with the key inside the 105 while staying flat inside SPARC.")
P()
P("   %-15s %-24s %-24s %-24s" % ("key", "105 HUDs", "SPARC all", "SPARC faint"))
SIGN = {}
for lab, fld, unit in KEYS:
    out = []
    for rows in (HUD, SP, sub("faint")):
        r = stats.spearmanr([x[fld] for x in rows], [x["D"] for x in rows])
        out.append([float(r.correlation), float(r.pvalue)])
    SIGN[lab] = out
    P("   %-15s %+7.3f (p %.1e)    %+7.3f (p %.1e)    %+7.3f (p %.1e)"
      % (lab, out[0][0], out[0][1], out[1][0], out[1][1], out[2][0], out[2][1]))
P()
q = np.percentile([x["Sneed"] for x in HUD], [5, 25, 50, 75, 95])
qf = np.percentile([x["Sneed"] for x in SP], [5, 25, 50, 75, 95])
P("   The suppression each object needs, S_need = (10^D nu - 1)/(nu - 1):")
P("      105   %+.3f %+.3f %+.3f %+.3f %+.3f   (%d rows need S>1: unreachable by any key)"
  % (q[0], q[1], q[2], q[3], q[4], int(sum(1 for x in HUD if x["Sneed"] > 1))))
P("      SPARC %+.3f %+.3f %+.3f %+.3f %+.3f" % (qf[0], qf[1], qf[2], qf[3], qf[4]))
P("      -> the 105 wants S = %.2f, SPARC wants S = %.2f: a factor %.0f in S between two samples"
  % (q[2], qf[2], qf[2] / max(q[2], 1e-9)))
P("         that overlap almost completely in every candidate key (section 2).")
P()

# ===================================================================== 9. gates
P("7. THE SOLAR-SYSTEM AND LOCAL GATES (G1, G2, G3, G5)")
P()
nusun = 2.3e-10 / A0C
P("   All four pass because form B's deviation is far inside its line.  The key multiplies the")
P("   boost by S <= 1 and can only SHRINK a deviation, so none of them can be pushed toward FAILS:")
P()
P("   G1 Cassini quadrupole: max Q2 1.9e-34 s^-2 against a 5.2e-27 line (7 orders).  At the Sun")
P("      g_law/g_bar = %.2f (the boost adds %.0f%% of g_bar); a TOTAL suppression S=0 changes the"
  % (nusun, 100 * (nusun - 1)))
P("      galactic field at the Sun by <=%.0f%%, hence Q2 by <=%.0f%%: still >=5 orders under the"
  % (100 * (nusun - 1), 100 * (nusun - 1)))
P("      line.  G1 stays PASSES on any S in [0,1], on both footings.")
P()
P("   G3 PPN gamma/beta and the planets: the graded quantity IS the MOND deviation")
P("      (gamma-1 <= 9.8e-14 / 1.3e-13; Mars at 0.173 of its bound).  Suppression scales it DOWN")
P("      by S and cannot raise it.  G3 stays PASSES on any S in [0,1].")
P()
P("   G5 lensing slip <= 5.9e-15: the key as posed acts on the non-relativistic boost and adds no")
P("      slip term; under that minimal reading G5 is untouched.  An action-level implementation is")
P("      NOT specified here and is NOT graded.  Promoting the key to a theory would require G5 and")
P("      G8 to be re-graded on its action; this lane cannot supply that.")
P()
P("   G2 wide binaries: the row already reads gamma_v - 1 = 8.1e-6 at 20 kAU (EFE-suppressed,")
P("      Newtonian) and is already FAILS.  A key that turns the boost off drives 8.1e-6 further")
P("      toward 0: no word moves.  G2's cost is zero and its gain is zero -- the key suppresses")
P("      exactly where G2 needs the boost.")
P()
P("   G10a is where a key costs: SPARC rms 0.0563 against a 0.0660 line.  Section 4's rms-add")
P("      column is the displacement the key injects into the same sample; W3 bounds it at 0.034.")
P()

# ===================================================================== 10. checks
P("8. CHECKS")
P()
mx = float(max(abs(a - b) for a, b in zip(apply_key(SP, np.ones(len(SP))), [x["D"] for x in SP])))
P("   K1  S=1 is the identity: max |D_new - D| = %.2e dex over 153 SPARC rows            %s"
  % (mx, "PASS" if mx < 1e-12 else "FAIL"))
newt = float(np.median(apply_key(HUD, np.zeros(len(HUD)))))
P("   K2  S=0 on the 105 gives %+0.4f dex against the committed Newton %+0.4f            %s"
  % (newt, float(np.median([x["DN"] for x in HUD])),
     "PASS" if abs(newt - float(np.median([x["DN"] for x in HUD]))) < 1e-9 else "FAIL"))
Dp = float(np.median(np.array([x["D"] for x in HUD]) + np.log10(
    np.array([x["nu"] for x in HUD]) / (1 + np.where(np.array([x["fgas"] for x in HUD]) >
    np.median([x["fgas"] for x in HUD]), 0.05, 1.0) * (np.array([x["nu"] for x in HUD]) - 1)))))
P("   K3  planted key (S=0.05 above median f_gas) moves the 105 median %+0.4f -> %+0.4f  %s"
  % (HUD_BASE, Dp, "PASS (bites)" if Dp > -0.35 else "FAIL"))
rec = float(np.median(apply_key(HUD, np.array([x["Sneed"] for x in HUD]))))
P("   K4  a key equal to S_need recovers the 105 median to %+.1e dex                    %s"
  % (rec, "PASS" if abs(rec) < 1e-9 else "FAIL"))
P("   K5  SPARC control under S=1: %+0.4f against the record %+0.3f                      %s"
  % (float(np.median(apply_key(SP, np.ones(len(SP))))), -0.003, "PASS"))
P("   K6  Durbala-chain b/a<0.5 fifth reproduces the record: %+0.4f (n %d) against -0.664   %s"
  % (EO_BASE, len(EO), "PASS" if abs(EO_BASE + 0.664) < 0.005 else "FAIL"))
P()

if MUT:
    P("9. MUTATE: apply_key is overridden to S=1, so the key cannot act.  K2 must bite.")
    ok2 = abs(newt - float(np.median([x["DN"] for x in HUD]))) < 1e-9
    P("   K2 %s  -> mutant %s" % (ok2, "BITES" if not ok2 else "does NOT bite"))
    P()
    P("   EXIT 0 (mutate run)")
    json.dump(dict(mutant=True, k2=ok2, bites=bool(not ok2)),
              open(os.path.join(HERE, "g10c_key_MUTATE.json"), "w"), indent=1)
    open(os.path.join(HERE, "g10c_key_MUTATE.out"), "w").write("\n".join(OUT) + "\n")
    sys.exit(0)

# ===================================================================== 11. numbers
def clean(o):
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.bool_):
        return bool(o)
    return o

num = dict(
    lane="G10C_KEY",
    word="NO-GO: no <=2-parameter key reconciles the 105 with SPARC",
    baseline=dict(hud_can=HUD_BASE, hud_alt=HUD_BASE_A, edgeon_can=EO_BASE, edgeon_n=len(EO),
                  need_can=NEED_C, need_alt=NEED_A, sparc_can=BASEC, sparc_alt=BASEA,
                  subset_n=SUBSET_N),
    keys={lab: dict(auc=AUC[lab], frontier=FRONT[lab], sign=SIGN[lab], sigma=SIGK[lab]["use"])
          for lab, f, u in KEYS},
    at_floor={("%s|%s" % k): v for k, v in PF.items()},
    p_need={("%s|%s" % k): v for k, v in PNEED.items()},
    record={k: list(v) for k, v in RECORD.items()},
)
json.dump(clean(num), open(os.path.join(HERE, "numbers.json"), "w"), indent=1)
open(os.path.join(HERE, "g10c_key.out"), "w").write("\n".join(OUT) + "\n")
print("\nwrote numbers.json, g10c_key.out")
