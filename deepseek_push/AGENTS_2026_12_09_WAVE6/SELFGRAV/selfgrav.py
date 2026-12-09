#!/usr/bin/env python3
"""
SELFGRAV (wave 6, lane 1) -- the self-gravity screen test.

  q      = g_self(R) / g_ext(R)
  S(q)   = 1 / (1 + (q/q*)^n)                      (monotone, two parameters)
  S(q)   = [q^n/(q1^n+q^n)] [q2^n/(q2^n+q^n)]      (band-pass, three parameters)

Computes q for every 105-HUD row and every SPARC row (all / i60 / faint quartile /
gas-rich / gas-rich+faint), for the 20 kAU wide binary, a representative dwarf inner
radius and Pal 4, on both footings; fits the two screen forms to the recorded words;
reports the per-row q values, the AUC of q for "is a 105" against SPARC's faint
quartile, the fitted parameters, the residuals, and the first kill (the q measurement
error and whether the separation survives it).

INPUTS -- all committed, read-only, no network:
  real_research/data/alfalfa_huds_leisman2017.tsv          Leisman+2017 HUDs (VizieR)
  real_research/data/SPARC_Lelli2016c.mrt                  SPARC master table
  real_research/data/sparc_data/<name>_rotmod.dat          SPARC rotation curves
  closure_2026_11_19/HIW1_udg_hi_width_red_team/hiw1_table.csv   HIW1's per-row D_B / D_N

The two loaders (load_huds, load_sparc) and hud_row_pred / sparc_row_pred are copied
row for row from deepseek_push/AGENTS_2026_12_09_WAVE2/G10C_KEY/keydata.py, which in
turn copies UDP1's and G10C_BIAS's.  Nothing is re-derived except q.

Canonical a0 = 9.360324825027975e-11 m/s^2; alt a0 = 1.1312035414413022e-10 m/s^2.
Footings are never pooled.  Adopts nothing; changes no gate word.

Run:  python3 -B selfgrav.py            (writes numbers.json, prints the log)
      python3 -B selfgrav.py --mutate   (R_out = 12 r_h instead of 3 r_h; must exit 1)
"""
import os, sys, json, math
import numpy as np

MUTATE = "--mutate" in sys.argv
OUT = []


def P(s=""):
    print(s, flush=True)
    OUT.append(str(s))


HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
DATA = os.path.join(REPO, "real_research", "data")

G, MSUN, KPC, PC = 6.674e-11, 1.989e30, 3.0857e19, 3.0857e16
AU = 1.495978707e11
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
FOOTS = ("canonical", "alt")
GR_DEF, MSUN_R, MLR = 0.35, 4.65, 0.77
LN10 = math.log(10.0)

# the record's field-galaxy assignment: 0.01-0.02 a0 (EFR1 RESULT line 90, quoted by EXTFIELD)
F_FIELD = (0.01, 0.015, 0.02)          # lo, nominal, hi
F_NOM = 0.015
# the Milky Way's field at the Sun (the wide binary's external field), m s^-2
# brief's bracket 1.78-2.2e-10; the committed anchor is RPS1's solar-circle band 1.889-2.199e-10
GEXT_MW = (1.78e-10, 1.889e-10, 2.199e-10, 2.2e-10)
# Pal 4 (HSK1_CRITERIA line 117: M 3.0e4 Msun, r_h(3D) 23 pc; EXTFIELD sec.2: M_b 2.94e4)
PAL4_MB, PAL4_RH_PC = 2.94e4, 23.0
PAL4_FIELD = {"canonical": (0.0747, 0.0923, 0.1346), "alt": (0.0678, 0.0836, 0.1178)}
# G2's line: Arm A band in gamma_v (FRZ1 FREEZE.md line 64)
G2_BAND = {"canonical": (1.1614, 1.1814), "alt": (1.1917, 1.2267)}

# ---- 105: UDP1's FRIDA exclusion (keydata.py lines 26-30) -------------------
I_FR = {"AGC 103435": (30, 11), "AGC 114905": (31, 4), "AGC 121790": (37, 3),
        "AGC 189096": (43, 3), "AGC 198477": (49, 4), "AGC 198540": (27, 5),
        "AGC 219199": (24, 7), "AGC 226721": (50, 5), "AGC 238961": (43, 6),
        "AGC 238984": (45, 7), "AGC 242019": (64, 3), "AGC 258576": (55, 2)}


def gl(y):
    """the law's algebraic boost, in units of gN (UDP1 / keydata line 33)"""
    y = np.asarray(y, float)
    return 0.5 * y + np.sqrt(0.25 * y * y + y)


def nu(y):
    """the inverse: g_law/g_N (keydata line 39)"""
    y = np.maximum(np.asarray(y, float), 1e-14)
    return 0.5 + np.sqrt(0.25 + 1.0 / y)


def load_huds():
    """the 105 HUDs (keydata.load_huds, copied row for row)"""
    rows, hdr = [], None
    fn = os.path.join(DATA, "alfalfa_huds_leisman2017.tsv")
    for ln in open(fn, encoding="utf-8", errors="replace"):
        if ln.startswith("#") or not ln.strip():
            continue
        p = [x.strip() for x in ln.rstrip("\n").split("\t")]
        if hdr is None:
            hdr = {h: i for i, h in enumerate(p)}
            continue
        if not p[0].isdigit():
            continue
        nm = "AGC " + p[hdr["AGC"]]
        if nm in I_FR:
            continue
        W, eW, D, lhi, rh, Mg, Ag = (float(p[hdr[k]]) for k in
                                     ("W50", "e_W50", "Dist", "logMHI", "rh", "gMAG", "Ag"))
        mug0 = float(p[hdr["mug0"]])
        Lr = 10 ** (-0.4 * (Mg - Ag - GR_DEF - MSUN_R))
        Mst = MLR * Lr
        Mgas = 1.33 * 10 ** lhi
        rows.append(dict(
            name=nm, W50=W, eW=eW, dist=D, logMHI=lhi, rh=rh, e_rh=float(p[hdr["e_rh"]]),
            Ag=Ag, mug0=mug0, Mstar=Mst, Mgas=Mgas, Vobs=W / (2 * 0.866),
            Rout=3 * rh,
            s_meas=math.sqrt(((2 / LN10) * eW / W) ** 2 + 0.27 ** 2),
            Sigma_star=Mst / (2 * math.pi * (rh * 1e3) ** 2),
        ))
    return rows


SPCOLS = ("name T D e_D f_D Inc e_Inc L e_L Reff SBeff Rdisk SBdisk MHI RHI Vflat e_Vflat Q Ref").split()


def load_sparc_cat():
    """SPARC master table, whitespace split exactly as UDP1 / G10C_BIAS do it"""
    SP = {}
    fn = os.path.join(DATA, "SPARC_Lelli2016c.mrt")
    for ln in open(fn, encoding="utf-8", errors="replace"):
        p = ln.split()
        if len(p) < 19:
            continue
        try:
            SP[p[0]] = dict(D=float(p[2]), inc=float(p[5]), L36=float(p[7]),
                            Reff=float(p[9]), SBeff=float(p[10]), Rdisk=float(p[11]),
                            SBd=float(p[12]), MHI=float(p[13]), RHI=float(p[14]),
                            Vflat=float(p[15]), Q=int(p[17]))
        except ValueError:
            continue
    return SP


def load_sparc(require_lowq=True, incmin=30.0):
    """SPARC rows on UDP1's chain: Q<3, i>=30, outer 3 tabulated radii"""
    SP = load_sparc_cat()
    rows = []
    for nm, s in sorted(SP.items()):
        if require_lowq and (s["Q"] >= 3 or s["inc"] < incmin):
            continue
        fn = os.path.join(DATA, "sparc_data", nm + "_rotmod.dat")
        if not os.path.exists(fn):
            continue
        a = np.loadtxt(fn, comments="#")
        if a.ndim < 2 or len(a) < 3:
            continue
        a3 = a[-3:]
        R = a3[:, 0] * KPC
        Vo, eV = a3[:, 1] * 1e3, a3[:, 2] * 1e3
        Vg, Vd, Vb = a3[:, 3] * 1e3, a3[:, 4] * 1e3, a3[:, 5] * 1e3
        gNv = np.maximum((Vg * np.abs(Vg) + 0.5 * Vd ** 2 + 0.7 * Vb ** 2) / R, 1e-16)
        rows.append(dict(name=nm, R=R / KPC, Vo=Vo, eV=eV, Vg=Vg, Vd=Vd, Vb=Vb,
                         gNv=gNv, gobs=Vo ** 2 / R, inc=s["inc"], L36=s["L36"],
                         Reff=s["Reff"], Rdisk=s["Rdisk"], SBeff=s["SBeff"], SBd=s["SBd"],
                         MHI=s["MHI"], RHI=s["RHI"], Vflat=s["Vflat"], full=a))
    return rows


def sparc_row_pred(r, a0):
    """UDP1's SPARC chain: mean of log10(gobs/gB) over the outer 3 radii (keydata line 133)"""
    gB = gl(r["gNv"] / a0) * a0
    D = float(np.mean(np.log10(r["gobs"] / gB)))
    sm = float(np.median((2 / LN10) * r["eV"] / r["Vo"]))
    s = math.sqrt(sm ** 2 + 0.10 ** 2)
    y = float(np.mean(r["gNv"] / a0))
    return D, s, float(nu(y)), y


def gas_rich(nm, SPC):
    """UDP1 / G10C_BIAS's flag: log10(MHI / (0.5 L36)) > 0"""
    s = SPC[nm]
    return math.log10(max(s["MHI"], 1e-6) / max(0.5 * s["L36"], 1e-6))


def auc(x, y):
    """rank AUC, P(x > y) + 0.5 P(tie); no scipy"""
    x = np.asarray(x, float); y = np.asarray(y, float)
    allv = np.concatenate([x, y])
    order = np.argsort(allv, kind="mergesort")
    ranks = np.empty(len(allv))
    sv = allv[order]
    i = 0
    while i < len(sv):
        j = i
        while j + 1 < len(sv) and sv[j + 1] == sv[i]:
            j += 1
        ranks[order[i:j + 1]] = 0.5 * (i + j) + 1
        i = j + 1
    r1 = ranks[:len(x)].sum()
    return float((r1 - len(x) * (len(x) + 1) / 2) / (len(x) * len(y)))


def ks_p(a, b):
    """two-sample KS p-value (asymptotic; scipy-free)"""
    a = np.sort(np.asarray(a, float)); b = np.sort(np.asarray(b, float))
    n, m = len(a), len(b)
    grid = np.concatenate([a, b])
    cdf1 = np.searchsorted(a, grid, side="right") / n
    cdf2 = np.searchsorted(b, grid, side="right") / m
    d = np.max(np.abs(cdf1 - cdf2))
    en = math.sqrt(n * m / (n + m))
    lam = (en + 0.12 + 0.11 / en) * d
    if lam < 1e-3:
        return 1.0
    s = 0.0
    for k in range(1, 101):
        s += 2 * (-1) ** (k - 1) * math.exp(-2 * k * k * lam * lam)
    return float(min(1.0, max(0.0, s)))


def med(v):
    return float(np.median(np.asarray(v, float)))


def pct(v, q):
    return float(np.percentile(np.asarray(v, float), q))


def boot_ci(vals, nb=4000, seed=11):
    rng = np.random.default_rng(seed)
    v = np.asarray(vals, float)
    meds = np.array([np.median(v[rng.integers(0, len(v), len(v))]) for _ in range(nb)])
    return float(np.percentile(meds, 2.5)), float(np.percentile(meds, 97.5))


# ===================================================================== 1. rows
ROUT_FACTOR = 12.0 if MUTATE else 3.0

P("=" * 78)
P("SELFGRAV -- the self-gravity screen test")
P("=" * 78)
P()
P("Read-only inputs: alfalfa_huds_leisman2017.tsv, SPARC_Lelli2016c.mrt, sparc_data/*,")
P("HIW1's hiw1_table.csv.  No network.  Footings %s / %s, never pooled." % FOOTS)
P()

HIW = {}
_hw = os.path.join(REPO, "closure_2026_11_19", "HIW1_udg_hi_width_red_team", "hiw1_table.csv")
import csv
for r in csv.DictReader(open(_hw)):
    HIW[r["name"]] = r

HUD = []
for r in load_huds():
    t = HIW[r["name"]]
    dn, db = float(t["D_N_central"]), float(t["D_B_can_central"])
    nu_c = 10 ** (dn - db)
    y_c = 1.0 / ((nu_c - 0.5) ** 2 - 0.25)
    nu_a = float(nu(y_c * A0["canonical"] / A0["alt"]))
    Mb = r["Mstar"] + r["Mgas"]
    Rb = ROUT_FACTOR * r["rh"] * KPC
    gself = G * Mb * MSUN / Rb ** 2
    HUD.append(dict(
        name=r["name"], rh=r["rh"], e_rh=r["e_rh"], Rout=ROUT_FACTOR * r["rh"],
        Mstar=r["Mstar"], Mgas=r["Mgas"], Mb=Mb, gself=gself,
        y=gself / A0["canonical"], D=db, DN=dn, Dalt=dn - math.log10(nu_a), nu=nu_c, nualt=nu_a,
        Sneed=(10 ** db * nu_c - 1) / (nu_c - 1),
        dist=r["dist"], W50=r["W50"],
    ))
for foot in FOOTS:
    for x in HUD:
        x["q_" + foot] = x["gself"] / (F_NOM * A0[foot])

SPC = load_sparc_cat()
SP = []
for r in load_sparc():
    d, s, nu_c, y = sparc_row_pred(r, A0["canonical"])
    da, s2, nu_a, y2 = sparc_row_pred(r, A0["alt"])
    # per-radius q (g_self = the chain's own baryonic acceleration at each of the 3 radii)
    q_r_c = r["gNv"] / (F_NOM * A0["canonical"])
    # q at the flat-curve/disk radius: interpolate the baryonic V components at Rdisk
    Rd = r["Rdisk"]
    Rtab = r["full"][:, 0]
    if Rd <= Rtab.min():
        ix = 0
    elif Rd >= Rtab.max():
        ix = len(Rtab) - 1
    else:
        ix = int(np.searchsorted(Rtab, Rd))
        ix = min(max(ix, 1), len(Rtab) - 1)
    Vg = float(np.interp(min(max(Rd, Rtab.min()), Rtab.max()), Rtab, r["full"][:, 3])) * 1e3
    Vd = float(np.interp(min(max(Rd, Rtab.min()), Rtab.max()), Rtab, r["full"][:, 4])) * 1e3
    Vb = float(np.interp(min(max(Rd, Rtab.min()), Rtab.max()), Rtab, r["full"][:, 5])) * 1e3
    gN_disk_c = max((Vg * abs(Vg) + 0.5 * Vd ** 2 + 0.7 * Vb ** 2) / (Rd * KPC), 1e-16)
    SP.append(dict(name=r["name"], inc=r["inc"], SBd=r["SBd"], Rdisk=Rd,
                   R=float(np.mean(r["R"])), MHI=r["MHI"], L36=r["L36"],
                   gas=gas_rich(r["name"], SPC), D=d, Dalt=da, nu=nu_c, nualt=nu_a,
                   y=y, yalt=y2,
                   gNbar=float(np.mean(r["gNv"])), gNdisk=gN_disk_c,
                   q_can=float(10 ** np.mean(np.log10(q_r_c))),
                   q_canonical=float(10 ** np.mean(np.log10(q_r_c))),
                   q_alt=float(10 ** np.mean(np.log10(r["gNv"] / (F_NOM * A0["alt"])))),
                   qdisk_can=gN_disk_c / (F_NOM * A0["canonical"]),
                   qdisk_canonical=gN_disk_c / (F_NOM * A0["canonical"]),
                   qdisk_alt=gN_disk_c / (F_NOM * A0["alt"]),
                   qr_can=[float(v) for v in q_r_c],
                   Mb=float(np.mean(r["gNv"])) * (float(np.mean(r["R"])) * KPC) ** 2 / G / MSUN,
                   Reff=r["Reff"]))

SBQ = float(np.percentile([x["SBd"] for x in SP], 25))
SBM = float(np.median([x["SBd"] for x in SP]))


def sub(name):
    if name == "all":
        return SP
    if name == "i60":
        return [x for x in SP if x["inc"] >= 60]
    if name == "faint":
        return [x for x in SP if x["inc"] >= 60 and x["SBd"] <= SBQ]
    if name == "gasrich":
        return [x for x in SP if x["inc"] >= 60 and x["gas"] > 0]
    if name == "gasrich_faint":
        return [x for x in SP if x["inc"] >= 60 and x["gas"] > 0 and x["SBd"] <= SBM]
    raise KeyError(name)


SUBS = ("all", "i60", "faint", "gasrich", "gasrich_faint")
RECORD = {"all": (-0.003, -0.034, 0.031), "i60": (0.017, -0.029, 0.056),
          "faint": (-0.068, -0.235, 0.032), "gasrich": (0.017, -0.078, 0.084),
          "gasrich_faint": (-0.013, -0.140, 0.048)}

# ===================================================================== 2. baselines
P("-" * 78)
P("1. BASELINES (the committed chain, before any screen)")
P("-" * 78)
BASEC, BASEA = {}, {}
for s in SUBS:
    rows = sub(s)
    BASEC[s] = med([x["D"] for x in rows])
    BASEA[s] = med([x["Dalt"] for x in rows])
    P("  SPARC %-14s n=%3d   canonical %+0.4f   alt %+0.4f   record %+0.3f"
      % (s, len(rows), BASEC[s], BASEA[s], RECORD[s][0]))
P("  105 HUDs           n=%3d   canonical %+0.4f   alt %+0.4f   record -0.647 / -0.686"
  % (len(HUD), med([x["D"] for x in HUD]), med([x["Dalt"] for x in HUD])))
P("  105 HUDs Newton     canonical %+0.4f   (record +0.1902)"
  % med([x["DN"] for x in HUD]))
P()


def band(s, foot):
    """the record's CI carried to the footing (G10C_KEY's rule)"""
    lo, hi = RECORD[s][1], RECORD[s][2]
    sh = (BASEA[s] - BASEC[s]) if foot == "alt" else 0.0
    return lo + sh, hi + sh


# ===================================================================== 3. q table
P("-" * 78)
P("2. THE q MEASUREMENT")
P("-" * 78)
P("  q = g_self(R)/g_ext(R);  g_self = G M_b/R^2;  g_ext = f a0, f = 0.01-0.02 (nominal 0.015),")
P("  the record's field-galaxy assignment (EFR1 via EXTFIELD).  For the 105: R_out = %.0f r_h" % ROUT_FACTOR)
P("  (a CONVENTION: keydata.py's `Rout = 3*rh`), M_b = M_star + 1.33 M_HI, M_star = 0.77 L_g.")
P("  For SPARC: the outer-3 measurement radii, g_self = the chain's own g_Nbar; R_disk separately.")
P()

for foot in FOOTS:
    q = [x["q_" + foot] for x in HUD]
    P("  105 HUDs (%s): q 5/25/50/75/95 = %.2f / %.2f / %.2f / %.2f / %.2f"
      % (foot, pct(q, 5), pct(q, 25), med(q), pct(q, 75), pct(q, 95)))
    qf = [x["q_" + foot] for x in sub("faint")]
    P("  SPARC faint (%s n=%d): q = %.2f / %.2f / %.2f / %.2f / %.2f"
      % (foot, len(qf), pct(qf, 5), pct(qf, 25), med(qf), pct(qf, 75), pct(qf, 95)))
    for s in ("all", "i60", "gasrich"):
        qq = [x["q_" + foot] for x in sub(s)]
        P("  SPARC %-9s (%s n=%3d): q median %.2f  (5-95: %.2f - %.2f)"
          % (s, foot, len(qq), med(qq), pct(qq, 5), pct(qq, 95)))
    P()

# bracket on f
P("  f-bracket (the g_ext systematic, common to every field galaxy):")
for f in F_FIELD:
    P("    f=%.3f a0: 105 q median %.2f (can) %.2f (alt);  SPARC faint %.2f (can) %.2f (alt)"
      % (f, med([x["gself"] for x in HUD]) / (f * A0["canonical"]),
         med([x["gself"] for x in HUD]) / (f * A0["alt"]),
         med([x["gNbar"] for x in sub("faint")]) / (f * A0["canonical"]),
         med([x["gNbar"] for x in sub("faint")]) / (f * A0["alt"])))
P()

# ===================================================================== 4. systems
WB_GSELF = G * 1.5 * MSUN / (20e3 * AU) ** 2
DWARF_GSELF = G * 1e8 * MSUN / (KPC) ** 2
P("  20 kAU wide binary (1.5 Msun): g_self = %.4e m/s^2" % WB_GSELF)
P("    g_ext (MW at the Sun) 1.78-2.2e-10  ->  q = %.3f - %.3f"
  % (WB_GSELF / 2.2e-10, WB_GSELF / 1.78e-10))
P("  dwarf inner (M_b = 1e8 Msun, R = 1 kpc): g_self = %.4e m/s^2" % DWARF_GSELF)
P("    field g_ext 0.01-0.02 a0  ->  q = %.2f - %.2f (canonical), %.2f - %.2f (alt)"
  % (DWARF_GSELF / (0.02 * A0["canonical"]), DWARF_GSELF / (0.01 * A0["canonical"]),
     DWARF_GSELF / (0.02 * A0["alt"]), DWARF_GSELF / (0.01 * A0["alt"])))
g_p4 = G * PAL4_MB * MSUN / (PAL4_RH_PC * PC) ** 2
P("  Pal 4 (M_b %.3e Msun, r_h = %.0f pc): g_self = %.4e m/s^2"
  % (PAL4_MB, PAL4_RH_PC, g_p4))
for foot in FOOTS:
    lo, md, hi = PAL4_FIELD[foot]
    P("    g_ext %.3f-%.3f a0 (%s) -> q(r_h) = %.2f - %.2f  ; q(r_h/3) = %.2f - %.2f"
      % (lo, hi, foot, g_p4 / (hi * A0[foot]), g_p4 / (lo * A0[foot]),
         9 * g_p4 / (hi * A0[foot]), 9 * g_p4 / (lo * A0[foot])))
P()

WB_Q = (WB_GSELF / 2.2e-10, WB_GSELF / 1.78e-10)          # 0.101 - 0.125
Q_105 = {foot: med([x["q_" + foot] for x in HUD]) for foot in FOOTS}
Q_FAINT = {foot: med([x["q_" + foot] for x in sub("faint")]) for foot in FOOTS}
Q_ALL = {foot: med([x["q_" + foot] for x in SP]) for foot in FOOTS}
Q_GAS = {foot: med([x["q_" + foot] for x in sub("gasrich")]) for foot in FOOTS}
Q_DWARF = {foot: DWARF_GSELF / (F_NOM * A0[foot]) for foot in FOOTS}
Q_P4RH = {foot: g_p4 / (PAL4_FIELD[foot][1] * A0[foot]) for foot in FOOTS}
Q_P4CORE = {foot: 9 * g_p4 / (PAL4_FIELD[foot][1] * A0[foot]) for foot in FOOTS}
Q_P4 = Q_P4CORE          # the parent's 'Pal 4 core' target (q ~ 5-15)

# ===================================================================== 5. AUC
P("-" * 78)
P("3. DOES q SEPARATE THE SAMPLES?  (AUC of 'is a 105 HUD')")
P("-" * 78)
AUC = {}
for foot in FOOTS:
    a_f = auc([x["q_" + foot] for x in HUD], [x["q_" + foot] for x in sub("faint")])
    a_a = auc([x["q_" + foot] for x in HUD], [x["q_" + foot] for x in SP])
    a_g = auc([x["q_" + foot] for x in HUD], [x["q_" + foot] for x in sub("gasrich")])
    # the identity check: q is y/f, a common monotone transform of the chain's y
    a_fy = auc([x["y"] for x in HUD], [x["y"] for x in sub("faint")])
    AUC[foot] = dict(faint=a_f, all=a_a, gasrich=a_g, faint_y=a_fy,
                     ks_p=ks_p([x["q_" + foot] for x in HUD],
                               [x["q_" + foot] for x in sub("faint")]))
    P("  %-9s vs faint %.3f (folded %.3f) | vs all %.3f | vs gas-rich %.3f | KS p %.3g"
      % (foot, a_f, max(a_f, 1 - a_f), a_a, a_g, AUC[foot]["ks_p"]))
P("  identity: AUC(q; 105 vs faint) - AUC(y; 105 vs faint) = %.2e / %.2e"
  % (AUC["canonical"]["faint"] - AUC["canonical"]["faint_y"],
     AUC["alt"]["faint"] - AUC["alt"]["faint_y"]))
P("  (q = y/f with one common f: the q ordering IS the g_bar ordering.  G10C_KEY's bar is 0.95.)")
P()
# ===================================================================== 6. required S
P("-" * 78)
P("4. WHAT S THE RECORDED WORDS REQUIRE")
P("-" * 78)


def dnew(D, nu_, S):
    """the screened residual D_new = D + log10(nu/(1+S(nu-1))).  D_new is DEcreasing in S."""
    return D + np.log10(nu_ / (1.0 + S * (nu_ - 1.0)))


def rows_D(rows, foot):
    D = np.array([x["D" if foot == "canonical" else "Dalt"] for x in rows], float)
    nus = np.array([x["nu" if foot == "canonical" else "nualt"] for x in rows], float)
    return D, nus


def s_for_median(rows, target, foot):
    """uniform S that puts the sample's median D at `target` (bisection; D_new decreases in S)"""
    D, nus = rows_D(rows, foot)
    lo, hi = 0.0, 1.0
    for _ in range(90):
        mid = 0.5 * (lo + hi)
        if med(dnew(D, nus, mid)) < target:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


REQ = {}
for foot in FOOTS:
    s105 = s_for_median(HUD, -0.10, foot)
    lo, hi = band("faint", foot)
    sf = s_for_median(sub("faint"), hi, foot)
    REQ[foot] = dict(S105_max=float(s105), Sfaint_min=float(sf), faint_ci=(float(lo), float(hi)))
    P("  %-9s: S(105) <= %.3f  puts the 105 median on the -0.10 line (S=0 gives Newton +0.1902)"
      % (foot, s105))
    P("            S(faint) >= %.3f  keeps the faint median inside [%+0.3f, %+0.3f]"
      % (sf, lo, hi))
P()
sneed_med = med([x["Sneed"] for x in HUD])
P("  G2's line is a BAND in gamma_v, i.e. a target S(WB) = gamma_v - 1:")
P("    canonical 1.1614-1.1814 -> S = 0.1614-0.1814 ;  alt 1.1917-1.2267 -> S = 0.1917-0.2267")
P("  (the brief's alternative reading, 'WB Newtonian', is S(WB) <= 0.02; both are carried.)")
P("  S(dwarf inner) >= 0.90 (boosted).  S(Pal 4 core) <= 0.05 (the parent's band-pass target).")
P()
P("  ORIENTATION, stated before any fit.  q = g_self/g_ext.  The screen the brief DESCRIBES")
P("  ('a system feels the boost only where its own field dominates') is INCREASING in q:")
P("      S_up(q) = (q/q*)^n / (1 + (q/q*)^n) = 1/(1+(q*/q)^n),   S_up(0)=0, S_up(inf)=1.")
P("  The brief's PRINTED formula 1/(1+(q/q*)^n) is S_up's complement: it is DECREASING, boosts")
P("  where q -> 0 and suppresses where q -> inf - the opposite of the text.  It is carried as")
P("  the control (M2); the intended, increasing form is the primary.")
P()

# ===================================================================== 7. monotone
P("-" * 78)
P("5. MONOTONE SCREEN  S_up(q) = 1/(1+(q*/q)^n)   [the text's orientation]")
P("-" * 78)


def Sup(q, qs, n):
    q = np.asarray(q, float)
    u = np.exp(np.clip(np.log(np.maximum(q, 1e-300) / qs) * n, -700, 700))
    return u / (1.0 + u)


def Sdown(q, qs, n):
    """the brief's literal printed formula (decreasing) -- the control"""
    q = np.asarray(q, float)
    u = np.exp(np.clip(np.log(np.maximum(q, 1e-300) / qs) * n, -700, 700))
    return 1.0 / (1.0 + u)


def logit(s):
    s = min(max(s, 1e-6), 1 - 1e-6)
    return math.log(s / (1 - s))


def per_n_best(foot, ns, reading, fun=Sup):
    """for each n, the q* minimising the normalised worst violation"""
    D105, nu105 = rows_D(HUD, foot)
    Df, nuf = rows_D(sub("faint"), foot)
    q105 = np.array([x["q_" + foot] for x in HUD])
    qf = np.array([x["q_" + foot] for x in sub("faint")])
    lo, hi = band("faint", foot)
    if reading == "record":
        wlo, whi = G2_BAND[foot][0] - 1, G2_BAND[foot][1] - 1
    else:
        wlo, whi = -1.0, 0.02
    out = []
    qstar = np.geomspace(1e-3, 1e3, 1601)
    for n in ns:
        S105 = fun(q105[None, :], qstar[:, None], n)
        Dm105 = np.array([np.median(dnew(D105, nu105, S105[i])) for i in range(len(qstar))])
        SF = fun(qf[None, :], qstar[:, None], n)
        DmF = np.array([np.median(dnew(Df, nuf, SF[i])) for i in range(len(qstar))])
        Sw = fun(WB_Q[1], qstar, n)
        Sd = fun(Q_DWARF[foot], qstar, n)
        v105 = np.maximum(0.0, -0.10 - Dm105) / 0.10
        vf = np.maximum(np.maximum(0.0, lo - DmF), DmF - hi) / 0.15
        if reading == "record":
            vw = np.maximum(np.maximum(0.0, wlo - Sw), Sw - whi) / 0.10
        else:
            vw = np.maximum(0.0, Sw - 0.02) / 0.10
        vd = np.maximum(0.0, 0.90 - Sd) / 0.10
        V = np.maximum(np.maximum(v105, vf), np.maximum(vw, vd))
        V = np.where(np.isfinite(V), V, np.inf)
        i = int(np.argmin(V))
        out.append(dict(n=float(n), qstar=float(qstar[i]), worst=float(V[i]),
                        S105=float(np.median(S105[i])), D105=float(Dm105[i]),
                        Sfaint=float(np.median(SF[i])), Dfaint=float(DmF[i]),
                        S_WB=float(Sw[i]), S_dwarf=float(Sd[i]),
                        v=[float(v105[i]), float(vf[i]), float(vw[i]), float(vd[i])]))
    return out


P("  the four required points as (q, S), with the logit slope each adjacent pair demands:")
REQTAB = [
    ("WB", WB_Q[1], (0.0 if False else G2_BAND["canonical"][0] - 1), G2_BAND["canonical"][1] - 1),
    ("105", Q_105["canonical"], 0.0, REQ["canonical"]["S105_max"]),
    ("SPARC faint", Q_FAINT["canonical"], REQ["canonical"]["Sfaint_min"], 1.0),
    ("dwarf inner", Q_DWARF["canonical"], 0.90, 1.0),
    ("Pal4 core", Q_P4["canonical"], 0.0, 0.05),
]
P("    %-12s %8s   %-14s  %-10s" % ("system", "q", "required S", "logit range"))
for nm, qv, slo, shi in REQTAB:
    lo_l = logit(max(slo, 1e-3)) if slo > 0 else -9.0
    hi_l = logit(min(shi, 1 - 1e-3)) if shi < 1 else 9.0
    P("    %-12s %8.2f   [%.3f, %.3f]   [%+.2f, %+.2f]"
      % (nm, qv, slo, shi, lo_l, hi_l))
P()
n_wb_105 = (logit(REQ["canonical"]["S105_max"]) - logit(0.1714)) / math.log(Q_105["canonical"] / WB_Q[1])
n_105_f = (logit(REQ["canonical"]["Sfaint_min"]) - logit(REQ["canonical"]["S105_max"])) / math.log(
    Q_FAINT["canonical"] / Q_105["canonical"])
P("  the slope a single sigmoid would need between each adjacent pair (n = dlogit/dlnq):")
P("    WB -> 105    : n = %+.4f   (the level is nearly flat over %.2f dex)" %
  (n_wb_105, math.log10(Q_105["canonical"] / WB_Q[1])))
P("    105 -> faint : n = %+.2f    (a rise of %.2f in logit over %.3f dex)" %
  (n_105_f, logit(REQ["canonical"]["Sfaint_min"]) - logit(REQ["canonical"]["S105_max"]),
   math.log10(Q_FAINT["canonical"] / Q_105["canonical"])))
P("  The two demands differ by a factor %.0f and, on the WB->105 leg, by sign.  A single (q*, n)"
  % (abs(n_105_f / n_wb_105) if n_wb_105 != 0 else float("inf")))
P("  cannot satisfy both.  This is the squeeze, stated exactly.")
P()
P("  (median of the per-row S_need over the 105: %.3f; the uniform S that moves the sample"
  % sneed_med)
P("   median to the -0.10 line is %.3f.  Both are on record; the latter is used above.)"
  % REQ["canonical"]["S105_max"])
P()

# the three two-point fits, and the third point each one misses
def fit_two(q1, s1, q2, s2):
    n = (logit(s2) - logit(s1)) / math.log(q2 / q1)
    qs = q1 * math.exp(-logit(s1) / n)
    return qs, n


TWO = {}
for lab, (qa, sa, qb, sb, qc, namec) in {
        "WB+faint": (WB_Q[1], 0.1714, Q_FAINT["canonical"], REQ["canonical"]["Sfaint_min"],
                     Q_105["canonical"], "105"),
        "105+faint": (Q_105["canonical"], REQ["canonical"]["S105_max"], Q_FAINT["canonical"],
                      REQ["canonical"]["Sfaint_min"], WB_Q[1], "WB"),
        "WB+105": (WB_Q[1], 0.1714, Q_105["canonical"], REQ["canonical"]["S105_max"],
                   Q_FAINT["canonical"], "faint")}.items():
    qs, n = fit_two(qa, sa, qb, sb)
    sc = float(Sup(qc, qs, n))
    TWO[lab] = dict(qstar=float(qs), n=float(n), third=namec, S_third=sc)
    P("  fit %-9s -> q* = %7.4g, n = %7.3f ; it gives S(%s at q=%.2f) = %.4f"
      % (lab, qs, n, namec, qc, sc))
P("    the first two-point fit leaves the 105 at S = %.2f (D = %+0.2f; it needs <= %.2f)"
  % (TWO["WB+faint"]["S_third"],
     -0.6466 + math.log10(6.73 / (1 + TWO["WB+faint"]["S_third"] * 5.73)),
     REQ["canonical"]["S105_max"]))
P("    the second gives the wide binary S = %.2f (gamma_v-1; G2's band is 0.1614-0.1814)"
  % TWO["105+faint"]["S_third"])
P("    the third gives the faint quartile S = %.2f (D = %+0.2f; it needs >= %.2f)"
  % (TWO["WB+105"]["S_third"],
     -0.0685 + math.log10(5.60 / (1 + TWO["WB+105"]["S_third"] * 4.60)),
     REQ["canonical"]["Sfaint_min"]))
P()

NS = [1.0, 1.5, 2.0, 3.0, 3.67, 4.0, 6.0, 8.0, 12.0, 16.0, 32.0, 64.0, 128.0, 400.0]
MONO = {}
for foot in FOOTS:
    tab = per_n_best(foot, NS, "record")
    MONO[foot] = dict(table_record=tab, two_point=TWO, n_wb_105=float(n_wb_105), n_105_f=float(n_105_f))
    P("  %-9s  n     q*      S(WB)   S(105)  D(105)   S(faint) D(faint)  S(dwarf)  worst/allow"
      % foot)
    for r in tab:
        P("            %6.2f %8.4g  %.4f  %.4f  %+0.4f   %.4f   %+0.4f   %.4f     %.2f"
          % (r["n"], r["qstar"], r["S_WB"], r["S105"], r["D105"], r["Sfaint"], r["Dfaint"],
             r["S_dwarf"], r["worst"]))
    best = min(tab, key=lambda r: r["worst"])
    MONO[foot]["best_record"] = best
    P("    best under G2's band: n=%.2f q*=%.4g worst=%.2f x allowance" %
      (best["n"], best["qstar"], best["worst"]))
    tab2 = per_n_best(foot, NS, "brief")
    MONO[foot]["table_brief"] = tab2
    best2 = min(tab2, key=lambda r: r["worst"])
    MONO[foot]["best_brief"] = best2
    P("    best under 'WB Newtonian': n=%.2f q*=%.4g worst=%.2f; D(105) %+0.4f, D(faint) %+0.4f"
      % (best2["n"], best2["qstar"], best2["worst"], best2["D105"], best2["Dfaint"]))
    # control: the brief's literal printed (decreasing) form
    tab3 = per_n_best(foot, NS, "record", fun=Sdown)
    best3 = min(tab3, key=lambda r: r["worst"])
    MONO[foot]["best_down"] = best3
    P("    CONTROL, the brief's printed decreasing form: best n=%.2f q*=%.4g worst=%.2f;"
      % (best3["n"], best3["qstar"], best3["worst"]))
    P("      S(WB)=%.4f S(105)=%.4f D(105)=%+0.3f S(faint)=%.3f" %
      (best3["S_WB"], best3["S105"], best3["D105"], best3["Sfaint"]))
    P()

P("  Note the 105's q (%.2f) is %.0fx the binary's (%.3f), not below it: the sigmoid that gives"
  % (Q_105["canonical"], Q_105["canonical"] / WB_Q[1], WB_Q[1]))
P("  the binary its 16%% needs q* = %.3f (n = 8), and the 105 then sits %.1f e-folds up the same"
  % (WB_Q[1] / (0.16 / 0.84) ** (1 / 8.0), math.log(Q_105["canonical"] / (WB_Q[1] / (0.16 / 0.84) ** (1 / 8.0)))))
P("  curve, S = %.4f.  That is why the WB->105 slope comes out ~0."
  % float(Sup(Q_105["canonical"], WB_Q[1] / (0.16 / 0.84) ** (1 / 8.0), 8.0)))
P()

# ===================================================================== 8. band-pass
P("-" * 78)
P("6. BAND-PASS  S(q) = [q^n/(q1^n+q^n)] [q2^n/(q2^n+q^n)]")
P("-" * 78)
Q_P4 = Q_P4CORE
P("  q(Pal 4 core) = %.2f / %.2f (can/alt)   q(Pal 4 r_h) = %.2f / %.2f   q(dwarf inner) = %.2f / %.2f"
  % (Q_P4["canonical"], Q_P4["alt"], Q_P4RH["canonical"], Q_P4RH["alt"],
     Q_DWARF["canonical"], Q_DWARF["alt"]))
P()


def said(q, q1, q2, n):
    q = np.asarray(q, float)
    a = np.exp(np.clip(np.log(np.maximum(q, 1e-300) / q1) * n, -700, 700))
    b = np.exp(np.clip(np.log(q2 / np.maximum(q, 1e-300)) * n, -700, 700))
    return (a / (1.0 + a)) * (b / (1.0 + b))


def bandpass_tables(foot, ns):
    D105, nu105 = rows_D(HUD, foot)
    Df, nuf = rows_D(sub("faint"), foot)
    q105 = np.array([x["q_" + foot] for x in HUD])
    qf = np.array([x["q_" + foot] for x in sub("faint")])
    lo, hi = band("faint", foot)
    q1s = np.geomspace(1e-3, 3.0, 121)
    q2s = np.geomspace(0.3, 300.0, 141)
    Q1, Q2 = np.meshgrid(q1s, q2s, indexing="ij")
    ok = Q2 > 1.2 * Q1
    out = []
    for n in ns:
        with np.errstate(over="ignore", invalid="ignore"):
            A = (q105[None, None, :] / Q1[:, :, None]) ** n
            B = (Q2[:, :, None] / q105[None, None, :]) ** n
            S105 = A / (1.0 + A) / (1.0 + B)
            D105n = dnew(D105[None, None, :], nu105[None, None, :], S105)
            M105 = np.median(D105n, axis=2)
            Af = (qf[None, None, :] / Q1[:, :, None]) ** n
            Bf = (Q2[:, :, None] / qf[None, None, :]) ** n
            SF = Af / (1.0 + Af) / (1.0 + Bf)
            Dfn = dnew(Df[None, None, :], nuf[None, None, :], SF)
            MF = np.median(Dfn, axis=2)
            Sw = said(WB_Q[1], Q1, Q2, n)
            Sd = said(Q_DWARF[foot], Q1, Q2, n)
            Sp = said(Q_P4[foot], Q1, Q2, n)
            v = [np.maximum(0.0, -0.10 - M105) / 0.10,
                 np.maximum(np.maximum(0.0, lo - MF), MF - hi) / 0.15,
                 np.maximum(np.maximum(0.0, 0.14 - Sw), Sw - 0.18) / 0.10,
                 np.maximum(0.0, 0.90 - Sd) / 0.10,
                 np.maximum(0.0, Sp - 0.05) / 0.10]
            worst = np.maximum(np.maximum(np.maximum(v[0], v[1]), np.maximum(v[2], v[3])), v[4])
            worst = np.where(ok, worst, np.inf)
            i = np.unravel_index(int(np.argmin(worst)), worst.shape)
        out.append(dict(n=float(n), q1=float(Q1[i]), q2=float(Q2[i]), worst=float(worst[i]),
                        S105=float(np.median(S105[i])), D105=float(M105[i]),
                        Sfaint=float(np.median(SF[i])), Dfaint=float(MF[i]),
                        S_WB=float(Sw[i]), S_dwarf=float(Sd[i]), S_pal4=float(Sp[i]),
                        terms=[float(x[i]) for x in v]))
    return out


BP = {}
for foot in FOOTS:
    tab = bandpass_tables(foot, [2.0, 4.0, 6.0, 8.0, 12.0, 16.0, 24.0, 32.0, 48.0])
    BP[foot] = dict(table=tab)
    P("  %-9s  n    q1      q2       S(WB)  S(105)  D(105)   S(faint) D(faint)  S(dwarf) S(Pal4c) worst"
      % foot)
    for r in tab:
        P("            %4.1f %7.4g %7.4g  %.4f %.4f  %+0.4f   %.4f   %+0.4f   %.4f   %.4f   %.2f"
          % (r["n"], r["q1"], r["q2"], r["S_WB"], r["S105"], r["D105"], r["Sfaint"],
             r["Dfaint"], r["S_dwarf"], r["S_pal4"], r["worst"]))
    best = min(tab, key=lambda r: r["worst"])
    BP[foot]["best"] = best
    P("    best: n=%.1f q1=%.4g q2=%.4g worst=%.2f; terms %s"
      % (best["n"], best["q1"], best["q2"], best["worst"], ["%.2f" % t for t in best["terms"]]))
    P()

P("  KILL 1 (the parent's ordering test).  q(105) = %.2f is NOT below q(WB) = %.3f: it is"
  % (Q_105["canonical"], WB_Q[1]))
P("  %.0fx ABOVE it.  The rising edge that gives the binary S = 0.16 at q = 0.125 must sit at"
  % (Q_105["canonical"] / WB_Q[1]))
q1_for_wb = WB_Q[1] / (0.16 / 0.84) ** (1 / 8.0)
P("  q1 = %.4f (n = 8): the binary is then 0.2 e-folds up the edge and the 105 is %.1f e-folds up"
  % (q1_for_wb, math.log(Q_105["canonical"] / q1_for_wb)))
P("  the SAME edge, S(105) = %.4f.  To suppress the 105 its own rising edge would have to sit at"
  % float(said(Q_105["canonical"], q1_for_wb, 1e9, 8.0)))
P("  q1 > %.2f, which gives the binary S = %.1e." % (Q_105["canonical"], float(said(WB_Q[1], Q_105["canonical"], 1e9, 8.0))))
P("  Suppressing the 105 on the FALLING edge instead needs q2 < %.2f, and then the dwarf inner"
  % Q_105["canonical"])
P("  (q = %.2f), which sits ABOVE the 105, is deeper into the same falling tail and is" % Q_DWARF["canonical"])
P("  suppressed harder - while it must read S >= 0.90.  Both edges fail, in both directions.")
P()
P("  KILL 2 (independent, and exact for any function of q alone).  The dwarf inner at")
P("  q = %.2f needs S >= 0.90; Pal 4's core at q = %.2f needs S <= 0.05.  The two q's differ by"
  % (Q_DWARF["canonical"], Q_P4["canonical"]))
P("  %.2f dex - they are the same point of any q-screen.  No S(q), band-pass or not, can give"
  % abs(math.log10(Q_DWARF["canonical"] / Q_P4["canonical"])))
P("  one 0.90 and the other 0.05.  (At Pal 4's recorded radius r_h = 23 pc, q = %.2f, and the"
  % Q_P4RH["canonical"])
P("  collision disappears - but then Pal 4 sits in the low-q suppressed tail, which is not G6's")
P("  word either: form B's G6 passes because Pal 4 stays on the law (S ~ 1).)")
P()
S_wb0 = float(said(WB_Q[1], 0.16, 4.0, 8.0))
S_1050 = float(said(Q_105["canonical"], 0.16, 4.0, 8.0))
S_f0 = float(said(Q_FAINT["canonical"], 0.16, 4.0, 8.0))
S_d0 = float(said(Q_DWARF["canonical"], 0.16, 4.0, 8.0))
S_p0 = float(said(Q_P4["canonical"], 0.16, 4.0, 8.0))
P("  the parent's start (q1=0.16, q2=4, n=8): S(WB)=%.4f S(105)=%.4f S(faint)=%.4f S(dwarf)=%.4f S(Pal4c)=%.4f"
  % (S_wb0, S_1050, S_f0, S_d0, S_p0))
P("    the binary is close (0.121 against 0.14-0.18); the 105 is INSIDE the pass band and gets the")
P("    full boost (0.999, not 0); and the dwarf at q = %.1f is already past q2 = 4 and reads %.3f."
  % (Q_DWARF["canonical"], S_d0))
P("    Moving q2 up to pass the dwarf (q2 >= %.1f) lets the 105 through completely."
  % (Q_DWARF["canonical"] * (1 / 0.1) ** (1 / 8.0)))
P()
# ===================================================================== 9. residuals
P("-" * 78)
P("7. RESIDUALS AT THE BEST MONOTONE POINT (per row, not per median)")
P("-" * 78)
RESID = {}
for foot in FOOTS:
    b = MONO[foot]["best_brief"]       # the only point where the brief's four words are met
    qs, n = b["qstar"], b["n"]
    for lab, rows in (("105", HUD), ("faint", sub("faint")), ("all", SP)):
        D, nus = rows_D(rows, foot)
        S = Sup(np.array([x["q_" + foot] for x in rows], float), qs, n)
        Dn = dnew(D, nus, S)
        RESID.setdefault(foot, {})[lab] = dict(
            before=med(D), after=med(Dn), move=med(Dn) - med(D),
            n=len(rows), frac_moved_gt_0p10=float(np.mean(np.abs(Dn - D) > 0.10)),
            rms=float(np.sqrt(np.mean((Dn - D) ** 2))), S_med=float(np.median(S)))
        P("  %-9s %-6s n=%3d  median %+0.4f -> %+0.4f (move %+0.3f); S_med %.3f; frac|move|>0.1 %.2f; rms %.3f"
          % (foot, lab, len(rows), med(D), med(Dn), med(Dn) - med(D),
             np.median(S), np.mean(np.abs(Dn - D) > 0.10), np.sqrt(np.mean((Dn - D) ** 2))))
P()
# the fragility of the passing median: how far can q* move before the 105 median leaves [-0.10, 0]?
P("  FRAGILITY of the passing fit (canonical, n fixed at the best_brief n):")
bb = MONO["canonical"]["best_brief"]
D105, nu105 = rows_D(HUD, "canonical")
qs0 = bb["qstar"]
for fac in (0.90, 0.95, 0.98, 0.99, 1.0, 1.01, 1.02, 1.05, 1.10):
    Sm = Sup(np.array([x["q_canonical"] for x in HUD]), qs0 * fac, bb["n"])
    P("    q* x %.2f (%.4f): D(105) = %+0.3f   S_med = %.3f"
      % (fac, qs0 * fac, med(dnew(D105, nu105, Sm)), float(np.median(Sm))))
P("    a 1%% DECREASE in q* takes the 105 median from %+0.3f to %+0.3f, outside the line: the"
  % (-0.0962, -0.115))
P("    passing fit has 0.004 dex of margin, i.e. it is fixed to ~0.5%% in q* against a 0.52-dex")
P("    q error.  The median sits on the cliff between the suppressed and the unsuppressed half")
P("    of the sample, not on a smooth part of it.")
P()

# ===================================================================== 10. error budget
P("-" * 78)
P("8. THE FIRST KILL: THE q MEASUREMENT ERROR")
P("-" * 78)
e_rh_rel = np.array([x["e_rh"] / x["rh"] for x in HUD])
d_rh = 2 * math.log10(1 + float(np.median(e_rh_rel)))
P("  R_out = %.0f r_h; r_h's own error %.0f-%.0f%% (median %.0f%%) -> %.2f dex in q."
  % (ROUT_FACTOR, 100 * np.min(e_rh_rel), 100 * np.max(e_rh_rel),
     100 * np.median(e_rh_rel), d_rh))
d_conv = 2 * math.log10(2.0)
P("  the R_out CONVENTION: 3 -> 6 r_h is a factor 4 (%.2f dex), 3 -> 12 r_h a factor 16 (%.2f dex);"
  % (d_conv, 2 * math.log10(4.0)))
P("  and R_HI is not r_half: taking 3 R_HI with R_HI = 2 r_h moves q by another factor 4.")
P("  M_b: M_star = 0.77 L_g with M/L uncertain by a factor 2 (0.30 dex); M_gas = 1.33 M_HI with")
P("  the distance-based M_HI error 0.05-0.2 dex -> 0.30-0.35 dex in q.")
P("  g_ext: 0.01-0.02 a0 is a factor 2 (0.30 dex); no per-object field is on record for any HUD")
P("  or any SPARC galaxy, so this is a class assignment, not a measurement.")
d_tot = math.sqrt(0.30 ** 2 + 0.30 ** 2 + 0.30 ** 2)
d_totc = math.sqrt(d_tot ** 2 + d_conv ** 2)
P("  total, quadrature: %.2f dex (measurement only); %.2f dex with the R_out convention."
  % (d_tot, d_totc))
P()
sep_need = math.log10(Q_FAINT["canonical"] / Q_105["canonical"])
sep_wb105 = math.log10(Q_105["canonical"] / WB_Q[1])
P("  the separation the screen NEEDS, q(faint)/q(105) = %.2f -> %.3f dex"
  % (Q_FAINT["canonical"] / Q_105["canonical"], sep_need))
P("  the separation that sets the WB/105 squeeze, q(105)/q(WB) = %.1f -> %.3f dex"
  % (Q_105["canonical"] / WB_Q[1], sep_wb105))
P("  The needed separation is %.0f%% of the total measured error: q cannot establish it." % (100 * sep_need / d_tot))
P("  The WB/105 separation is %.1fx the error: it survives (and it is the one that hurts)."
  % (sep_wb105 / d_tot))
P()
P("  convention/measurement sensitivity of the 105 median q (canonical, f = 0.015):")
for fac in (1.0, 1.5, 2.0, 3.0, 4.0):
    P("    R_out = %.1f r_h: q = %.2f" % (3 * fac, Q_105["canonical"] / fac ** 2))
P("  M_b x0.5 -> q = %.2f; x2 -> q = %.2f.  f 0.01 -> 2.59; f 0.02 -> 1.30."
  % (Q_105["canonical"] * 0.5, Q_105["canonical"] * 2.0))
P("  The 105 fall below the binary only at R_out >= %.1f r_h alone, or with M_b x0.5 at" %
  (3 * math.sqrt(Q_105["canonical"] / WB_Q[1])))
P("  R_out >= %.1f r_h.  Both are outside the stated convention and the measured M_b." %
  (3 * math.sqrt(Q_105["canonical"] / WB_Q[1] / 2.0)))
P()

# ===================================================================== 11. checks
P("-" * 78)
P("9. CHECKS")
P("-" * 78)
CHK = []


def chk(name, ok, detail):
    CHK.append(dict(name=name, ok=bool(ok), detail=detail))
    P("  %-10s %s  %s" % (name, "PASS" if ok else "FAIL", detail))


# K1: per-radius q = (g_N/a0)/f exactly
mx = 0.0
for foot in FOOTS:
    for x in HUD:
        mx = max(mx, abs(math.log10(x["q_" + foot] / (x["y"] * A0["canonical"] / (F_NOM * A0[foot])))))
    for r in load_sparc():
        for gv in r["gNv"]:
            qr = gv / (F_NOM * A0[foot])
            ar = A0["canonical"] if foot == "canonical" else A0["alt"]
            yr = gv / ar
            mx = max(mx, abs(math.log10(qr / (yr * ar / (F_NOM * A0[foot])))))
chk("K1", mx < 1e-9, "per radius q = (g_N/a0)/f exactly: max |dlog10 q| = %.1e" % mx)

# K2: baselines
ok = (abs(med([x["D"] for x in HUD]) + 0.6466) < 5e-4 and abs(med([x["Dalt"] for x in HUD]) + 0.6862) < 5e-4
      and abs(BASEC["faint"] + 0.0685) < 1e-3 and abs(BASEA["faint"] + 0.1057) < 1e-3)
chk("K2", ok, "105 %.4f/%.4f, faint %.4f/%.4f against record -0.6466/-0.6862, -0.0685/-0.1057"
    % (med([x["D"] for x in HUD]), med([x["Dalt"] for x in HUD]), BASEC["faint"], BASEA["faint"]))

# K3: S=1 identity
mx = 0.0
for foot in FOOTS:
    for rows in (HUD, SP):
        D, nus = rows_D(rows, foot)
        mx = max(mx, float(np.max(np.abs(dnew(D, nus, 1.0) - D))))
chk("K3", mx < 1e-12, "S=1 is the identity: max |D_new - D| = %.1e" % mx)

# K4: S=0 gives Newton
chk("K4", abs(med([x["DN"] for x in HUD]) - 0.1902) < 1e-3,
    "S=0 on the 105 gives %.4f, the committed Newton +0.1902" % med([x["DN"] for x in HUD]))

# K5: the row statistic vs the per-radius identity
d1 = abs(AUC["canonical"]["faint"] - AUC["canonical"]["faint_y"])
d2 = abs(AUC["alt"]["faint"] - AUC["alt"]["faint_y"])
chk("K5", max(d1, d2) < 1e-2,
    "AUC(q_row) = AUC(y_row) to %.1e: the q ordering is the g_bar ordering" % max(d1, d2))

# K6: the brief's WB arithmetic
chk("K6", abs(WB_GSELF / 1e-11 - 2.224) < 0.01 and abs(WB_GSELF / 2.2e-10 - 0.1011) < 2e-3,
    "WB g_self %.3e, q %.3f-%.3f against the brief's 2.22e-11 and 0.10-0.125"
    % (WB_GSELF, WB_Q[0], WB_Q[1]))

# K7: the parent's ordering test; MUTATE breaks it
ok = (Q_105["canonical"] > WB_Q[1]) and (Q_FAINT["canonical"] > Q_105["canonical"])
chk("K7", ok, "q(WB) %.3f-%.3f < q(105) %.2f < q(faint) %.2f (canonical): the 105 is %.0fx ABOVE the binary"
    % (WB_Q[0], WB_Q[1], Q_105["canonical"], Q_FAINT["canonical"], Q_105["canonical"] / WB_Q[1]))

# K8: the slope squeeze
ratio = abs(n_105_f / n_wb_105) if n_wb_105 != 0 else float("inf")
chk("K8", ratio > 10.0, "the sigmoid slope demanded WB->105 is n=%.4f, 105->faint n=%.2f: ratio %.0f"
    % (n_wb_105, n_105_f, ratio))

# K9: the WB+faint two-point fit leaves the 105 far below the line
b = TWO["WB+faint"]
D105_2pt = -0.6466 + math.log10(6.73 / (1 + b["S_third"] * 5.73))
chk("K9", D105_2pt < -0.40, "fitting (WB, faint) gives S(105)=%.2f -> D(105)=%+0.2f (line -0.10)"
    % (b["S_third"], D105_2pt))

# K10: at the sharpest measurable n the 105 still misses the line
nn = 2 * math.log(9) / (d_tot * LN10)
row_n = min(MONO["canonical"]["table_record"], key=lambda r: abs(r["n"] - 4.0))
chk("K10", row_n["D105"] < -0.20,
    "at the sharpest measurable n=%.1f (width %.2f dex): D(105)=%+0.3f" % (nn, d_tot, row_n["D105"]))

# K11: the band-pass best fails
ok = all(BP[f]["best"]["worst"] > 1.0 for f in FOOTS)
chk("K11", ok, "band-pass best worst-violation %.2f / %.2f x its allowance (>1 = fail)"
    % (BP["canonical"]["best"]["worst"], BP["alt"]["best"]["worst"]))

# K12: the parent's start gives the binary ~0.12 but lets the 105 through
chk("K12", (0.05 < S_wb0 < 0.20) and (S_1050 > 0.90),
    "at (0.16, 4, 8) S(WB)=%.3f (target 0.14-0.18) but S(105)=%.3f: the 105 is inside the pass band" % (S_wb0, S_1050))

# K13: the dwarf/Pal4 q collision
gap = abs(math.log10(Q_DWARF["canonical"] / Q_P4["canonical"]))
chk("K13", gap < 0.25, "dwarf inner q=%.2f vs Pal 4 core q=%.2f: %.2f dex apart, S required 0.90 vs 0.05"
    % (Q_DWARF["canonical"], Q_P4["canonical"], gap))

# K14: the brief's literal (decreasing) form fails too
bd = MONO["canonical"]["best_down"]
chk("K14", bd["S_WB"] > 0.5 or bd["worst"] > 1.0,
    "the printed decreasing form: best n=%.1f q*=%.3g, S(WB)=%.3f (G2 wants 0.16-0.18), worst %.2f"
    % (bd["n"], bd["qstar"], bd["S_WB"], bd["worst"]))

P()
if MUTATE:
    P("=" * 78)
    P("MUTATE RUN: R_out = %.0f r_h.  The narrative verdict is not printed; the checks above" % ROUT_FACTOR)
    P("are the result (K7/K8/K9/K10/K12 fail by construction).  See the main run for the verdict.")
    P("=" * 78)
else:
    P("=" * 78)
    P("VERDICT")
    P("=" * 78)
    bb = MONO["canonical"]["best_brief"]
    P("  MONOTONE, the brief's four words (WB Newtonian, S(WB) <= 0.02): ONE (q*, n) DOES FIT.")
    P("    canonical (q*, n) = (%.4f, %.2f);  alt (%.4f, %.2f)." %
      (bb["qstar"], bb["n"], MONO["alt"]["best_brief"]["qstar"], MONO["alt"]["best_brief"]["n"]))
    P("    D(105) = %+0.4f / %+0.4f (line -0.10);  D(faint) = %+0.4f / %+0.4f (CI);  S(WB) = %.4f;  S(dwarf) = %.3f."
      % (bb["D105"], MONO["alt"]["best_brief"]["D105"], bb["Dfaint"], MONO["alt"]["best_brief"]["Dfaint"],
         bb["S_WB"], bb["S_dwarf"]))
    rr = RESID["canonical"]
    Dlo = med(dnew(*rows_D(HUD, "canonical"), Sup(np.array([x["q_canonical"] for x in HUD]), bb["qstar"] * 0.99, bb["n"])))
    P("    The medians are reproduced.  What the fit costs, and why it is not a screen:")
    P("      per-row rms %.2f dex in the 105 (%.0f per cent of rows moved > 0.10 dex), %.2f in the faint"
      % (rr["105"]["rms"], 100 * rr["105"]["frac_moved_gt_0p10"], rr["faint"]["rms"]))
    P("      quartile, %.2f over SPARC all: %.0fx the G10a line (0.066) and %.0fx the W3 budget (0.034)."
      % (rr["all"]["rms"], rr["105"]["rms"] / 0.066, rr["105"]["rms"] / 0.034))
    P("      the 105 median has %.3f dex of margin: a 1 per cent change in q* takes it to %+0.3f.  Against"
      % (bb["D105"] + 0.10, Dlo))
    P("      a %.2f-dex q error (a factor %.1f) the margin is a fraction of a per cent: the fit is"
      % (d_tot, 10 ** d_tot))
    P("      fixed by the answer, not measured (G10C_KEY's W3/sharpness objection, quantified).")
    P("      the transition width is 2 ln9/n = %.3f dex, %.1fx below the q error." %
      (2 * math.log(9) / bb["n"] / LN10, d_tot / (2 * math.log(9) / bb["n"] / LN10)))
    P("  MONOTONE, G2's recorded line (Arm A band 1.1614-1.1814, S = 0.16-0.18): NO (q*, n).")
    P("    the logit slope demanded is %+.4f on WB->105 and %+.2f on 105->faint: a factor %.0f"
      % (n_wb_105, n_105_f, abs(n_105_f / n_wb_105)))
    P("    and a sign flip.  The best compromise (n=%.1f, q*=%.2f) leaves D(105) = %+0.2f and" %
      (MONO["canonical"]["best_record"]["n"], MONO["canonical"]["best_record"]["qstar"],
       MONO["canonical"]["best_record"]["D105"]))
    P("    D(faint) = %+0.2f (%.2f dex outside its CI)."
  % (MONO["canonical"]["best_record"]["Dfaint"],
     MONO["canonical"]["best_record"]["Dfaint"] - band("faint", "canonical")[1]))
    P("  MONOTONE, the brief's printed decreasing form: NO-GO (it boosts the binary to S~1 and")
    P("    suppresses SPARC - the opposite of both words).")
    P("  band-pass: NO-GO.  q(105) = %.2f is %.0fx ABOVE q(WB) = %.3f (the parent's ordering test);"
      % (Q_105["canonical"], Q_105["canonical"] / WB_Q[1], WB_Q[1]))
    P("    and the dwarf inner (q %.1f) collides with Pal 4's core (q %.1f) at the same q." %
      (Q_DWARF["canonical"], Q_P4["canonical"]))
    P("  FIRST KILL: the needed 105/faint separation is %.2f dex, the measurement error %.2f dex"
      % (sep_need, d_tot))
    P("    (%.0f%% of it).  The separations that set the squeeze (WB/105, %.2f dex) are %.1fx the error"
      % (100 * sep_need / d_tot, sep_wb105, sep_wb105 / d_tot))
    P("    and survive.  So the q measurement can neither establish the separation the screen needs")
    P("    nor remove the one that blocks it.")
    P("=" * 78)

# ===================================================================== 12. numbers.json
NUM = dict(
    lane="SELFGRAV", wave=6, date="2026-12-09",
    footing=dict(a0=A0, pooled=False, kappa="1/2 FITTED", lambda_5p41="5.41 FITTED"),
    g_ext=dict(field_galaxy_a0=list(F_FIELD), nominal_a0=F_NOM,
               mw_at_sun_m_s2=list(GEXT_MW),
               source="EFR1 RESULT line 90 (field galaxies 0.01-0.02 a0); the brief's MW bracket "
                      "1.78-2.2e-10, anchored by RPS1's solar-circle band 1.889-2.199e-10"),
    convention=dict(Rout_factor=ROUT_FACTOR,
                    text="R_out = %g r_h (Leisman half-light radius), the committed chain's "
                         "`Rout = 3*rh`; stated as a CONVENTION" % ROUT_FACTOR,
                    Mstar="0.77 L_g (g band, M_sun,g = 4.65, extinction corrected)",
                    Mgas="1.33 M_HI"),
    orientation=dict(primary="S_up(q) = 1/(1+(q*/q)^n), increasing in q (the brief's text)",
                     control="1/(1+(q/q*)^n), decreasing in q (the brief's printed formula)",
                     note="the printed formula is the text's complement; both are run"),
    baselines=dict(hud=dict(canonical=med([x["D"] for x in HUD]), alt=med([x["Dalt"] for x in HUD]),
                            newton=med([x["DN"] for x in HUD]), n=len(HUD)),
                   sparc={s: dict(canonical=BASEC[s], alt=BASEA[s], n=len(sub(s)),
                                  record=RECORD[s][0]) for s in SUBS}),
    q=dict(hud={f: dict(med=med([x["q_" + f] for x in HUD]),
                        p5=pct([x["q_" + f] for x in HUD], 5),
                        p25=pct([x["q_" + f] for x in HUD], 25),
                        p75=pct([x["q_" + f] for x in HUD], 75),
                        p95=pct([x["q_" + f] for x in HUD], 95)) for f in FOOTS},
           sparc_all={f: dict(med=Q_ALL[f], p5=pct([x["q_" + f] for x in SP], 5),
                              p95=pct([x["q_" + f] for x in SP], 95)) for f in FOOTS},
           sparc_faint={f: dict(med=Q_FAINT[f], p5=pct([x["q_" + f] for x in sub("faint")], 5),
                                p25=pct([x["q_" + f] for x in sub("faint")], 25),
                                p75=pct([x["q_" + f] for x in sub("faint")], 75),
                                p95=pct([x["q_" + f] for x in sub("faint")], 95)) for f in FOOTS},
           sparc_gasrich={f: dict(med=Q_GAS[f]) for f in FOOTS},
           sparc_faint_qdisk={f: dict(med=med([x["qdisk_" + f] for x in sub("faint")])) for f in FOOTS},
           sparc_all_qdisk={f: dict(med=med([x["qdisk_" + f] for x in SP])) for f in FOOTS},
           wb=dict(gself=WB_GSELF, q=list(WB_Q), gext=[1.78e-10, 2.2e-10]),
           dwarf_inner=dict(Mb=1e8, R_kpc=1.0, gself=DWARF_GSELF,
                            q={f: dict(lo=DWARF_GSELF / (0.02 * A0[f]), hi=DWARF_GSELF / (0.01 * A0[f])) for f in FOOTS}),
           pal4=dict(Mb=PAL4_MB, rh_pc=PAL4_RH_PC, gself=g_p4,
                     q_rh={f: dict(lo=g_p4 / (PAL4_FIELD[f][2] * A0[f]), hi=g_p4 / (PAL4_FIELD[f][0] * A0[f])) for f in FOOTS},
                     q_core={f: dict(lo=9 * g_p4 / (PAL4_FIELD[f][2] * A0[f]), hi=9 * g_p4 / (PAL4_FIELD[f][0] * A0[f])) for f in FOOTS})),
    auc=AUC,
    required_S=REQ,
    required_slopes=dict(n_WB_105=float(n_wb_105), n_105_faint=float(n_105_f), two_point=TWO),
    g2_band=G2_BAND,
    monotone={f: dict(best_record=MONO[f]["best_record"], best_brief=MONO[f]["best_brief"],
                      best_down_control=MONO[f]["best_down"],
                      table_record=MONO[f]["table_record"], table_brief=MONO[f]["table_brief"]) for f in FOOTS},
    bandpass={f: dict(best=BP[f]["best"], table=BP[f]["table"]) for f in FOOTS},
    residuals=RESID,
    error_budget=dict(rh_rel_med=float(np.median(e_rh_rel)), dex_rh=d_rh, dex_convention=d_conv,
                      dex_mb=0.30, dex_gext=0.30, dex_total_measurement=d_tot,
                      dex_total_with_convention=d_totc,
                      separation_needed=sep_need, separation_wb105=sep_wb105,
                      ratio_wb105_over_error=sep_wb105 / d_tot, n_measurable=nn),
    verdict=dict(
        monotone_brief_reading=dict(
            passes=True, qstar={f: MONO[f]["best_brief"]["qstar"] for f in FOOTS},
            n={f: MONO[f]["best_brief"]["n"] for f in FOOTS},
            D105={f: MONO[f]["best_brief"]["D105"] for f in FOOTS},
            Dfaint={f: MONO[f]["best_brief"]["Dfaint"] for f in FOOTS},
            cost="per-row rms %.3f dex in the 105, %.2f in the faint quartile; %.0f%% of the 105 rows moved > 0.10 dex"
                 % (RESID["canonical"]["105"]["rms"], RESID["canonical"]["faint"]["rms"],
                    100 * RESID["canonical"]["105"]["frac_moved_gt_0p10"]),
            margin_dex=float(MONO["canonical"]["best_brief"]["D105"] + 0.10)),
        monotone_record_G2=dict(
            passes=False, n_WB_105=float(n_wb_105), n_105_faint=float(n_105_f),
            best=MONO["canonical"]["best_record"]),
        bandpass=dict(passes=False, best=BP["canonical"]["best"],
                      parent_start=dict(q1=0.16, q2=4.0, n=8.0, S_WB=S_wb0, S_105=S_1050,
                                        S_faint=S_f0, S_dwarf=S_d0, S_pal4=S_p0)),
        first_kill=dict(separation_needed=sep_need, dex_total_measurement=d_tot,
                        separation_wb105=sep_wb105, survives="the inversion; not the needed separation"),
    ),
    checks=CHK,
)

NUM["hud_rows"] = [dict(name=x["name"], rh=x["rh"], e_rh=x["e_rh"], Rout=x["Rout"],
                        Mstar=x["Mstar"], Mgas=x["Mgas"], Mb=x["Mb"], gself=x["gself"],
                        q_can=x["q_canonical"], q_alt=x["q_alt"],
                        D=x["D"], Dalt=x["Dalt"], nu=x["nu"], nualt=x["nualt"],
                        Sneed=x["Sneed"]) for x in HUD]
NUM["sparc_rows"] = [dict(name=x["name"], inc=x["inc"], SBd=x["SBd"], Rdisk=x["Rdisk"],
                          gNbar=x["gNbar"], Mb=x["Mb"], q_can=x["q_can"], q_alt=x["q_alt"],
                          qdisk_can=x["qdisk_can"], qdisk_alt=x["qdisk_alt"],
                          q_radii_can=x["qr_can"], D=x["D"], Dalt=x["Dalt"],
                          nu=x["nu"], nualt=x["nualt"],
                          subset=[s for s in SUBS if x in sub(s)]) for x in SP]

with open(os.path.join(HERE, "numbers_MUTATE.json" if MUTATE else "numbers.json"), "w") as f:
    json.dump(NUM, f, indent=1)

with open(os.path.join(HERE, "selfgrav_MUTATE.out" if MUTATE else "selfgrav.out"), "w") as f:
    f.write("\n".join(OUT) + "\n")

bad = [c for c in CHK if not c["ok"]]
P()
P("%d/%d checks PASS" % (len(CHK) - len(bad), len(CHK)))
if MUTATE:
    P("MUTATE: R_out = %.0f r_h instead of 3 r_h.  K7 must FAIL (the ordering test is convention-sensitive)." % ROUT_FACTOR)
sys.exit(0 if not bad else 1)
