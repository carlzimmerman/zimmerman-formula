"""
HISTKEY / hist_probe.py -- coverage and baseline probe (not the verdict run).

Checks, before any key is fitted:
  P1  the 105-HUD baseline reproduces -0.6466 / -0.6862
  P2  the SPARC subset medians reproduce the record (-0.003 / +0.017 / -0.068 / +0.017)
  P3  the faint quartile is n = 17 by SBd <= 25th percentile of SBd over the 153
  P4  the committed SPARC 2M++ density is reproduced from the cube (max |diff|)
  P5  HUD 2M++ coverage and colour coverage
  P6  which brief proxies exist for both samples at all

Run: python3 -B hist_probe.py
"""
import os, sys, math
import numpy as np

import histdata as K

P = print

# ---------------------------------------------------------------- rows exactly as G10C_KEY
HIW = K.load_hiw1()
HUD = []
for r in K.load_huds():
    t = HIW[r["name"]]
    dn, db = t["DN"], t["DB"]
    nu_c = 10 ** (dn - db)
    y_c = 1.0 / ((nu_c - 0.5) ** 2 - 0.25)
    nu_a = float(K.nu(y_c * K.A0["canonical"] / K.A0["alt"]))
    HUD.append(dict(name=r["name"], D=db, Dalt=dn - math.log10(nu_a), nu=nu_c, nualt=nu_a,
                    gr0=r["gr0"], egr=r["egr"], ra=r["ra"], dec=r["dec"], dist=r["dist"],
                    Mstar=r["Mstar"], Mgas=r["Mgas"], rh=r["rh"]))

SP = []
for r in K.load_sparc():
    d, s, nu_c, y = K.sparc_row_pred(r, K.A0["canonical"])
    da, s2, nu_a, y2 = K.sparc_row_pred(r, K.A0["alt"])
    Ms, Mg = 0.5 * r["L36"] * 1e9, 1.33 * r["MHI"] * 1e9
    SP.append(dict(name=r["name"], D=d, Dalt=da, nu=nu_c, nualt=nu_a, inc=r["inc"],
                   SBd=r["SBd"], fgas=Mg / (Ms + Mg),
                   gas=math.log10(max(r["MHI"], 1e-6) / max(0.5 * r["L36"], 1e-6)),
                   RHI=r["RHI"], Reff=r["Reff"], L36=r["L36"], MHI=r["MHI"]))

SBQ = float(np.percentile([x["SBd"] for x in SP], 25))
SBM = float(np.median([x["SBd"] for x in SP]))
FAINT = [x for x in SP if x["inc"] >= 60 and x["SBd"] <= SBQ]

P("=" * 100)
P("HISTKEY probe: baselines, coverage, and which history proxies exist on the record")
P("=" * 100)

P("\nP1  HUD 105 (n=%d): canonical %+0.4f  alt %+0.4f   [record -0.6466 / -0.6862]"
  % (len(HUD), np.median([x["D"] for x in HUD]), np.median([x["Dalt"] for x in HUD])))

P("P2  SPARC all (n=%d) can %+0.4f alt %+0.4f | i60 %+0.4f | faint(quartile) %+0.4f | gas-rich %+0.4f"
  % (len(SP), np.median([x["D"] for x in SP]), np.median([x["Dalt"] for x in SP]),
     np.median([x["D"] for x in SP if x["inc"] >= 60]),
     np.median([x["D"] for x in FAINT]),
     np.median([x["D"] for x in SP if x["inc"] >= 60 and x["gas"] > 0])))
P("P3  SBd quartile threshold %.3f mag/arcsec2 (median %.3f); faint quartile n=%d"
  % (SBQ, SBM, len(FAINT)))
P("    faint names: " + ", ".join(x["name"] for x in FAINT))

# ---------------------------------------------------------------- P4 env reproduction
ENV = K.load_sparc_env()
P("\nP4  committed SPARC 2M++ match: %d rows" % len(ENV))
diffs = []
for x in SP:
    e = ENV.get(x["name"])
    if e is None:
        continue
    od = K.delta_2mpp(e["ra"], e["dec"], e["D"])
    if od is None:
        continue
    diffs.append(abs(od - e["onepd"]))
P("    recomputed 1+delta vs committed: n=%d  max|diff|=%.2e  (lg 2M++ grid is 4 Mpc/h smooth)"
  % (len(diffs), max(diffs) if diffs else float("nan")))
nf_env = sum(1 for x in FAINT if x["name"] in ENV)
P("    faint quartile with committed environment: %d/%d" % (nf_env, len(FAINT)))

# ---------------------------------------------------------------- P5 HUD env + colour coverage
nb = 0
for h in HUD:
    od = K.delta_2mpp(h["ra"], h["dec"], h["dist"])
    h["onepd"] = od
    if od is not None:
        nb += 1
P("\nP5  HUD 2M++ coverage: %d/%d (RA/Dec/Dist from Leisman Table 1; D 28-120 Mpc)"
  % (nb, len(HUD)))
gq = np.percentile([h["gr0"] for h in HUD], [5, 25, 50, 75, 95])
P("    HUD dereddened g-r (5/25/50/75/95): %.2f %.2f %.2f %.2f %.2f  (n=%d)"
  % (*gq, len(HUD)))

RC3 = K.load_rc3()
P("    RC3 entries: %d" % len(RC3))
# SPARC name match
def match(nm):
    return K._rc3_key(nm) in RC3
n_all = sum(1 for x in SP if match(x["name"]))
n_faint = sum(1 for x in FAINT if match(x["name"]))
P("    SPARC RC3 B-VT coverage: %d/%d all, %d/%d faint" % (n_all, len(SP), n_faint, len(FAINT)))

# ---------------------------------------------------------------- P6 proxy inventory
P("\nP6  brief proxy inventory on the register's data")
inv = [
    ("specific SFR", "absent both", "no SFR column in Leisman Table 1, SPARC Table 1, or any committed ALFALFA/SPARC table"),
    ("stellar age/colour", "one side only (g-r, 105); SPARC has RC3 B-VT (different band)",
     "Leisman g-r + Ag/Ar; SPARC Table 1 has no optical colour"),
    ("t_dep = M_gas/SFR", "absent both", "needs SFR; not on record for either sample"),
    ("HI asymmetry / concentration", "absent both", "no resolved-HI morphology table; HRC1 has 15 resolved curves only"),
    ("HI extent", "SPARC only (RHI, RHI/Reff)", "Leisman Table 1 has no HI radius; A100 Haynes also none"),
    ("environment / local density", "both (2M++)", "twompp_density.npy + sparc_cosmicweb_match.csv"),
    ("companion / merger indicator", "absent both", "no HI-asymmetry or close-pair catalogue on record"),
    ("gas fraction at accretion", "absent both", "no measured proxy; requires an accretion-history model"),
]
for a, b, c in inv:
    P("    %-28s %-55s %s" % (a, b, c))

# ---------------------------------------------------------------- P7 AUC preview: environment
def auc(a, b):
    """P(a > b) with ties 0.5, plus folded value"""
    a, b = np.asarray(a, float), np.asarray(b, float)
    gt = sum((x > y) for x in a for y in b)
    eq = sum((x == y) for x in a for y in b)
    u = (gt + 0.5 * eq) / (len(a) * len(b))
    return u, max(u, 1 - u)

eh = np.log10([h["onepd"] for h in HUD if h.get("onepd") is not None])
ef = np.log10([ENV[x["name"]]["onepd"] for x in FAINT if x["name"] in ENV])
P("\nP7  environment preview: HUD n=%d median log10(1+d)=%+.3f | faint n=%d median %+.3f"
  % (len(eh), np.median(eh), len(ef), np.median(ef)))
P("    AUC 105>faint = %.3f  (folded %.3f)  contrast %.3f dex"
  % (*auc(eh, ef), np.median(eh) - np.median(ef)))

P("\nDONE (probe only; no verdict computed here)")
