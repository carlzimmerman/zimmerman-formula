#!/usr/bin/env python3
"""GLC3 outskirts table and KA4 (FROZEN_CRITERIA.md sections 2, 5): the record's gas beyond R500 against the measured outskirts model
(M1, NOT ADOPTED) by mass; variant anchors (P24, CL) computed here and written to glc3_anchors.json for the graders.
    python3 -I glc3_outskirts.py      -> glc3_outskirts.out / glc3_anchors.json
kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed."""
import os, sys, json, math, importlib.util
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP)
sys.path.insert(0, HERE); import glc3_gas as GG
from colossus.cosmology import cosmology
from colossus.halo import mass_defs, concentration
from scipy.optimize import brentq
from astropy.io import fits
LOG = []; CHK = {}
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def check(n, ok, t): CHK[n] = bool(ok); P(f"{n} {'PASS' if ok else 'FAIL'}: {t}")
spec = importlib.util.spec_from_file_location("ocs1_formb", os.path.join(UP, "OCS1_independent_outer_cluster_shear", "ocs1_formb.py"))
F = importlib.util.module_from_spec(spec); spec.loader.exec_module(F); NS = F.NS; MSUN, MPC = NS["MSUN"], NS["MPC"]
ORIG = NS["_gc2_ext"]; FB = 1 / (1 + NS["NAT_RRAT"])
cosmology.setCosmology("planck18")
P("GLC3 outskirts table; kappa = 1/2 and X FITTED; cold dark energy, never a particle; not theory closed; model NOT ADOPTED")
# ------------------------------------------------------------------ variant anchors
def m200_x200(M500, z=0.05):
    """M200c, R200c / R500c and c200c for an NFW halo of M500c with Dutton & Maccio (2014) c200c (colossus "dutton14")."""
    h = cosmology.getCurrent().h; M200 = 1.4 * M500 * h
    for _ in range(40):
        c2 = concentration.concentration(M200, "200c", z, model="dutton14")
        Mn, R5, c5 = mass_defs.changeMassDefinition(M200, c2, z, "200c", "500c"); M200 *= (M500 * h) / Mn
    c2 = concentration.concentration(M200, "200c", z, model="dutton14")
    return M200 / h, ((M200 / h) / M500 * 500 / 200) ** (1 / 3), c2
f500 = lambda M: 2.23e-7 * M ** 0.39
f200 = lambda M: 2.09e-6 * M ** 0.33
A0 = GG.anchors("primary"); P24 = []
for lM in (A0[0], A0[3]):
    M5 = 10 ** lM; M2, x2, c2 = m200_x200(M5); G = f200(M2) * M2 / (f500(M5) * M5); P24.append((G, x2))
    P(f"P24 at log M500 {lM:.3f}: M200 {M2:.3e} (c200c DM14 {c2:.2f}), x200 {x2:.3f}, f500 {f500(M5):.4f}, f200 {f200(M2):.4f}, G200 {G:.3f}")
# CL: group slope such that gas(<3 R200c) = 0.9 f_b M_NFW(<3 R200c) at the K26 anchor (G200 primary)
K = GG.K26; M5g = 10 ** K["lM500"]; M2g = 10 ** K["lM200"]; c2g = concentration.concentration(M2g * cosmology.getCurrent().h, "200c", 0.05, model="dutton14")
mu = lambda y: math.log1p(y) - y / (1 + y); MN3 = M2g * mu(3 * c2g) / mu(c2g); x3 = 3 * K["x200"]; Mg5 = K["f500"] * M5g
def gas3(s): k = GG.k_of(K["G200"], K["x200"], s); p = 3 - s; return Mg5 * (1 + k * (x3 ** p - 1) / p)
s_cl = brentq(lambda s: gas3(s) - 0.9 * FB * MN3, 1.2, 2.9)
P(f"CL: group anchor c200c {c2g:.2f}, M_NFW(<3 R200c) {MN3:.3e}, target gas {0.9 * FB * MN3:.3e}; slope s_cl {s_cl:.3f} (primary 2.28)")
ANCH = {n: GG.anchors(n, P24=P24, s_cl=s_cl) for n in ("primary", "UP", "DN", "CL", "P24")}
for n, a in ANCH.items(): P(f"  anchors {n:8s}: group (logM {a[0]:.3f}, k {a[1]:.4f}, s {a[2]:.3f}); cluster (logM {a[3]:.3f}, k {a[4]:.4f}, s {a[5]:.4f})")
json.dump(dict(anchors=ANCH, P24=P24, s_cl=s_cl), open(os.path.join(HERE, "glc3_anchors.json"), "w"), indent=1)
# ------------------------------------------------------------------ helpers on the installed model
GG.install(NS, dict(mode="off"))
def R500_of(M500, z):
    H0 = NS["NAT_h"] * 100e3 / MPC; Ez2 = NS["NAT_OM"] * (1 + z) ** 3 + 1 - NS["NAT_OM"]; rhoc = 3 * H0 * H0 * Ez2 / (8 * math.pi * 6.674e-11)
    return (M500 * MSUN / (500 * rhoc * 4 / 3 * math.pi)) ** (1 / 3) / MPC
def run(cfg, Mg, R5, z, fs=0.0):
    GG.set_cfg(NS, cfg); NS["FSTAR_INJ"] = fs; Mb, Mbt = NS["_gc2_ext"](Mg, R5, z, Mg * MSUN * (1 + fs) * 3.0)
    rta = NS["r_ta_com"](Mbt) / (1 + z); return Mb, Mbt, rta / MPC
def G_at(Mb, R5, Mg, x): return float(np.interp(x * R5 * MPC, NS["RM"], Mb)) / (Mg * MSUN)
# ------------------------------------------------------------------ KA1 part (identity, mode off) on ESH1's clusters
CL = json.load(open(os.path.join(UP, "ESH1_erass1_independent_shear_outer", "esh1_clusters.json")))["clusters"]; dmax = 0.0; LMS = []
for c in CL:
    if c["flag"] != "assoc" or c["MGAS500"] <= 0: continue
    z = c["cat_z"]; q = F.qd(z, 0.672); mg = c["MGAS500"] * 1e11 * 10 ** 0.005 * q ** 2.5; R5 = c["R500_kpc"] / 1e3 * q
    NS["FSTAR_INJ"] = 0.034; GG.set_cfg(NS, dict(mode="off")); b = NS["_gc2_ext"](mg, R5, z, mg * MSUN * 1.034 * 3.0)
    ns2 = dict(NS); ns2["_gc2_ext"] = ORIG; a = ORIG(mg, R5, z, mg * MSUN * 1.034 * 3.0)
    dmax = max(dmax, float(np.max(np.abs(a[0] - b[0]))), abs(a[1] - b[1]))
    GG.set_cfg(NS, dict(mode="M1", anch=ANCH["primary"])); NS["GLC3_STAT"].clear(); run(dict(mode="M1", anch=ANCH["primary"]), mg, R5, z, 0.034)
    lm = NS["GLC3_STAT"][-1][0]; Mb0, Mt0, rt0 = run(dict(mode="off"), mg, R5, z, 0.034); Mb1, Mt1, rt1 = run(dict(mode="M1", anch=ANCH["primary"]), mg, R5, z, 0.034)
    LMS.append(dict(name=c["name"], lM500=lm, f500=mg / 10 ** lm, G15_rec=G_at(Mb0, R5, mg, 1.5) / 1.034, G15_M1=None, Mbt_ratio=Mt1 / Mt0, rta_ratio=rt1 / rt0))
check("KA1-ext", dmax == 0.0, f"mode off vs the record's _gc2_ext on {len(LMS)} ESH1 clusters, max |d| {dmax:.1e}")
P(f"ESH1 clusters (record frame, h 0.672): median log M500 {np.median([r['lM500'] for r in LMS]):.3f} (16-84 {np.percentile([r['lM500'] for r in LMS], 16):.3f}-{np.percentile([r['lM500'] for r in LMS], 84):.3f}); "
  f"M1 / record M_b,tot median {np.median([r['Mbt_ratio'] for r in LMS]):.3f}, r_ta ratio {np.median([r['rta_ratio'] for r in LMS]):.3f}")
# ------------------------------------------------------------------ KA4: anchors reproduced by the installed code
z0 = 0.05; ka4 = []
for n, lM, Gq, xa in (("K26 group G200", GG.K26["lM500"], GG.K26["G200"], GG.K26["x200"]), ("X-COP G(1.5)", GG.XCOP_LM, GG.XCOP_G15, 1.5),
                      ("P24 group G200", GG.K26["lM500"], P24[0][0], P24[0][1]), ("P24 cluster G200", GG.XCOP_LM, P24[1][0], P24[1][1])):
    an = ANCH["P24"] if n.startswith("P24") else ANCH["primary"]; M5 = 10 ** lM; R5 = R500_of(M5, z0); Mg = 0.1 * M5
    Mb, _, _ = run(dict(mode="M1", anch=an), Mg, R5, z0, 0.0); g = G_at(Mb, R5, Mg, xa); ka4.append(abs(g - Gq))
    P(f"  KA4 {n}: model {g:.6f} vs source {Gq:.6f}")
check("KA4", max(ka4) <= 1e-3, f"model reproduces the anchors, max |d| {max(ka4):.1e} (A1 line 1e-3: read on the RG grid)")
XC = []
for c in sorted(os.listdir(os.path.join(REPO, "real_research", "data", "xcop"))):
    p = os.path.join(REPO, "real_research", "data", "xcop", c, f"{c}_fgas_profile.fits")
    if not os.path.exists(p): continue
    d = fits.open(p)[1].data; x = d["RADIUS"]
    if x.max() < 1.5: continue
    XC.append(dict(name=c, G15=float(np.interp(1.5, x, d["MGAS"]) / np.interp(1.0, x, d["MGAS"])), M500=float(np.interp(1.0, x, d["M_NFW"]))))
gmed = float(np.median([c["G15"] for c in XC])); grms = float(np.std([c["G15"] for c in XC]))
P(f"  X-COP: {len(XC)} clusters, median G(1.5) {gmed:.4f} (frozen 1.547), scatter {grms:.3f}, median M500 {np.median([c['M500'] for c in XC]):.3e}")
M5k = 10 ** GG.K26["lM500"]; M2k = 10 ** GG.K26["lM200"]
P(f"  reported: P24 at K26's medians f500 {f500(M5k):.4f} (K26 {GG.K26['f500']}), f200 {f200(M2k):.4f} (K26 {GG.K26['f200']})")
Mg = GG.K26["f500"] * M5k; R5 = R500_of(M5k, z0); Mb, _, _ = run(dict(mode="M1", anch=ANCH["primary"]), Mg, R5, z0, 0.0)
share = G_at(Mb, R5, Mg, 3 * GG.K26["x200"]) * Mg / 0.9 / (FB * MN3)
P(f"  reported: primary model at the group anchor, (gas + 10 % stars) / (f_b M_NFW) inside 3 R200c = {share:.3f} (H25: ~1 by 2-3 virial radii)")
Mb, _, _ = run(dict(mode="off"), Mg, R5, z0, 0.0); P(f"  reported: the record's own G(1.5) {G_at(Mb, R5, Mg, 1.5):.4f} vs X-COP {gmed:.4f}; record G200 at x {GG.K26['x200']:.3f}: {G_at(Mb, R5, Mg, GG.K26['x200']):.4f} vs K26 {GG.K26['G200']:.3f}")
# ------------------------------------------------------------------ outskirts table
P("\nOUTSKIRTS TABLE (z 0.2, f* 0.034, gas fraction at R500 from P24's f500 relation; G = M_gas(< x R500) / M_gas500; r_ta self-consistent per model)")
P(f"{'log M500':>8s} {'f500':>6s} | {'x':>5s}: {'record G':>9s} {'M1 G':>7s} {'P24 G':>7s} {'CL G':>7s} | record misses (M1, P24, CL) as % of the model gas")
TAB = []
for lM in (13.0, 13.4, 13.8, 14.2, 14.5, 14.75, 15.0):
    M5 = 10 ** lM; z = 0.2; R5 = R500_of(M5, z); Mg = min(f500(M5), 0.14) * M5; o = {}
    for n, cfg in (("rec", dict(mode="off")), ("M1", dict(mode="M1", anch=ANCH["primary"])), ("P24", dict(mode="M1", anch=ANCH["P24"])), ("CL", dict(mode="M1", anch=ANCH["CL"]))):
        Mb, Mbt, rta = run(cfg, Mg, R5, z, 0.0); o[n] = dict(Mb=Mb, xta=rta / R5)
    for x in (1.5, 2.0, 3.0, 4.5, "ta"):
        g = {n: G_at(o[n]["Mb"], R5, Mg, (o[n]["xta"] if x == "ta" else x)) for n in o}
        row = dict(lM500=lM, f500=Mg / M5, x=(x if x != "ta" else "r_ta"), xta={n: o[n]["xta"] for n in o}, G=g, miss={n: 1 - g["rec"] / g[n] for n in ("M1", "P24", "CL")}); TAB.append(row)
        xs = f"{x:5.1f}" if x != "ta" else "r_ta "
        P(f"{lM:8.2f} {Mg / M5:6.3f} | {xs}: {g['rec']:9.3f} {g['M1']:7.3f} {g['P24']:7.3f} {g['CL']:7.3f} | {100 * row['miss']['M1']:+6.1f} {100 * row['miss']['P24']:+6.1f} {100 * row['miss']['CL']:+6.1f}"
          + (f"   (x_ta rec {o['rec']['xta']:.2f}, M1 {o['M1']['xta']:.2f}, P24 {o['P24']['xta']:.2f}, CL {o['CL']['xta']:.2f})" if x == "ta" else ""))
json.dump(dict(checks=CHK, table=TAB, esh1=LMS, xcop=XC, P24=P24, s_cl=s_cl, anchors=ANCH, share_group_3R200=share), open(os.path.join(HERE, "glc3_outskirts.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "glc3_outskirts.out"), "w").write("\n".join(LOG) + "\n")
