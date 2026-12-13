#!/usr/bin/env python3
"""SNL1: the stellar mass scale form B alone needs on the nearby SNELLS lenses, against SLACS (FROZEN_CRITERIA.md, 667aefb752).

Carl's decision (2026-12-13). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED;
footings never pooled. No network. Reads snl1_inputs.csv and SLX1's committed Auger+2009 table.
Run (from the repository root):  python3 closure_2026_12_13/SNL1_snells_nearby_lenses/snl1.py            -> snl1.out, snl1.json
                                  ... snl1.py --twin a|b|c|d                                              -> snl1_twin_<x>.out/.json
Method copied from closure_2026_12_11/SLX1_strong_lens_fdm/slx1.py lines 26-27 (nu_B) and 80-92 (stars, cyl, boost, yE);
the Sersic index is a parameter only for variant V3 (n = 4 gives slx1.py's expressions exactly).
"""
import os, sys, json, math, hashlib, csv
import numpy as np
from scipy.special import gammainc
from scipy.optimize import brentq

TWIN = None
if "--twin" in sys.argv:
    TWIN = sys.argv[sys.argv.index("--twin") + 1].lower()
    assert TWIN in ("a", "b", "c", "d")
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA_REL = "real_research/data/slacs_auger2009_lenses.tsv"
SHA = "d78d7627d6bbcc0789bde334ca607f760b40b5b7f8a1d04720eae8206f2d7b6d"
trap = getattr(np, "trapezoid", None) or np.trapz

G = 6.67430e-11; c = 2.99792458e8; Msun = 1.98847e30; kpc = 3.0856775814913673e19; Mpc = 1e3 * kpc
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
FOOTS = ("canonical", "alt")
SLX1_K0D = {("canonical", "Chabrier"): 0.537, ("alt", "Chabrier"): 0.559, ("canonical", "Salpeter"): 0.857, ("alt", "Salpeter"): 0.884}
SAL = 1.55          # Salpeter / Kroupa (S15 Sect. 4)
SYS_MEAN = 0.10     # S15 Table 3 systematic on the SNELLS mean alpha
SYS_LENS = 0.15     # C18b per-lens systematic on alpha
EY_FRAC = 0.12 / 1.47
CVD = {"SNL-0": 1.27, "SNL-1": 1.46, "SNL-2": 1.40}   # V6, S15 CvD12 J-band Upsilon_ref
out = []
def P(s=""): out.append(s); print(s)

# ---------------------------------------------------------------- law (slx1.py 26-27)
def nu_B(y):
    y = np.maximum(np.asarray(y, float), 1e-300); return 0.5 + np.sqrt(0.25 + 1.0 / y)
def nu_one(y): return np.ones_like(np.asarray(y, float))
KERN = {"B": nu_B, "one": nu_one}

# ---------------------------------------------------------------- stars (slx1.py 80-92, n a parameter)
_SC = {}
def sersic(SN):
    if SN not in _SC:
        BN = 2 * SN - 1 / 3 + 4 / (405 * SN) + 46 / (25515 * SN ** 2); PP = 1 - 0.6097 / SN + 0.05463 / SN ** 2
        M2D = lambda x: float(gammainc(2 * SN, BN * max(float(x), 1e-12) ** (1 / SN)))
        M3D = lambda x: gammainc(SN * (3 - PP), BN * np.maximum(x, 1e-12) ** (1 / SN))
        _SC[SN] = (M2D, M3D)
    return _SC[SN]
def cyl(rr, M, R):
    dM = np.gradient(M, rr)
    w = np.where(rr <= R, 1.0, 1.0 - np.sqrt(np.clip(1.0 - (R / np.maximum(rr, 1e-30)) ** 2, 0, 1)))
    return float(trap(dM * w, rr))
def boost(Ms_kg, Re_kpc, a0, R_m, kern, rmax_kpc=3000.0, n=6000, SN=4.0):
    M2D, M3D = sersic(SN)
    Re = Re_kpc * kpc; rr = np.geomspace(1e-5 * Re, rmax_kpc * kpc, n)
    Mb = Ms_kg * M3D(rr / Re); gN = G * Mb / rr ** 2
    ph = cyl(rr, KERN[kern](gN / a0) * Mb - Mb, R_m)
    return 1.0 + ph / (Ms_kg * M2D(R_m / Re))
def yE(Ms_kg, Re_kpc, R_m, a0, SN=4.0):
    return G * Ms_kg * float(sersic(SN)[1](np.array([R_m / (Re_kpc * kpc)]))[0]) / R_m ** 2 / a0

# ---------------------------------------------------------------- cosmology
def cosmo(OM, OL, h):
    H0 = 100 * h * 1e3 / Mpc
    zg = np.linspace(0, 4, 4001); Ez = 1 / np.sqrt(OM * (1 + zg) ** 3 + OL)
    Ig = np.concatenate([[0], np.cumsum(0.5 * (Ez[1:] + Ez[:-1]) * np.diff(zg))])
    DC = lambda z: c / H0 * float(np.interp(z, zg, Ig))
    return (lambda z: DC(z) / (1 + z)), (lambda z1, z2: (DC(z2) - DC(z1)) / (1 + z2))
DA_A, DA12_A = cosmo(0.3, 0.7, 0.7)          # Auger (SLACS)
DA_W, DA12_W = cosmo(0.272, 0.728, 0.704)    # WMAP7 (SNELLS papers)
ARC = 1 / 206264.806

# ---------------------------------------------------------------- SNELLS inputs
def F(v):
    try: return float(v.strip())
    except Exception: return float("nan")
ROWS = []
for r in csv.DictReader(open(os.path.join(HERE, "snl1_inputs.csv"), encoding="utf-8")):
    d = dict(set=r["set"], lens=r["lens"], zl=F(r["z_lens"]), zs=F(r["z_src"]), thE=F(r["theta_E_arcsec"]),
             Rap_as=F(r["R_ap_arcsec"]), Re_as=F(r["Re_arcsec"]), Map=F(r["M_ap_1e10Msun"]), eMap=F(r["e_M_ap_1e10Msun"]),
             Lap=F(r["L_ap_1e10Lsun"]), eLap=F(r["e_L_ap_1e10Lsun"]), Y=F(r["Yref"]), eY=F(r["e_Yref"]),
             MDM=F(r["M_DM_1e10Msun"]), aA=F(r["alpha_auth"]), eaA=F(r["e_alpha_auth"]), REpub=F(r["R_E_kpc_pub"]),
             src=r["source"].split(" (")[0].split(" Table")[0].split(" Sect")[0])
    d["eY_filled"] = not np.isfinite(d["eY"])
    if d["eY_filled"]: d["eY"] = d["Y"] * EY_FRAC
    da = DA_W(d["zl"]); d["Rap_kpc"] = d["Rap_as"] * ARC * da / kpc; d["Re_kpc"] = d["Re_as"] * ARC * da / kpc
    d["key"] = d["set"] + ":" + d["lens"]
    ROWS.append(d)
BY = {d["key"]: d for d in ROWS}
PRIM = [d["key"] for d in ROWS if d["set"] == "primary"]
V1SET = ["primary:SNL-0", "V1_S15:SNL-1", "V1_S15:SNL-2", "primary:J0403"]

# ---------------------------------------------------------------- SLACS inputs (as slx1.py 33-66)
path = os.path.join(ROOT, DATA_REL)
sha = hashlib.sha256(open(path, "rb").read()).hexdigest()
lines = [l.rstrip("\n") for l in open(path, encoding="latin-1")]
hi = [i for i, l in enumerate(lines) if l.startswith("recno")][0]
hdr = lines[hi].split("\t"); col = {k: i for i, k in enumerate(hdr)}
raw = [l.split("\t") for l in lines[hi + 3:] if l.strip() and not l.startswith("#")]
L = [dict(name=r[col["SDSS"]].strip(), zl=F(r[col["zlens"]]), zs=F(r[col["zsrc"]]), RE=F(r[col["RE"]]), lME=F(r[col["Mass"]]),
          Fc=F(r[col["Fc"]]), Fs=F(r[col["Fs"]]), lMc=F(r[col["logMc"]]), lMs=F(r[col["logMs"]]),
          ReV=F(r[col["Re(V)"]]), ReI=F(r[col["Re(I)"]])) for r in raw]
S = [d for d in L if all(np.isfinite([d["zl"], d["zs"], d["RE"], d["lME"], d["Fc"], d["Fs"], d["lMc"], d["lMs"]]))
     and (np.isfinite(d["ReV"]) or np.isfinite(d["ReI"]))]
for d in S:
    for b, o in (("V", "I"), ("I", "V")):
        a = d["Re" + b] if np.isfinite(d["Re" + b]) else d["Re" + o]
        d["Re_" + b] = a * ARC * DA_A(d["zl"]) / kpc
NS = len(S)
rng = np.random.default_rng(20261211)
BOOT = rng.integers(0, NS, size=(4000, NS))
R_A = float(np.median([10 ** (d["lMs"] - d["lMc"]) for d in S]))

# ---------------------------------------------------------------- SLACS scale
_slc = {}
def slacs_scale(foot, band="V", rmax=3000.0, npts=6000):
    k = (foot, band, rmax)
    if k in _slc: return _slc[k]
    a0 = A0[foot]; al = []
    for d in S:
        Mc = 10 ** d["lMc"] * Msun; R = d["RE"] * kpc
        f = lambda a: d["Fc"] * a * boost(a * Mc, d["Re_" + band], a0, R, "B", rmax, npts) - 1.0
        al.append(brentq(f, 0.05, 5.0, xtol=1e-10, rtol=1e-12) if f(0.05) * f(5.0) < 0 else float("nan"))
    al = np.array(al); ok = np.isfinite(al)
    med = float(np.median(al[ok])); bs = np.median(al[BOOT], axis=1)
    res = dict(alpha_S=med, e_S=float(np.std(bs)), n_root=int(ok.sum()), p16=float(np.percentile(al[ok], 16)),
               p84=float(np.percentile(al[ok], 84)))
    _slc[k] = res
    return res

# ---------------------------------------------------------------- SNELLS per lens
def lens_calc(d, a0, kern="B", SN=4.0, re_x=1.0, rmax=3000.0, npts=6000, Y=None, Map_x=1.0, Y_x=1.0):
    Yv = (d["Y"] if Y is None else Y) * Y_x; eYrel = d["eY"] / d["Y"]
    Map = d["Map"] * Map_x; Lap = d["Lap"]
    Re = d["Re_kpc"] * re_x; R = d["Rap_kpc"] * kpc; M2D = sersic(SN)[0]
    m2 = M2D(d["Rap_kpc"] / Re)
    def solve(Mapv, Mref):
        Mtot = Mref / m2
        f = lambda a: a * Mref * boost(a * Mtot * 1e10 * Msun, Re, a0, R, kern, rmax, npts, SN) - Mapv
        return brentq(f, 0.05, 5.0, xtol=1e-13, rtol=1e-14) if f(0.05) * f(5.0) < 0 else float("nan")
    Mref = Yv * Lap; aB = solve(Map, Mref); h = 1e-3
    dM = (solve(Map * (1 + h), Mref) - solve(Map * (1 - h), Mref)) / (2 * h)     # d alpha / d ln M_ap
    dR = (solve(Map, Mref * (1 + h)) - solve(Map, Mref * (1 - h))) / (2 * h)     # d alpha / d ln L = d alpha / d ln Y
    rM, rL, rY = d["eMap"] / d["Map"], d["eLap"] / Lap, eYrel
    eaB = math.sqrt((dM * rM) ** 2 + (dR * rL) ** 2 + (dR * rY) ** 2)
    a0v = Map / Mref; ea0 = a0v * math.sqrt(rM ** 2 + rL ** 2 + rY ** 2)
    arep = (Map - d["MDM"]) / Mref; erel = math.sqrt(rM ** 2 + rL ** 2 + rY ** 2)
    Mtot = Mref / m2
    Bb = boost(aB * Mtot * 1e10 * Msun, Re, a0, R, kern, rmax, npts, SN) if np.isfinite(aB) else float("nan")
    zs = {}
    for nm, s in (("Kroupa", 1.0), ("Salpeter", SAL)):
        Mp = s * Mref * boost(s * Mtot * 1e10 * Msun, Re, a0, R, kern, rmax, npts, SN)
        zs[nm] = dict(Mpred_over_Map=Mp / Map, z=(Mp / Map - 1) / erel)
    yref = yE(Mtot * 1e10 * Msun, Re, R, a0, SN)
    return dict(alpha_B=aB, e_alpha_B=eaB, alpha_0=a0v, e_alpha_0=ea0, alpha_rep=arep, alpha_auth=d["aA"], e_alpha_auth=d["eaA"],
                B_at_alpha_B=Bb, added_frac=1 - 1 / Bb, gN_over_a0_ref=yref, zfix=zs, Mref=Mref, Mtot_ref=Mtot, M2D_ap=m2)

def zword(z):
    return "OVER-PREDICTS" if z > 1 else ("UNDER-PREDICTS" if z < -1 else "FORM B MATCHES SNELLS M(<R)")
def lens_word(aS, eS, aB, eaB):
    ei = math.sqrt(eaB ** 2 + eS ** 2 + (SYS_LENS * aB) ** 2); D = aS - aB
    if D > 3 * ei: w = "BELOW THE SLACS SCALE"
    elif -D > 3 * ei: w = "ABOVE THE SLACS SCALE"
    elif abs(D) <= ei: w = "WITHIN THE SLACS SCALE"
    else: w = "NOT SEPARATED"
    return w, ei
def foot_word(D, sig):
    if abs(D) <= sig: return "ONE SCALE FITS BOTH SAMPLES"
    if D > 3 * sig: return "SCALES DIFFER (SLACS needs the heavier scale)"
    if D < -3 * sig: return "SCALES DIFFER (SNELLS needs the heavier scale)"
    return "NOT SEPARATED"

# ---------------------------------------------------------------- checks K0a-K0e
K = {}; K0 = {}
k0a = {}
for d in ROWS:
    Scr = c ** 2 * DA_W(d["zs"]) / (4 * math.pi * G * DA_W(d["zl"]) * DA12_W(d["zl"], d["zs"]))
    RE = d["thE"] * ARC * DA_W(d["zl"])
    ME = Scr * math.pi * RE ** 2 / Msun / 1e10
    checked = d["set"] == "V1_S15" or d["lens"] in ("SNL-0", "J0403")
    rat = ME / d["Map"]
    k0a[d["key"]] = dict(M_Ein=ME, ratio=rat, checked=checked, R_E_kpc=RE / kpc, R_E_kpc_pub=d["REpub"],
                         passed=(abs(rat - 1) <= 0.05) if checked else None)
k0b = {}
for d in ROWS:
    arep = (d["Map"] - d["MDM"]) / (d["Y"] * d["Lap"])
    k0b[d["key"]] = dict(alpha_rep=arep, alpha_auth=d["aA"], e=d["eaA"], passed=abs(arep - d["aA"]) <= d["eaA"])
row_ok = {k: (k0a[k]["passed"] is not False) and k0b[k]["passed"] for k in BY}
K["K0a"] = all(v["passed"] for v in k0a.values() if v["checked"])
K["K0b"] = all(v["passed"] for v in k0b.values())
k0c = {}
for d in ROWS:
    r = lens_calc(d, A0["canonical"], kern="one")
    k0c[d["key"]] = abs(r["alpha_B"] - r["alpha_0"])
K["K0c"] = max(k0c.values()) <= 1e-6
k0d = {}
for f in FOOTS:
    for imf in ("Chabrier", "Salpeter"):
        Fk, lk = ("Fc", "lMc") if imf == "Chabrier" else ("Fs", "lMs")
        v = float(np.median([d[Fk] * boost(10 ** d[lk] * Msun, d["Re_V"], A0[f], d["RE"] * kpc, "B") for d in S]))
        k0d[f"{f}_{imf}"] = (round(v, 4), SLX1_K0D[(f, imf)])
K["K0d"] = all(abs(a - b) <= 0.002 for a, b in k0d.values())
vv = []
M2D4, M3D4 = sersic(4.0)
for x in (0.3, 0.6, 1.0, 2.0):
    rr = np.geomspace(1e-5 * 5 * kpc, 3000 * kpc, 6000); vv.append(cyl(rr, M3D4(rr / (5 * kpc)), x * 5 * kpc) / M2D4(x))
K["K0e"] = bool(np.all(np.abs(np.array(vv) - 1) < 0.03))
K = {k: bool(v) for k, v in K.items()}

# ---------------------------------------------------------------- one full evaluation
def evaluate(keys, foot, sn_cfg=None, slacs_cfg=None, Yover=None, a0x=1.0, Yx=1.0, Mx=1.0, aS_override=None, conv=1.0):
    sn_cfg = sn_cfg or {}; slacs_cfg = slacs_cfg or {}
    sl = slacs_scale(foot, **slacs_cfg)
    aS, eS = sl["alpha_S"] * conv, sl["e_S"] * conv
    lens = {}
    for k in keys:
        d = BY[k]; Y = Yover.get(d["lens"]) if Yover else None
        lens[k] = lens_calc(d, A0[foot] * a0x, Y=Y, Y_x=Yx, Map_x=Mx, **sn_cfg)
    use = [k for k in keys if row_ok[k] and np.isfinite(lens[k]["alpha_B"])]
    a = np.array([lens[k]["alpha_B"] for k in use]); e = np.array([lens[k]["e_alpha_B"] for k in use])
    w = 1 / e ** 2; mean = float(np.sum(w * a) / np.sum(w)); emean = float(1 / math.sqrt(np.sum(w)))
    if aS_override is not None: aS = aS_override(mean, emean, eS)
    sig = math.sqrt(emean ** 2 + eS ** 2 + SYS_MEAN ** 2); D = aS - mean
    reasons = []
    if len(use) < 3: reasons.append(f"only {len(use)} rows pass K0a-K0b")
    bad = [k for k in ("K0c", "K0d", "K0e") if not K[k]]
    if bad: reasons.append("check failed: " + ",".join(bad))
    wd = ("NOT EVALUABLE (" + "; ".join(reasons) + ")") if reasons else foot_word(D, sig)
    for k in keys:
        r = lens[k]
        r["lens_word"], r["e_i"] = lens_word(aS, eS, r["alpha_B"], r["e_alpha_B"])
        r["word_Kroupa"] = zword(r["zfix"]["Kroupa"]["z"]); r["word_Salpeter"] = zword(r["zfix"]["Salpeter"]["z"])
    return dict(foot=foot, alpha_S=aS, e_S=eS, slacs=sl, conv=conv, rows=list(keys), used=use, mean_alpha_B=mean, e_mean=emean,
                unweighted_mean=float(np.mean(a)), sigma_tot=sig, D=D, D_over_sigma=D / sig, word=wd, lens=lens)

VARIANTS = [
    ("primary", dict(keys=PRIM)),
    ("V1_S15_masses", dict(keys=V1SET)),
    ("V2_drop_J0403", dict(keys=[k for k in PRIM if not k.endswith("J0403")])),
    ("V3_sersic_n3", dict(keys=PRIM, sn_cfg=dict(SN=3.0))),
    ("V3_sersic_n6", dict(keys=PRIM, sn_cfg=dict(SN=6.0))),
    ("V4_Re_x0.7", dict(keys=PRIM, sn_cfg=dict(re_x=0.7))),
    ("V4_Re_x1.4", dict(keys=PRIM, sn_cfg=dict(re_x=1.4))),
    ("V5_los_20Mpc", dict(keys=PRIM, sn_cfg=dict(rmax=20000.0, npts=8000), slacs_cfg=dict(rmax=20000.0, npts=8000))),
    ("V6_CvD12_Yref", dict(keys=V1SET, Yover=CVD)),
    ("V7_via_Salpeter", dict(keys=PRIM, conv=SAL / R_A)),
    ("V8_SLACS_I_band", dict(keys=PRIM, slacs_cfg=dict(band="I"))),
]

# ---------------------------------------------------------------- twins
def twins(prim):
    T = {}
    for f in FOOTS:
        p = prim[f]
        ta = evaluate(PRIM, f, a0x=100.0); tb = evaluate(PRIM, f, Yx=0.5); tc = evaluate(PRIM, f, Mx=0.5)
        rb_all = {k: evaluate(PRIM + ["V1_S15:SNL-1", "V1_S15:SNL-2"], f, Yx=0.5)["lens"][k]["alpha_B"] / lens_calc(BY[k], A0[f])["alpha_B"]
                  for k in PRIM + ["V1_S15:SNL-1", "V1_S15:SNL-2"]}
        rep_ratio = {k: ((BY[k]["Map"] - BY[k]["MDM"]) / (0.5 * BY[k]["Y"] * BY[k]["Lap"])) / k0b[k]["alpha_rep"] for k in BY}
        td_hi = evaluate(PRIM, f, aS_override=lambda m, e, eS: m + 5 * math.sqrt(e ** 2 + eS ** 2 + SYS_MEAN ** 2))
        td_eq = evaluate(PRIM, f, aS_override=lambda m, e, eS: m)
        T[f] = dict(
            a=dict(run=ta, ratio=ta["mean_alpha_B"] / p["mean_alpha_B"], bites=ta["mean_alpha_B"] <= 0.5 * p["mean_alpha_B"]),
            b=dict(run=tb, alpha_B_ratio=rb_all, alpha_rep_ratio=rep_ratio,
                   bites=all(v >= 1.8 for v in rb_all.values()) and all(abs(v - 2) <= 0.02 for v in rep_ratio.values())),
            c=dict(run=tc, ratio=tc["mean_alpha_B"] / p["mean_alpha_B"], bites=tc["mean_alpha_B"] <= 0.6 * p["mean_alpha_B"]),
            d=dict(run_plus5=td_hi, run_equal=td_eq, word_plus5=td_hi["word"], word_equal=td_eq["word"],
                   bites=td_hi["word"].startswith("SCALES DIFFER") and td_eq["word"] == "ONE SCALE FITS BOTH SAMPLES"))
    return T

def strip(o):
    if isinstance(o, dict): return {str(k): strip(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)): return [strip(v) for v in o]
    if isinstance(o, (bool, np.bool_)): return bool(o)
    if isinstance(o, (float, np.floating)): return None if not np.isfinite(o) else float(f"{float(o):.8g}")
    if isinstance(o, (int, np.integer)): return int(o)
    return o

def lens_table(run):
    P(f"  {'row':22} {'alpha_0':>13} {'alpha_B':>13} {'auth':>11} {'rep':>6} {'added':>6} {'gN/a0':>6} {'B':>6} "
      f"{'z_Kr':>6} {'z_Sal':>6}  per-lens word | fixed Kroupa | fixed Salpeter")
    for k in run["rows"]:
        r = run["lens"][k]
        P(f"  {k:22} {r['alpha_0']:6.3f}+-{r['e_alpha_0']:.3f} {r['alpha_B']:6.3f}+-{r['e_alpha_B']:.3f} "
          f"{r['alpha_auth']:5.2f}+-{r['e_alpha_auth']:.2f} {r['alpha_rep']:6.3f} {100*r['added_frac']:5.1f}% {r['gN_over_a0_ref']:6.1f} "
          f"{r['B_at_alpha_B']:6.3f} {r['zfix']['Kroupa']['z']:+6.2f} {r['zfix']['Salpeter']['z']:+6.2f}  {r['lens_word']} | "
          f"{r['word_Kroupa']} | {r['word_Salpeter']}")

def foot_line(run):
    return (f"alpha_S {run['alpha_S']:.4f} +- {run['e_S']:.4f} (SLACS N={run['slacs']['n_root']}) | SNELLS mean alpha_B "
            f"{run['mean_alpha_B']:.4f} +- {run['e_mean']:.4f} (unweighted {run['unweighted_mean']:.4f}, n={len(run['used'])}) | "
            f"D {run['D']:+.4f} | sigma_tot {run['sigma_tot']:.4f} | D/sigma {run['D_over_sigma']:+.2f} | {run['word']}")

# ---------------------------------------------------------------- main
P("SNL1 " + (f"TWIN {TWIN}" if TWIN else "primary") + f" run. SLACS data {DATA_REL} sha256 " + ("MATCHES" if sha == SHA else "DIFFERS"))
if sha != SHA: sys.exit(2)
P("Carl's decision (2026-12-13). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
P(f"SLACS sample N = {NS} (criteria expect 70); r_A = median 10^(logMs-logMc) = {R_A:.4f}")
P("\n=== CHECKS ===")
for k, v in k0a.items():
    P(f"K0a {k:22} Sigma_cr pi R_E^2 = {v['M_Ein']:.3f}e10 vs M_ap {BY[k]['Map']}e10 ratio {v['ratio']:.4f} "
      f"(R_E {v['R_E_kpc']:.3f} kpc, published {v['R_E_kpc_pub']}) {'PASS' if v['passed'] else ('FAIL' if v['checked'] else 'reported, not checked')}")
for k, v in k0b.items():
    P(f"K0b {k:22} alpha_rep {v['alpha_rep']:.4f} vs alpha_auth {v['alpha_auth']} +- {v['e']} {'PASS' if v['passed'] else 'FAIL'}")
P(f"K0c Newton (nu = 1): max |alpha_B - alpha_0| = {max(k0c.values()):.2e} {'PASS' if K['K0c'] else 'FAIL'}")
P("K0d SLX1 reproduction (median F x B at alpha = 1, V): " + "; ".join(f"{k} {a:.4f} vs {b}" for k, (a, b) in k0d.items())
  + f" {'PASS' if K['K0d'] else 'FAIL'}")
P("K0e projection: projected/exact at R/R_e 0.3,0.6,1,2 = " + ", ".join(f"{v:.4f}" for v in vv) + f" {'PASS' if K['K0e'] else 'FAIL'}")
P(f"checks {K}")
P("rows used (pass K0a-K0b): " + ", ".join(k for k in BY if row_ok[k]) + ("" if all(row_ok.values()) else
  " | EXCLUDED: " + ", ".join(k for k in BY if not row_ok[k])))

PRIMRUN = {f: evaluate(PRIM, f) for f in FOOTS}
TW = twins(PRIMRUN)

if TWIN is None:
    RES = {}
    for name, cfg in VARIANTS:
        RES[name] = {}
        for f in FOOTS:
            run = PRIMRUN[f] if name == "primary" else evaluate(foot=f, **cfg)
            RES[name][f] = run
    P("\n=== TWINS (bite tests; a twin that does not bite voids the primary word of that footing) ===")
    void = {}
    for f in FOOTS:
        t = TW[f]
        P(f"{f}: twin_a mean ratio {t['a']['ratio']:.3f} (<= 0.5) {'BITES' if t['a']['bites'] else 'DOES NOT BITE'} | "
          f"twin_b min alpha_B ratio {min(t['b']['alpha_B_ratio'].values()):.3f} (>= 1.8), alpha_rep ratio "
          f"{min(t['b']['alpha_rep_ratio'].values()):.4f}-{max(t['b']['alpha_rep_ratio'].values()):.4f} {'BITES' if t['b']['bites'] else 'DOES NOT BITE'} | "
          f"twin_c mean ratio {t['c']['ratio']:.3f} (<= 0.6) {'BITES' if t['c']['bites'] else 'DOES NOT BITE'} | "
          f"twin_d +5 sigma -> {t['d']['word_plus5']}; equal -> {t['d']['word_equal']} {'BITES' if t['d']['bites'] else 'DOES NOT BITE'}")
        void[f] = [x for x in "abcd" if not t[x]["bites"]]
    P("\n=== PRIMARY (per footing) ===")
    for f in FOOTS:
        run = RES["primary"][f]
        if void[f]: run["word"] = f"VOID (twin {','.join(void[f])} did not bite; computed word was {run['word']})"
        P(f"[{f}] a0 = {A0[f]:.5g}  " + foot_line(run))
        lens_table(run)
        P(f"  SLACS alpha_S,i 16-84: {run['slacs']['p16']:.3f}-{run['slacs']['p84']:.3f}")
    P("\n=== VARIANTS (each its own word; primary stands) ===")
    for name, _ in VARIANTS[1:]:
        for f in FOOTS:
            P(f"{name:18} [{f:9}] " + foot_line(RES[name][f]))
            P("     per lens: " + "; ".join(f"{k.split(':')[1]} {RES[name][f]['lens'][k]['alpha_B']:.3f} {RES[name][f]['lens'][k]['lens_word']}"
                                         for k in RES[name][f]["rows"]))
    res = dict(lane="SNL1", criteria="667aefb752", sha256_slacs=sha, N_slacs=NS, r_A=R_A, a0=A0, checks=K,
               K0a=k0a, K0b=k0b, K0c=k0c, K0d={k: list(v) for k, v in k0d.items()}, K0e=vv, rows_used=row_ok,
               results=RES, twins={f: {x: dict(bites=TW[f][x]["bites"]) for x in "abcd"} for f in FOOTS},
               note="Carl's decision (2026-12-13). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED; footings never pooled.")
    stem = "snl1"
else:
    P(f"\n=== TWIN {TWIN} (SNELLS side changed; SLACS held at the primary value) ===")
    res = dict(lane="SNL1", twin_name=TWIN, criteria="667aefb752", checks=K, primary={f: dict(mean_alpha_B=PRIMRUN[f]["mean_alpha_B"],
               word=PRIMRUN[f]["word"], lens={k: PRIMRUN[f]["lens"][k]["alpha_B"] for k in PRIM}) for f in FOOTS}, twin={})
    for f in FOOTS:
        t = TW[f][TWIN]
        if TWIN in "abc":
            P(f"[{f}] twin " + foot_line(t["run"])); lens_table(t["run"])
            P(f"[{f}] primary mean alpha_B {PRIMRUN[f]['mean_alpha_B']:.4f}")
        if TWIN in "ac":
            P(f"[{f}] mean ratio twin/primary {t['ratio']:.4f} (bite line <= {0.5 if TWIN == 'a' else 0.6}) -> {'BITES' if t['bites'] else 'DOES NOT BITE'}")
        if TWIN == "b":
            for k, v in t["alpha_B_ratio"].items():
                P(f"[{f}] {k:22} alpha_B ratio {v:.4f} (>= 1.8) | alpha_rep ratio {t['alpha_rep_ratio'][k]:.4f} (2 within 1%)")
            P(f"[{f}] -> {'BITES' if t['bites'] else 'DOES NOT BITE'}")
        if TWIN == "d":
            P(f"[{f}] alpha_S -> mean + 5 sigma_tot: " + foot_line(t["run_plus5"]))
            P(f"[{f}] alpha_S -> mean:              " + foot_line(t["run_equal"]))
            P(f"[{f}] -> {'BITES' if t['bites'] else 'DOES NOT BITE'}")
        res["twin"][f] = t
    stem = f"snl1_twin_{TWIN}"
json.dump(strip(res), open(os.path.join(HERE, stem + ".json"), "w"), indent=1, sort_keys=True)
open(os.path.join(HERE, stem + ".out"), "w").write("\n".join(out) + "\n")
