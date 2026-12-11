#!/usr/bin/env python3
"""SLX1: form B's dark fraction inside the Einstein radius of SLACS lenses (criteria FROZEN_CRITERIA.md, 454be97b04).

Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Footings never pooled. No network. Reads the committed Auger+2009 table; writes slx1[_MUTATE].json and prints a report.
Run: python3 slx1.py            (MUTATE=1 for nu_B -> 2 nu_B)
"""
import os, sys, json, math, hashlib
import numpy as np
from scipy.special import gammainc

MUTATE = os.environ.get("MUTATE", "0") == "1"
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
DATA_REL = "real_research/data/slacs_auger2009_lenses.tsv"
SHA = "d78d7627d6bbcc0789bde334ca607f760b40b5b7f8a1d04720eae8206f2d7b6d"
trap = getattr(np, "trapezoid", None) or np.trapz

G = 6.67430e-11; c = 2.99792458e8; Msun = 1.98847e30; kpc = 3.0856775814913673e19; Mpc = 1e3 * kpc
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
A0_H53 = {"canonical": 9.36e-11, "alt": 1.13e-10}
FOOTS = ("canonical", "alt"); IMFS = ("Chabrier", "Salpeter"); BANDS = ("V", "I")
out = []
def P(s=""): out.append(s); print(s)

def nu_B(y):
    y = np.maximum(np.asarray(y, float), 1e-300); return 0.5 + np.sqrt(0.25 + 1.0 / y)
def nu_RAR(y):
    y = np.maximum(np.asarray(y, float), 1e-12); return 1.0 / (1.0 - np.exp(-np.sqrt(y)))
def nu_one(y): return np.ones_like(np.asarray(y, float))
KERN = {"B": (lambda y: 2 * nu_B(y)) if MUTATE else nu_B, "RAR": nu_RAR, "one": nu_one}

# ---------------------------------------------------------------- data
path = os.path.join(ROOT, DATA_REL)
sha = hashlib.sha256(open(path, "rb").read()).hexdigest()
P(f"SLX1 {'MUTATE (nu_B -> 2 nu_B)' if MUTATE else 'main'} run. Data {DATA_REL} sha256 {'MATCHES' if sha == SHA else 'DIFFERS: ' + sha}")
if sha != SHA: sys.exit(2)
lines = [l.rstrip("\n") for l in open(path, encoding="latin-1")]
hi = [i for i, l in enumerate(lines) if l.startswith("recno")][0]
hdr = lines[hi].split("\t"); col = {k: i for i, k in enumerate(hdr)}
raw = [l.split("\t") for l in lines[hi + 3:] if l.strip() and not l.startswith("#")]
def F(v):
    try: return float(v.strip())
    except Exception: return float("nan")
L = [dict(name=r[col["SDSS"]].strip(), zl=F(r[col["zlens"]]), zs=F(r[col["zsrc"]]), RE=F(r[col["RE"]]), lME=F(r[col["Mass"]]),
          Fc=F(r[col["Fc"]]), eFc=F(r[col["e_Fc"]]), Fs=F(r[col["Fs"]]), eFs=F(r[col["e_Fs"]]),
          lMc=F(r[col["logMc"]]), elMc=F(r[col["e_logMc"]]), lMs=F(r[col["logMs"]]), elMs=F(r[col["e_logMs"]]),
          ReV=F(r[col["Re(V)"]]), ReI=F(r[col["Re(I)"]])) for r in raw]

# Auger's cosmology
OM, OL, hA = 0.3, 0.7, 0.7; H0A = 100 * hA * 1e3 / Mpc
zg = np.linspace(0, 4, 4001); Ez = 1 / np.sqrt(OM * (1 + zg) ** 3 + OL)
Ig = np.concatenate([[0], np.cumsum(0.5 * (Ez[1:] + Ez[:-1]) * np.diff(zg))])
DC = lambda z: c / H0A * float(np.interp(z, zg, Ig)); DA = lambda z: DC(z) / (1 + z)
DA12 = lambda z1, z2: (DC(z2) - DC(z1)) / (1 + z2)
ARC = 1 / 206264.806

S = [d for d in L if all(np.isfinite([d["zl"], d["zs"], d["RE"], d["lME"], d["Fc"], d["Fs"], d["lMc"], d["lMs"]]))
     and (np.isfinite(d["ReV"]) or np.isfinite(d["ReI"]))]
for d in S:
    for b, o in (("V", "I"), ("I", "V")):
        a = d["Re" + b] if np.isfinite(d["Re" + b]) else d["Re" + o]
        d["Re_" + b] = a * ARC * DA(d["zl"]) / kpc
    d["eFc"] = d["eFc"] if np.isfinite(d["eFc"]) else float("nan"); d["eFs"] = d["eFs"] if np.isfinite(d["eFs"]) else float("nan")
N = len(S)
P(f"rows {len(L)}; sample N = {N} (criteria expect 70)")

# ---------------------------------------------------------------- K0a geometry
off = []
for d in S:
    Scr = c ** 2 * DA(d["zs"]) / (4 * math.pi * G * DA(d["zl"]) * DA12(d["zl"], d["zs"]))
    d["ME"] = Scr * math.pi * (d["RE"] * kpc) ** 2 / Msun
    off.append(math.log10(d["ME"]) - d["lME"])
off = np.array(off)
K = {}
K["K0a"] = bool(abs(np.median(off)) < 0.01 and off.std() < 0.01)
P(f"K0a geometry: M_E recomputed vs table: median {np.median(off):+.4f} dex, scatter {off.std():.4f} dex -> {'PASS' if K['K0a'] else 'FAIL'}")

# ---------------------------------------------------------------- stars
SN = 4.0; BN = 2 * SN - 1 / 3 + 4 / (405 * SN) + 46 / (25515 * SN ** 2); PP = 1 - 0.6097 / SN + 0.05463 / SN ** 2
M2D = lambda x: float(gammainc(2 * SN, BN * max(float(x), 1e-12) ** (1 / SN)))
M3D = lambda x: gammainc(SN * (3 - PP), BN * np.maximum(x, 1e-12) ** (1 / SN))
def cyl(rr, M, R):
    dM = np.gradient(M, rr)
    w = np.where(rr <= R, 1.0, 1.0 - np.sqrt(np.clip(1.0 - (R / np.maximum(rr, 1e-30)) ** 2, 0, 1)))
    return float(trap(dM * w, rr))
def boost(Ms_kg, Re_kpc, a0, R_m, kern, rmax_kpc=3000.0, n=6000, gas=1.0):
    Re = Re_kpc * kpc; rr = np.geomspace(1e-5 * Re, rmax_kpc * kpc, n)
    Mb = gas * Ms_kg * M3D(rr / Re); gN = G * Mb / rr ** 2
    ph = cyl(rr, KERN[kern](gN / a0) * Mb - Mb, R_m)
    return 1.0 + ph / (gas * Ms_kg * M2D(R_m / Re))
def yE(Ms_kg, Re_kpc, R_m, a0): return G * Ms_kg * float(M3D(np.array([R_m / (Re_kpc * kpc)]))[0]) / R_m ** 2 / a0

vv = []
for x in (0.3, 0.6, 1.0, 2.0):
    rr = np.geomspace(1e-5 * 5 * kpc, 3000 * kpc, 6000); vv.append(cyl(rr, M3D(rr / (5 * kpc)), x * 5 * kpc) / M2D(x))
K["K0c"] = bool(np.all(np.abs(np.array(vv) - 1) < 0.03))
P("K0c projection: projected/exact at R/R_e 0.3,0.6,1,2 = " + ", ".join(f"{v:.4f}" for v in vv) + f" -> {'PASS' if K['K0c'] else 'FAIL'}")

def lensM(d, imf): return 10 ** (d["lMc"] if imf == "Chabrier" else d["lMs"]) * Msun
def Fk(imf): return ("Fc", "eFc") if imf == "Chabrier" else ("Fs", "eFs")

# K0b Newton
mx = max(abs(boost(lensM(d, "Salpeter"), d["Re_V"], A0["canonical"], d["RE"] * kpc, "one") - 1) for d in S)
K["K0b"] = bool(mx < 1e-9)
P(f"K0b Newtonian control (nu = 1): max |B - 1| = {mx:.2e} -> f_pred = 0 -> {'PASS' if K['K0b'] else 'FAIL'}")

# K0d h53 code control (nu_RAR, h53 a0, Salpeter kappa_bar = F_s B)
h53 = {("canonical", "V"): 0.825, ("canonical", "I"): 0.794, ("alt", "V"): 0.854, ("alt", "I"): 0.812}
dev = {}
for (f, b), v in h53.items():
    kb = np.median([d["Fs"] * boost(lensM(d, "Salpeter"), d["Re_" + b], A0_H53[f], d["RE"] * kpc, "RAR") for d in S])
    dev[f"{f}_{b}"] = (round(float(kb), 4), v)
K["K0d"] = bool(all(abs(a - b) < 0.005 for a, b in dev.values()))
P(f"K0d h53 control (nu_RAR, h53 a0): " + "; ".join(f"{k} {a:.4f} vs {b}" for k, (a, b) in dev.items()) + f" -> {'PASS' if K['K0d'] else 'FAIL'}")

# ---------------------------------------------------------------- main grade
rng = np.random.default_rng(20261211)
BOOT = rng.integers(0, N, size=(4000, N))
def word(z):
    mz = float(np.median(z)); bs = np.median(z[BOOT], axis=1); lo, hi_ = np.percentile(bs, [2.5, 97.5])
    if mz > 1 and lo > 0: w = "OVER-PREDICTS"
    elif mz < -1 and hi_ < 0: w = "UNDER-PREDICTS"
    elif abs(mz) <= 1: w = "FORM B MATCHES SLACS M(<R_E)"
    else: w = "NOT DECIDED"
    return w, mz, float(lo), float(hi_)
pc = lambda a, q: float(np.percentile(a, q))
RES = {}
for foot in FOOTS:
    a0 = A0[foot]
    for imf in IMFS:
        fk, ek = Fk(imf); cell = {}
        for b in BANDS:
            Bv = np.array([boost(lensM(d, imf), d["Re_" + b], a0, d["RE"] * kpc, "B") for d in S])
            Fv = np.array([d[fk] for d in S]); eF = np.array([d[ek] for d in S])
            ok = np.isfinite(eF) & (eF > 0)
            fpred = 1 - 1 / Bv; fobs = 1 - Fv; z = (fpred - fobs) / np.where(ok, eF, np.nan)
            zz = z[ok] if ok.all() else z  # all expected finite
            w, mz, lo, hi_ = word(np.nan_to_num(z, nan=0.0)) if ok.all() else word(z[ok])
            y = np.array([yE(lensM(d, imf), d["Re_" + b], d["RE"] * kpc, a0) for d in S])
            f3 = 1 - 1 / KERN["B"](y)
            mod_frac = np.array([lensM(d, imf) * M2D(d["RE"] / d["Re_" + b]) / Msun / d["ME"] for d in S])  # model M*_2D/M_E
            cell[b] = dict(word=w, median_z=mz, boot95=[lo, hi_], z16=pc(z, 16), z84=pc(z, 84), n_err_ok=int(ok.sum()),
                           f_pred_med=float(np.median(fpred)), f_pred_16=pc(fpred, 16), f_pred_84=pc(fpred, 84),
                           f_obs_med=float(np.median(fobs)), f_obs_16=pc(fobs, 16), f_obs_84=pc(fobs, 84),
                           df_med=float(np.median(fpred - fobs)), Mpred_over_ME_med=float(np.median(Fv * Bv)),
                           Mpred_over_ME_16=pc(Fv * Bv, 16), Mpred_over_ME_84=pc(Fv * Bv, 84),
                           B_med=float(np.median(Bv)), y_RE_med=float(np.median(y)),
                           B1_f3D_med=float(np.median(f3)), B2_model_Mratio_med=float(np.median(mod_frac * Bv)),
                           frac_within_2sig=float(np.mean(np.abs(z) <= 2)), median_eF=float(np.median(eF)),
                           per_lens=[dict(name=d["name"], B=round(float(Bv[i]), 4), f_pred=round(float(fpred[i]), 4),
                                          f_obs=round(float(fobs[i]), 3), eF=float(eF[i]), z=round(float(z[i]), 3))
                                     for i, d in enumerate(S)])
        wv, wi = cell["V"]["word"], cell["I"]["word"]
        cell["word"] = wv + ("" if wv == wi else " (BAND-SENSITIVE: I gives " + wi + ")")
        RES[f"{foot}_{imf}"] = cell

P("\n=== GRADE (primary band V; I beside) ===")
for k, cell in RES.items():
    for b in BANDS:
        c_ = cell[b]
        P(f"{k:20} {b}: f_pred {100*c_['f_pred_med']:5.1f}% ({100*c_['f_pred_16']:.1f}-{100*c_['f_pred_84']:.1f}) | f_obs {100*c_['f_obs_med']:5.1f}% "
          f"({100*c_['f_obs_16']:.1f}-{100*c_['f_obs_84']:.1f}) | df {100*c_['df_med']:+5.1f} pts | M_pred/M_E {c_['Mpred_over_ME_med']:.3f} "
          f"({c_['Mpred_over_ME_16']:.3f}-{c_['Mpred_over_ME_84']:.3f}) | z med {c_['median_z']:+.2f} [{c_['boot95'][0]:+.2f},{c_['boot95'][1]:+.2f}] "
          f"16-84 {c_['z16']:+.2f}/{c_['z84']:+.2f} | B {c_['B_med']:.3f} y(R_E) {c_['y_RE_med']:.1f} | 3-D f {100*c_['B1_f3D_med']:.1f}% "
          f"| model M ratio {c_['B2_model_Mratio_med']:.3f} | {c_['word']}")
    P(f"   WORD {k}: {cell['word']}")

# ---------------------------------------------------------------- beside rows (main run only)
BES = {}
if not MUTATE:
    # B3 gas bracket, B4 20 Mpc, B6 nu_RAR at frozen a0 -- Salpeter + Chabrier, V, both footings
    for foot in FOOTS:
        for imf in IMFS:
            fk, ek = Fk(imf)
            gasf = lambda d: 1 + 10 ** (-0.69 * (d["lMc"] if imf == "Chabrier" else d["lMs"]) + 6.63)
            r3 = np.median([1 - 1 / boost(lensM(d, imf), d["Re_V"], A0[foot], d["RE"] * kpc, "B", gas=gasf(d)) for d in S])
            r4 = np.median([1 - 1 / boost(lensM(d, imf), d["Re_V"], A0[foot], d["RE"] * kpc, "B", rmax_kpc=20000.0, n=8000) for d in S])
            r6 = np.median([1 - 1 / boost(lensM(d, imf), d["Re_V"], A0[foot], d["RE"] * kpc, "RAR") for d in S])
            BES[f"{foot}_{imf}"] = dict(B3_gas_f_pred=float(r3), B4_20Mpc_f_pred=float(r4), B6_nuRAR_f_pred=float(r6))
            P(f"beside {foot}_{imf} V: B3 gas-bracket f_pred {100*r3:.1f}% | B4 20 Mpc {100*r4:.1f}% | B6 nu_RAR {100*r6:.1f}%")
    # B5 rough estimate
    b5 = {}
    for foot in FOOTS:
        for Re in (5.0, 7.0, 10.0):
            B = boost(3e11 * Msun, Re, A0[foot], 5 * kpc, "B"); y = yE(3e11 * Msun, Re, 5 * kpc, A0[foot])
            b5[f"{foot}_Re{Re:g}"] = dict(y=float(y), f_cyl=float(1 - 1 / B), f_3D=float(1 - 1 / nu_B(y)))
            P(f"B5 M*=3e11, R_E=5 kpc, R_e={Re:g} kpc, {foot}: y(R_E) {y:.1f}, cylinder f {100*(1-1/B):.1f}%, local 3-D f {100*(1-1/nu_B(y)):.1f}%")
    BES["B5"] = b5

Kall = all(K.values())
P(f"\nchecks {K} -> {'ALL PASS' if Kall else 'A CHECK FAILED: no word is read'}")
res = dict(lane="SLX1", criteria="454be97b04", mutate=MUTATE, data=DATA_REL, sha256=sha, N=N, a0=A0, checks=K, K0d=dev,
           K0a=dict(median=float(np.median(off)), scatter=float(off.std())), cells=RES, beside=BES,
           note="Carl's decision (2026-12-11). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.")
fn = os.path.join(HERE, "slx1_MUTATE.json" if MUTATE else "slx1.json")
json.dump(res, open(fn, "w"), indent=1)
open(os.path.join(HERE, "slx1_MUTATE.out" if MUTATE else "slx1.out"), "w").write("\n".join(out) + "\n")
import resource
P(f"peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e9:.2f} GB")
