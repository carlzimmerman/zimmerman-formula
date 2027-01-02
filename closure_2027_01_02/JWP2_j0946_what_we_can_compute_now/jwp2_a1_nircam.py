#!/usr/bin/env python3
"""JWP2 addendum 1 (frozen 037d498905): NIRCam and F814W magnitudes of the stars the law needs, from FSPS single bursts.
Run with the local FSPS environment: SPS_HOME=<...>/fsps <env>/bin/python jwp2_a1_nircam.py [mutate]. Information only; kappa = 1/2 FITTED."""
import os, sys, json, math
import numpy as np
import fsps
from astropy.cosmology import Planck15, FlatLambdaCDM
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = "mutate" in sys.argv; TAG = "_MUTATE" if MUT else ""
Z = 0.222; BANDS = ["wfc_acs_f814w", "jwst_f070w", "jwst_f115w", "jwst_f200w", "jwst_f277w", "jwst_f356w", "jwst_f444w"]
DM_P = Planck15.distmod(Z).value; DM_F = FlatLambdaCDM(H0=72, Om0=0.27).distmod(Z).value
J = json.load(open(os.path.join(HERE, "jwp2.json"))); S = json.load(open(os.path.join(ROOT, "campaign_fresh_gravity/CFG667_j0946_jwst_prereg/cfg667_predictions.json")))
def sealed_mb(foot, R): return [v for v in S["points"][foot].values() if abs(v["R_kpc"] - R) < 1e-9 and (R != 1.0 or abs(math.log10(v["M_lens"]) - 8.9) < 0.01)][0]["M_b_min"]
MASS = {}
for foot in ("canonical", "alt"):
    A = J["A"][foot]["r=1R"]
    MASS[f"{foot} 1 kpc, host aligned"] = A["1 kpc, 10^8.9"]["Mb_min_aligned"]
    MASS[f"{foot} 1 kpc, host total"] = A["1 kpc, 10^8.9"]["Mb_min_total"]
    MASS[f"{foot} 1 kpc, isolated"] = sealed_mb(foot, 1.0)
    MASS[f"{foot} 0.3 kpc, host total"] = A["0.3 kpc, 5.8e8"]["Mb_min_total"]
    MASS[f"{foot} 0.3 kpc, isolated"] = sealed_mb(foot, 0.3)
if MUT: MASS = {k: 10 * v for k, v in MASS.items()}
L, out = [], {"frozen": "037d498905", "fsps_commit": "9351fac", "DM_planck15": DM_P, "DM_fsps": DM_F, "masses_Msun": MASS, "pops": {}}
def say(s): L.append(s); print(s, flush=True)
sp = fsps.StellarPopulation(zcontinuous=1, sfh=0, imf_type=1)
# K1: own integration of the FSPS spectrum with Planck15 distances
def own_mag(band, tage):
    lam, fnu = sp.get_spectrum(tage=tage, peraa=False)       # Lsun/Hz per Msun formed, rest frame
    f = fsps.get_filter(band); tl, tt = f.transmission
    lo = lam * (1 + Z); Lsun = 3.828e33; DL = Planck15.luminosity_distance(Z).to("cm").value
    fobs = fnu * Lsun * (1 + Z) / (4 * math.pi * DL ** 2)       # erg/s/cm2/Hz
    T = np.interp(lo, tl, tt, left=0, right=0); num = np.trapezoid(fobs * T / lo, lo); den = np.trapezoid(3631e-23 * T / lo, lo)
    return -2.5 * math.log10(num / den)
k1 = []
first = True
for imf_name, imf in (("Chabrier", 1), ("Salpeter", 0)):
    sp.params["imf_type"] = imf
    for logz in (-1.0, -0.5, 0.0):
        sp.params["logzsol"] = logz
        for age in (5.0, 8.0, 10.0):
            m1 = np.array(sp.get_mags(tage=age, bands=BANDS, redshift=Z)) - DM_F + DM_P   # per 1 Msun formed
            ms = sp.stellar_mass                                                         # surviving stars per 1 Msun formed
            restm = sp.get_mags(tage=age, bands=["sdss_r", "sdss_i"]); Msun_ri = (4.65, 4.53)   # solar AB absolute mags (Willmer 2018)
            ups = [ms / 10 ** (-0.4 * (restm[j] - Msun_ri[j])) for j in (0, 1)]
            if imf == 1 and first:
                for bi, b in enumerate(BANDS):
                    k1.append(abs(own_mag(b, age) - m1[bi])); 
                first = False
            key = f"{imf_name} logZ {logz:+.1f} age {age:.0f}"
            row = {}
            for mk, M in MASS.items():
                row[mk] = [round(float(x - 2.5 * math.log10(M / ms)), 3) for x in m1]
            out["pops"][key] = dict(Upsilon_r=ups[0], Upsilon_i=ups[1], mags=row)
            say(f"{key}: Upsilon_r {ups[0]:.2f}, Upsilon_i {ups[1]:.2f}")
k1ok = max(k1) < 0.02
say(f"K1 own integration with Planck15 vs FSPS with its distance swapped: max diff {max(k1):.4f} mag -> {'PASS' if k1ok else 'FAIL'}")
out["K1_maxdiff"] = max(k1)
say("magnitudes (AB) of the needed stars, columns " + " ".join(b.split('_')[-1].upper() for b in BANDS))
for mk in MASS:
    say(f"-- {mk}: stellar mass {MASS[mk]:.3g} (no gas; 20 % gas makes every magnitude 0.24 fainter)")
    for key in ("Chabrier logZ -1.0 age 10", "Chabrier logZ -0.5 age 8", "Chabrier logZ +0.0 age 10", "Chabrier logZ -1.0 age 5", "Salpeter logZ -0.5 age 10"):
        say(f"   {key:28s} " + "  ".join(f"{x:5.2f}" for x in out["pops"][key]["mags"][mk]))
json.dump(out, open(os.path.join(HERE, f"jwp2_a1{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"jwp2_a1{TAG}.out"), "w").write("\n".join(L) + "\n")
if not k1ok: sys.exit(2)
