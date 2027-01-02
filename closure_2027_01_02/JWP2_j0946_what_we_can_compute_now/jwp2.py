#!/usr/bin/env python3
"""JWP2 (criteria 4709f741b0): the J0946+1006 perturber before JWST GO 12088. A: sealed cap with the host's pull (two readings);
B: He et al. 2025's light against the stellar mass the law needs; C: that mass, and the F814W magnitude of the light. Information only.
JWP2_MUTATE=1: host field x 100 (Q_max must go to 1). kappa = 1/2 FITTED; footings never pooled."""
import os, sys, io, json, math, contextlib
import numpy as np
from scipy.optimize import brentq
from scipy.special import gammaincinv, gammainc
from astropy.cosmology import Planck15
import astropy.units as u
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "campaign_fresh_gravity"))
with contextlib.redirect_stdout(io.StringIO()):
    import CFG4_common as C4
MUT = os.environ.get("JWP2_MUTATE", "0") == "1"; TAG = "_MUTATE" if MUT else ""
G, MSUN, KPC, C = C4.G_SI, C4.MSUN, C4.KPC, 2.99792458e8
nu = lambda y: float(C4.nu_mono(np.asarray([y], float))[0])
out, L = {"criteria": "4709f741b0", "mutate": MUT}, []
def say(s): L.append(s); print(s)
# inputs
zl, zs, thE, pos = 0.222, 0.609, 1.43, (-0.651, 1.040)
Dl, Ds = Planck15.angular_diameter_distance(zl), Planck15.angular_diameter_distance(zs); Dls = Planck15.angular_diameter_distance_z1z2(zl, zs)
kpc_as = (Dl * (1 * u.arcsec).to(u.rad).value).to(u.kpc).value; DL = Planck15.luminosity_distance(zl).to(u.Mpc).value
k1 = abs(kpc_as / 3.69 - 1) < 0.01 and abs(DL / 1136.8 - 1) < 0.01
say(f"K1 distances: {kpc_as:.3f} kpc/arcsec (He 3.69), D_L {DL:.1f} Mpc (He 1136.8): {'PASS' if k1 else 'FAIL'}")
if not k1: sys.exit("stop: distances disagree")
Rp = math.hypot(*pos) * kpc_as
gE = (thE * math.pi / 648000) * C**2 * (Ds / Dls).decompose().value / (2 * math.pi)   # g_ext * r  [m^2/s^2]
sig = math.sqrt(gE / 2) / 1e3
say(f"perturber projected R = {math.hypot(*pos):.3f}\" = {Rp:.2f} kpc; SIS sigma from the ring = {sig:.0f} km/s")
def gext(r_kpc): return (100 if MUT else 1) * gE / (r_kpc * KPC)
def yN_of(yact):  # host Newtonian field from its actual field
    return brentq(lambda y: nu(y) * y - yact, 1e-8, yact + 1) if yact > 0 else 0.0
def g_int(Mb, Rk, a0, ye_act, mode):
    yi = G * Mb * MSUN / (Rk * KPC) ** 2 / a0
    if ye_act == 0: return nu(yi) * yi * a0
    ye = yN_of(ye_act)
    if mode == "aligned": return (nu(yi + ye) * (yi + ye) - nu(ye) * ye) * a0
    return nu(yi + ye) * yi * a0
def qmax(Mlens, Rk, a0, ye_act, mode):
    f = lambda lm: math.log(g_int(10 ** lm, Rk, a0, ye_act, mode) * (Rk * KPC) ** 2 / (G * MSUN)) - math.log(Mlens)
    mb = 10 ** brentq(f, math.log10(Mlens) - 12, math.log10(Mlens) + 1, xtol=1e-12); return Mlens / mb, mb
sealed = json.load(open(os.path.join(ROOT, "campaign_fresh_gravity/CFG667_j0946_jwst_prereg/cfg667_predictions.json")))
PTS = [("0.3 kpc, 5.8e8", 5.8e8, 0.3), ("0.6 kpc, 1.1e9", 1.1e9, 0.6), ("1 kpc, 10^8.9", 10 ** 8.9, 1.0)]
out["A"] = {}; tighten = True; k2 = True
for foot, a0 in C4.A0.items():
    say(f"== A, {foot} (a0 = {a0:.4e}) ==")
    for rfac in (1.0, 2.0):
        ya = gext(rfac * Rp) / a0
        say(f"  host at r = {rfac:.0f} R = {rfac*Rp:.2f} kpc: actual field {ya:.2f} a0, Newtonian {yN_of(ya):.2f} a0")
        for name, M, Rk in PTS:
            q0, _ = qmax(M, Rk, a0, 0, "aligned"); qa, mba = qmax(M, Rk, a0, ya, "aligned"); qt, mbt = qmax(M, Rk, a0, ya, "total")
            s = [v for v in sealed["points"][foot].values() if abs(v["R_kpc"] - Rk) < 1e-9 and abs(v["M_lens"] / M - 1) < 1e-6][0]["Q_max"]
            k2 &= abs(q0 - s) < 1e-3; tighten &= qa < s and qt < s
            out["A"].setdefault(foot, {}).setdefault(f"r={rfac:.0f}R", {})[name] = dict(sealed=s, aligned=round(qa, 4), total=round(qt, 4), Mb_min_aligned=mba, Mb_min_total=mbt)
            say(f"    {name}: sealed Q_max {s:.3f}; with host: aligned {qa:.3f}, total {qt:.3f}  (normal matter >= {100/max(qa,qt):.1f} %)")
say(f"K2 host field zero gives the sealed Q_max to 1e-3: {'PASS' if k2 else 'FAIL'}")
k3 = all(abs(qmax(M, Rk, 1e-30, yy, md)[0] - 1) < 1e-6 for _, M, Rk in PTS for yy, md in ((0, "aligned"), (gext(Rp) / 1e-30, "aligned"), (gext(Rp) / 1e-30, "total")))
say(f"K3 a0 -> 0 gives Q_max = 1 (isolated and with the host): {'PASS' if k3 else 'FAIL'}")
say(f"A word: the cap {'TIGHTENS' if tighten else 'DOES NOT TIGHTEN everywhere'} with the host's pull")
out["A_word"] = "TIGHTENS" if tighten else "DOES NOT TIGHTEN"
# B
Ltot, Re = 2.5e8, 0.77
def frac(n, R): b = gammaincinv(2 * n, 0.5); return float(gammainc(2 * n, b * (R / Re) ** (1 / n)))
say("== B: He et al.'s light against the law (inside projected 1 kpc) ==")
out["B"] = {}
for n in (0.5, 1.0, 2.0):
    L1 = frac(n, 1.0) * Ltot; say(f"  Sersic n = {n}: light inside 1 kpc {L1:.3g} L_sun ({100*L1/Ltot:.0f} %)")
    for foot, a0 in C4.A0.items():
        for read, ya in (("isolated", 0.0), ("host r=R aligned", gext(Rp) / a0), ("host r=2R aligned", gext(2 * Rp) / a0), ("host r=R total", gext(Rp) / a0)):
            mode = "total" if "total" in read else "aligned"
            row = {}
            for tag, lm in (("low95", 8.1), ("median", 8.9), ("high95", 10.0)):
                q, mb = qmax(10 ** lm, 1.0, a0, ya, mode)
                row[tag] = (mb / (1.25 * L1), 10 ** lm / L1)   # Upsilon range: lowest (gas 20 %, law's full boost) to highest (no gas, no boost)
            med = row["median"]; word = "FITS" if med[1] >= 1.5 and med[0] <= 3.5 else ("NEEDS HEAVY STARS" if med[0] > 3.5 else "NEEDS LIGHT STARS")
            out["B"].setdefault(f"n={n}", {}).setdefault(foot, {})[read] = dict(Upsilon_need=row, word_median=word)
            say(f"    {foot:9s} {read:18s}: Upsilon needed at the median mass {med[0]:.2f} to {med[1]:.2f} -> {word};  95% ends {row['low95'][0]:.2f}-{row['low95'][1]:.2f} / {row['high95'][0]:.2f}-{row['high95'][1]:.2f}")
say("  forward prediction, n = 1, isolated / host r=R aligned:")
L1 = frac(1.0, 1.0) * Ltot; out["B_forward"] = {}
for foot, a0 in C4.A0.items():
    for Ups in (1.5, 2.5, 3.5):
        Mb = Ups * L1; r = []
        for ya in (0.0, gext(Rp) / a0):
            gi = g_int(Mb, 1.0, a0, ya, "aligned"); r.append(math.log10(gi * KPC ** 2 / (G * MSUN)))
        out["B_forward"].setdefault(foot, {})[Ups] = r
        say(f"    {foot:9s} Upsilon {Ups}: M(<1 kpc) = 10^{r[0]:.2f} isolated, 10^{r[1]:.2f} with the host (measured 10^8.9, 95% 8.1-10.0)")
# C
mF = 4.52 - 2.5 * math.log10(Ltot) + 5 * math.log10(DL * 1e5)
say(f"== C: He et al.'s light as a rough F814W magnitude: {mF:.1f} AB (no k-correction). Stellar mass the law needs inside 0.3 kpc (Vegetti's mass): see A, Mb_min; inside 1 kpc at 10^8.9: see B.")
out["C_mF814W_rough"] = round(mF, 2)
if MUT:
    bite = all(v["aligned"] < 1.01 and v["total"] < 1.01 for f in out["A"].values() for rr in f.values() for v in rr.values())
    say("MUTATE host x 100: " + ("BITES (Q_max -> 1)" if bite else "DOES NOT BITE"))
json.dump(out, open(os.path.join(HERE, f"jwp2{TAG}.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, f"jwp2{TAG}.out"), "w").write("\n".join(L) + "\n")
if MUT: sys.exit(1 if bite else 0)
