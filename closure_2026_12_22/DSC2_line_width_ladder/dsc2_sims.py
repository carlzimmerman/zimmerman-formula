#!/usr/bin/env python3
"""DSC2, after addendum A1: are the halos of gas-rich discs more alike than the recipes say? Asked of two simulated skies: Simba (full gas physics, m100n1024, z 0.19) and UniverseMachine (halo by halo, z 0.19).
No observed speed enters the first two parts; the last sets Simba's spread in speed at 30 kpc beside the measured one.  python3 -B dsc2_sims.py
Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, json, math; sys.dont_write_bytecode = True
import h5py, numpy as np, dsc2 as X
P = X.P; S = P.Out(); E = os.path.join(X.REPO, "_external_data"); rs = lambda a: 1.4826 * np.median(abs(a - np.median(a))) if len(a) > 4 else float("nan")
def about(x, y, w=0.25):
    """y minus its running median at x"""
    o = np.argsort(x); xs, ys = x[o], y[o]; n = max(11, min(61, len(x) // 8)); m = np.array([np.median(ys[max(0, i - n // 2):i + n // 2 + 1]) for i in range(len(xs))]); r = np.empty(len(x)); r[o] = ys - m; return r
f = h5py.File(os.path.join(E, "simba_m100n1024_s50_caesar", "m100n1024_140.hdf5"), "r"); g, h = f["galaxy_data"], f["halo_data"]; q = lambda k: g["dicts"][k][:].astype(float); S("units: stars " + str(dict(g["dicts/masses.stellar"].attrs)) + ", halo " + str(dict(h["dicts/virial_quantities.m200c"].attrs)))
cen = g["central"][:].astype(bool); i = g["parent_halo_index"][:]; ms, hi = q("masses.stellar"), q("masses.HI"); m2 = h["dicts/virial_quantities.m200c"][:].astype(float)[i]; m25 = h["dicts/virial_quantities.m2500c"][:].astype(float)[i]; kap = q("rotation.stellar_kappa_rot"); sfr = g["sfr"][:].astype(float); d30 = q("masses.dm_30kpc") + q("masses.stellar_30kpc") + q("masses.gas_30kpc"); k = cen & (ms > 10 ** 9.3) & (m2 > 0) & (hi > 0); L = np.log10; lms, lhi, lb = L(ms[k]), L(hi[k]), L(ms[k] + 1.33 * hi[k]); lm = L(m2[k]); ssfr = L(np.maximum(sfr[k], 1e-6) / ms[k]); kap = kap[k]; con = L(np.maximum(m25[k], 1) / m2[k]); v30 = 0.5 * L(P.G * d30[k] / 30)
t = X.table(); c = np.polyfit(t["ms"], t["mg"] - math.log10(1.33), 2); low = lhi > np.polyval(c, np.clip(lms, 8, 11.3)) - 0.5; cuts = {"all central galaxies": np.ones(len(lms), bool), "star-forming (log rate/mass > -11)": ssfr > -11, "as rich in hydrogen as the ALFALFA discs (down to 0.5 dex below their mean)": low, "the same and turning (kappa > 0.5)": low & (kap > 0.5)}
S("Simba: scatter of log halo mass at given STAR mass / at given ORDINARY mass (robust, dex)")
for lab, u in cuts.items(): a, b = about(lms[u], lm[u]), about(lb[u], lm[u]); S(f"  {lab:78s} " + "; ".join(f"{lo}-{lo + .5}: {rs(a[(lms[u] >= lo) & (lms[u] < lo + .5)]):.3f} / {rs(b[(lb[u] >= lo) & (lb[u] < lo + .5)]):.3f} ({int(((lms[u] >= lo) & (lms[u] < lo + .5)).sum())})" for lo in (9.5, 10.0, 10.5, 11.0)))
S("the recipe's own (Moster, 0.15 dex) at 9.75, 10.25, 10.75, 11.25: "); import dsc2_spread as Z; x, w = Z.WD["moster", False]; S("  " + ", ".join(f"{rs(w[int(np.argmin(abs(x - m)))]):.3f}" for m in (9.75, 10.25, 10.75, 11.25)))
S("Simba: scatter of log speed at 30 kpc (all matter inside) at given ordinary mass; its slope and level beside the law's canonical")
for lab, u in cuts.items():
    b = about(lb[u], v30[u]); o = []
    for lo in (9.75, 10.25, 10.75, 11.25):
        j = (lb[u] >= lo - .25) & (lb[u] < lo + .25)
        if j.sum() > 12: gb = P.G * 10 ** lb[u][j] / 30; vl = 0.5 * L(0.5 * (gb + np.sqrt(gb ** 2 + 4 * P.A0["canonical"] * 30 * gb))); o.append(f"{lo}: {rs(b[j]):.3f} (n {int(j.sum())}, speed over the law's {np.median(v30[u][j] - vl):+.3f})")
    S(f"  {lab:78s} " + "; ".join(o))
r = json.load(open(os.path.join(X.HERE, "dsc2.json")))["canonical"]["law"]["sd"]; mb = json.load(open(os.path.join(X.HERE, "dsc2.json")))["canonical"]["mb"]; S("measured spread of the ALFALFA discs about the law, all errors included: " + "; ".join(f"{a:.2f}: {b:.3f}" for a, b in zip(mb, r) if a > 9.5))
dt = np.dtype([("id", "i8"), ("descid", "i8"), ("upid", "i8"), ("flags", "i4"), ("uparent_dist", "f4"), ("pos", "f4", 6), ("vmp", "f4"), ("lvmp", "f4"), ("mp", "f4"), ("m", "f4"), ("v", "f4"), ("r", "f4"), ("rank1", "f4"), ("rank2", "f4"), ("ra", "f4"), ("rarank", "f4"), ("A_UV", "f4"), ("sm", "f4"), ("icl", "f4"), ("sfr", "f4"), ("obs_sm", "f4"), ("obs_sfr", "f4"), ("obs_uv", "f4"), ("empty", "f4")]); fn = os.path.join(E, "universemachine_dr1_bolshoip", "sfr_catalog_0.842842.bin")
if os.path.getsize(fn) % dt.itemsize == 0:
    u = np.memmap(fn, dt, "r"); u = u[np.r_[0:len(u):1]]; k = (u["upid"] == -1) & (u["sm"] > 10 ** 9.3); a = u[k]; hh = 0.678; m, s, sf = L(a["m"].astype(float) / hh), L(a["sm"].astype(float)), L(np.maximum(a["sfr"].astype(float), 1e-9) / a["sm"].astype(float)); S(f"UniverseMachine, central galaxies {k.sum()}: scatter of log halo mass at given star mass (true, no measuring error)")
    for lab, z in (("all", sf > -99), ("star-forming", sf > -11)): b = about(s[z][:200000], m[z][:200000]) if False else None; S(f"  {lab:14s} " + "; ".join(f"{lo}-{lo + .5}: " + (lambda j: f"{rs(m[j] - np.polyval(np.polyfit(s[j], m[j], 2), s[j])):.3f} ({int(j.sum())})")(z & (s >= lo) & (s < lo + .5)) for lo in (9.5, 10.0, 10.5, 11.0)))
else: S("UniverseMachine: record size does not fit; left out")
open(os.path.join(X.HERE, "dsc2_sims.out"), "w").write("\n".join(S.L) + "\nAfter the fact. Adopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
