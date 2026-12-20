#!/usr/bin/env python3
"""LIP2 POST HOC (DEPARTURES.md D3, committed alone first): are the catalogue's stellar masses on the scale the LCDM
line assumes? Committed before its run. Not a word of the lane; the frozen word stands.

  nice -n 15 python3 -I -B lip2_abundance.py      -> lip2_abundance.out / lip2_abundance.json   (needs lip2.json)

Counts the DESI group catalogue's central galaxies above a stellar mass in 0.05 <= z <= 0.20 per comoving volume,
computes the density of centrals the L3 ingredients imply (Sheth-Tormen mass function x Moster 2013 with 0.15 dex
scatter), and reports the stellar-mass offset that equalises the two at each threshold. Then grades L3-AM: L3 with
each lens's stellar mass moved by that offset before the halo is assigned. Nothing is fitted to the lensing data.
kappa = 1/2, 5.41 and L* FITTED. Footings never pooled. Adopts nothing."""
import contextlib, io, json, math, os, sys, time
import numpy as np
from scipy.special import ndtr

HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.join(HERE, "lip2.py"); T0 = time.time(); OUT = []; RES = {}
def P(s=""): OUT.append(str(s)); print(s, flush=True)
src = open(LANE).read(); cut = src.index("# ---------------- mutations M1 and M2")
L = {"__file__": LANE, "__name__": "lip2_lib"}; _a = sys.argv; sys.argv = [LANE]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], LANE, "exec"), L)
sys.argv = _a
G = L["G"]; NS = L["NS"]; D1 = L["D1"]; C1 = L["C1"]; FOOTS = L["FOOTS"]; GR = L["GR"]; ALL = L["ALL"]; full = L["full"]; LMH = L["LMH"]
ra = np.asarray(G["ra"], float); de = np.asarray(G["de"], float); z = np.asarray(G["z"], float); zaf = np.asarray(G["zaf"]); lm = np.asarray(G["lm"], float)
sat = np.asarray(G["sat"], bool); hasm = np.asarray(G["hasm"], bool)
P(f"LIP2 POST HOC (D3). catalogue rows {len(z):,}; assigned-redshift share {np.mean(zaf != 0):.3f}  [{time.time() - T0:.0f} s]")

# ---------------- footprint area from the catalogue's own sky occupancy (0.25 deg^2 equal-area cells)
DS = 0.5 * math.pi / 180; cell = np.floor(ra / 0.5).astype(np.int64) * 100000 + np.floor((np.sin(np.radians(de)) + 1) / DS).astype(np.int64)
_, cnt = np.unique(cell, return_counts=True); med = float(np.median(cnt[cnt >= 0.3 * np.median(cnt)]))
A_occ = 0.25 * len(cnt); A_thr = 0.25 * int(np.sum(cnt >= 0.3 * np.median(cnt))); A_eff = 0.25 * len(z) / med
P(f"footprint: occupied cells {A_occ:.0f} deg^2; cells above 0.3 x median {A_thr:.0f} deg^2; effective (rows / median density) {A_eff:.0f} deg^2; "
  f"median surface density {med / 0.25:.0f} per deg^2")
RES["area_deg2"] = dict(occupied=A_occ, above_threshold=A_thr, effective=A_eff, median_density_per_deg2=med / 0.25)
Z1, Z2 = 0.05, 0.20; Dc = lambda v: float(np.interp(v, G["zz"], G["chz"]))
def volume(area): return area / 41252.96 * 4 * math.pi / 3 * (Dc(Z2) ** 3 - Dc(Z1) ** 3)          # comoving Mpc^3 (h = 0.7)

# ---------------- catalogue and model cumulative densities of centrals
TS = np.round(np.arange(10.8, 11.7001, 0.05), 2); inz = (~sat) & hasm & (z >= Z1) & (z <= Z2)
Ncat = {"all": np.array([int(np.sum(inz & (lm >= t))) for t in TS]), "spec": np.array([int(np.sum(inz & (zaf == 0) & (lm >= t))) for t in TS])}
ZM = 0.14; lnn = L["lnn_st"](ZM); lms = np.log10(NS["mstar_of_mh"](LMH, ZM)); dlnM = (LMH[1] - LMH[0]) * math.log(10)
XG = np.arange(9.5, 12.8001, 0.005); nmod = np.array([float(np.sum(np.exp(lnn) * ndtr((lms - x) / 0.15)) * dlnM) for x in XG])
_ok = nmod > 0
def offset(ncat): return TS - np.interp(np.log(ncat), np.log(nmod[_ok][::-1]), XG[_ok][::-1])
nm_at = np.interp(TS, XG, nmod); RES["thresholds"] = TS.tolist(); RES["n_model"] = nm_at.tolist(); RES["offsets"] = {}; RES["n_cat"] = {}
P(f"\nnumber density of centrals above log M* (comoving Mpc^-3), {Z1} <= z <= {Z2}; model at z {ZM}")
for area_tag, area in (("effective area", A_eff), ("occupied-cell area", A_occ)):
    for sel in ("all", "spec"):
        n = Ncat[sel] / volume(area); d = offset(n); RES["offsets"][f"{area_tag}|{sel}"] = d.tolist(); RES["n_cat"][f"{area_tag}|{sel}"] = n.tolist()
        P(f"  [{area_tag}; {'all redshifts' if sel == 'all' else 'measured redshifts only'}]")
        for i in range(0, len(TS), 2):
            P(f"    log M* >= {TS[i]:.2f}: N {Ncat[sel][i]:7,d}  catalogue {n[i]:.3e}  model {nm_at[i]:.3e}  ratio {n[i] / nm_at[i]:6.2f}  offset {d[i]:+.3f} dex")
DAM = offset(Ncat["all"] / volume(A_eff)); RES["offset_used"] = DAM.tolist()
P(f"\noffset used for L3-AM (effective area, all redshifts): " + " ".join(f"{t:.2f}:{d:+.2f}" for t, d in zip(TS[::2], DAM[::2])))
for fac in (1.1, 1 / 1.1):
    dd = offset(Ncat["all"] / volume(A_eff) * fac); P(f"  with the density x {fac:.2f}: " + " ".join(f"{t:.2f}:{d:+.2f}" for t, d in zip(TS[::2], dd[::2])))

# ---------------- L3-AM
def mst_am(lg):
    l = math.log10(NS["mstar_of_mgal"](10 ** lg)); return 10 ** (l - float(np.interp(l, TS, DAM)))
L["mst_of"] = mst_am; L["_PROF"].clear(); L["_TWOH"].clear()
S = L["stack_L"]("L3", L["w_eq"]); r = full(S["model"], D1, C1); J = json.load(open(os.path.join(HERE, "lip2.json")))
P(f"\nL3-AM (log mean M_h {S['log_mean_Mh']:.2f})  [{time.time() - T0:.0f} s]")
P("  D-ABS  : " + " ".join(f"{g} {r['ABS'][g]['A']:.3f}+-{r['ABS'][g]['sigma']:.3f}({r['ABS'][g]['nsig']:+.2f}s){'' if r['ABS'][g]['pass_'] else '*'}" for g in GR) + f" | chi2 {r['ABS_chi2']:.1f}/{len(ALL)} p {r['ABS_p']:.3g}")
P("  D-SHAPE: " + " ".join(f"{g} {r['SHAPE'][g]['A']:.3f}+-{r['SHAPE'][g]['sigma']:.3f}({r['SHAPE'][g]['nsig']:+.2f}s){'' if r['SHAPE'][g]['pass_'] else '*'}" for g in ("G300", "G1M", "G3M"))
  + f" | chi2 {r['SHAPE_chi2']:.1f}/9 p {r['SHAPE_p']:.3g} (anchor {r['anchor']:.3f}) -> {r['word']}")
RES["L3_AM"] = dict(grade=r, model=S["model"].tolist(), log_mean_Mh=S["log_mean_Mh"], dchi2_abs={}, dchi2_shape={})
for f in FOOTS:
    b = J["formB"][f]["grade"]; da = r["ABS_chi2"] - b["ABS_chi2"]; ds = r["SHAPE_chi2"] - b["SHAPE_chi2"]; RES["L3_AM"]["dchi2_abs"][f] = da; RES["L3_AM"]["dchi2_shape"][f] = ds
    P(f"  [{f}] Dchi2 (L3-AM - form B): D-ABS {da:+.1f} (form B {b['ABS_chi2']:.1f}); D-SHAPE {ds:+.1f} (form B {b['SHAPE_chi2']:.1f})")
P(f"done [{time.time() - T0:.0f} s]. POST HOC; the frozen word stands. Adopts nothing.")
json.dump(RES, open(os.path.join(HERE, "lip2_abundance.json"), "w"), indent=1, default=lambda o: o.tolist() if hasattr(o, "tolist") else (bool(o) if isinstance(o, np.bool_) else float(o)))
open(os.path.join(HERE, "lip2_abundance.out"), "w").write("\n".join(OUT) + "\n")
