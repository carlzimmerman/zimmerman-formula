#!/usr/bin/env python3
"""TRG1 TRGB depth check (FROZEN_CRITERIA.md TRGB section; AMENDMENTS A3) for AGC 242019 in HST SNAP 16758.
Reads the HAP single-visit F814W point-source catalogue (downloaded to _external_data/trg1/hap/), measures the depth,
compares it with m_TRGB + 0.5 at the sealed window and at the flow distance, and only if the depth suffices would run the
frozen edge detector.  Also reports (FLAGGED, not graded) the point-source excess over background inside 1.5 r_e.
Run: python3 -I trg1_depth.py  -> trg1_depth.json, trg1_depth.out.   Adopts nothing.  kappa = 1/2 FITTED; not theory closed."""
import os, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
CAT = os.path.join(REPO, "_external_data", "trg1", "hap", "hst_16758_01_wfc3_uvis_f814w_iemf01_point-cat.ecsv")
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))

RA0, DEC0 = 218.4717, 1.4850           # Leisman+2017 position
RH_KPC, D_LEIS = 3.3, 29.0             # Leisman r_h at their distance
RE = RH_KPC / (D_LEIS * 1e3) * 206265.0  # arcsec
AB_VEGA = 0.42                          # WFC3/UVIS F814W AB - Vega (STScI zeropoints, approximate)
EBV = 0.04                              # SFD at l 351.0, b +54.5 (approximate; x 0.86 recalibration below)
A814 = 1.526 * 0.86 * EBV               # F814W / E(B-V) ~ 1.526 for SFD x 0.86
M_TRGB = -4.05                          # F814W Vega, metal-poor

def mu(D): return 5 * math.log10(D * 1e6) - 5
def read():
    lines = [l for l in open(CAT) if not l.startswith("#")]
    hdr = lines[0].split(); a = np.array([[float(x) for x in l.split()] for l in lines[1:]])
    return {h: a[:, i] for i, h in enumerate(hdr)}

if __name__ == "__main__":
    c = read()
    m = c["MagAp2"]; e = c["MagErrAp2"]; ok = (m > 0) & (m < 40)
    ra, dec = c["RA"], c["DEC"]
    r = np.hypot((ra - RA0) * math.cos(math.radians(DEC0)), dec - DEC0) * 3600.0
    mv = m - AB_VEGA - A814                                   # Vega, extinction-corrected
    P(f"TRG1 depth check: AGC 242019, HST 16758 WFC3/UVIS F814W 750 s, HAP point catalogue; {ok.sum()} sources with MagAp2")
    P(f"  r_e = {RE:.1f} arcsec (Leisman r_h {RH_KPC} kpc at {D_LEIS} Mpc); A_F814W = {A814:.3f}; AB - Vega = {AB_VEGA}")
    h, ed = np.histogram(mv[ok], bins=np.arange(20, 30.01, 0.1)); pk = 0.5 * (ed[np.argmax(h)] + ed[np.argmax(h) + 1])
    s5 = ok & (e > 0)
    snr5 = float(np.median(mv[s5 & (np.abs(e - 0.2171) < 0.03)])) if np.any(s5 & (np.abs(e - 0.2171) < 0.03)) else float("nan")
    snr10 = float(np.median(mv[s5 & (np.abs(e - 0.1086) < 0.015)])) if np.any(s5 & (np.abs(e - 0.1086) < 0.015)) else float("nan")
    P(f"  depth: counts peak (proxy for 50 % completeness) at F814W(Vega, dereddened) = {pk:.2f}; S/N 5 at {snr5:.2f}; S/N 10 at {snr10:.2f}")
    depth = pk                                                # A3: counts peak; S/N 5 reported as the cross-check
    res = dict(depth_peak=round(pk, 2), depth_snr5=round(snr5, 2), depth_snr10=round(snr10, 2), depth_used=round(depth, 2))
    rows = {}
    for lab, D in (("window canonical near 12.32", 12.32), ("canonical central 14.47", 14.47), ("window canonical far 17.46", 17.46),
                   ("window alt near 11.28", 11.28), ("window alt far 16.03", 16.03), ("flow 30.8", 30.8), ("NED TF 23.7", 23.7)):
        mt = mu(D) + M_TRGB; need = mt + 0.5
        rows[lab] = dict(D=D, m_TRGB=round(mt, 2), needed=round(need, 2), reached=bool(depth >= need), short_by=round(need - depth, 2))
        P(f"  {lab:28s}: m_TRGB {mt:.2f}, needs depth {need:.2f} -> {'REACHED' if depth >= need else f'NOT reached (short by {need - depth:.2f} mag)'}")
    res["per_distance"] = rows
    reach_all_window = all(rows[k]["reached"] for k in rows if k.startswith("window"))
    res["word"] = "ATTEMPT TRGB" if reach_all_window else "NOT EVALUABLE"
    P(f"  frozen rule (complete to m_TRGB + 0.5 over the sealed window): {res['word']}")
    # FLAGGED (not graded): resolved point-source excess inside 1.5 r_e vs background beyond 3 r_e
    xs, ys = c["X-Center"], c["Y-Center"]
    ok0 = ok & (c["Flags"] == 0)
    P(f"  sources with Flags = 0: {ok0.sum()} of {ok.sum()}; galaxy centre is "
      f"{np.hypot((np.median(ra) - RA0) * math.cos(math.radians(DEC0)), np.median(dec) - DEC0) * 3600:.0f} arcsec from the catalogue's median position")
    inner = ok0 & (r < 1.5 * RE); outer = ok0 & (r > 3 * RE)
    rng = np.random.default_rng(19)
    # area by Monte Carlo over the occupied pixel region (bounding box of all sources, arcsec^2 via 0.04"/pix)
    from scipy.spatial import ConvexHull
    from matplotlib.path import Path
    g = ok & np.isfinite(xs) & np.isfinite(ys)
    hull = ConvexHull(np.c_[xs[g], ys[g]]); poly = Path(np.c_[xs[g], ys[g]][hull.vertices])
    xr = (xs[g].min(), xs[g].max()); yr = (ys[g].min(), ys[g].max())
    px = rng.uniform(*xr, 400000); py = rng.uniform(*yr, 400000)
    inside = poly.contains_points(np.c_[px, py])
    A = np.c_[xs[g] - xr[0], ys[g] - yr[0], np.ones(g.sum())]
    cra = np.linalg.lstsq(A, ra[g], rcond=None)[0]; cde = np.linalg.lstsq(A, dec[g], rcond=None)[0]
    B = np.c_[px - xr[0], py - yr[0], np.ones_like(px)]
    pra = B @ cra; pde = B @ cde
    pr = np.hypot((pra - RA0) * math.cos(math.radians(DEC0)), pde - DEC0) * 3600.0
    pr[~inside] = np.inf
    box = (xr[1] - xr[0]) * (yr[1] - yr[0]) * 0.04 ** 2
    P(f"  footprint (convex hull of all sources) {box * inside.mean():.0f} arcsec^2")
    a_in = box * np.mean(pr < 1.5 * RE); a_out = box * np.mean(np.isfinite(pr) & (pr > 3 * RE))
    P(f"  FLAGGED (not graded; HAP aperture photometry, Flags = 0 only, not a crowded-field PSF catalogue) point-source counts, areas {a_in:.0f} / {a_out:.0f} arcsec^2 (inner 1.5 r_e / outer > 3 r_e):")
    exc = {}
    for lo, hi in ((22, 25), (25, 26), (26, 26.5), (26.5, 27), (27, 27.5)):
        ni = int(np.sum(inner & (mv >= lo) & (mv < hi))); no = int(np.sum(outer & (mv >= lo) & (mv < hi)))
        bg = no * a_in / a_out if a_out > 0 else float("nan")
        exc[f"{lo}-{hi}"] = dict(n_in=ni, bg_expected=round(bg, 1), excess=round(ni - bg, 1))
        P(f"    F814W {lo:4.1f}-{hi:4.1f}: inner {ni:4d}, background expected {bg:6.1f}, excess {ni - bg:+6.1f}")
    res["flagged_excess"] = exc
    json.dump(res, open(os.path.join(HERE, "trg1_depth.json"), "w"), indent=1)
    open(os.path.join(HERE, "trg1_depth.out"), "w").write("\n".join(OUT) + "\n")
