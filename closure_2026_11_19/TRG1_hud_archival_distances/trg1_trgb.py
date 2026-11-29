#!/usr/bin/env python3
"""TRG1 TRGB attempt (FROZEN_CRITERIA.md TRGB section; AMENDMENTS A3, A6) on HAP single-visit point catalogues:
KA on KDG 215 (HST 12878, published F814W tip 24.33), then UGC 7983 (HST 15922) and KDG 177 = AGC 220901 (HST 12878).
Run: python3 -I trg1_trgb.py -> trg1_trgb.json, trg1_trgb.out.  Adopts nothing.  kappa = 1/2 FITTED; not theory closed."""
import os, json, math
import numpy as np
from scipy.spatial import cKDTree, ConvexHull
from matplotlib.path import Path
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
HAP = os.path.join(REPO, "_external_data", "trg1", "hap")
OUT = []
def P(s=""): print(s, flush=True); OUT.append(str(s))
AB2V = {"f606w": 0.09, "f814w": 0.42}
M_TRGB = -4.05
# name: (visit stem, RA, Dec, a26 arcmin, E(B-V) SFD approx, reference tip or None)
OBJ = {"KDG 215 (KA)": ("hst_12878_17_acs_wfc_{}_jbz217", 193.91875, 19.20917, None, 0.015, 24.33),
       "UGC 7983": ("hst_15922_0h_acs_wfc_{}_je0y0h", 192.44576, 3.8423, 0.81, 0.02, None),
       "KDG 177 = AGC 220901": ("hst_12878_11_acs_wfc_{}_jbz211", 189.9940354, 13.78055554, 0.89, 0.03, None)}
A26_KDG215 = None   # filled from UNGC below if present (else 1.0 arcmin)

def read(fn):
    lines = [l for l in open(fn) if not l.startswith("#")]
    hdr = lines[0].split(); a = np.array([[float(x) for x in l.split()] for l in lines[1:]])
    return {h: a[:, i] for i, h in enumerate(hdr)}

def catalogue(stem):
    c6 = read(os.path.join(HAP, stem.format("f606w") + "_point-cat.ecsv"))
    c8 = read(os.path.join(HAP, stem.format("f814w") + "_point-cat.ecsv"))
    def good(c): return (c["MagAp2"] > 0) & (c["MagAp2"] < 40) & (c["Flags"] <= 1)
    g6, g8 = good(c6), good(c8)
    dec0 = float(np.median(c8["DEC"]))
    def xy(c, g): return np.c_[c["RA"][g] * math.cos(math.radians(dec0)), c["DEC"][g]] * 3600.0
    t = cKDTree(xy(c6, g6)); d, j = t.query(xy(c8, g8), distance_upper_bound=0.1)
    m = np.isfinite(d)
    i8 = np.where(g8)[0][m]; i6 = np.where(g6)[0][j[m]]
    # depth from all F814W sources (A3 counts peak), Vega
    h, ed = np.histogram(c8["MagAp2"][(c8["MagAp2"] > 0) & (c8["MagAp2"] < 40)] - AB2V["f814w"], bins=np.arange(18, 31.01, 0.1))
    depth = float(0.5 * (ed[np.argmax(h)] + ed[np.argmax(h) + 1]))
    allxy = np.c_[c8["X-Center"], c8["Y-Center"]][(c8["MagAp2"] > 0)]
    return dict(ra=c8["RA"][i8], dec=c8["DEC"][i8], m8=c8["MagAp2"][i8] - AB2V["f814w"], e8=c8["MagErrAp2"][i8],
                m6=c6["MagAp2"][i6] - AB2V["f606w"], depth=depth, n8=int(g8.sum()), nmatch=int(m.sum()),
                X=c8["X-Center"][i8], Y=c8["Y-Center"][i8], allxy=allxy, allra=c8["RA"][(c8["MagAp2"] > 0)], alldec=c8["DEC"][(c8["MagAp2"] > 0)])

def areas(cat, ra0, dec0, rin, rout):
    xy = cat["allxy"]; hull = ConvexHull(xy); poly = Path(xy[hull.vertices])
    rng = np.random.default_rng(5)
    lo, hi = xy.min(0), xy.max(0); pts = rng.uniform(lo, hi, (300000, 2)); ins = poly.contains_points(pts)
    A = np.c_[xy - lo, np.ones(len(xy))]
    cra = np.linalg.lstsq(A, cat["allra"], rcond=None)[0]; cde = np.linalg.lstsq(A, cat["alldec"], rcond=None)[0]
    B = np.c_[pts - lo, np.ones(len(pts))]
    r = np.hypot((B @ cra - ra0) * math.cos(math.radians(dec0)), B @ cde - dec0) * 3600.0
    box = float(np.prod(hi - lo)) * 0.05 ** 2           # ACS/WFC drizzled 0.05"/pix
    return box * np.mean(ins & (r < rin)), box * np.mean(ins & (r > rout))

GRID = np.arange(20.0, 29.0, 0.05)
def glf(m, e):
    e = np.maximum(e, 0.02)
    return np.sum(np.exp(-0.5 * ((GRID[None, :] - m[:, None]) / e[:, None]) ** 2) / (e[:, None] * math.sqrt(2 * math.pi)), axis=0)
def edge(mi, ei, mo, eo, scale, mmax):
    phi = glf(mi, ei) - scale * glf(mo, eo)
    E = np.zeros_like(phi); E[1:-1] = phi[2:] - phi[:-2]       # Sobel [-1, 0, +1]
    ok = GRID < mmax
    if not np.any(ok) or E[ok].max() <= 0: return None, phi, E
    k = int(np.argmax(np.where(ok, E, -np.inf))); return float(GRID[k]), phi, E

def run(name, spec, rad_arcsec):
    stem, ra0, dec0, a26, ebv, ref = spec
    c = catalogue(stem)
    r = np.hypot((c["ra"] - ra0) * math.cos(math.radians(dec0)), c["dec"] - dec0) * 3600.0
    col = c["m6"] - c["m8"]
    sel = (col >= 0.8) & (col <= 1.6)
    rin, rout = 1.5 * rad_arcsec, 3.0 * rad_arcsec
    ain, aout = areas(c, ra0, dec0, rin, rout); scale = ain / aout if aout > 0 else 0.0
    inn = sel & (r < rin); out = sel & (r > rout)
    mmax = c["depth"] - 0.3
    tip, phi, E = edge(c["m8"][inn], c["e8"][inn], c["m8"][out], c["e8"][out], scale, mmax)
    rng = np.random.default_rng(500); bt = []
    ii, oo = np.where(inn)[0], np.where(out)[0]
    for _ in range(500):
        bi = rng.choice(ii, len(ii)) if len(ii) else ii; bo = rng.choice(oo, len(oo)) if len(oo) else oo
        t, _, _ = edge(c["m8"][bi], c["e8"][bi], c["m8"][bo], c["e8"][bo], scale, mmax)
        if t is not None: bt.append(t)
    A814 = 1.526 * 0.86 * ebv
    res = dict(n_f814w=c["n8"], n_matched=c["nmatch"], n_rgb_in=int(inn.sum()), n_rgb_out=int(out.sum()), area_in=round(ain, 1),
               area_out=round(aout, 1), depth=c["depth"], r_in=round(rin, 1), tip=tip,
               tip_boot=[float(np.percentile(bt, 16)), float(np.percentile(bt, 50)), float(np.percentile(bt, 84))] if bt else None,
               A814=round(A814, 3), ref=ref)
    n_in_bright = int(np.sum(inn & (c["m8"] < mmax))); n_bg_bright = scale * np.sum(out & (c["m8"] < mmax))
    res["rgb_colour_excess_brighter_than_depth"] = dict(n_in=n_in_bright, bg=round(float(n_bg_bright), 1))
    if tip is not None:
        st = math.sqrt(((res["tip_boot"][2] - res["tip_boot"][0]) / 2) ** 2 + 0.1 ** 2) if bt else None
        mu = tip - A814 - M_TRGB; D = 10 ** (mu / 5 + 1) / 1e6
        res.update(mu=round(mu, 3), D=round(D, 2), sigma_tip=round(st, 3) if st else None,
                   sigma_D=round(D * math.log(10) / 5 * st, 2) if st else None)
    res["D_lower_limit_if_no_edge"] = round(10 ** ((c["depth"] - 0.5 - A814 - M_TRGB) / 5 + 1) / 1e6, 2)
    P(f"  {name}: F814W {c['n8']} sources, {c['nmatch']} matched; RGB-colour stars inner {inn.sum()} (r < {rin:.0f}\", {ain:.0f} arcsec^2) "
      f"outer {out.sum()} ({aout:.0f} arcsec^2); depth (counts peak) {c['depth']:.2f}; strongest edge brighter than {mmax:.2f}: "
      f"{tip if tip is None else round(tip, 2)}; bootstrap {res['tip_boot']}")
    P(f"     RGB-colour stars brighter than depth - 0.3: inner {n_in_bright}, background expected {n_bg_bright:.1f}")
    return res

if __name__ == "__main__":
    P("TRG1 TRGB attempt on HAP point catalogues (A6). Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
    R = {}
    # radius: 0.5 x a26 / 2 (A6); KDG 215 has no a26 here -> 0.5 arcmin (stated, KA only)
    for name, spec in OBJ.items():
        rad = 60.0 * 0.5 * (spec[3] / 2) if spec[3] else 30.0 * 0.5 * 2
        R[name] = run(name, spec, rad)
    ka = R["KDG 215 (KA)"]
    ok = ka["tip"] is not None and abs(ka["tip"] - 24.33) <= 0.15
    P(f"  KA4 KDG 215: edge {ka['tip']} vs published 24.33 -> {'PASS' if ok else 'FAIL'} (tol 0.15)")
    R["KA4_pass"] = bool(ok)
    json.dump(R, open(os.path.join(HERE, "trg1_trgb.json"), "w"), indent=1)
    open(os.path.join(HERE, "trg1_trgb.out"), "w").write("\n".join(OUT) + "\n")
