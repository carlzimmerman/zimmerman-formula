#!/usr/bin/env python3
"""RAW13b extraction (RAW13b FROZEN_CRITERIA.md section 1, items 1-3; else RAW13 section 2 steps 1-3, 8): fine radial profiles of raw eRASS1 0.6-2.3 keV events
and vignetted exposure around every target, in the nearest tile, with the point-source / cluster masks.
Writes prof/<target>.npz. Fine bins: projected physical radius 0-7.5 Mpc, 0.02 Mpc wide (h 0.70, Om 0.30); pixels
beyond 40 arcmin are dropped. Masks stored as variants: point-source radius 0, 0.5, 1, 1.5 arcmin (cluster masks always).
    python3 -I raw13_extract.py [--centroid]     # --centroid: own X-ray centroid (step 8), mask 1 arcmin only
Read-only on raw/. Preemptible: one file per target, skipped if present."""
import json, math, os, sys, glob, signal
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.cosmology import FlatLambdaCDM
HERE = os.path.dirname(os.path.abspath(__file__)); R13 = os.path.join(os.path.dirname(HERE), "RAW13_g13a_raw_cluster_shear"); RAW = os.path.join(R13, "raw"); E1 = os.path.join(RAW, "erass1_dr1")
REPO = os.path.dirname(os.path.dirname(HERE))
COS = FlatLambdaCDM(H0=70.0, Om0=0.30)
EDGE = np.arange(0.0, 7.5 + 1e-9, 0.02); NB = len(EDGE) - 1; CAP = 40.0  # arcmin
MASKS = (0.0, 0.5, 1.0, 1.5)  # own detections (primary 1.0); DR1 Main at 1.0 stored as C_mdr1 / X_mdr1 (sweep item)
DETD = os.path.join(HERE, "tmp", "det"); os.makedirs(DETD, exist_ok=True)
CENT = "--centroid" in sys.argv
OUTD = os.path.join(HERE, "tmp", "prof_cen" if CENT else "prof"); os.makedirs(OUTD, exist_ok=True)
signal.signal(signal.SIGTERM, lambda *a: sys.exit(75))
def targets():
    d = np.load(os.path.join(REPO, "rebuild_2026_10_22", "X7_cluster_core_significance", "x7_measure_percluster.npz"))
    cat = fits.getdata(os.path.join(REPO, "real_research", "data", "erass1cl_primary_v3.2.fits"), 1)
    nm = np.array([str(x).strip() for x in cat["NAME"]]); ix = {n: i for i, n in enumerate(nm)}
    T = []
    for n, a, b, z, mg in zip(d["name"], d["ra"], d["dec"], d["z"], d["Mgas500"]):
        r = cat[ix[str(n).strip()]]
        T.append(dict(name=str(n).strip(), ra=float(a), dec=float(b), z=float(z), Mgas500=float(mg), R500=float(r["R500"]) / 1e3, kind="erass"))
    X = os.path.join(REPO, "real_research", "data", "xcop")
    for c in sorted(os.listdir(X)):
        f = os.path.join(X, c, f"{c}_fgas_profile.fits")
        if os.path.exists(f):
            h = fits.getheader(f, 1)
            T.append(dict(name="XCOP_" + c, ra=float(h["RA"]), dec=float(h["DEC"]), z=float(h["REDSHIFT"]), R500=float(h["R500"]) / 1e3, Mgas500=float("nan"), kind="xcop"))
    return T, cat
def sep_deg(ra1, de1, ra2, de2):
    r1, d1, r2, d2 = map(np.radians, (ra1, de1, ra2, de2))
    s = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(s, 0, 1))))
_TC = {}
def tile(t):
    if t in _TC: return _TC[t]
    s = f"{t:06d}"; d = os.path.join(E1, s)
    with fits.open(glob.glob(os.path.join(d, f"e?01_{s}_022_Image_c010.fits.gz"))[0], memmap=False) as h:
        ev = h["EVENTS"].data; era, ede = np.array(ev["RA"], float), np.array(ev["DEC"], float)
    with fits.open(glob.glob(os.path.join(d, f"e?01_{s}_022_ExposureMap_c010.fits.gz"))[0], memmap=False) as h:
        ex = np.array(h[0].data, float); w = WCS(h[0].header)
    _TC.clear(); _TC[t] = (era, ede, ex, w); return _TC[t]
def detect(t):
    """own point-source detection on the tile's raw 0.6-2.3 keV counts image (criteria 1.1), cached per tile.
    N15 = counts within 15" (pixel centres within 3.75 px of 4"); background: 1-3 arcmin annulus, median over 8 sectors of the
    sector surface density (a per-pixel median is 0 at these count levels; see DEPARTURES); detection P(>=N15|b) < 1e-6 and
    N15 >= 6 at a local maximum of N15 (7x7 px); point-like: (N15 - b A15) / (N(15-45") - b A(15-45)) >= 0.8 (or denominator <= 0)."""
    f = os.path.join(DETD, f"{t:06d}.npy")
    if os.path.exists(f): return np.load(f)
    from scipy.signal import fftconvolve
    from scipy.ndimage import maximum_filter
    from scipy.stats import poisson
    s = f"{t:06d}"; d = os.path.join(E1, s)
    with fits.open(glob.glob(os.path.join(d, f"e?01_{s}_022_Image_c010.fits.gz"))[0], memmap=False) as h:
        img = np.array(h[0].data, float); w = WCS(h[0].header)
    pix = abs(w.wcs.cdelt[0]) * 3600.0
    yy, xx = np.mgrid[-46:47, -46:47]; rr = np.hypot(xx, yy) * pix
    k15 = (rr <= 15.0).astype(float); k45 = (rr <= 45.0).astype(float); A15, A45 = k15.sum(), k45.sum()
    ann = (rr >= 60.0) & (rr <= 180.0); th = (np.degrees(np.arctan2(yy, xx)) % 360 // 45).astype(int)
    N15 = np.rint(fftconvolve(img, k15, mode="same")); N45 = np.rint(fftconvolve(img, k45, mode="same"))
    cand = np.argwhere((N15 >= 6) & (N15 == maximum_filter(N15, size=7)))
    P = np.pad(img, 46); out = []; taken = []
    for (y, x) in cand[np.argsort(-N15[cand[:, 0], cand[:, 1]])]:
        if any((y - a) ** 2 + (x - b) ** 2 <= 3.75 ** 2 for (a, b) in taken): continue
        cut = P[y:y + 93, x:x + 93]
        b = float(np.median([cut[ann & (th == k)].sum() / (ann & (th == k)).sum() for k in range(8)]))
        n15 = N15[y, x]
        if poisson.sf(n15 - 1, max(b * A15, 1e-12)) >= 1e-6: continue
        den = (N45[y, x] - n15) - b * (A45 - A15); num = n15 - b * A15
        if den > 0 and num / den < 0.8: continue
        taken.append((y, x)); ra, de = w.pixel_to_world_values(float(x), float(y)); out.append((float(ra), float(de)))
    out = np.array(out, float).reshape(-1, 2); np.save(f, out); return out
def cones(name):
    f = os.path.join(RAW, "erass1_dr1_main_cones", name.replace(" ", "_") + ".json")
    J = json.load(open(f)); rows = J if isinstance(J, list) else J.get("sources", J.get("data", []))
    out = []
    for r in rows:
        ext = float(r.get("EXT", r.get("ext", 0)) or 0)
        if ext == 0: out.append((float(r.get("RA", r.get("ra"))), float(r.get("DEC", r.get("dec")))))
    return np.array(out).reshape(-1, 2)
def cones_at(ra, dec):
    """random positions: the point-source mask from the cone files already fetched (union of all cones), within 0.7 deg"""
    global _ALLPS
    if "_ALLPS" not in globals():
        P = [cones(os.path.basename(f)[:-5]) for f in glob.glob(os.path.join(RAW, "erass1_dr1_main_cones", "*.json"))]
        _ALLPS = np.unique(np.round(np.vstack([p for p in P if len(p)]), 6), axis=0)
    k = sep_deg(ra, dec, _ALLPS[:, 0], _ALLPS[:, 1]) < 0.7; return _ALLPS[k]
def _uv(ra, de):
    r, d = np.radians(ra), np.radians(de); return np.c_[np.cos(d) * np.cos(r), np.cos(d) * np.sin(r), np.sin(d)]
def nearest_deg(src, ra, de):
    """angular distance (deg) from each position to the nearest source in src (N, 2); inf when src is empty"""
    if len(src) == 0 or len(ra) == 0: return np.full(len(ra), np.inf)
    from scipy.spatial import cKDTree
    dch, _ = cKDTree(_uv(src[:, 0], src[:, 1])).query(_uv(ra, de), k=1); return np.degrees(2 * np.arcsin(np.clip(dch / 2, 0, 1)))
def profile(T0, ra, dec, era, ede, ex, w, cat_rd, ps, dr1):
    z = T0["z"]; DA = COS.angular_diameter_distance(z).value  # Mpc
    amin_per_mpc = 1.0 / DA * 180 / math.pi * 60
    rmax_deg = min(CAP, 7.5 * amin_per_mpc) / 60
    cx, cy = w.world_to_pixel_values(ra, dec); pix = abs(w.wcs.cdelt[0]) if w.wcs.has_cd() is False else abs(w.wcs.cd[0, 0])
    n = int(rmax_deg / pix) + 3; x0, x1 = max(0, int(cx) - n), min(ex.shape[1], int(cx) + n + 1); y0, y1 = max(0, int(cy) - n), min(ex.shape[0], int(cy) + n + 1)
    yy, xx = np.mgrid[y0:y1, x0:x1]; pra, pde = w.pixel_to_world_values(xx.ravel(), yy.ravel())
    e = ex[y0:y1, x0:x1].ravel(); sp = sep_deg(ra, dec, pra, pde); keep = (sp <= rmax_deg) & np.isfinite(e) & (e > 0)
    pra, pde, e, sp = pra[keep], pde[keep], e[keep], sp[keep]
    om = (pix * 60) ** 2  # arcmin^2 per pixel (SIN, small field: projection area change < 1e-4 within 40 arcmin)
    sv = sep_deg(ra, dec, era, ede); ke = sv <= rmax_deg; vra, vde, sv = era[ke], ede[ke], sv[ke]
    rp = sp * 60 / amin_per_mpc; rv = sv * 60 / amin_per_mpc
    # cluster masks (other eRASS1 clusters, radius their R500), always on
    cm_p = np.zeros(len(rp), bool); cm_v = np.zeros(len(rv), bool)
    for (cra, cde, cr) in cat_rd:
        cm_p |= sep_deg(cra, cde, pra, pde) <= cr; cm_v |= sep_deg(cra, cde, vra, vde) <= cr
    out = {}
    np_p, np_v = nearest_deg(ps, pra, pde), nearest_deg(ps, vra, vde)  # distance to the nearest masked source (same rule as a loop)
    for m in MASKS:
        pm_p = cm_p.copy(); pm_v = cm_v.copy()
        if m > 0:
            pm_p |= np_p <= m / 60; pm_v |= np_v <= m / 60
        C = np.histogram(rv[~pm_v], EDGE)[0].astype(float); X = np.histogram(rp[~pm_p], EDGE, weights=e[~pm_p] * om)[0]
        out[f"C_m{m}"] = C; out[f"X_m{m}"] = X
    pm_p = cm_p | (nearest_deg(dr1, pra, pde) <= 1.0 / 60); pm_v = cm_v | (nearest_deg(dr1, vra, vde) <= 1.0 / 60)
    out["C_mdr1"] = np.histogram(rv[~pm_v], EDGE)[0].astype(float); out["X_mdr1"] = np.histogram(rp[~pm_p], EDGE, weights=e[~pm_p] * om)[0]
    out["amin_per_mpc"] = amin_per_mpc; return out
def main():
    T, cat = targets(); TL = json.load(open(os.path.join(E1, "tiles.json")))
    import importlib.util
    spec = importlib.util.spec_from_file_location("f", os.path.join(R13, "raw13_fetch.py")); F = importlib.util.module_from_spec(spec); spec.loader.exec_module(F)
    need = F.nearest_tiles()
    cra, cde, cr5, cz = np.array(cat["RA"], float), np.array(cat["DEC"], float), np.array(cat["R500"], float) / 1e3, np.array(cat["BEST_Z"], float)
    cnm = np.array([str(x).strip() for x in cat["NAME"]])
    # K1/K2 random positions (criteria section 6): 150, seed 7, in the downloaded tiles, >= 30 arcmin from any eRASS1 cluster,
    # each a copy of a random M3 cluster's (z, R500, MGAS500)
    rng = np.random.default_rng(11); tl = sorted(set(need.values())); M3 = [t for t in T if t["kind"] == "erass" and t["Mgas500"] >= 1.73e13]
    nr = 0
    while nr < 300:
        t = int(rng.choice(tl)); s = f"{t:06d}"; tra = float(s[:3]) + rng.uniform(-1.3, 1.3); tde = (float(s[3:]) - 90.0)
        tra = tra / max(math.cos(math.radians(tde)), 0.05) if False else tra
        T_ = [v for v in TL.values() for x in v["tiles"] if x["srvmap"] == t][:1]
        if not T_: continue
        x0 = [x for x in T_[0]["tiles"] if x["srvmap"] == t][0]; dde = rng.uniform(-1.3, 1.3); dra = rng.uniform(-1.3, 1.3) / math.cos(math.radians(x0["de_cen"] + dde))
        ra, de = (x0["ra_cen"] + dra) % 360, x0["de_cen"] + dde; c = M3[int(rng.integers(len(M3)))]
        if np.min(sep_deg(ra, de, cra, cde)) < 1.0: continue
        nm = f"RAND_{nr:03d}"; T.append(dict(name=nm, ra=ra, dec=de, z=c["z"], R500=c["R500"], Mgas500=c["Mgas500"], kind="rand", copy=c["name"])); need[nm] = t; nr += 1
    order = sorted([t for t in T if t["name"] in need and (not CENT or t["kind"] != "rand")], key=lambda t: need[t["name"]])
    SH = [a for a in sys.argv if a.startswith("--shard=")]  # --shard=k/n: every n-th target from k (parallel workers; files are per target)
    if SH: k_, n_ = map(int, SH[0][8:].split("/")); order = order[k_::n_]
    for T0 in order:
        f = os.path.join(OUTD, T0["name"].replace(" ", "_") + ".npz")
        if os.path.exists(f): continue
        s_ = f"{need[T0['name']]:06d}"
        if len(glob.glob(os.path.join(E1, s_, f"e?01_{s_}_022_*_c010.fits.gz"))) < 2: continue  # tile not fetched yet (run again later)
        era, ede, ex, w = tile(need[T0["name"]]); ra, dec = T0["ra"], T0["dec"]
        if CENT:  # step 8: iterative mean position within 0.5 Mpc, 10 iterations
            DA = COS.angular_diameter_distance(T0["z"]).value; rr = 0.5 / DA * 180 / math.pi
            for _ in range(10):
                k = sep_deg(ra, dec, era, ede) <= rr
                if k.sum() < 3: break
                dra = ((era[k] - ra + 180) % 360 - 180) * math.cos(math.radians(dec)); ra = ra + float(np.mean(dra)) / math.cos(math.radians(dec)); dec = float(np.mean(ede[k]))
        # other catalogue clusters within 45 arcmin (exclude the target itself and X-COP's own eRASS1 entry within 3 arcmin)
        s = sep_deg(T0["ra"], T0["dec"], cra, cde); near = (s < 1.5) & (s > 0.05) & (cnm != T0["name"])
        cat_rd = []
        for j in np.where(near)[0]:
            if not (cz[j] > 0): continue
            da = COS.angular_diameter_distance(cz[j]).value; cat_rd.append((cra[j], cde[j], 3.0 * cr5[j] / da * 180 / math.pi))  # 3 R500 (criteria 1.2)
        dr1 = cones(T0["name"]) if T0["kind"] != "rand" else cones_at(ra, dec)
        DA0 = COS.angular_diameter_distance(T0["z"]).value; ex0 = 0.1 * T0["R500"] / DA0 * 180 / math.pi
        ps = detect(need[T0["name"]]); ds = sep_deg(ra, dec, ps[:, 0], ps[:, 1]) if len(ps) else np.zeros(0)
        ps = ps[(ds <= CAP / 60 + 0.05) & (ds > ex0)]  # not within 0.1 R500 of the centre (criteria 1.1)
        O = profile(T0, ra, dec, era, ede, ex, w, cat_rd, ps, dr1)
        off = sep_deg(T0["ra"], T0["dec"], ra, dec) * 60 / O["amin_per_mpc"] * 1e3  # kpc
        np.savez(f + f".{os.getpid()}.tmp.npz", tile=need[T0["name"]], ra=ra, dec=dec, off_kpc=off, n_ps=len(ps), n_dr1=len(dr1), n_cm=len(cat_rd), **{k: v for k, v in T0.items() if k not in ("name", "copy", "ra", "dec")}, cat_ra=T0["ra"], cat_dec=T0["dec"], copy=T0.get("copy", ""), name=T0["name"], **O)
        os.replace(f + f".{os.getpid()}.tmp.npz", f); print(T0["name"], need[T0["name"]], f"off {off:.0f} kpc", int(O["C_m1.0"][:int(1.0 / 0.02)].sum()), flush=True)
if __name__ == "__main__":
    main()
