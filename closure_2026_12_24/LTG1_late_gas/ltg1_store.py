"""LTG1 store: how young are the stars of each disc? Whole-disc colour g - r (Siena atlas) for the discs with measured curves (RGO1's store) and for GSH1's discs with line widths;
star formation rates and star masses fitted to the whole galaxy's light (DESI DR1 CIGALE, on disk); break at 4000 Angstrom of the middle (SDSS, on disk, GSP2's match).
python3 -W ignore -B ltg1_store.py      prints counts and how the clocks go with each other; no speed is read here
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, csv, math; sys.dont_write_bytecode = True
for k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[k] = "1"
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.join(HERE, "..", ".."); EXT = os.path.join(REPO, "_external_data"); sys.argv = [sys.argv[0]]
sys.path[:0] = [os.path.join(REPO, *d) for d in (("closure_2026_12_23", "GSP2_ages_from_spectra"), ("closure_2026_12_22", "GSH1_gas_share_of_equal_discs"), ("closure_2026_12_22", "APF1_apertif_fresh_outer_speeds"))]
import numpy as np, gsp2 as Q, apf1_light as LI; from scipy.spatial import cKDTree; from astropy.io import fits
L10 = np.log10; S = Q.S; P_ = S.P; xyz = Q.xyz; J = LI.json.load(open(os.path.join(os.path.dirname(LI.__file__), "apf1_light.json")))["fr"]
def curves(A, names):
    D = dict(np.load(os.path.join(EXT, "rgo1_rings.npz"))); n = len(D["name"]); gr = np.full(n, np.nan); pos = np.full((n, 2), np.nan); where = {LI.key(a): i for i, a in enumerate(names) if a}
    ap = {q["AWES"]: (P_.num(q["RAJ2000"]), P_.num(q["DEJ2000"])) for q in P_.tsv(os.path.join(P_.FR, "galaxies.tsv"))}; M = P_.meta(); ok = np.isfinite(A["ra"] + A["dec"]); ix = np.flatnonzero(ok); T = cKDTree(xyz(A["ra"][ok], A["dec"][ok])); wal = {}
    for f in ("AS102.wallaby_pilot_dr1_kinmodel_cat_v01.csv", "AS102.wallaby_pdr2_kinematic_models_v01.csv"): wal.update({r["name"]: (P_.num(r["ra"]), P_.num(r["dec"])) for r in csv.DictReader(open(os.path.join(EXT, "wrb1", f)))})
    off = []
    for i, a in enumerate(D["name"]):
        if D["src"][i] == 0:
            j = where.get(LI.key(a))
            if j is not None: gr[i], pos[i] = A["gr"][j], (A["ra"][j], A["dec"][j])
            continue
        p = ap.get(a) or wal.get(a)
        if p is None: continue
        near = ix[T.query_ball_point(xyz(np.array([p[0]]), np.array([p[1]]))[0], math.radians(.1))]                       # same galaxy as in the store: the one whose light gives the listed star mass
        d = [abs(L10(.5 * A["fr"][j]) + J["c0"] + J["c1"] * (A["gr"][j] - .6) - D["ms"][i] + 2 * L10(DIST(i, D))) for j in near] if DIST(i, D) else []
        if d and np.nanmin(d) < .003: j = near[int(np.nanargmin(d))]; gr[i], pos[i] = A["gr"][j], (A["ra"][j], A["dec"][j]); off.append(np.nanmin(d))
    return D, gr, pos
def DIST(i, D):
    q = AP.get(D["name"][i]); return q if q else WD.get(D["name"][i], 0.)
if __name__ == "__main__":
    rows = list(csv.DictReader(open(LI.SGA))); a_ = [LI.light(x) for x in rows]; A = {k: np.array([a[k] for a in a_], float) for k in ("ra", "dec", "gr", "fr", "a50")}; names = [x["galaxy"] for x in rows]
    AP = {q["AWES"]: P_.num(q["Dcf4-1"]) for q in P_.tsv(os.path.join(P_.FR, "galaxies.tsv"))}
    WD = {}
    for f in ("AS102.wallaby_pilot_dr1_sourcefind_cat_v01.csv", "AS102.wallaby_pdr2_sourcecatalogue_v01.csv"): WD.update({r["name"]: P_.num(r["dist_h"]) for r in csv.DictReader(open(os.path.join(EXT, "wrb1", f)))})
    D, gr, pos = curves(A, names); s = D["src"]; print("discs with measured curves:", len(gr), "with a whole-disc colour:", {n: f"{int((np.isfinite(gr) & (s == k)).sum())} of {int((s == k).sum())}" for k, n in enumerate(("SPARC", "Apertif", "WALLABY"))}, "| new:", int((np.isfinite(gr) & (D["new"] == 1)).sum()))
    F = Q.spectra(); m = Q.fibres(np.nan_to_num(pos[:, 0]), np.nan_to_num(pos[:, 1]), np.full(len(gr), np.nan), F); m[~np.isfinite(pos[:, 0])] = -1; d4 = np.where(m >= 0, F[m, 4], np.nan)
    B = fits.open(os.path.join(EXT, "desi_dr1_bgs_groups_v1.0", "bgs-groups-dr1-v1.0.fits"), memmap=True)[1].data; bt, br, bd = np.array(B["TARGETID"]).astype("i8"), np.array(B["RA"], float), np.array(B["DEC"], float)
    C = np.load(os.path.join(EXT, "cig1", "cigale_rows.npz")); lo = (C["Z"] > .002) & (C["Z"] < .09) & np.isfinite(C["LOGM"]) & np.isfinite(C["LOGSFR"]) & (C["LOGM"] > 7) & (C["FLAG_MASSPDF"] > .2) & (C["FLAG_MASSPDF"] < 5) & (C["FLAG_SFRPDF"] > .2) & (C["FLAG_SFRPDF"] < 5); o = np.argsort(bt); j = o[np.clip(np.searchsorted(bt[o], C["TARGETID"]), 0, len(bt) - 1)]; lo &= bt[j] == C["TARGETID"]; j = j[lo]; T = cKDTree(xyz(br[j], bd[j])); ci = {k: C[k][lo] for k in ("LOGM", "LOGSFR", "LOGM_ERR", "LOGSFR_ERR", "Z")}
    def rates(ra, dec, z=None, sep=5.):
        g = np.isfinite(ra + dec); d, i = T.query(xyz(np.where(g, ra, 0), np.where(g, dec, -89))); h = g & (d * 206265 < sep); h &= (abs(ci["Z"][i] - z) < .003) if z is not None else True; return [np.where(h, ci[k][i], np.nan) for k in ("LOGM", "LOGSFR", "LOGSFR_ERR")]
    lm, ls, es = rates(pos[:, 0], pos[:, 1]); I = np.load(os.path.join(REPO, "closure_2026_12_23", "SWI2_star_discs_from_images", "swi2_light.npz")); W = {q["name"]: i for i, q in enumerate(csv.DictReader(open(os.path.join(REPO, "closure_2026_12_23", "SWI2_star_discs_from_images", "swi2_targets.csv"))))}
    oc, ic = np.full(len(gr), np.nan), np.full(len(gr), np.nan)       # colour of the outer disc (0.6 to 1 of the 26 mag axis) and of the inner disc (0.1 to 0.4), from the images
    for i, a in enumerate(D["name"]):
        k = W.get(a)
        if k is not None and I["ok"][k]: u = I["mid"]; q = lambda a, b: (lambda c, w: float((c * w).sum() / w.sum()) if w.sum() > 0 else np.nan)(I["col"][k][(u > a) & (u < b)], np.nan_to_num(I["I"][k] * u)[(u > a) & (u < b)]); ic[i], oc[i] = q(.1, .4), q(.6, 1.)
    np.savez(os.path.join(EXT, "ltg1_curves.npz"), gr=gr, ra=pos[:, 0], dec=pos[:, 1], d4=d4, lm=lm, ls=ls, es=es, outer=oc, inner=ic); print("of these with SDSS break", int(np.isfinite(d4).sum()), "with fitted rate", int(np.isfinite(ls).sum()), "with outer colour from images", int(np.isfinite(oc).sum()))
    t = S.sample(); T_ = dict(np.load(S.B.OUT)); key = {(round(float(a), 6), round(float(b), 6), round(float(c), 4)): n for n, (a, b, c) in enumerate(zip(T_["msS"], T_["mhi"] + S.HE, T_["D"])) if a == a}; j = np.array([key[(round(float(a), 6), round(float(b), 6), round(float(c), 4))] for a, b, c in zip(t["ms"], t["mg"], t["D"])]); ra, dec = A["ra"][T_["sga"][j]], A["dec"][T_["sga"][j]]
    lm, ls, es = rates(ra, dec, T_["cz"][j] / 299792.458); m = Q.fibres(ra, dec, T_["cz"][j], F); d4 = np.where(m >= 0, F[m, 4], np.nan); g = T_["gr"][j]; np.savez(os.path.join(EXT, "ltg1_widths.npz"), j=j, gr=g, d4=d4, lm=lm, ls=ls, es=es, ms=t["ms"], mg=t["mg"], x=t["x"], mb=t["mb"])
    k = np.isfinite(ls); print("discs with line widths:", len(g), "with fitted rate", int(k.sum()), "with SDSS break", int(np.isfinite(d4).sum()))
    if k.sum() > 50:
        y = ls - lm; M = np.c_[np.ones(k.sum()), g[k] - .5, lm[k] - 10]; p = np.linalg.lstsq(M, y[k], rcond=None)[0]; r = y[k] - M @ p; print("log(rate / star mass) = %.2f %+.2f (g-r - 0.5) %+.2f (log mass - 10), scatter %.2f; middle listed error of the rate %.2f; fitted less listed star mass: middle %+.3f, scatter %.3f" % (*p, 1.4826 * np.median(abs(r)), np.median(es[k]), np.median((lm - t["ms"])[k]), 1.4826 * np.median(abs((lm - t["ms"])[k] - np.median((lm - t["ms"])[k])))))
        for a, b in ((9, 9.75), (9.75, 10.25), (10.25, 10.75), (10.75, 11.5)):
            q = (t["mb"][k] >= a) & (t["mb"][k] < b); print("ordinary mass 10^%.2f-%.2f: n %d, middle log(rate / star mass) %.2f, slope of it on gas share %+.2f; on colour %+.2f per mag" % (a, b, q.sum(), np.median(y[k][q]), np.polyfit(t["x"][k][q], y[k][q], 1)[0], np.polyfit(g[k][q], y[k][q], 1)[0]))
