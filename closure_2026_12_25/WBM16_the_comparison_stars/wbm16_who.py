#!/usr/bin/env python3
"""WBM16 step 0: who the comparison stars are. Star numbers, Gaia's lists, brightness, colour, distance, image number only. No visit file is opened.
python3 -B wbm16_who.py -> wbm16_who.out ; writes _external_data/wbm16/who.npz"""
import csv, glob, os, sys
import numpy as np
from concurrent.futures import ThreadPoolExecutor
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", "..")); D = os.path.join(ROOT, "real_research/data/widebinaries/dr4ea1"); OUT = os.path.join(ROOT, "_external_data/wbm16"); os.makedirs(OUT, exist_ok=True)
S = np.load(os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract/stage_A.npz")); S = {k: S[k] for k in ("source_id", "phot_g_mean_mag", "bp_rp", "parallax", "parallax_error", "ruwe", "ipd_frac_multi_peak")}; o = np.argsort(S["source_id"]); S = {k: v[o] for k, v in S.items()}
def look(ids): q = np.minimum(np.searchsorted(S["source_id"], ids), len(o) - 1); assert (S["source_id"][q] == ids).all(); return {k: S[k][q].astype(float) for k in S if k != "source_id"}
N = np.load(os.path.join(D, "nss_p1p2.npz")); acc = np.sort(N["p1"])
def rd(f): z = np.load(f); return z["source_id"], z["solution_type"], z["period"]
with ThreadPoolExecutor(6) as p: R = list(p.map(rd, sorted(glob.glob(os.path.join(D, "nss_cache/NssTwoBodyOrbit/*.npz")))))
oid, ot, op = (np.concatenate([r[i] for r in R]) for i in range(3)); ast = np.isin(ot, ["AstroSpectroSB1", "AstroSpectroSB2", "Orbital", "OrbitalAlternative", "OrbitalPoorlyConstrained"]); YR = 365.2425
B, C = np.load(os.path.join(D, "samples_base.npz")), np.load(os.path.join(D, "samples_controls.npz")); field, ctrl, cat = B["field_order"], C["ctrl_order"], B["cat"]
def kinds(ids):
    """0 on neither list, 1 acceleration (with or without orbit), 2 orbit from positions of 3 years or more, 3 such an orbit below 3 years, 4 orbit from speeds or eclipses only"""
    a = np.isin(ids, acc); k = np.zeros(len(ids), int); k[np.isin(ids, oid[~ast])] = 4; k[np.isin(ids, oid[ast & (op < 3 * YR)])] = 3; k[np.isin(ids, oid[ast & (op >= 3 * YR)])] = 2; k[a] = 1; return k
LAB = ["on neither kind of list", "acceleration", "orbit seen in positions, 3 years or more", "the same, below 3 years", "orbit from speeds or eclipses"]
REL = os.path.join(ROOT, "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02"); rows = lambda f: list(csv.DictReader(open(os.path.join(REL, f)))); cr, rr = rows("wide_binaries_dr4.csv"), rows("nss_off_rung_dr4.csv"); have = {(r["source_id1"], r["source_id2"]) for r in cr}; gone = [r for r in rr if (r["source_id1"], r["source_id2"]) not in have]
gid = np.array([[int(r["source_id1"]), int(r["source_id2"])] for r in gone], np.int64); gv = np.array([float(r["v_perp_kms"]) / (29.7847 * np.sqrt((float(r["M1_msun"]) + float(r["M2_msun"])) / (float(r["sep_kAU"]) * 1e3))) for r in gone]); gk = kinds(gid.ravel()).reshape(-1, 2)
# Gaia's smaller lists, on disk for stars of pairs only: an acceleration of another kind counts as one (1); any other entry is 5; a pair on no list at all left the catalogue through the random draw in our own cut on speed errors, not through Gaia
from astropy.io import fits
sup = {}
for f in glob.glob(os.path.join(ROOT, "real_research/data/widebinaries/dr4_extract/nss_ids/*.fits")):
    T = [h for h in fits.open(f) if getattr(h, "columns", None)][0]; c = T.columns.names; ty = np.array(T.data["solution_type"]).astype(str) if "solution_type" in c else [""] * len(T.data)
    for s_, y in zip(np.array(T.data["source_id"], np.int64), ty): sup.setdefault(int(s_), set()).add(y)
bentype = lambda s_: any(("Accel" in y or "Jerk" in y) for y in sup.get(int(s_), ()))
for i in range(len(gid)):
    for j in (0, 1):
        if bentype(gid[i, j]): gk[i, j] = 1
        elif gk[i, j] == 0 and int(gid[i, j]) in sup: gk[i, j] = 5
byg = (gk > 0).any(1); print("pairs missing from the catalogue but for the lists: %d; on a list of Gaia %d, on none %d (fast %d)" % (len(gid), byg.sum(), (~byg).sum(), (gv[~byg] > 1.2).sum()))
Zp = {k[7:]: v for k, v in np.load(os.path.join(ROOT, "_external_data/wbm_shared/pairs.npz")).items() if k.startswith("U_main|")}; rel = {(int(r["source_id1"]), int(r["source_id2"])): r for r in cr}; two = [(rel.get((int(a_), int(b_))) or rel.get((int(b_), int(a_)))) for a_, b_ in zip(Zp["source_id1"], Zp["source_id2"])]; vz = Zp["v_perp_kms"] / (29.7847 * np.sqrt((Zp["M1_msun"] + Zp["M2_msun"]) / (Zp["sep_kAU"] * 1e3))); vr = np.array([float(r["v_perp_kms"]) / (29.7847 * np.sqrt((float(r["M1_msun"]) + float(r["M2_msun"])) / (float(r["sep_kAU"]) * 1e3))) if r else np.nan for r in two]); fac = np.nanmedian(vz / vr)
print("speeds: ours over the release's, same %d pairs: middle %.4f; gone pairs are multiplied by it: fast %d instead of %d" % (np.isfinite(vr).sum(), fac, (gv[byg] * fac > 1.2).sum(), (gv[byg] > 1.2).sum())); gid, gk, gv = gid[byg], gk[byg], gv[byg] * fac
fm, cm, pm = look(field), look(ctrl), look(cat); fk, ck = kinds(field), kinds(ctrl); clean = lambda m: (m["ruwe"] < 1.4) & (m["ipd_frac_multi_peak"] <= 2) & (m["parallax"] / m["parallax_error"] >= 40)
print("field stars %d (%d also hold parallax to 1 in 40); controls %d, of these inside our own cuts on image quality %d" % (len(field), clean(fm).sum(), len(ctrl), clean(cm).sum()))
print("%-44s %8s %10s %14s %22s" % ("Gaia's lists", "field", "controls", "inside cuts", "stars of the gone pairs"))
for i, l in enumerate(LAB): print("%-44s %8d %10d %14d %22d" % (l, (fk == i).sum(), (ck == i).sum(), ((ck == i) & clean(cm)).sum(), (gk == i).sum()))
n = 2 * (len(cr) + len(gid)); print("stars per thousand on the lists: field / our pairs before the lists:", "  ".join("%s %.1f / %.1f" % (LAB[i][:12], 1e3 * (fk == i).mean(), 1e3 * (gk == i).sum() / n) for i in (1, 2, 3, 4)))
for i in (1, 2, 3, 4): m = (gk == i).any(1); print("   gone pairs with %-44s %4d, fast %.3f" % (LAB[i], m.sum(), (gv[m] > 1.2).mean()))
m = ~((gk > 0) & (gk < 5)).any(1); print("   gone pairs on smaller lists of Gaia only        %4d, fast %.3f" % (m.sum(), (gv[m] > 1.2).mean()))
# weights that make the field look like the stars of our pairs: cells of brightness, distance, colour
ed = [np.r_[-9, np.arange(9, 17, 1.), 99], np.r_[0, 75, 125, 160, 190, 220, 1e9], np.r_[-9, .9, 1.4, 1.9, 2.4, 2.9, 99]]; cell = lambda m: np.ravel_multi_index([np.digitize(x, e) - 1 for x, e in zip((m["phot_g_mean_mag"], 1e3 / m["parallax"], np.nan_to_num(m["bp_rp"], nan=9.)), ed)], [len(e) - 1 for e in ed]); a, b = cell(fm), cell(pm); q = clean(fm); K = np.prod([len(e) - 1 for e in ed]); nf, np_ = np.bincount(a[q], minlength=K), np.bincount(b, minlength=K); w = np.where(q, (np_ / np.maximum(nf, 1))[a], 0.); lost = np_[nf == 0].sum()
print("weights: %d of %d pair stars lie in a cell without a field star; the weighted field is worth %d stars; largest weight over the middle one %.1f" % (lost, len(cat), w.sum() ** 2 / (w ** 2).sum(), w.max() / np.median(w[w > 0])))
for i in (1, 2, 3, 4): print("   per thousand, weighted field: %-42s %.1f +- %.1f" % (LAB[i], 1e3 * w[fk == i].sum() / w.sum(), 1e3 * np.sqrt((w[fk == i] ** 2).sum()) / w.sum()))
only = np.isin(ctrl, C["p4"]) & ~np.isin(ctrl, C["p1"]) & ~np.isin(ctrl, C["p2"]); teach = clean(cm) & (cm["phot_g_mean_mag"] < 17) & ~only & ~np.isin(ctrl, field) & (ck > 0); print("teachers for the gone pairs (inside our cuts, G below 17, not picked only for a changed motion, each star once): controls + field", ["%s %d + %d" % (LAB[i][:28], (teach & (ck == i)).sum(), (fk == i).sum()) for i in (1, 2, 3, 4)]); print("middle RUWE of the field's accelerations %.2f; middle brightness of the field G %.2f" % (np.median(fm["ruwe"][fk == 1]), np.median(fm["phot_g_mean_mag"])))
np.savez(os.path.join(OUT, "who.npz"), teach=teach, field=field, fk=fk, fw=w, ctrl=ctrl, ck=ck, gid=gid, gk=gk, gv=gv, fclean=q, cclean=clean(cm))
