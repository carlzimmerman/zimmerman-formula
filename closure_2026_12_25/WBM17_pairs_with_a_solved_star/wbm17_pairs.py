#!/usr/bin/env python3
"""WBM17 step 1: wide pairs in which one star (or both) carries an orbit solved by Gaia, so that the catalogue gives the motion of its centre.
Cuts and columns as in WBM8 (`wbm8_data.py`), but for the solved star. Prints counts, errors and distances only: no speed, no direction of a real pair.
Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import glob, sys
from pathlib import Path
import numpy as np
sys.dont_write_bytecode = True
REPO = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(REPO / "closure_2026_12_24" / "WBM8_blind_rebuild"))
import wbm8_data as B
P, W, SIDE = B.P, B.W, B.SIDE; OUT = REPO / "_external_data" / "wbm17"
GMAX, SHORT = 18.5, 100.0                                              # faintest star; a short orbit is one under so many days


def main():
    z = np.load(SIDE / "stage_A.npz"); ids = z["source_id"]; order = np.argsort(ids); sid = ids[order]
    where = lambda x: (lambda i: np.where(sid[i] == x, order[i], -1))(np.minimum(np.searchsorted(sid, x), len(sid) - 1))
    # stars with an orbit
    fs = sorted(glob.glob(str(W / "dr4ea1/nss_cache/NssTwoBodyOrbit/*.npz"))); Q = [np.load(f) for f in fs]; qi = np.concatenate([q["source_id"] for q in Q]); qt = np.concatenate([q["solution_type"] for q in Q]); qp = np.concatenate([q["period"] for q in Q])
    ruwe = z["ruwe"]; per = np.full(len(ids), np.nan, np.float32); m = np.isin(qt, ("Orbital", "AstroSpectroSB1")); at = where(qi[m]); g = at >= 0; per[at[g]] = qp[m][g]
    m2 = ~np.isin(qt, ("Pulsation", "VIMO", "OrbitalPoorlyConstrained")); at = where(qi[m2]); g = at >= 0; longest = np.zeros(len(ids), np.float32); np.maximum.at(longest, at[g], np.where(np.isfinite(qp[m2][g]), qp[m2][g], 1e9))
    other = np.zeros(len(ids), bool)                                    # a further companion: changed motion, two orbits, a drift in speed
    for n in ("nss_acceleration_astro", "nss_acceleration_astro_supp", "nss_non_linear_spectro", "nss_multiple_orbits", "nss_vim_fl", "bh_two_body_orbit"): k = where(np.load(W / "dr4cs1_shell/w2/rows" / (n + ".npz"))["source_id"]); other[k[k >= 0]] = True
    kind = np.zeros(len(ids), np.int8); kind[np.isfinite(per) & ~np.isfinite(ruwe) & ~other] = 1       # the main table took the solved orbit over: no RUWE of a single star
    kind[(longest > 0) & (longest < SHORT) & (ruwe < 1.4) & ~other] = 2; solved = kind > 0; per = np.where(kind == 2, longest, per)   # every solution short, image quality of a single star: the wobble averages out
    bad = np.zeros(len(ids), bool)
    for n in B.NSS: k = where(np.load(W / "dr4cs1_shell/w2/rows" / (n + ".npz"))["source_id"]); bad[k[k >= 0]] = True
    k = where(qi); bad[k[k >= 0]] = True
    print("stars", len(ids), "solved orbit in the main table", int((kind == 1).sum()), "; short orbit", int((kind == 2).sum()), "; on a list of Gaia's", int(bad.sum()))
    # the finder's pairs
    zn = np.load(W / "dr4_extract/stage_A.npz")["source_id"]; sn = np.load(W / "dr4_extract/stage_F.npz"); st = np.load(W / "dr4cs1_shell/stage_F/stage_F.npz")
    F = {k: z[k] for k in ("parallax", "parallax_error", "phot_g_mean_mag", "ipd_frac_multi_peak", "b", "pmra_error", "pmdec_error")}; av = np.load(SIDE / "AV_sfd98.npz")["av"]; keep = {}
    for smp, lo, hi, a, b, th, R in (("U", 0, 250, where(zn[sn["a"]]), where(zn[sn["b"]]), sn["th"], sn["R"]), ("R", 250, 500, st["a"], st["b"], st["th"], st["R"])):
        q = (solved[a] | solved[b]) & (a >= 0) & (b >= 0); a, b, th, R = a[q], b[q], th[q], R[q]; print(smp, "finder's pairs with a solved star", len(a))
        sw = F["phot_g_mean_mag"][a] > F["phot_g_mean_mag"][b]; a, b = np.where(sw, b, a), np.where(sw, a, b)
        p1, p2 = F["parallax"][a], F["parallax"][b]; e1, e2 = F["parallax_error"][a], F["parallax_error"][b]; d1, d2 = 1e3 / p1, 1e3 / p2; sd = np.hypot(1e3 * e1 / p1 ** 2, 1e3 * e2 / p2 ** 2); d = .5 * (d1 + d2); s = th / p1; G1, G2 = F["phot_g_mean_mag"][a], F["phot_g_mean_mag"][b]
        star = lambda i: solved[i] | ((ruwe[i] < 1.4) & ~bad[i])        # solved, or as clean as in all lanes before
        steps = (("G < %.1f" % GMAX, (G1 < GMAX) & (G2 < GMAX)), ("|b| > 15", abs(F["b"][a]) > 15), ("parallax 1 in 40", (p1 > 40 * e1) & (p2 > 40 * e2)), ("one image", (F["ipd_frac_multi_peak"][a] <= 2) & (F["ipd_frac_multi_peak"][b] <= 2)), ("other star clean or solved", star(a) & star(b)),
                 ("distances agree", abs(d1 - d2) < np.minimum(4 * sd, 8)), ("dust", (av[a] < .5) & (av[b] < .5)), ("distance", (d >= lo) & (d < hi)), ("0.3 to 30 kAU", (s > .3) & (s < 30)), ("not by chance (above 2 kAU)", (R < .01) | (s < 2)))
        ok = np.ones(len(a), bool)
        for nm, c in steps: ok &= np.nan_to_num(c).astype(bool); print("   %-28s %6d" % (nm, ok.sum()))
        keep[smp] = (a[ok], b[ok], R[ok])
    use = np.unique(np.concatenate([x for v in keep.values() for x in v[:2]])); T = {k: z[k][use] for k in ("ra", "dec", "parallax", "parallax_error", "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "bp_rp", "ruwe", "ipd_frac_multi_peak", "radial_velocity", "radial_velocity_error", "b")}; T["source_id"] = ids[use]
    c = np.load(SIDE / "corr_extract.npz"); i = np.searchsorted(sid, T["source_id"])
    for k in ("parallax_pmra_corr", "parallax_pmdec_corr"): T[k] = np.nan_to_num(c[k][i].astype(float))
    T["kind"] = kind[use]; T["per"] = np.where(solved[use], per[use], np.nan); np.savez(OUT / "stars.npz", **T); np.savez(OUT / "cand.npz", **{s + k: (np.searchsorted(use, v) if k != "R" else v) for s, t in keep.items() for k, v in zip("abR", t)}); print("stars kept", len(use))


if __name__ == "__main__": main()
