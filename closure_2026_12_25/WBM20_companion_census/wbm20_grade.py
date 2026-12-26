"""WBM20 step 10: the graded table. Every star of all 57,249 wide pairs, and of the reading's close pairs, with every sign of a companion we hold, and a grade:
 3 CONFIRMED  a companion seen as a star of its own within 2 thousand au (same distance, motion of a bound star), or an orbit, a curved path or a speed orbit solved by Gaia DR4
 2 STRONG     RUWE > 1.4 | two peaks in more than 10 % of its images | motion changed by over 4 errors from DR3 to DR4 | path bends visit by visit, D > 30 (WBM15, second program)
 1 WEAK       RUWE 1.2 to 1.4 | two peaks 3 to 10 % | changed by 3 to 4 errors | D 13.8 to 30 | in Gaia's list of suspected multiples | too bright for its colour by 0.45 mag against its partner
 0 CLEAN      none of these. How many of the five kinds of test a star has had is kept (`tests`).
No speed is used or kept. argv: table | count. The table stays outside the public folder. Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
from wbm20_flags import *
SOLVED = ("two_body_orbit", "two_body_orbit_supp", "rvs_two_body_orbit", "rv_combined_orbital_solutions", "rv_constrained_multiple_systems", "acceleration_astro", "acceleration_astro_supp", "non_linear_spectro", "multiple_orbits", "multiple_orbits_supp", "resolved_pair_orbit", "vim_fl"); SUSPECT = ("multiplicity", "resolved_pair", "resolved_pair_supp")


def table():
    z = np.load(OUT / "census.npz"); A = np.load(B.SIDE / "stage_A.npz"); S = A["source_id"]; pr = np.load(OUT / "pairs_read.npz"); x3 = np.load(OUT / "third_extra.npz"); ida, idb = np.r_[z["id1"], S[pr["i"]]], np.r_[z["id2"], S[pr["j"]]]; ids = np.unique(np.r_[ida, idb]); o = np.argsort(S); at = o[np.searchsorted(S, ids, sorter=o)]; assert np.array_equal(S[at], ids); n = len(ids); c = {k: A[k][at].astype(float) for k in ("phot_g_mean_mag", "bp_rp", "ruwe", "ipd_frac_multi_peak", "parallax")}; T = dict(id=ids, G=c["phot_g_mean_mag"], bp_rp=c["bp_rp"], ruwe=c["ruwe"], peaks=c["ipd_frac_multi_peak"], d=1e3 / c["parallax"])
    find = lambda x: (np.clip(np.searchsorted(ids, x), 0, n - 1), np.isin(x, ids)); gm = A["phot_g_mean_mag"]; ho, co, th = np.r_[z["c_host"], x3["host"]], np.r_[z["c_comp"], x3["comp"]], np.r_[z["c_th"], x3["th"]]; hid, cid, dg = S[ho], S[co], gm[co] - gm[ho]; partner = {}
    for a, b in zip(ida.tolist(), idb.tolist()): partner.setdefault(a, set()).add(b); partner.setdefault(b, set()).add(a)
    T["comp_th"] = np.full(n, np.nan); T["comp_dG"] = np.full(n, np.nan); T["comp_id"] = np.zeros(n, np.int64); k = np.searchsorted(ids, hid)
    for i, t, g, q in sorted(zip(k.tolist(), th.tolist(), dg.tolist(), cid.tolist()), key=lambda r: -r[1]):
        if partner[int(ids[i])] == {q}: continue                            # the only partner is no third star; a star with two partners is in a triple
        T["comp_th"][i], T["comp_dG"][i], T["comp_id"][i] = t, g, q
    L = listed(ids); T["solved"] = np.any([L[k] for k in SOLVED if k in L], 0); T["suspect"] = np.any([L[k] for k in SUSPECT if k in L], 0)
    T["change"] = np.full(n, np.nan); sg = np.load(REPO / "_external_data" / "wbm6" / "signs.npz"); ps = np.load(REPO / "_external_data" / "wbm_shared" / "pairs.npz")
    for s in "UR":
        for m in "12": i, ok = find(ps["%s_main|source_id%s" % (s, m)]); T["change"][i[ok]] = np.fmax(T["change"][i[ok]], sg[s + "_chi"][ok])  # a change of the pair: it marks both stars
    D2 = np.load(REPO / "_external_data" / "wbm15_second" / "stars.npz"); sid2 = second_ids(); T["bend"] = np.full(n, np.nan); i, ok = find(sid2); T["bend"][i[ok]] = D2["D"][ok]
    MG = T["G"] - 5 * np.log10(T["d"] / 10); q = (T["d"] < 250) & (T["ruwe"] < 1.1) & (T["bp_rp"] > .8) & (T["bp_rp"] < 3.2) & (MG > 4.3); e = np.arange(.8, 3.25, .05); mid = [np.median(MG[q & (T["bp_rp"] >= a) & (T["bp_rp"] < a + .05)]) for a in e[:-1]]; off = np.where((T["bp_rp"] > .8) & (T["bp_rp"] < 3.2) & (MG > 3.6), MG - np.interp(T["bp_rp"], e[:-1] + .025, mid), np.nan); T["bright"] = np.full(n, np.nan); i, j = np.searchsorted(ids, ida), np.searchsorted(ids, idb); T["bright"][i] = off[i] - off[j]; T["bright"][j] = off[j] - off[i]
    r, p, x, b = T["ruwe"], T["peaks"], T["change"], T["bend"]; g = np.zeros(n, int); g[(r > 1.2) | (p > 2) | (x > 11.83) | (b > 13.8) | T["suspect"] | ((T["bright"] < -.45) & (off < -.25))] = 1; g[(r > 1.4) | (p > 10) | (x > 19.33) | (b > 30)] = 2; g[np.isfinite(T["comp_th"]) | T["solved"]] = 3; T["grade"] = g; T["tests"] = np.isfinite(r).astype(int) + np.isfinite(p) + np.isfinite(x) + np.isfinite(b) + np.isfinite(T["bright"]); np.savez(OUT / "graded_stars.npz", **T); print("stars graded:", n, {k: int((g == v).sum()) for k, v in dict(confirmed=3, strong=2, weak=1, clean=0).items()})


def second_ids():
    """star ids of WBM15's second program, in the order of its table"""
    f = OUT / "second_ids.npy"
    if not f.exists():
        import subprocess; h = REPO / "closure_2026_12_24" / "WBM15_hidden_stars_visit_by_visit" / "second_program"; r = subprocess.run([sys.executable, "-B", "-c", "import sys; sys.path.insert(0, %r); from s2_lib import *; A = load(); print([(k, v.shape) for k, v in A.items() if v.dtype == np.int64]); np.save(%r, A['ids'])" % (str(h), str(f))], capture_output=True, text=True); print(r.stdout[-400:], r.stderr[-400:])
    return np.load(f)


if __name__ == "__main__":
    if sys.argv[1] == "table": table()
    T = np.load(OUT / "graded_stars.npz"); g, ids = T["grade"], T["id"]; new = g == 2; print("signs held by star: resolved companion %d | solved by Gaia %d | RUWE > 1.4 %d | peaks > 10 %% %d | changed 4 errors %d | bend over 30 %d | suspected list %d | too bright %d" % (np.isfinite(T["comp_th"]).sum(), T["solved"].sum(), (T["ruwe"] > 1.4).sum(), (T["peaks"] > 10).sum(), (T["change"] > 19.33).sum(), (T["bend"] > 30).sum(), T["suspect"].sum(), (T["bright"] < -.45).sum())); print("strong sign and neither a resolved nor a solved companion (candidates):", int(new.sum()), "| of these with two or more strong signs:", int((new & (((T["ruwe"] > 1.4).astype(int) + (T["peaks"] > 10) + (T["change"] > 19.33) + (T["bend"] > 30)) >= 2)).sum()))
    sys.path.insert(0, str(HERE.parent / "WBM18_a_reading_without_orbit_shapes")); from wbm18_known import sample; import wbm18_lib as W18
    for nm in ("old", "solved", "new"):
        D = sample(nm); wk = {f: D["gN"] / W18.W.A0[f] < 1 for f in ("can", "alt")}; G2 = np.stack([np.where(np.isin(D[k], ids), g[np.clip(np.searchsorted(ids, D[k]), 0, len(ids) - 1)], -1) for k in ("id1", "id2")], 1); w = G2.max(1); wide = D["s"] > 2
        for f in wk: q = wk[f]; print("%-7s %-9s weak-pull pairs %5d | worst grade: clean %d, weak sign %d, strong %d, confirmed %d, star not in the table %d | median error over circular speed %.3f" % (nm, f, q.sum(), *[(w[q] == v).sum() for v in (0, 1, 2, 3)], (G2[q] < 0).any(1).sum(), np.median(D["err"][q])))
