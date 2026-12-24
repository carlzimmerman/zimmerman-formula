#!/usr/bin/env python3
"""WBM7, step 1: which wide pairs lie on disk that our samples left out, and why.  No speed and no direction of motion is computed here.
  python3 -B wbm7_inventory.py master OUT     every pair of the pair finder at 2 to 60 kAU with its cuts    -> OUT/master.npz
  python3 -B wbm7_inventory.py groups OUT     the groups                                                     -> wbm7_inventory.json / .out
Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import csv, glob, json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "prep_2026/gaia_dr4_prep"))
import wide_binary_pipeline as wbp  # noqa: E402
W = os.path.join(ROOT, "real_research/data/widebinaries"); SH = os.path.join(W, "dr4cs1_shell"); EXT = os.path.join(SH, "side/real_research/data/widebinaries/dr4_extract")
SHARED = os.path.join(ROOT, "_external_data/wbm_shared"); FOOT = {"canonical": wbp.A0_CAN, "alt": wbp.A0_ALT}
STAR = ("source_id", "ra", "dec", "parallax", "parallax_error", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "phot_g_mean_mag", "bp_rp", "ruwe", "ipd_frac_multi_peak", "radial_velocity", "radial_velocity_error", "b", "l")


def nss_flags(s1, s2):
    """the registered reading of the non-single-star cut (A17 primary), from ESA's full lists on disk."""
    ids = np.unique(np.r_[s1, s2]); bad = np.zeros(len(ids), bool); own = {(min(x, y), max(x, y)) for x, y in zip(s1.tolist(), s2.tolist())}; pair_bad = np.zeros(len(s1), bool); D = os.path.join(SH, "w2/rows")

    def mark(x):
        i = np.clip(np.searchsorted(ids, x), 0, len(ids) - 1); i = i[ids[i] == x]; bad[i] = True
    for t in ("bh_two_body_orbit", "nss_acceleration_astro", "nss_acceleration_astro_supp", "nss_multiple_orbits", "nss_multiple_orbits_supp", "nss_non_linear_spectro", "nss_two_body_orbit", "nss_two_body_orbit_supp", "nss_vim_fl",
              "rv_combined_orbital_solutions", "rv_constrained_multiple_systems", "rv_constrained_single_systems", "rvs_two_body_orbit"):
        mark(np.load(os.path.join(D, t + ".npz"))["source_id"])
    own_bad = set()
    for t in ("nss_resolved_pair", "nss_resolved_pair_supp", "resolved_pair_orbit"):
        z = np.load(os.path.join(D, t + ".npz")); x, y = z["source_id"], z["source_id_secondary"]; hit = np.isin(x, ids) | np.isin(y, ids); x, y = x[hit], y[hit]
        typ = z["solution_type_dict"][z["solution_type"][hit]] if "solution_type" in z.files else np.array(["orbit"] * len(x))
        for p, q, k in zip(x.tolist(), y.tolist(), typ.tolist()):
            key = (min(p, q), max(p, q))
            if key in own:
                if k not in ("ResolvedPairFixed", "ResolvedPairLinear"):
                    own_bad.add(key)
            else:
                mark(np.array([p, q]))
    f = lambda x: bad[np.searchsorted(ids, x)]
    return f(s1) | f(s2) | np.array([(min(x, y), max(x, y)) in own_bad for x, y in zip(s1.tolist(), s2.tolist())])


def derived(S, a, b, th):
    p1, p2 = S["parallax"][a], S["parallax"][b]; e1, e2 = S["parallax_error"][a], S["parallax_error"][b]; d1, d2 = 1000 / p1, 1000 / p2; d = (d1 + d2) / 2; sep = d1 * th / 1000
    G1, G2 = S["phot_g_mean_mag"][a].astype(float), S["phot_g_mean_mag"][b].astype(float); mg1, mg2 = (g - 5 * np.log10(d / 10) for g in (G1, G2)); M1, M2 = wbp.mass_of_MG(mg1), wbp.mass_of_MG(mg2); M = M1 + M2
    vc = np.sqrt(wbp.G * M * wbp.MSUN / (sep * wbp.KAU)) / 1e3
    pm = np.sqrt((S["pmra_error"][a] ** 2 + S["pmdec_error"][a] ** 2 + S["pmra_error"][b] ** 2 + S["pmdec_error"][b] ** 2) / 2)           # one direction
    return dict(d=d, sep=sep, G1=G1, G2=G2, mg1=mg1, mg2=mg2, M1=M1, M2=M2, gN=wbp.G * M * wbp.MSUN / (sep * wbp.KAU) ** 2, vc=vc, sv=4.74047 * pm * d / 1000 / vc, sn=np.minimum(p1 / e1, p2 / e2),
                sd=np.hypot(1000 * e1 / p1 ** 2, 1000 * e2 / p2 ** 2), dd=np.abs(d1 - d2), dz=np.abs(p1 - p2) / np.hypot(e1, e2), th=th)


def master(out):
    Z = np.load(os.path.join(EXT, "stage_A.npz")); S = {k: Z[k] for k in STAR}; F = np.load(os.path.join(SH, "stage_F/stage_F.npz")); av = np.load(os.path.join(EXT, "AV_sfd98.npz"))["av"]
    a, b, th, R = F["a"], F["b"], F["th"], F["R"]; q = 1000 / S["parallax"][a] * th / 1000; m = (q > 2) & (q < 60); a, b, th, R = a[m], b[m], th[m], R[m]; D = derived(S, a, b, th); T = dict(D, R=R, a=a, b=b)
    for n, k in (("1", a), ("2", b)):
        for f in STAR:
            T[f + n] = S[f][k]
        T["av" + n] = av[k]
    e = np.hypot(T["radial_velocity_error1"], T["radial_velocity_error2"]); T["rv_bad"] = np.isfinite(T["radial_velocity1"]) & np.isfinite(T["radial_velocity2"]) & (np.abs(T["radial_velocity1"] - T["radial_velocity2"]) > np.maximum(3 * e, 3 * T["vc"]))
    T["nss"] = nss_flags(T["source_id1"], T["source_id2"])
    P = np.load(os.path.join(SHARED, "pairs.npz")); used, stars = set(), set()
    for s in ("U_main", "R_main", "U_registered", "R_registered"):
        x, y = P[s + "|source_id1"].tolist(), P[s + "|source_id2"].tolist(); used |= {(min(p, q), max(p, q)) for p, q in zip(x, y)}; stars |= set(x) | set(y)
    T["used"] = np.array([(min(x, y), max(x, y)) in used for x, y in zip(T["source_id1"].tolist(), T["source_id2"].tolist())]); T["star_used"] = np.isin(T["source_id1"], np.array(sorted(stars))) | np.isin(T["source_id2"], np.array(sorted(stars)))
    print("pairs of the finder at 2 to 60 kAU:", len(a), " used before:", int(T["used"].sum()), "of", len(used), " pairs sharing a star with a used one but not used:", int((T["star_used"] & ~T["used"]).sum()))
    np.savez(os.path.join(out, "master.npz"), **T)


def shifted(out):
    """unrelated pairs: the pair finder's 30 shifted skies (El-Badry's way), at 2 to 60 kAU, with the same formulas.  Each sky stands for one draw of the chance pairs."""
    Z = np.load(os.path.join(EXT, "stage_A.npz")); S = {k: Z[k] for k in STAR if k not in ("ra", "dec")}; av = np.load(os.path.join(EXT, "AV_sfd98.npz"))["av"]; L = []
    for r in range(30):
        E = np.load(os.path.join(SH, "stage_E", "stage_E_r%02d.npz" % r)); a, b, th = E["a"], E["b"], E["th"]; q = th / S["parallax"][a]; m = (q > 2) & (q < 60) & (S["ruwe"][a] < 1.4) & (S["ruwe"][b] < 1.4); a, b, th = a[m], b[m], th[m]; D = derived(S, a, b, th); D.update(a=a, b=b, r=np.full(len(a), r))
        L.append(D)
    T = {k: np.concatenate([x[k] for x in L]) for k in L[0]}
    for n, k in (("1", T["a"]), ("2", T["b"])):
        for f in STAR:
            if f not in ("ra", "dec"):
                T[f + n] = S[f][k]
        T["av" + n] = av[k]
    e = np.hypot(T["radial_velocity_error1"], T["radial_velocity_error2"]); T["rv_bad"] = np.isfinite(T["radial_velocity1"]) & np.isfinite(T["radial_velocity2"]) & (np.abs(T["radial_velocity1"] - T["radial_velocity2"]) > np.maximum(3 * e, 3 * T["vc"]))
    T["nss"] = np.zeros(len(T["a"]), bool); T["used"] = np.zeros(len(T["a"]), bool); np.savez(os.path.join(out, "shifted.npz"), **T); print("chance pairs, 30 skies, 2 to 60 kAU, RUWE below 1.4:", len(T["a"]))


def quality(T):
    """cuts that say a star or a pair is not what we need: kept for every group."""
    nov = ~(np.isfinite(T["radial_velocity1"]) | np.isfinite(T["radial_velocity2"])); th = T["sep"] * 1e3 / 206264.8 / T["d"]; wd = np.zeros(len(T["d"]), bool); gi = wd.copy()
    for n in "12":
        col = np.nan_to_num(T["bp_rp" + n], nan=99.); wd |= T["mg" + n] > 3.25 * col + 9.625; gi |= (T["mg" + n] < 4) & (col > .95)
    q = {"RUWE below 1.4": (T["ruwe1"] < 1.4) & (T["ruwe2"] < 1.4), "one light peak": (T["ipd_frac_multi_peak1"] <= 2) & (T["ipd_frac_multi_peak2"] <= 2), "radial speeds agree": ~T["rv_bad"], "not in Gaia's lists of double stars": ~T["nss"],
         "no white dwarf": ~wd, "no giant": ~gi & np.isfinite(T["bp_rp1"]) & np.isfinite(T["bp_rp2"]), "mass relation reaches (MG below 11.1, mass below 4.31)": (T["mg1"] < 11.1) & (T["mg2"] < 11.1) & (T["M1"] + T["M2"] < 4.31),
         "line-of-sight speed known or harmless": ~nov | (40 * th / T["vc"] < .1), "parallaxes agree to 4 errors": T["dd"] < 4 * T["sd"]}
    if "R" in T:
        q["not flagged as unrelated"] = ~(T["R"] >= .01)
    return q


def oldlike(T):
    return (np.abs(T["b1"]) > 15) & (T["G1"] < 17) & (T["G2"] < 17) & (T["d"] < 500) & (T["sn"] >= 40)


def chosen(T, svmax=.2):
    """the frozen choice (FROZEN_CRITERIA.md)."""
    m = np.all(list(quality(T).values()), 0) & (T["sep"] < 30) & (T["av1"] < .5) & (T["av2"] < .5) & (T["sn"] >= 20) & (T["d"] < 550) & (T["sv"] < svmax) & ~T["used"]
    return m & (~oldlike(T) | (T["dd"] >= 8) | (T["sv"] >= .1))


def groups(out):
    T = dict(np.load(os.path.join(out, "master.npz"))); X = dict(np.load(os.path.join(out, "shifted.npz"))); gm = lambda T: np.maximum(T["G1"], T["G2"]); Q, QX = quality(T), quality(X); q, qx = (np.all(list(v.values()), 0) for v in (Q, QX)); J = {}; new = ~T["used"]
    base = lambda T: (T["sep"] < 30) & (T["sn"] >= 20) & (T["d"] < 550) & (T["av1"] < .5) & (T["av2"] < .5)
    but = lambda skip: (lambda T: np.all([v for k, v in quality(T).items() if k not in skip], 0))
    G = {"the 20,472 pairs of all earlier readings (and 177 of the registered lists)": None,
         "10 to 15 degrees from the plane": lambda T: base(T) & (np.abs(T["b1"]) < 15), "parallax over error 20 to 40": lambda T: base(T) & (T["sn"] < 40),
         "G 17 to 18, under 250 pc": lambda T: base(T) & (gm(T) >= 17) & (gm(T) < 18) & (T["d"] < 250), "G 17 to 18, 250 to 550 pc": lambda T: base(T) & (gm(T) >= 17) & (gm(T) < 18) & (T["d"] >= 250),
         "G 18 to 19": lambda T: base(T) & (gm(T) >= 18) & (gm(T) < 19), "500 to 550 pc": lambda T: base(T) & (T["d"] >= 500),
         "lost to the cut on the speed's error": lambda T: base(T) & oldlike(T) & (T["dd"] < 8), "lost to the 8 pc cut on the two distances": lambda T: base(T) & oldlike(T) & (T["dd"] >= 8),
         "behind dust (A_V above 0.5)": lambda T: (T["sep"] < 30) & (T["sn"] >= 20) & (T["d"] < 550) & ~((T["av1"] < .5) & (T["av2"] < .5)), "30 to 60 thousand au": lambda T: (T["sep"] >= 30) & (T["sn"] >= 20) & (T["d"] < 550) & (T["av1"] < .5) & (T["av2"] < .5)}
    odd = {"with a white dwarf": ("no white dwarf", "mass relation reaches (MG below 11.1, mass below 4.31)"), "with a giant": ("no giant",), "very faint stars (MG above 11.1), no white dwarf": ("mass relation reaches (MG below 11.1, mass below 4.31)",), "RUWE above 1.4 or two light peaks": ("RUWE below 1.4", "one light peak"),
           "in Gaia's lists of double stars, or radial speeds differ": ("not in Gaia's lists of double stars", "radial speeds agree"), "flagged as unrelated (known only for the old far sample)": ("not flagged as unrelated",)}
    print("%-76s %7s %6s %6s | %7s %6s %6s %6s %8s %6s %6s" % ("group (the groups overlap)", "pairs", "can", "alt", "sv<0.2", "can", "alt", "sv", "chance %", "err c", "err a"))

    def row(name, m, mx):
        w = {f: T["gN"] < FOOT[f] for f in FOOT}; wx = X["gN"] < FOOT["alt"]; g = m & (T["sv"] < .2); nx = (mx & wx & (X["sv"] < .2)).sum() / 30; s = T["sv"][g & w["alt"]]; n = {f: int((g & w[f]).sum()) for f in FOOT}
        e = {f: 1.5 * np.sqrt(np.mean((1 + (T["sv"][g & w[f]] / .35) ** 2) ** 2) / max(n[f], 1)) / B if n[f] else np.nan for f, B in (("canonical", .163), ("alt", .195))}         # scaled from WBM2's own scatter
        r = dict(pairs=int(m.sum()), deep={f: int((m & w[f]).sum()) for f in FOOT}, good=int(g.sum()), good_deep=n, median_error=float(np.median(s)) if len(s) else None, chance_share=float(nx / max(n["alt"], 1)), error_of_share={f: float(e[f]) for f in FOOT}); J[name] = r
        print("%-76s %7d %6d %6d | %7d %6d %6d %6.3f %8.2f %6.2f %6.2f" % (name, r["pairs"], r["deep"]["canonical"], r["deep"]["alt"], r["good"], n["canonical"], n["alt"], r["median_error"] or 0, 100 * r["chance_share"], e["canonical"], e["alt"]))
    for k, f in G.items():
        row(k, T["used"] if f is None else q & new & f(T), qx & f(X) if f else np.zeros(len(X["d"]), bool))
    for k, skip in odd.items():
        o = but(skip); bad = lambda T, Q: ~np.all([Q[s] for s in skip if s in Q and not (k.startswith("with a white") and s.startswith("mass"))] or [np.ones(len(T["d"]), bool)], 0)
        row(k, o(T) & new & base(T) & bad(T, Q) & (Q["no white dwarf"] if k.startswith("very") else True), o(X) & base(X) & bad(X, QX) & (QX["no white dwarf"] if k.startswith("very") else True))
    for sv in (.15, .2, .3):
        row("CHOICE, error of the scaled speed below %.2f" % sv, chosen(T, sv), chosen(X, sv))
    m = chosen(T); print("in the choice: stars also in a used pair:", int((m & T["star_used"]).sum()), "  each star in one pair only:", len(np.unique(np.r_[T["source_id1"][m], T["source_id2"][m]])) == 2 * m.sum()); C = np.load(os.path.join(EXT, "stage_C.npz")); Dd = np.load(os.path.join(EXT, "stage_D.npz")); k = "a" if "a" in C.files else C.files[0]
    s = 1 / np.load(os.path.join(EXT, "stage_A.npz"))["parallax"]; f = lambda Z: int(((s[Z["a"]] * Z["th"] > 2) & (s[Z["a"]] * Z["th"] < 30)).sum()); J["third star or cluster nearby"] = [f(C), f(Dd)]; print("pairs at 2 to 30 kAU before / after the finder's own cleaning of triples and clusters:", *J["third star or cluster nearby"])
    json.dump(J, open(os.path.join(HERE, "wbm7_inventory.json"), "w"), indent=1)


if __name__ == "__main__":
    {"master": master, "shifted": shifted, "groups": groups}[sys.argv[1]](sys.argv[2])
