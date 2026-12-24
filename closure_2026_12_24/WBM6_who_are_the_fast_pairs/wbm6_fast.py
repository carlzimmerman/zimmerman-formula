#!/usr/bin/env python3
"""WBM6 part A: who are the fast pairs (rules: FROZEN_CRITERIA.md)?
  python3 -B wbm6_fast.py known SHARED OUT     K2: hidden stars planted in made-up pairs come back; none planted, no sign shows   -> wbm6_fast_known.json
  python3 -B wbm6_fast.py real SHARED OUT      the real pairs                                                                 -> wbm6_fast.json
Lines fixed before the real pairs were read: RUWE > 1.1; radial-speed error and brightness 2 widths; change of motion chi2 > 11.83; radial speeds of the two stars 3 km/s and 3 errors apart (floor 0.3 km/s);
excess noise > 0.1 mas; off the main sequence 1.5 mag. Information only; kappa = 1/2 FITTED; footings never pooled."""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
from scipy.optimize import linear_sum_assignment
from scipy.spatial import cKDTree
from scipy.stats import fisher_exact, mannwhitneyu, norm
HERE = os.path.dirname(os.path.abspath(__file__)); FAST, SLOW, NTW, NBOOT = 1.2, .8, 4, 2000


def twins(f, k, P):
    """NTW slow twins for every fast pair, none twice: nearest first by assignment, one round after another. (400 nearest candidates each.)"""
    T = []; left = k.copy()
    for _ in range(NTW):
        D = np.sqrt(((P[f][:, None] - P[left][None]) ** 2).sum(2)); a, b = linear_sum_assignment(D); t = np.zeros(len(f), int); t[a] = left[b]; T.append(t); left = np.setdiff1d(left, t)
    return np.stack(T, 1)


def seen_chance(vt, info, cov, rng, sig=1.0, noise=True):
    """chance that a hidden star which makes a pair fast shows RUWE > 1.1 or a changed motion (the star's own part, without what twins show)."""
    ru, dv = info[..., 0], info[..., 1:3]; h = np.isfinite(ru) & (vt > FAST); ru = np.sqrt(1 + (ru ** 2 - 1) / sig ** 2); k, i = np.nonzero(h); L = np.linalg.cholesky(np.where(np.isfinite(cov), cov, np.eye(2)))[i]; x = dv[k, i] + np.einsum("nij,nj->ni", L, rng.standard_normal((len(i), 2)))
    c = np.einsum("ni,nij,nj->n", x, np.linalg.inv(np.where(np.isfinite(cov), cov, np.eye(2)))[i], x) > 11.829; a = ru[k, i] > 1.1; return float((a | c).mean()), float(a.mean()), float(c.mean()), h


def share(p, t, m, n, nN):
    """share of the excess. m = (chance that a fast-making hidden star shows a sign, signs of hidden stars among slow twins and number of fast pairs with a hidden star in the made-up skies).
    Twins hold hidden stars too, in step with those in the fast pairs (DEPARTURES 1): p = b + (1 - b) eps h / n, t = b + (1 - b) x0 h / h0, solved for h and b."""
    eps, x0, h0 = m; b, h = t, 0.0
    for _ in range(60):
        h = (p - b) / ((1 - b) * eps) * n; x = min(max(x0 * h / h0, 0), .9 * t); b = (t - x) / (1 - x)
    return h / (n - nN)


def model(vt, info, cov, P, rng, sig=1.0, skies=8):
    """the three numbers of `share` from made-up skies, and the parts of the first."""
    e = seen_chance(vt, info, cov, rng, sig); h0 = float(e[3].sum(1).mean()); x = []; c0 = np.where(np.isfinite(cov), cov, np.eye(2)); L, Ci = np.linalg.cholesky(c0), np.linalg.inv(c0)
    for k in range(skies):
        T = twins(np.flatnonzero(vt[k] > FAST), np.flatnonzero(vt[k] < SLOW), P).ravel(); ru = np.sqrt(1 + (np.nan_to_num(info[k, T, 0], nan=1.) ** 2 - 1) / sig ** 2); d = info[k, T, 1:3]; h = np.isfinite(d[:, 0]); y = np.nan_to_num(d) + np.einsum("nij,nj->ni", L[T], rng.standard_normal((len(T), 2))); x.append((h & ((ru > 1.1) | (np.einsum("ni,nij,nj->n", y, Ci[T], y) > 11.829))).mean())
    return (e[0], float(np.mean(x)), h0), e[:3]


def known(shared, out):
    A = np.load(os.path.join(out, "skyA.npz")); S = np.load(os.path.join(out, "signs.npz")); Z = np.load(os.path.join(shared, "pairs.npz")); J = {}; rng = np.random.default_rng(9)
    for s in "UR":
        P = props(Z, S, s); nN = (A[s + "_N_vt"] > FAST).sum(1).mean(); cov = S[s + "_covchange"]; have = np.isfinite(cov[:, 0, 0]); Li = np.linalg.cholesky(np.where(np.isfinite(cov), cov, np.eye(2))); Ci = np.linalg.inv(np.where(np.isfinite(cov), cov, np.eye(2)))
        for kind in ("mix", "slow"):
            eps, _ = model(A["%s_%s_vt" % (s, kind)][24:], A["%s_%s_info" % (s, kind)][24:], cov, P, rng); r = []
            for k in range(12):
                vt, I = A["%s_%s_vt" % (s, kind)][k], A["%s_%s_info" % (s, kind)][k]; n = len(vt); x = np.nan_to_num(I[:, 1:3]) + np.einsum("nij,nj->ni", Li, rng.standard_normal((n, 2))); sign = (np.nan_to_num(I[:, 0]) > 1.1) | (np.einsum("ni,nij,nj->n", x, Ci, x) > 11.829) & have | (rng.random(n) < .045)
                f = np.flatnonzero(vt > FAST); T = twins(f, np.flatnonzero(vt < SLOW), P); true = np.isfinite(I[f, 0]).mean() * len(f) / (len(f) - nN); r.append([share(sign[f].mean(), sign[T].mean(), eps, len(f), nN), true])
            r = np.array(r); J["%s planted %s" % (s, kind)] = dict(eps=[round(x, 3) for x in eps], read=round(float(r[:, 0].mean()), 3), planted=round(float(r[:, 1].mean()), 3), scatter=round(float(r[:, 0].std()), 3), ok=bool(abs((r[:, 0] - r[:, 1]).mean()) < .15))
        p = []
        for k in range(12):
            vt = A[s + "_N_vt"][k]; sign = np.random.default_rng([4, k]).random(len(vt)) < .045; f = np.flatnonzero(vt > FAST); T = twins(f, np.flatnonzero(vt < SLOW), P); p.append(fisher(sign[f], sign[T]))
        J[s + " nothing planted"] = dict(smallest_p=round(float(min(p)), 4), ok=bool(min(p) > .01 / 40))
    J["K2"] = all(v["ok"] for v in J.values()); json.dump(J, open(os.path.join(HERE, "wbm6_fast_known.json"), "w"), indent=1); print(json.dumps(J, indent=1))


def fisher(a, b):
    a, b = np.ravel(a), np.ravel(b); return float(fisher_exact([[a.sum(), (~a).sum()], [b.sum(), (~b).sum()]])[1])


def props(Z, S, s):
    g = np.sort(S[s + "_phot_g_mean_mag"], 1); return np.stack([g[:, 0], g[:, 1], 5 * np.log10(Z[s + "_main|d_pc"]), 3 * np.log10(Z[s + "_main|sep_kAU"]), 4 * np.log10(Z[s + "_main|M1_msun"] + Z[s + "_main|M2_msun"])], 1)


def real(shared, out):
    import wbm2_data as D
    A = np.load(os.path.join(out, "skyA.npz")); S = np.load(os.path.join(out, "signs.npz")); C = np.load(os.path.join(out, "chance.npz")); CJ = json.load(open(os.path.join(HERE, "wbm6_chance.json"))); Z = np.load(os.path.join(shared, "pairs.npz")); J, words = {}, {}
    for s, nm in (("U", "near"), ("R", "far")):
        rng = np.random.default_rng(11); z = lambda k: Z["%s_main|%s" % (s, k)]; q = lambda k: S["%s_%s" % (s, k)]; vt = z("v_perp_kms") / (29.7847 * np.sqrt((z("M1_msun") + z("M2_msun")) / (z("sep_kAU") * 1e3))); P = props(Z, S, s); f = np.flatnonzero(vt > FAST); T = twins(f, np.flatnonzero(vt < SLOW), P); n = len(f)
        N = {c: (A["%s_%s_vt" % (s, c)] > FAST).sum(1).mean() for c in ("N", "noise", "tails", "B_canonical", "B_alt", "mix", "slow")}; nN = N["N"]; E = n - nN; eE = np.sqrt(n + (A[s + "_N_vt"] > FAST).sum(1).var()); r = J[nm] = dict(pairs=len(vt), fast=n, made_up={k: round(float(v), 1) for k, v in N.items()}, excess=round(float(E), 1), excess_error=round(float(eE), 1)); print("\n==", nm, r)
        # motion of star 2 against star 1, its direction, the error ellipse
        st = D.stars(s, z("source_id1"), z("source_id2"), ("ra", "dec", "parallax", "pmra", "pmdec", "pmra_error", "pmdec_error", "pmra_pmdec_corr", "parallax_error", "radial_velocity", "radial_velocity_error")); al, ac, mu, _ = D.motion(st, z("d_pc")); pa = np.radians(z("pa_deg")); dE, dN = al * np.sin(pa) - ac * np.cos(pa), al * np.cos(pa) + ac * np.sin(pa)
        ca = st["pmra_error1"] ** 2 + st["pmra_error2"] ** 2; cd = st["pmdec_error1"] ** 2 + st["pmdec_error2"] ** 2; cx = sum(st["pmra_error" + t] * st["pmdec_error" + t] * st["pmra_pmdec_corr" + t] for t in "12"); ax = .5 * np.arctan2(2 * cx, ca - cd); longaxis = np.cos(2 * (np.arctan2(dN, dE) - ax)); aniso = np.hypot(ca - cd, 2 * cx) / (ca + cd); longaxis = np.where(aniso > .1, longaxis, np.nan)
        p1, p2 = st["parallax1"] - z("bias1"), st["parallax2"] - z("bias2"); zp = np.abs(p1 - p2) / np.hypot(st["parallax_error1"], st["parallax_error2"]); drv = np.abs(st["radial_velocity1"] - st["radial_velocity2"]); erv = np.sqrt(st["radial_velocity_error1"] ** 2 + st["radial_velocity_error2"] ** 2 + .09); hasrv = np.isfinite(drv / erv)
        common = 4.74047 * np.hypot(st["pmra1"] + st["pmra2"], st["pmdec1"] + st["pmdec2"]) / 2 * z("d_pc") / 1000; ru = q("ruwe") > 1.1; mx = lambda k: np.nanmax(np.nan_to_num(q(k), nan=-9), 1); alone = np.abs(q("offset")) > 1.5
        yes = {"hidden: RUWE > 1.1": ru.any(1), "hidden: radial-speed error": mx("u_rv") > 2, "hidden: too bright": np.abs(np.nan_to_num(q("u_bright"))) > 2, "hidden: motion changed": np.nan_to_num(q("chi")) > 11.829, "radial speeds differ": hasrv & (drv > 3) & (drv > 3 * erv), "image with two peaks": mx("ipd_frac_multi_peak") > 0,
               "excess noise": mx("astrometric_excess_noise") > .1, "in Gaia's lists of doubles": mx("listed") > 0, "errors: parallaxes disagree by 2": zp > 2, "masses: a star off the main sequence": alone.any(1)}
        num = {"errors: disturbed field stars nearby": q("field").mean(1), "errors: motion along the long axis": longaxis, "errors: scan-angle signal": np.nanmax(np.nan_to_num(q("astro_scanangle_sig35"), nan=0), 1), "errors: scan directions uneven": q("scan_direction_strength_k2").max(1), "errors: image shape signal": q("ipd_gof_harmonic_amplitude").max(1), "crowding: height above the Galaxy's plane": np.abs(z("b_gal")),
               "not bound: stars moving alike nearby": C[s + "_alike"].astype(float), "not bound: builder's chance number": np.nan_to_num(C[s + "_R"]), "not bound: moving apart": al / mu, "young: slow common motion": common}
        both = lambda i: ru[i].all(-1); t = {}
        for k, v in yes.items():
            t[k] = (float(v[f].mean()), float(v[T].mean()), fisher(v[f], v[T]))
        t["errors: both stars disturbed"] = (float(both(f).mean()), float(both(T).mean()), fisher(both(f), both(T)))
        for k, v in num.items():
            a, b = v[f], v[T].ravel(); a, b = a[np.isfinite(a)], b[np.isfinite(b)]; g = np.mean if k in ("errors: motion along the long axis", "not bound: moving apart", "not bound: stars moving alike nearby") else np.median; t[k] = (float(g(a)), float(g(b)), float(mannwhitneyu(a, b)[1]))
        nt = 2 * len(t); r["tests"] = {k: dict(fast=round(a, 4), twins=round(b, 4), p=p, corrected=min(1.0, p * nt), shows=bool(p * nt < .01)) for k, (a, b, p) in t.items()}
        print(" sign tests (near and far together): %d" % nt)
        for k, v in r["tests"].items():
            print("  %-46s fast %8.3f  twins %8.3f  p %.1e  corrected %.1e  %s" % (k, v["fast"], v["twins"], v["p"], v["corrected"], "SHOWS" if v["shows"] else ""))
        # the partner of a disturbed star
        w = lambda i: ru[i][ru[i].any(-1)]; pf, pt = w(f), w(T); a, b = pf.all(1).mean(), pt.all(1).mean(); ea, eb = (np.sqrt(max(x * (1 - x), 1 / m) / m) for x, m in ((a, len(pf)), (b, len(pt)))); r["partner of a disturbed star disturbed"] = dict(fast=round(float(a), 3), fast_n=len(pf), twins=round(float(b), 3), twins_n=len(pt), error=round(float(np.hypot(ea, eb)), 3), any_star_of_twins=round(float(ru[T].mean()), 3)); one = a <= b + 2 * np.hypot(ea, eb)
        # shares of the excess
        sign = yes["hidden: RUWE > 1.1"] | yes["hidden: motion changed"]; y, t0 = sign[f], sign[T]; sh = {}
        for kind in ("mix", "slow"):
            for lab, sg in (("", 1.0), (", noise of a crossing 0.7", .7), (", noise of a crossing 1.4", 1.4)):
                m0, e = model(A["%s_%s_vt" % (s, kind)], A["%s_%s_info" % (s, kind)], q("covchange"), P, rng, sg); b = []
                for _ in range(NBOOT):
                    i = rng.integers(0, n, n); b.append(share(y[i].mean(), t0[i].mean(), m0, n, nN))
                sh["hidden stars, %s%s" % (kind, lab)] = dict(share=round(float(share(y.mean(), t0.mean(), m0, n, nN)), 3), error=round(float(np.std(b)), 3), chance_seen=[round(x, 3) for x in e], signs_twins_made=round(m0[1], 3), signs_fast=round(float(y.mean()), 3), signs_twins=round(float(t0.mean()), 3), fast_made=round(float(N[kind]), 1))
        bad = max(N["noise"], N["tails"]) - nN; sh["bad errors"] = dict(share=round(float(bad / E), 3), error=round(float(np.sqrt(2 * nN / 48 + bad * .0) / E + bad / E * eE / E), 3), larger_noise=round(float((N["noise"] - nN) / E), 3), fat_tails=round(float((N["tails"] - nN) / E), 3))
        c = CJ[s]["60 to 200"]; Rf = np.nansum(C[s + "_R"][f]); sh["not bound: strangers and loose groups"] = dict(share=round(c["fast"] / E, 3), error=round(float(np.hypot(c["fast_error"], .5 * abs(c["fast"] - CJ[s]["200 to 600"]["fast"])) / E), 3), count=round(c["fast"], 1), from_200_to_600=round(CJ[s]["200 to 600"]["fast"], 1), builder_R_sum=round(float(Rf), 2))
        away = int((al[f] > 0).sum()); sh["not bound: coming apart"] = dict(share=round((2 * away - n) / E, 3), error=round(float(np.sqrt(n) / E), 3), away=away, towards=n - away); m = {}
        for x in (.1, .2):
            g = rng.standard_normal(A[s + "_N_vt"].shape); v = A[s + "_N_vt"] * np.exp(.5 * np.log(1 + x) * g); m[x] = ((v > FAST).sum(1).mean() - nN) / E
        m2 = Z[s + "_mass2|v_perp_kms"] / (29.7847 * np.sqrt((Z[s + "_mass2|M1_msun"] + Z[s + "_mass2|M2_msun"]) / (Z[s + "_mass2|sep_kAU"] * 1e3))); sh["wrong masses"] = dict(share=round(float(m[.2]), 3), error=round(float(m[.2] * eE / E), 3), at_10_per_cent=round(float(m[.1]), 3), fast_with_second_masses=int((m2 > FAST).sum()), needed_mass_factor_median=round(float(np.median((vt[f] / 1.2) ** 2)), 2))
        for g in ("canonical", "alt"):
            sh["the law, " + g] = dict(share=round(float((N["B_" + g] - nN) / E), 3), error=round(float((N["B_" + g] - nN) / E * eE / E), 3), fast_pairs=round(float(N["B_" + g]), 1))
        print(" shares of the excess of %.0f +- %.0f" % (E, eE)); r["shares"] = sh
        for k, v in sh.items():
            print("  %-46s %s" % (k, v))
        others = ("bad errors", "not bound: strangers and loose groups", "not bound: coming apart", "wrong masses"); lowo = sum(max(sh[k]["share"], 0) for k in others); elo = np.sqrt(sum(sh[k]["error"] ** 2 for k in others)); hm = sh["hidden stars, mix"]; r["others together"] = [round(float(lowo), 3), round(float(elo), 3)]
        r["left over with the mix"] = [round(float(1 - hm["share"] - lowo), 3), round(float(np.sqrt(elo ** 2 + hm["error"] ** 2)), 3)]; r["pairs with any of the four hidden signs"] = [round(float(np.any([yes[k][f] for k in yes if k.startswith("hidden")], 0).mean()), 3), round(float(np.any([yes[k][T] for k in yes if k.startswith("hidden")], 0).mean()), 3)]
        nsig = sum(v["shows"] for k, v in r["tests"].items() if k.startswith("hidden")); hid = nsig >= 2 and one and (hm["share"] - hm["error"] >= .5 or lowo + 2 * elo < .5); g = {k: sh[k]["share"] - 2 * sh[k]["error"] for k in others}; show = lambda p: any(v["shows"] for k, v in r["tests"].items() if k.startswith(p))
        words[nm] = "HIDDEN STARS" if hid else "BAD ERRORS" if g["bad errors"] > .5 and show("errors") else "NOT BOUND" if max(g[others[1]], g[others[2]]) > .5 and show("not bound") else "MIXED" if sum(x > .1 for x in [hm["share"] - 2 * hm["error"]] + list(g.values())) >= 2 else "CANNOT TELL"
        r["unlike signs that show"], r["one star only"], r["word"] = int(nsig), bool(one), words[nm]; print(" partner:", r["partner of a disturbed star disturbed"], "\n others together", r["others together"], " left over", r["left over with the mix"], " any hidden sign", r["pairs with any of the four hidden signs"], "\n WORD", nm, words[nm], " signs", nsig, " one star only", bool(one))
        # shown: by separation and speed
        r["by separation"] = [[lo, hi, int(((z("sep_kAU")[f] >= lo) & (z("sep_kAU")[f] < hi)).sum()), round(float(((A[s + "_N_vt"] > FAST) & (z("sep_kAU") >= lo) & (z("sep_kAU") < hi)).sum(1).mean()), 1), round(float(y[(z("sep_kAU")[f] >= lo) & (z("sep_kAU")[f] < hi)].mean()), 3)] for lo, hi in ((2, 4), (4, 8), (8, 15), (15, 30))]
        r["by speed"] = [[lo, hi, int(((vt[f] >= lo) & (vt[f] < hi)).sum()), round(float(((A[s + "_N_vt"] >= lo) & (A[s + "_N_vt"] < hi)).sum(1).mean()), 1), round(float(y[(vt[f] >= lo) & (vt[f] < hi)].mean()), 3)] for lo, hi in ((1.2, 1.4), (1.4, 1.8), (1.8, 9))]; print(" by separation (from, to, fast, Newton, share with a sign)", r["by separation"], "\n by speed", r["by speed"])
    J["joint word"] = words["near"] if words["near"] == words["far"] else "CANNOT TELL (near %s, far %s)" % (words["near"], words["far"]); print("\nJOINT:", J["joint word"]); json.dump(J, open(os.path.join(HERE, "wbm6_fast.json"), "w"), indent=1)


if __name__ == "__main__":
    sys.path.insert(0, os.path.join(HERE, "..", "..", "closure_2026_12_23", "WBM2_every_repair_at_once")); {"known": known, "real": real}[sys.argv[1]](*sys.argv[2:])
