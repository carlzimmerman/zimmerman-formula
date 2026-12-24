#!/usr/bin/env python3
"""WBM6, afterwards, no vote (looked at because of what part A showed): is it the same star that shows every sign, how many fast pairs show any sign once the image signs count,
does each sign alone ask for the same share of hidden stars, and do nearby strangers in the image explain it (then low galactic latitude would matter)?
  python3 -B wbm6_after.py SHARED OUT  -> wbm6_after.json       Information only; kappa = 1/2 FITTED."""
import sys; sys.dont_write_bytecode = True
import json, os
import numpy as np
from scipy.stats import fisher_exact
import wbm6_fast as F
from wbm6_signs import widths
HERE = F.HERE


def main(shared, out):
    A = np.load(os.path.join(out, "skyA.npz")); S = np.load(os.path.join(out, "signs.npz")); Z = np.load(os.path.join(shared, "pairs.npz")); J = {}
    for s, nm in (("U", "near"), ("R", "far")):
        rng = np.random.default_rng(12); z = lambda k: Z["%s_main|%s" % (s, k)]; q = lambda k: S["%s_%s" % (s, k)]; vt = z("v_perp_kms") / (29.7847 * np.sqrt((z("M1_msun") + z("M2_msun")) / (z("sep_kAU") * 1e3))); P = F.props(Z, S, s); f = np.flatnonzero(vt > F.FAST); T = F.twins(f, np.flatnonzero(vt < F.SLOW), P); n = len(f); nN = (A[s + "_N_vt"] > F.FAST).sum(1).mean(); r = J[nm] = {}; G = q("phot_g_mean_mag"); m = len(G); fl = lambda x: x.T.ravel()
        W2 = lambda x: widths(fl(x), fl(G)).reshape(2, m).T; im = W2(np.log(q("ipd_gof_harmonic_amplitude"))); sc = W2(q("astro_scanangle_sig35")); ru = q("ruwe") > 1.1; ch = np.nan_to_num(q("chi")) > 11.829; image = (np.nan_to_num(im, nan=-9) > 3)
        r["image shape more than 3 widths off"] = [round(float(image[f].any(1).mean()), 3), round(float(image[T].any(2).mean()), 3)]
        any_ = ru.any(1) | ch | image.any(1); a, b = any_[f].mean(), any_[T].mean(); r["any of RUWE, motion, image shape"] = [round(float(a), 3), round(float(b), 3)]; r["fast pairs beyond their twins that show it, as a share of the excess (needs no model)"] = [round(float((a - b) / (1 - b) * n / (n - nN)), 3), round(float(np.sqrt(a * (1 - a) / n) / (1 - b) * n / (n - nN)), 3)]
        k = f[ru[f].any(1)]; star = np.where(ru[k, 0], 0, 1); x = np.arange(len(k)); r["fast pairs with one star's RUWE above 1.1: image shape off in that star / in its partner"] = [len(k), round(float(image[k, star].mean()), 3), round(float(image[k, 1 - star].mean()), 3)]
        off = q("offset"); d = off[k, star] - off[k, 1 - star]; ms = np.isfinite(d) & (np.abs(d) < 1.5); r["that star against its partner, magnitudes off the track (negative = too bright), median and error"] = [round(float(np.median(d[ms])), 3), round(float(1.25 * d[ms].std() / np.sqrt(ms.sum())), 3)]
        t = T[ru[T].any(2)]; r["the disturbed star is the fainter of the two"] = round(float((G[k, star] > G[k, 1 - star]).mean()), 3)
        quiet = f[~(ru[f].any(1) | ch[f])]; tq = T.ravel(); tq = tq[~(ru[tq].any(1) | ch[tq])]; a, b = image[quiet].any(1), image[tq].any(1); r["fast pairs without RUWE or motion sign: image shape off, against such twins"] = [len(quiet), round(float(a.mean()), 3), round(float(b.mean()), 3), F.fisher(a, b)]
        e = S[s + "_covchange"]; one = {}
        for kind in ("mix", "slow"):
            h = F.seen_chance(A["%s_%s_vt" % (s, kind)], A["%s_%s_info" % (s, kind)], e, rng)
            for lab, y, c in (("RUWE", ru.any(1), h[1]), ("motion change", ch, h[2])):
                p, t0 = y[f].mean(), y[T].mean(); one["%s, %s alone" % (kind, lab)] = dict(share=round(float((p - t0) / (c * (1 - t0)) * n / (n - nN)), 2), error=round(float(np.sqrt(p * (1 - p) / n) / c * n / (n - nN)), 2), chance=round(c, 3))
        r["share asked for by each sign alone"] = one; lat = np.abs(z("b_gal")); lo = lat < np.median(lat[f]); w = ru.any(1); r["signs in fast pairs at low / high galactic latitude"] = [round(float(any_[f][lo[f]].mean()), 3), round(float(any_[f][~lo[f]].mean()), 3)]
        L = (A[s + "_N_vt"] > F.FAST).mean(0); r["fast share of all pairs at low / high latitude"] = [round(float((vt > F.FAST)[lo].mean()), 4), round(float((vt > F.FAST)[~lo].mean()), 4)]
        print("\n==", nm); [print("  ", k_, v) for k_, v in r.items()]
    json.dump(J, open(os.path.join(HERE, "wbm6_after.json"), "w"), indent=1)


if __name__ == "__main__":
    main(*sys.argv[1:])
