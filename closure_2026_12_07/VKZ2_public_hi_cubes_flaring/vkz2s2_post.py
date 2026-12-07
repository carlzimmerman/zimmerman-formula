#!/usr/bin/env python3
"""VKZ2 stage 2 POST-RESULT information (not frozen, changes no word): (1) errors scaled per galaxy so the best
model has chi2/N = 1; (2) per-ring count of rings where AQUAL's predicted thickness is closer to the measured one
than the best halo's (reading A); (3) the same with rings whose fitted sigma sits on a bound (2 or 30 km/s) removed;
(4) leave-one-galaxy-out sample Dmin after scaling. Reads vkz2s2_grade.json. Adopts nothing."""
import json, numpy as np, os
HERE = os.path.dirname(os.path.abspath(__file__))
d = json.load(open(os.path.join(HERE, "vkz2s2_grade.json")))
out = {}
for ft in ("canonical", "alt"):
    rows, S = {}, {}
    for g, v in d["galaxies"].items():
        x = v[ft]; n = v["n_res"]; c = x["chi2_A"]
        s2 = min(c.values()) / n
        Dn = {k: c[k] / s2 - c[ft] / s2 for k in c if k != ft}
        ok = np.array(v["resolved"]); h = np.array(v["h_obs"])[ok]; s = np.array(v["s_obs"])[ok]
        best = min(Dn, key=Dn.get)
        ha = np.array(x["h_pred_A"][ft]); hb = np.array(x["h_pred_A"][best])
        closer = np.abs(h - ha) < np.abs(h - hb)
        free = (s > 2.05) & (s < 29.95)
        rows[g] = dict(scale_chi2N=s2, Dmin_scaled=Dn[best], best_halo=best, Dsph_scaled=min(v2 for k, v2 in Dn.items() if k.endswith("q1.0")),
                       rings_aqual_closer=int(closer.sum()), rings=int(n), rings_aqual_closer_free_sigma=int((closer & free).sum()),
                       rings_free_sigma=int(free.sum()), median_ratio_obs_over_aqual=float(np.median(h / ha)), median_ratio_obs_over_halo=float(np.median(h / hb)))
        for k, v2 in Dn.items():
            S[k] = S.get(k, 0.0) + v2
    loo = {g: min(sum(rows_k for rows_k in [0]) + sum(
        (d["galaxies"][h2][ft]["chi2_A"][k] - d["galaxies"][h2][ft]["chi2_A"][ft]) / rows[h2]["scale_chi2N"] for h2 in rows if h2 != g)
        for k in S) for g in rows}
    out[ft] = dict(galaxies=rows, sample_Dmin_scaled=min(S.values()), sample_Dsph_scaled=min(v2 for k, v2 in S.items() if k.endswith("q1.0")),
                   leave_one_out_Dmin_scaled=loo)
json.dump(out, open(os.path.join(HERE, "vkz2s2_post.json"), "w"), indent=1)
for ft, o in out.items():
    print(ft, "sample Dmin scaled %.1f  Dsph %.1f" % (o["sample_Dmin_scaled"], o["sample_Dsph_scaled"]))
    print("  leave-one-out", {g: round(v, 1) for g, v in o["leave_one_out_Dmin_scaled"].items()})
    for g, r in o["galaxies"].items():
        print("  %-9s chi2/N %7.1f  Dmin %6.1f (%s)  Dsph %6.1f  closer %d/%d  free-sigma %d/%d  med h/hA %.2f h/hH %.2f" % (
            g, r["scale_chi2N"], r["Dmin_scaled"], r["best_halo"], r["Dsph_scaled"], r["rings_aqual_closer"], r["rings"],
            r["rings_aqual_closer_free_sigma"], r["rings_free_sigma"], r["median_ratio_obs_over_aqual"], r["median_ratio_obs_over_halo"]))
