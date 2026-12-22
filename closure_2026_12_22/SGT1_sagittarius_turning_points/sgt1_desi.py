"""SGT1 section 7: line-of-sight speeds of DESI's RR Lyrae labelled Sgr (arXiv:2504.02924, zenodo 21231356) along both arms against the best stream of each field. Nothing is fitted to them. Printed only.
  python3 -B sgt1_more.py desi   -> sgt1_desi.json / .out"""
import os, json, csv, math
import numpy as np
import sgt1 as S, sgt1_more as M
ZEN = os.path.join(S.REPO, "_external_data", "desi_y1_rrl_zenodo_21231356", "unzipped"); W = 10.0
def stars():
    """labelled Sgr: direction, speed, distance"""
    pos = {}
    for r in csv.DictReader(open(os.path.join(ZEN, "fig2.csv"))): pos[r["source_id"]] = (float(r["l"]), float(r["b"]))
    o = []; n = dict(sgr=0, noplace=0)
    for r in csv.DictReader(open(os.path.join(ZEN, "DESI_DR1_RRLs.csv"))):
        if "Sgr" not in r["system_name"]: continue
        n["sgr"] += 1
        if r["source_id"] not in pos: n["noplace"] += 1; continue
        l, b = (math.radians(v) for v in pos[r["source_id"]]); u = np.array([math.cos(b) * math.cos(l), math.cos(b) * math.sin(l), math.sin(b)]); o.append((*u, float(r["v0_mean"]), float(r["v0_std"]), float(r["dh"]), float(r["dh_err"])))
    return np.array(o), n
def main():
    say, R = S.Out(), {}; A, n = stars(); u = (A[:, :3] @ S.F._ICRS2GAL) @ S.F.RM.T; d = A[:, 5]; ok = np.isfinite(A[:, 3]) & np.isfinite(d) & (d > 0); say(f"SGT1: DESI's RR Lyrae labelled Sgr: {n['sgr']}, {n['noplace']} without a place in the table, {ok.sum()} used"); u, d, v, ev = u[ok], d[ok], A[ok, 3], A[ok, 4]
    pos = S.F.P0 + d[:, None] * u; lon, lat, dd = S.lonlat(pos); vg = v + u @ np.asarray(S.F.VSUN, float); R["stars"] = int(ok.sum()); arms = dict(leading=(lambda L, D, r: (L > 20) & (L < 120) & (D > 20)), trailing=(lambda L, D, r: (L > 120) & (L < 240) & (D > 20))); fits = {}
    for tag in M.TAGS:
        if not os.path.exists(os.path.join(S.HERE, "runs", f"fit_{tag}.json")): continue
        m, kn, names, lo, hi = S.spec(tag); b = M.best(tag)["main"]; q = dict(zip(b["names"], b["x"])); fl = S.make_field(m, kn, q); o = np.vstack([S.run_one(fl, q, n=12000, dt=0.003, seed=40 + s, raw=True) for s in range(3)]); vs = np.array([S.F.VSUN[0], q["vs"], S.F.VSUN[2]]); w = o[:, :3] - S.F.P0; D = np.sqrt((w ** 2).sum(1)); fits[tag] = (*S.lonlat(o[:, :3])[:2], D, (o[:, 3:6] * w).sum(1) / D, np.degrees(o[:, 6]), q)
    for arm, cut in arms.items():
        k = cut(lon, d, None) & (np.abs(lat) < 12); say(f"\n{arm} arm: {k.sum()} stars; rest-frame speed along the line of sight, middle value per {W:.0f} deg of stream longitude (km/s)"); bins = np.arange(20 if arm == "leading" else 120, 121 if arm == "leading" else 241, W); T = []
        for a in bins[:-1]:
            j = k & (lon >= a) & (lon < a + W)
            if j.sum() < 6: continue
            sg = 1 if arm == "leading" else -1; med = float(np.median(vg[j])); e = 1.2533 * 1.4826 * float(np.median(np.abs(vg[j] - med))) / math.sqrt(j.sum()); row = dict(lon=a + W / 2, n=int(j.sum()), v=med, e=e, D=float(np.median(d[j])), spread=1.4826 * float(np.median(np.abs(vg[j] - med))))
            for tag, (L, B, D, V, ang, q) in fits.items(): i = (L >= a) & (L < a + W) & (np.abs(B) < 12) & (sg * ang > 15) & (sg * ang < 300) & (D > 20); row[tag] = (float(np.median(V[i])), float(np.median(D[i])), int(i.sum())) if i.sum() >= 15 else None
            T.append(row)
        R[arm] = T; say("   longitude  stars  distance   speed          " + "  ".join(f"{t:>18s}" for t in fits))
        for r in T: say(f"   {r['lon']:7.0f}  {r['n']:5d}  {r['D']:7.1f}  {r['v']:+7.0f} +- {r['e']:3.0f}   " + "  ".join(f"{r[t][0]:+8.0f} ({r[t][1]:5.1f})" if r[t] else "                 -" for t in fits))
        for t in fits:
            g = [(r["v"] - r[t][0], math.hypot(r["e"], 10.0)) for r in T if r[t]]
            if g: c = sum((x / y) ** 2 for x, y in g); R[f"{arm}_{t}"] = dict(chi2=c, bins=len(g), rms=float(np.sqrt(np.mean([x * x for x, y in g]))), mean=float(np.mean([x for x, y in g]))); say(f"   {t:12s}: {len(g)} bins, chi^2 {c:.0f} with 10 km/s allowed for the program; typical miss {R[f'{arm}_{t}']['rms']:.0f} km/s, mean {R[f'{arm}_{t}']['mean']:+.0f}")
    S.save(R, say, "sgt1_desi")
