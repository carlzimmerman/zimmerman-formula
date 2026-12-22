#!/usr/bin/env python3
"""CLD08: is the DESI table missing galaxies or light in the clusters? Written AFTER the count and the known answers were seen (DEPARTURES.md). KiDS DR4 bright sample (r < 20, own photometry) and the Siena atlas (SGA-2020) against the table, inside R500 of the same eRASS1 clusters.
    python3 -I cld08_lost.py -> cld08_lost.out, cld08_lost.json"""
import json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__)); src = open(os.path.join(HERE, "cld08_count.py")).read(); n = {"__file__": os.path.join(HERE, "cld08_count.py"), "__name__": "x"}; _o = sys.stdout; sys.stdout = open(os.devnull, "w"); exec(compile(src[:src.index("# ---------------- second route, variations, mutation")], "x", "exec"), n); sys.stdout = _o
import numpy as np
from types import SimpleNamespace
from astropy.io import fits
from scipy.spatial import cKDTree
N = SimpleNamespace(**n); G = N.G; OUT = []; RES = {}
def P(s=""): print(s, flush=True); OUT.append(s)
K = fits.open(os.path.join(N.REPO, "_external_data", "lam1_kids_bright_2026_11_03", "KiDS_DR4_brightsample.fits"), memmap=True)[1].data; ka, kd, km, kz, kk = (np.array(K[c]).astype(float) for c in ("RAJ2000", "DECJ2000", "MAG_AUTO_CALIB", "zphot_ANNz2", "masked")); g = (kd > -10) & (kk == 0) & (km > 12) & np.isfinite(km); ka, kd, km, kz = ka[g], kd[g], km[g], kz[g]; KT = cKDTree(N.vec(ka, kd))
dd, ii = N.T.query(N.vec(ka, kd), distance_upper_bound=math.radians(2.5 / 3600)); hit = np.isfinite(dd); dm = np.where(hit, km - np.where(hit, G["APP_MAG_R"][np.minimum(ii, len(G["RA"]) - 1)], 0), np.nan)
ang = lambda R, z: R / N.C.angular_diameter_distance(z).value; pos = N.vec(N.ra, N.de); cl = []; Z3 = {k: [] for k in range(4)}; bcg = []
raw = {j: r for j, r in zip(N.J, N.raw)}
for j in N.J:
    z, r5 = N.zc[j], N.r5[j]; r5 = r5 if r5 < 10 else r5 / 1000; v = N.vec(N.ra[j], N.de[j]).reshape(-1); t5 = ang(r5, z); k4 = np.array(KT.query_ball_point(v, 2 * math.sin(ang(4., z) / 2)), int)
    if len(k4) < 200: continue
    r = np.arccos(np.clip(N.vec(ka[k4], kd[k4]) @ v, -1, 1)); dens = np.array([(r[(r > a * t5) & (r < b * t5)].size) / (b * b - a * a) for a, b in ((0, 1), (1, 2), (2, 3))])
    if dens[1] == 0 or dens[2] == 0: continue
    cl.append(j); m = abs(kz[k4] - z) < .03 * (1 + z)
    for q, (a, b) in enumerate(((0, .3), (.3, .6), (.6, 1.))): s = m & (r > a * t5) & (r < b * t5) & (km[k4] < 19.3); Z3[q].append(k4[s])
    s = m & (r > ang(2., z)) & (km[k4] < 19.3); Z3[3].append(k4[s]); c = m & (r < ang(.2, z)); b = raw[j][5]
    if c.any(): kb = k4[c][np.argmin(km[k4][c])]; bcg.append((j, km[kb], G["APP_MAG_R"][b] if b >= 0 else np.nan, bool(hit[kb]), (ii[kb] == b) if hit[kb] else False))
fl = lambda k: 10 ** (-.4 * (km[k] - 19)); P(f"clusters with KiDS coverage: {len(cl)}; KiDS galaxies r < 19.3, photometric redshift within 0.03 (1+z) of the cluster, share found in the DESI table within 2.5 arcsec")
for q, lab in enumerate(("0 to 0.3 R500", "0.3 to 0.6", "0.6 to 1", "ring 2 to 4 Mpc")):
    k = np.concatenate(Z3[q]); x = hit[k]; w = fl(k); o = x & (abs(dm[k]) < 1.); P(f"  {lab:16s} {len(k):6d} galaxies: number {x.mean():.3f}, light {w[x].sum() / w.sum():.3f}; matched, KiDS auto minus table magnitude: median {np.median(dm[k][o]):+.3f}, light-weighted table/KiDS {(10 ** (-.4 * (km[k][o] - dm[k][o] - 19))).sum() / w[o].sum():.3f}"); RES[lab] = [int(len(k)), float(x.mean()), float(w[x].sum() / w.sum()), float(np.median(dm[k][o])), float((10 ** (-.4 * (km[k][o] - dm[k][o] - 19))).sum() / w[o].sum())]
for lo, hi in ((13, 15.5), (15.5, 16.5), (16.5, 17.5), (17.5, 18.5), (18.5, 19.3)): k = np.concatenate([np.concatenate(Z3[q]) for q in range(3)]); k = k[(km[k] > lo) & (km[k] < hi)]; print(f"  inside R500, r {lo} to {hi}: {len(k)} galaxies, found {hit[k].mean():.3f}, magnitude offset {np.nanmedian(dm[k]):+.3f}") if len(k) else None
B = np.array([(a, b, c, d) for _, a, b, c, d in bcg], float); L = 10 ** (-.4 * B[:, 0]); C_ = np.where(np.isfinite(B[:, 1]), 10 ** (-.4 * np.nan_to_num(B[:, 1], nan=99)), 0); w2 = (B[:, 2] == 0) & (L > C_)
P(f"brightest KiDS candidate within 200 kpc ({len(B)} clusters): in the table {B[:, 2].mean():.2f}; brighter than the central counted AND not in the table {w2.mean():.2f}; brighter than the central counted by any margin over 0.2 mag {np.mean(L > 1.2 * C_):.2f}"); RES["bcg"] = [len(B), float(B[:, 2].mean()), float(w2.mean())]
# ---- an independent count: KiDS magnitudes and photometric redshifts, no spectra, no weights; light at the cluster's redshift, one red colour for all; the table's count restricted to galaxies that KiDS sees unmasked
back, _ = KT.query(N.vec(G["RA"], G["DEC"]), distance_upper_bound=math.radians(2.5 / 3600)); seen = np.isfinite(back); rows = []; gi = {j: g for j, g in zip(N.J, N.GA)}
for W in (.03, .04, .06):
    rows = []
    for j in cl:
        z = N.zc[j]; r5 = N.r5[j] / 1000 if N.r5[j] > 10 else N.r5[j]; v = N.vec(N.ra[j], N.de[j]).reshape(-1); t5 = ang(r5, z); g_ = gi[j]; k = np.array(KT.query_ball_point(v, 2 * math.sin(ang(4., z) / 2)), int); r = np.arccos(np.clip(N.vec(ka[k], kd[k]) @ v, -1, 1)); m = (abs(kz[k] - z) < W * (1 + z)) & (km[k] < 19.5); l = N.lum(km[k], .9, z); A = r5 ** 2 / 12.; kid = l[m & (r < t5)].sum() - A * l[m & (r > ang(2., z))].sum()
        ml = N.lum(G["APP_MAG_R"], .9, z) * seen; c, sat, cyl, bk, nn, ib = N.count(g_, N.STK, ml); des = (c if np.isfinite(c) else 0) + cyl - bk; rows.append((kid, des, float(N.lg[list(N.J).index(j)])))
    q = np.array(rows); u = q[:, 2] >= 12.2; q = q[u]; bt = np.random.default_rng(5); bs = [math.log10(q[k, 1].sum() / q[k, 0].sum()) for k in bt.integers(0, len(q), (2000, len(q)))]; P(f"light of members to r 19.5 inside R500 (cylinder, ring subtracted), {len(q)} clusters: table with spectra over KiDS with photometric redshifts within {W:.2f} (1+z): {math.log10(q[:, 1].sum() / q[:, 0].sum()):+.3f} +- {np.std(bs):.3f} dex"); RES[f"kids_count_{W}"] = [math.log10(q[:, 1].sum() / q[:, 0].sum()), float(np.std(bs)), len(q)]
# ---- what the random positions leave: central and satellites apart
rg = np.random.default_rng(81); u = np.where(N.lg >= 12.2)[0]; S = []; pool = np.where(N.SP & (G["Z"] < .3))[0]
while len(S) < 3 * len(u):
    c = u[len(S) % len(u)]; j = N.J[c]; p = rg.integers(len(pool)); a = G["RA"][pool[p]] + rg.uniform(-1, 1); d = G["DEC"][pool[p]] + rg.uniform(-1, 1); r5 = N.r5[j] / 1000 if N.r5[j] > 10 else N.r5[j]
    if not N.covered(a, d, N.zc[j], r5): continue
    o = N.count(N.gather(a, d, N.zc[j], r5, False), N.STK, N.MSF); S.append((o[0] if np.isfinite(o[0]) else 0, o[1]))
S = np.array(S); real = np.where(N.miss, 0, N.cen)[u].sum() + N.sat[u].sum(); m = S.reshape(3, len(u), 2).mean(0); bs = np.array([m[k].sum(0) for k in rg.integers(0, len(u), (2000, len(u)))]) / real; P(f"random positions, share of the real sum: chance 'central' {m[:, 0].sum() / real:+.4f} +- {bs[:, 0].std():.4f}, satellites {m[:, 1].sum() / real:+.4f} +- {bs[:, 1].std():.4f}"); RES["random"] = [m[:, 0].sum() / real, float(bs[:, 0].std()), m[:, 1].sum() / real, float(bs[:, 1].std())]
# ---- centrals far below the relation taken as lost, and the galaxies the table lacks
low = np.nan_to_num(N.cen, nan=0) < .32 * N.AB; t2 = np.where(low, N.AB, N.cen) + N.sat; h0 = N.head(N.TOT, np.ones(len(N.lg), bool)); h1 = N.head(t2, np.ones(len(N.lg), bool)); P(f"centrals below a third of Akino's relation ({low[u].sum()} of {len(u)}) replaced by the relation: headline {h0[0]:+.3f} -> {h1[0]:+.3f}"); RES["fill"] = [h0[0], h1[0]]
# ---- the LoCuSS clusters per unit richness
KN = json.load(open(os.path.join(HERE, "cld08_known.json"))); R = np.array([[float(x) for x in l.split("\t")] for l in open(os.path.join(N.REPO, "campaign_fresh_gravity", "CFG668_count_magnification", "redmapper_all_z01_06.tsv")) if l[:1].strip() and l[0] in "0123456789" and len(l.split("\t")) == 4]); T_ = cKDTree(N.vec(R[:, 0], R[:, 1])); LO = {c["name"]: c for c in json.load(open(os.path.join(N.REPO, "closure_2026_11_19", "CAG2_per_cluster_lensing_amplitude", "cag2_samples.json")))["S1"]}
src2 = open(os.path.join(HERE, "cld08_known.py")).read(); POS = eval(src2[src2.index("POS = {") + 6:src2.index("}", src2.index("POS = {")) + 1]); e = []
def cyl_l(a, d, z, r5): c, sat, cy, bk, nn, ib = N.count(N.gather(a, d, z, r5, False), N.STK, N.L0); return ((c if np.isfinite(c) else 0) + (cy - bk) * N.faint(z, -1.05)) / 1e12
for nme, (a, d) in POS.items():
    if nme not in LO or not LO[nme]["LK"]: continue
    c = LO[nme]; q = T_.query_ball_point(N.vec(a, d).reshape(-1), math.radians(4 / 60)); q = [x for x in q if abs(R[x, 2] - c["z"]) < .03]
    if q: e.append((nme, R[max(q, key=lambda x: R[x, 3]), 3], c["LK"], c["M_lens"], c["z"], N.covered(a, d, c["z"], (3 * c["M_lens"] * 1e14 / (4 * math.pi * 500 * N.C.critical_density(c["z"]).to("Msun/Mpc3").value)) ** (1 / 3))))
lk = np.array([(x[1], x[2], x[3], x[5]) for x in e], float); P(f"LoCuSS clusters with a redMaPPer richness: {len(e)}; K light per richness member {1e2 * lk[:, 1].sum() / lk[:, 0].sum():.1f}e10 Sun (all), {1e2 * lk[lk[:, 3] > 0, 1].sum() / max(lk[lk[:, 3] > 0, 0].sum(), 1):.1f}e10 (the {int(lk[:, 3].sum())} covered by the table)")
s = (R[:, 2] > .15) & (R[:, 2] < .25) & (R[:, 3] > 40); v = []
for a, d, z, lam in R[s]:
    r5 = (3 * 3e14 * (lam / 40) ** 1.1 * .6 / (4 * math.pi * 500 * N.C.critical_density(z).to("Msun/Mpc3").value)) ** (1 / 3)
    if N.covered(a, d, z, r5): v.append((lam, cyl_l(a, d, z, r5)))
v = np.array(v); loc = [(x[1], cyl_l(*POS[x[0]], x[4], (3 * x[3] * 1e14 / (4 * math.pi * 500 * N.C.critical_density(x[4]).to("Msun/Mpc3").value)) ** (1 / 3))) for x in e if x[5]]; loc = np.array(loc)
P(f"r light counted per richness member: {len(v)} redMaPPer clusters (z 0.15 to 0.25, richness > 40) {1e2 * v[:, 1].sum() / v[:, 0].sum():.2f}e10 Sun; the LoCuSS ones {1e2 * loc[:, 1].sum() / loc[:, 0].sum():.2f}e10"); RES["per_richness"] = [1e2 * lk[:, 1].sum() / lk[:, 0].sum(), 1e2 * v[:, 1].sum() / v[:, 0].sum(), 1e2 * loc[:, 1].sum() / loc[:, 0].sum()]
# ---- known answer 2 graded as PLAN.md words it (all clusters with published stars together), and the LoCuSS miss in the same band: r light counted x measured K/r ratio of red galaxies (KiDS + VIKING)
LP = fits.open(os.path.join(N.REPO, "_external_data", "lam1_kids_bright_2026_11_03", "KiDS_DR4_brightsample_LePhare.fits"), memmap=True)[1].data; Mr, MK, Mg_, zl = (np.array(LP[c]).astype(float) for c in ("MAG_ABS_r", "MAG_ABS_Ks", "MAG_ABS_g", "REDSHIFT")); s = (zl > .15) & (zl < .25) & (Mr < -20.5) & (Mr > -26) & (MK > -28) & (MK < -18) & (Mg_ - Mr > .65) & (Mg_ - Mr < 1.1); kr = 10 ** (-.4 * (MK[s] - 5.08) + .4 * (Mr[s] - 4.65)); lr = 10 ** (-.4 * Mr[s]); KR = float((kr * lr).sum() / lr.sum()); P(f"K over r light of {int(s.sum())} red galaxies (z 0.15 to 0.25, solar units, AB Sun 5.08 / 4.65): {KR:.2f}, median {np.median(kr):.2f}; so 0.75 per K light is {.75 * KR:.2f} per r light, against {float(N.UZ(.2)):.2f} for the burst")
q = []
for nme, (a, d) in POS.items():
    if nme not in LO or not LO[nme]["LK"]: continue
    c = LO[nme]; r5 = (3 * c["M_lens"] * 1e14 / (4 * math.pi * 500 * N.C.critical_density(c["z"]).to("Msun/Mpc3").value)) ** (1 / 3)
    if N.covered(a, d, c["z"], r5): q.append((cyl_l(a, d, c["z"], r5) * KR, c["LK"]))
q = np.array(q); x = np.log10(q[:, 0] / q[:, 1]); P(f"LoCuSS in K light: counted over published, {len(x)} clusters: mean {x.mean():+.3f} +- {x.std(ddof=1) / math.sqrt(len(x)):.3f} dex, ratio of sums {math.log10(q[:, 0].sum() / q[:, 1].sum()):+.3f}"); RES["locuss_K"] = [x.mean(), x.std(ddof=1) / math.sqrt(len(x)), math.log10(q[:, 0].sum() / q[:, 1].sum()), KR]
# ---- light lost in big central galaxies: Siena atlas total r magnitudes (curve of growth) against the table's, for the centrals counted
SG = fits.open(os.path.join(N.REPO, "_external_data", "dtf1_desi_tf", "sga_fits", "SGA-2020.fits"), memmap=True); SG = next(h.data for h in SG if getattr(h, "columns", None) is not None and "RA" in h.columns.names and any("MTOT" in c for c in h.columns.names)); cn = SG.columns.names; mc = next(c for c in cn if c.startswith("R_") and "MTOT" in c); ec = next((c for c in cn if c.upper() in ("EBV", "EBV_SFD")), None); sa, sd, sm = (np.array(SG[c]).astype(float) for c in ("RA", "DEC", mc)); g = np.isfinite(sa) & np.isfinite(sd) & (sm > 5) & (sm < 20); sa, sd, sm = sa[g], sd[g], sm[g]; ST = cKDTree(N.vec(sa, sd)); ib = np.array([r[5] for r in N.raw]); ok = ib >= 0; ds, js = ST.query(N.vec(G["RA"][ib[ok]], G["DEC"][ib[ok]]), distance_upper_bound=math.radians(5 / 3600)); hs = np.isfinite(ds); df = G["APP_MAG_R"][ib[ok]][hs] - sm[js[hs]]
P(f"Siena atlas ({mc}, extinction column {ec}): {int(hs.sum())} of {int(ok.sum())} centrals matched; table minus atlas magnitude median {np.median(df):+.3f}, 16 to 84 % {np.percentile(df, 16):+.3f} to {np.percentile(df, 84):+.3f}"); lost = []
for c, j in enumerate(N.J):
    z = N.zc[j]; q = ST.query_ball_point(N.vec(N.ra[j], N.de[j]).reshape(-1), ang(.2, z)); q = [x for x in q if ib[c] < 0 or sm[x] < G["APP_MAG_R"][ib[c]] - .5]
    if q: lost.append((c, z, min(sm[x] for x in q)))
P(f"  clusters with an atlas galaxy more than 0.5 mag brighter than the central counted (or none counted) within 200 kpc: {len(lost)} of {len(N.J)}; z of them " + ", ".join(f"{z:.3f}" for _, z, _ in lost[:14])); RES["sga"] = [int(hs.sum()), float(np.median(df)), len(lost)]
json.dump(RES, open(os.path.join(HERE, "cld08_lost.json"), "w"), indent=1); open(os.path.join(HERE, "cld08_lost.out"), "w").write("\n".join(OUT) + "\n")
