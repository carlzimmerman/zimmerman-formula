#!/usr/bin/env python3
"""GSH1 table: discs of FASHI DR2 (FAST telescope) that ALFALFA did not see, with hydrogen widths and masses, star masses and tilts from the Siena Galaxy Atlas.
python3 -B gsh1_build.py   No forecast of any model is computed here. Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, csv, json, math; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); [sys.path.insert(0, os.path.join(HERE, "..", d)) for d in ("APF1_apertif_fresh_outer_speeds", "DSC1_disc_ladder_fair_halos", "DSC2_line_width_ladder")]
import apf1 as P, apf1_light as LI, numpy as np, pandas as pd
from scipy.spatial import cKDTree
OUT = os.path.join(REPO, "_external_data", "gsh1", "fashi.npz"); FD = os.path.join(REPO, "_external_data", "fashi_dr2_2026_10_18")
xyz = lambda ra, dec: np.stack([np.cos(np.radians(dec)) * np.cos(np.radians(ra)), np.cos(np.radians(dec)) * np.sin(np.radians(ra)), np.sin(np.radians(dec))], 1)
def main():
    S = P.Out(); f = pd.read_csv(os.path.join(FD, "fashi_dr2.csv")); f.columns = [c.strip() for c in f.columns]; S(f"FASHI DR2: {len(f)} sources; columns {', '.join(f.columns[:12])} ...")
    c = pd.read_csv(os.path.join(FD, "fashi_alfalfa.csv")); r = np.log10(c.FASHI_S / 1000 / (c.ALFALFA_S / 1000)); w = np.log10(c.FASHI_W50 / c.ALFALFA_W50); g = np.isfinite(r) & np.isfinite(w); S(f"seen by both: {len(c)}; flux FASHI over ALFALFA {np.median(r[g]):+.3f} dex (spread {1.4826 * np.median(abs(r[g] - np.median(r[g]))):.3f}); width {np.median(w[g]):+.3f} (spread {1.4826 * np.median(abs(w[g] - np.median(w[g]))):.3f})")
    A = [LI.light(x) for x in csv.DictReader(open(LI.SGA))]; ra, dec, d26, z = (np.array([a[k] for a in A], float) for k in ("ra", "dec", "d26", "z")); ok = np.isfinite(ra) & np.isfinite(dec); T = cKDTree(xyz(ra[ok], dec[ok])); ix = np.flatnonzero(ok); J = json.load(open(os.path.join(HERE, "..", "APF1_apertif_fresh_outer_speeds", "apf1_light.json")))
    with open(LI.SGA) as h: extra = [(x["morphtype"], LI.f(x["ebv"]), LI.f(x["group_mult"])) for x in csv.DictReader(h)]
    p = xyz(f.ra.values, f.dec.values); near = T.query_ball_point(p, 2 * math.sin(math.radians(90 / 3600) / 2)); b3 = T.query_ball_point(p, 2 * math.sin(math.radians(180 / 3600) / 2)); best = np.full(len(f), -1); comp = np.zeros(len(f), int); cz = f.v_opt.values
    for i, n in enumerate(near):
        n = [ix[j] for j in n if not (z[ix[j]] > 0 and abs(z[ix[j]] * 299792.458 - cz[i]) > 500)]
        if n: s = [np.linalg.norm(xyz(ra[[j]], dec[[j]])[0] - p[i]) for j in n]; best[i] = n[int(np.argmin(s))] if len(n) == 1 else n[int(np.argmax([d26[j] for j in n]))]
        if best[i] >= 0: comp[i] = sum(1 for j in b3[i] if ix[j] != best[i] and not (z[ix[j]] > 0 and abs(z[ix[j]] * 299792.458 - cz[i]) > 1000))
    k = best >= 0; q = best[k]; F = f[k]; D_ = F.distance.values; fr = np.array([A[i]["fr"] for i in q], float); gr = np.array([A[i]["gr"] for i in q], float); good = (fr > 0) & (gr > -0.3) & (gr < 1.6); ms = np.where(good, np.log10(0.5 * np.where(fr > 0, fr, 1) * D_ ** 2) + J["fr"]["c0"] + J["fr"]["c1"] * (np.clip(gr, -.3, 1.6) - 0.6), np.nan); seen = np.isin(F.fashi_id.values, c.FASHI_ID.values)
    np.savez(OUT, n=F.fashi_id.values, ra=F.ra.values, dec=F.dec.values, cz=F.v_opt.values, D=D_, eD=F.distance_err.values, W=F.W_50.values, eW=F.W_50_err.values, W20=F.W_20.values, snr=F.snr.values, mhi=F.mass.values, emhi=F.mass_err.values, Sb=F.S_bf.values, Ss=F.S_sum.values, sba=np.array([A[i]["ba"] for i in q], float), a50=np.array([A[i]["a50"] for i in q], float), d26=d26[q], gr=gr, msS=ms, ebv=np.array([extra[i][1] for i in q]), morph=np.array([extra[i][0] for i in q]), comp=comp[k], seen=seen, sga=q)
    m = F.mass.values; mine = np.log10(2.356e5 * D_ ** 2 * F.S_bf.values / 1000); S(f"matched to the atlas {int(k.sum())}, of them not in ALFALFA {int((~seen).sum())}; listed hydrogen mass minus 2.356e5 D^2 S: {np.nanmedian(m - mine):+.3f}; distance times 70 over cz: {np.nanmedian(D_ * 70 / cz[k]):.3f}")
    u = np.isfinite(ms) & ~seen; S(f"new and with star mass: {int(u.sum())}; no other atlas galaxy within 3 arcmin at like redshift: {int((u & (comp[k] == 0)).sum())}"); open(os.path.join(HERE, "gsh1_build.out"), "w").write("\n".join(S.L) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
if __name__ == "__main__": main()
